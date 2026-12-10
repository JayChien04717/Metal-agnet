"""Independent FEniCSx (dolfinx 0.10) cross-check of the design6 steady report case solved by cryo_thermal.py.

Same physics and inputs (config_design6.json, report_case), different discretization of the interfaces:
- One conformal gmsh mesh of all bodies (gmsh OCC fragment), continuous P1 temperature.
- Each contact (chip glue, PCB-base Kapitza + pressed contact, back-shell seam) is an explicit thin slab of
  thickness t with through-thickness conductivity k_z(T) = t * h(T), h = a * T^n, and ~zero lateral conductivity.
  In 1D this gives exactly q = a/(n+1) * (Th^(n+1) - Tc^(n+1)), the integrated law cryo_thermal.py uses, so the
  slab method reproduces the same law with no node-to-surface coupling code.
  Chip and PCB slabs are carved out of the Cu base and surrounded by a thin vacuum moat (so no slab side touches cold
  Cu); they are carved out of the Cu base (top 0.40 mm of the shelf ring / 2 x 50 um of the island); the
  slab thickness does not change the exact slab law, and the chip slab is thick so that several elements resolve the
  strongly nonlinear GE profile (T rises ~45 % across it). The seam slab fills the 20 um CAD gap between the back-shell land (z = -0.488) and the base island (z = -0.508).
- Cold plate: nonlinear Robin boundary q = a/2 (T^2 - T_mxc^2) on the back-shell z = 3.3 face.
- Lagrange P1 temperature by default (P2 is available through --levels scale:2 but needs more memory).
- Newton on UFL-derived Jacobian, assembled by dolfinx, solved with scipy spsolve (this Windows dolfinx has no PETSc).

Run (fenicsx env):  python sample_holder/thermal_test/scripts/fenicsx_steady_crosscheck.py [--levels 1.0:1 0.7:2 ...]
Writes results/<UTC>_design6_fenicsx_crosscheck/{run.json, inputs/, code/, raw/, summaries/, figures/, logs/}.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import platform
import shutil
import sys
import time
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("I_MPI_FABRICS", "shm")  # Intel MPI singleton init fails on this machine without it

HERE = Path(__file__).resolve().parents[1]  # thermal_test/
SCRIPTS = HERE / "scripts"
sys.path.insert(0, str(SCRIPTS))
if sys.platform.startswith("win32"):
    import fenicsx_win_mingw  # noqa: F401,E402  (FFCx JIT through MinGW gcc; no MSVC here)

import gmsh  # noqa: E402
import numpy as np  # noqa: E402
import scipy  # noqa: E402
import scipy.sparse.linalg as spla  # noqa: E402
import ufl  # noqa: E402
import dolfinx  # noqa: E402
from dolfinx import fem  # noqa: E402
from dolfinx import mesh as dmesh  # noqa: E402
from dolfinx.io import gmsh as dgmsh  # noqa: E402
from mpi4py import MPI  # noqa: E402

CFG_PATH = HERE / "config_design6.json"
REF_CASES = HERE / "results" / "20261205T132626Z_design6" / "summaries" / "cases.json"

TAG = dict(base=1, cover=2, pcb=3, chip=4, chip_slab=11, pcb_kapitza=12, pcb_pressed=13, seam=14)
SLAB_T_MM = dict(chip_slab=0.40, pcb_kapitza=0.05, pcb_pressed=0.05, seam=0.020)
LATERAL = 1e-4  # slab lateral / through-thickness conductivity ratio


def screw_force(c):
    return c["screws"] * c["torque_Nm"] / (c["nut_factor_K"] * c["screw_d_m"])


# ------------------------------------------------------------------ geometry + mesh (gmsh, mm)


def build_gmsh(cfg, par, scale, say):
    g = cfg["geometry"]
    m = g["mesh_mm"]
    pc = g["pcb"]
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("design6_fenicsx")
    occ = gmsh.model.occ
    base = occ.importShapes(str((HERE / g["base_step"]).resolve()))
    cover = occ.importShapes(str((HERE / g["cover_step"]).resolve()))
    # PCB (same construction as run_design6.pcb_builder)
    sx, sy = pc["size_mm"]
    t = pc["thickness_mm"]
    r = occ.addRectangle(-sx / 2, -sy / 2, -t, sx, sy, roundedRadius=pc["corner_r_mm"])
    vol = [e for e in occ.extrude([(2, r)], 0, 0, t) if e[0] == 3]
    cx, cy = pc["cutout_mm"]
    tools = [(3, occ.addBox(-cx / 2, -cy / 2, -t - 0.1, cx, cy, t + 0.2))]
    for hx, hy in par["pcb"]["mounting_holes"]["positions_mm"]:
        tools.append((3, occ.addCylinder(hx, hy, -t - 0.1, 0, 0, t + 0.2, pc["hole_d_mm"] / 2)))
    for bx in (-8.05, 8.05):
        for by in (-8.05, 8.05):
            tools.append((3, occ.addCylinder(bx, by, -t - 0.1, 0, 0, t + 0.2, pc["cap_bolt_hole_d_mm"] / 2)))
    pcb, _ = occ.cut(vol, tools)
    cb = g["chip_box_mm"]
    chip = [(3, occ.addBox(-cb["x"] / 2, -cb["y"] / 2, cb["z_bottom"], cb["x"], cb["y"], cb["z_top"] - cb["z_bottom"]))]
    occ.synchronize()

    def base_copy():
        return occ.copy(base)

    # chip glue slab: the shelf ring under the chip footprint only. The 0.15 mm of shelf outside the chip footprint is
    # removed in the slab band (vacuum moat, see below): a slab side touching cold Cu lets heat leak diagonally from
    # the chip edge through k_z and adds ~5 % effective glue area (seen in the first runs).
    tc = SLAB_T_MM["chip_slab"]
    shelf = 10.3
    cxb, cyb = g["chip_box_mm"]["x"], g["chip_box_mm"]["y"]
    chip_slab, _ = occ.intersect([(3, occ.addBox(-cxb / 2, -cyb / 2, -0.5 - tc, cxb, cyb, tc))], base_copy())
    moat_chip, _ = occ.cut([(3, occ.addBox(-shelf / 2, -shelf / 2, -0.5 - tc, shelf, shelf, tc))],
                           [(3, occ.addBox(-cxb / 2, -cyb / 2, -0.5 - tc - 0.01, cxb, cyb, tc + 0.02))])
    # PCB slabs: PCB outline grown by 0.1 mm (stays 0.05 mm inside the back-shell land opening), minus the shelf
    zi = -t  # -0.508 island top
    grow = 0.1

    def pcb_band(z0, dz):
        rr = occ.addRectangle(-sx / 2 - grow, -sy / 2 - grow, z0, sx + 2 * grow, sy + 2 * grow,
                              roundedRadius=pc["corner_r_mm"] + grow)
        v = [e for e in occ.extrude([(2, rr)], 0, 0, dz) if e[0] == 3]
        v, _ = occ.cut(v, [(3, occ.addBox(-shelf / 2, -shelf / 2, z0 - 0.01, shelf, shelf, dz + 0.02))])
        out, _ = occ.intersect(v, base_copy())
        return out

    tk, tp = SLAB_T_MM["pcb_kapitza"], SLAB_T_MM["pcb_pressed"]
    pcb_kap = pcb_band(zi - tk, tk)
    pcb_press = pcb_band(zi - tk - tp, tp)
    # same for the PCB slabs: a 0.04 mm vacuum moat around their outline (inside the back-shell land opening)
    moat_w = 0.04
    r_out = occ.addRectangle(-sx / 2 - grow - moat_w, -sy / 2 - grow - moat_w, zi - tk - tp, sx + 2 * (grow + moat_w),
                             sy + 2 * (grow + moat_w), roundedRadius=pc["corner_r_mm"] + grow + moat_w)
    r_in = occ.addRectangle(-sx / 2 - grow, -sy / 2 - grow, zi - tk - tp, sx + 2 * grow, sy + 2 * grow,
                            roundedRadius=pc["corner_r_mm"] + grow)
    v_out = [e for e in occ.extrude([(2, r_out)], 0, 0, tk + tp) if e[0] == 3]
    v_in = [e for e in occ.extrude([(2, r_in)], 0, 0, tk + tp) if e[0] == 3]
    moat_pcb, _ = occ.cut(v_out, v_in)
    # seam slab: fills the CAD gap z = -0.508 .. -0.488 where the back-shell land is over the base island
    ts = SLAB_T_MM["seam"]
    cov_dn = occ.copy(cover)
    occ.translate(cov_dn, 0, 0, -ts)
    base_up = base_copy()
    occ.translate(base_up, 0, 0, ts)
    band = [(3, occ.addBox(-40, -40, zi, 80, 80, ts))]
    s1, _ = occ.intersect(band, cov_dn)
    seam, _ = occ.intersect(s1, base_up)
    seam, _ = occ.cut(seam, occ.copy(pcb))
    base, _ = occ.cut(base, moat_chip + moat_pcb)
    occ.synchronize()

    groups = [("chip_slab", chip_slab), ("pcb_kapitza", pcb_kap), ("pcb_pressed", pcb_press), ("seam", seam),
              ("chip", chip), ("pcb", pcb), ("cover", cover), ("base", base)]   # priority order
    flat = [dt_ for _, lst in groups for dt_ in lst]
    owners = [name for name, lst in groups for _ in lst]
    _, omap = occ.fragment(flat, [])
    occ.synchronize()
    vol_owner, multi = {}, {}
    for name, outs in zip(owners, omap):
        for d, tg in outs:
            if d != 3:
                continue
            if tg in vol_owner:
                multi.setdefault(tg, {vol_owner[tg]}).add(name)
            else:
                vol_owner[tg] = name
    overlaps = {}
    slabs = {"chip_slab", "pcb_kapitza", "pcb_pressed", "seam"}
    for tg, names in multi.items():
        solid = names - slabs
        if len(solid) > 1:
            overlaps[str(tg)] = dict(bodies=sorted(names), volume_mm3=occ.getMass(3, tg))
    for name in TAG:
        tags = [tg for tg, o in vol_owner.items() if o == name]
        if not tags:
            raise RuntimeError(f"no gmsh volume for {name}")
        gmsh.model.addPhysicalGroup(3, tags, TAG[name], name=name)
        say(f"  {name}: {len(tags)} volume(s), {sum(occ.getMass(3, x) for x in tags):.4f} mm^3")
    if overlaps:
        say("  WARNING overlapping solid bodies:", overlaps)

    # mesh sizes (mm): original run_design6 sizes, times `scale`
    f = gmsh.model.mesh.field
    hw = m["fine_box_halfwidth"]

    def box(x0, x1, y0, y1, z0, z1, v_in, v_out):
        b = f.add("Box")
        for k, v in dict(XMin=x0, XMax=x1, YMin=y0, YMax=y1, ZMin=z0, ZMax=z1, VIn=v_in, VOut=v_out).items():
            f.setNumber(b, k, v)
        return b

    fields = [box(-hw, hw, -hw, hw, m.get("fine_box_zmin", -3.0), 0.5, m["fine"] * scale, m["coarse"] * scale),
              box(-5.3, 5.3, -5.3, 5.3, -0.6, 0.05, m["chip"] * scale, m["coarse"] * scale),
              box(-40, 40, -40, 40, -0.62, -0.47, 0.6 * scale, m["coarse"] * scale),
              box(-5.3, 5.3, -5.3, 5.3, -0.5 - SLAB_T_MM["chip_slab"] - 0.05, -0.45, 0.1 * scale, m["coarse"] * scale)]
    fm = f.add("Min")
    f.setNumbers(fm, "FieldsList", fields)
    f.setAsBackgroundMesh(fm)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", m["coarse"] * scale)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.005)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)
    gmsh.model.mesh.generate(3)
    return overlaps


# ------------------------------------------------------------------ dolfinx model


def facet_data(msh, ct):
    """Midpoints (m) and the sorted pair of cell tags (0 = exterior) of every facet."""
    msh.topology.create_connectivity(2, 3)
    f2c = msh.topology.connectivity(2, 3)
    nf = msh.topology.index_map(2).size_local
    mid = dmesh.compute_midpoints(msh, 2, np.arange(nf, dtype=np.int32))
    ncell = msh.topology.index_map(3).size_local + msh.topology.index_map(3).num_ghosts
    ctag = np.zeros(ncell, dtype=np.int32)
    ctag[ct.indices] = ct.values
    off = f2c.offsets
    arr = f2c.array
    first = ctag[arr[off[:-1]]]
    two = (off[1:] - off[:-1]) == 2
    second = np.zeros(nf, dtype=np.int32)
    second[two] = ctag[arr[off[:-1][two] + 1]]
    pair = np.sort(np.c_[first, second], axis=1)
    return mid, pair


def linsolve(J, b):
    """Direct sparse solve (SuperLU). Limit on this machine: ~150k-dof P1 systems. A pyamg-preconditioned GMRES
    did not converge at 226k dofs (conductivity contrast ~1e8 between Cu and the slabs), so it is not used."""
    return spla.spsolve(J.tocsc(), b)


def setup_level(cfg, par, scale, say):
    """Mesh, cell/facet tags, contact areas and power-law parameters; shared by the steady and transient solvers."""
    t0 = time.time()
    overlaps = build_gmsh(cfg, par, scale, say)
    md = dgmsh.model_to_mesh(gmsh.model, MPI.COMM_WORLD, 0, gdim=3)
    gmsh.finalize()
    msh, ct = md.mesh, md.cell_tags
    msh.geometry.x[:] *= 1e-3  # mm -> m
    ncell = msh.topology.index_map(3).size_local
    nvert = msh.topology.index_map(0).size_local
    say(f"  mesh: {nvert} vertices, {ncell} tets, {time.time() - t0:.1f} s")
    counts = {n: int((ct.values == v).sum()) for n, v in TAG.items()}
    say("  tets per body:", counts)

    mid, pair = facet_data(msh, ct)
    z = mid[:, 2] * 1e3

    def sel(a, b, zz=None):
        p = np.sort([TAG.get(a, 0), TAG.get(b, 0)])
        ok = (pair[:, 0] == p[0]) & (pair[:, 1] == p[1])
        if zz is not None:
            ok &= np.abs(z - zz) < 1e-4
        return np.flatnonzero(ok).astype(np.int32)

    Tb = cfg["bath"]["T_mxc_K"]
    rc = cfg["loads"]["report_case"]
    P_chip, P_coax = rc["P_chip_W"], rc["P_coax_per_port_W"]
    tc = SLAB_T_MM["chip_slab"]
    ftags = {
        1: sel("cover", "ext", 3.3),                        # cold plate (bath)
        2: sel("chip", "ext", 0.0),                         # chip top: P_chip
        21: sel("chip", "chip_slab", -0.5),                 # chip glue, hot side
        22: sel("chip_slab", "base", -0.5 - tc),            # chip glue, cold side
        31: sel("pcb", "pcb_kapitza", -0.508),
        32: sel("pcb_pressed", "base", -0.508 - 0.1),
        41: sel("cover", "seam", -0.488),
        42: sel("seam", "base", -0.508),
    }
    ext_base = sel("base", "ext", -2.8)
    cen = mid[ext_base] * 1e3
    for i, p in enumerate(par["chip"]["ports"]):
        rr = np.hypot(cen[:, 0] - p["smp_pos_mm"][0], cen[:, 1] - p["smp_pos_mm"][1])
        ftags[100 + i] = ext_base[(rr > 2.7) & (rr < 4.0)]
    idx = np.concatenate(list(ftags.values()))
    val = np.concatenate([np.full(len(v), k, dtype=np.int32) for k, v in ftags.items()])
    o = np.argsort(idx)
    ft = dmesh.meshtags(msh, 2, idx[o], val[o])
    ds = ufl.Measure("ds", domain=msh, subdomain_data=ft)
    dS = ufl.Measure("dS", domain=msh, subdomain_data=ft)
    one = fem.Constant(msh, 1.0)

    def area(k, interior=False):
        return fem.assemble_scalar(fem.form(one * (dS(k) if interior else ds(k))))

    A = {"bath": area(1), "chip_top": area(2), "chip_glue": area(21, True), "chip_slab_bottom": area(22, True),
         "pcb_base": area(31, True), "pcb_slab_bottom": area(32, True), "seam": area(41, True),
         "seam_bottom": area(42, True)}
    A_coax = {i: area(100 + i) for i in range(len(par["chip"]["ports"]))}
    say("  areas mm^2:", {k: round(v * 1e6, 2) for k, v in A.items()},
        "coax ring", round(np.mean(list(A_coax.values())) * 1e6, 2))

    # material and interface laws (same inputs as run_design6.set_material_laws / layers_for)
    mat, it = cfg["materials"], cfg["interfaces"]
    cu, si, ro = mat["cu_ofhc"], mat["si"], mat["ro4350b"]
    glue = cfg["chip_mounts"][it["chip_glue"]["mount"]]
    F_seam, F_cp, F_pcb = (screw_force(it[n]) for n in ("seam", "cold_plate", "pcb_base"))
    a_seam = it["seam"]["c_F_W_NK2"] * F_seam / A["seam"]
    a_cp = it["cold_plate"]["c_F_W_NK2"] * F_cp / A["bath"]
    a_pcb_press = it["pcb_base"]["c_F_W_NK2"] * F_pcb / A["pcb_base"]
    laws = {  # name: (k0, n, lateral)  with k = k0 * T^n  [W/m/K]
        "base": (cu["k0_W_mK2"], 1.0, 1.0), "cover": (cu["k0_W_mK2"], 1.0, 1.0),
        "pcb": (ro["k0_W_mK"], ro["n"], 1.0), "chip": (si["k0_W_mK"], si["n"], 1.0),
        # slabs: k_z = t * h(T), h = a T^n
        "chip_slab": (tc * 1e-3 * glue["n"] * glue["k_per_area_W_m2Kn"], glue["n"] - 1.0, LATERAL),
        "pcb_kapitza": (SLAB_T_MM["pcb_kapitza"] * 1e-3 / it["pcb_base"]["A_K_m2K4_W"], 3.0, LATERAL),
        "pcb_pressed": (SLAB_T_MM["pcb_pressed"] * 1e-3 * a_pcb_press, 1.0, LATERAL),
        "seam": (SLAB_T_MM["seam"] * 1e-3 * a_seam, 1.0, LATERAL),
    }
    return SimpleNamespace(msh=msh, ct=ct, ft=ft, ds=ds, dS=dS, area=area, A=A, A_coax=A_coax, laws=laws, a_cp=a_cp,
                           Tb=Tb, P_chip=P_chip, P_coax=P_coax, overlaps=overlaps, counts=counts, ncell=ncell)


def solve_level(cfg, par, scale, say, degree=1):
    L = setup_level(cfg, par, scale, say)
    msh, ct, ds, dS, area, A, A_coax, laws, a_cp = L.msh, L.ct, L.ds, L.dS, L.area, L.A, L.A_coax, L.laws, L.a_cp
    Tb, P_chip, P_coax, overlaps, counts, ncell = L.Tb, L.P_chip, L.P_coax, L.overlaps, L.counts, L.ncell
    Q0 = fem.functionspace(msh, ("DG", 0))
    k0, nn, lat = fem.Function(Q0), fem.Function(Q0), fem.Function(Q0)
    for name, (a, n, l) in laws.items():
        dofs = Q0.dofmap.list[ct.find(TAG[name])].ravel()  # DG0 dof numbering differs from cell numbering
        k0.x.array[dofs], nn.x.array[dofs], lat.x.array[dofs] = a, n, l

    V = fem.functionspace(msh, ("Lagrange", degree))
    T = fem.Function(V)
    nvert = V.dofmap.index_map.size_local
    T.x.array[:] = Tb
    v = ufl.TestFunction(V)
    dx = ufl.Measure("dx", domain=msh, metadata={"quadrature_degree": 4 + 2 * degree})
    gT, gv = ufl.grad(T), ufl.grad(v)
    k = k0 * T ** nn
    q_cp = a_cp / 2.0 * (T ** 2 - Tb ** 2)
    F = k * (lat * (gT[0] * gv[0] + gT[1] * gv[1]) + gT[2] * gv[2]) * dx + q_cp * v * ds(1)
    F -= fem.Constant(msh, P_chip / A["chip_top"]) * v * ds(2)
    for i, Ai in A_coax.items():
        F -= fem.Constant(msh, P_coax / Ai) * v * ds(100 + i)
    Fform = fem.form(F)
    Jform = fem.form(ufl.derivative(F, T))
    t1 = time.time()
    for itn in range(60):
        R = fem.assemble_vector(Fform).array[:nvert]
        J = fem.assemble_matrix(Jform).to_scipy()[:nvert, :nvert]
        dT = linsolve(J, -R)
        x = T.x.array[:nvert]
        lim = np.min(np.where(dT < 0, -0.5 * x / np.minimum(dT, -1e-300), np.inf))
        alpha = min(1.0, lim)
        T.x.array[:nvert] = x + alpha * dT
        T.x.scatter_forward()
        rel = float(np.max(np.abs(alpha * dT) / T.x.array[:nvert]))
        say(f"    newton {itn}: alpha={alpha:.3f} max|dT|/T={rel:.2e}")
        if rel < 1e-10:
            break
    else:
        raise RuntimeError("Newton did not converge")
    newton_s = time.time() - t1

    def fmean(k_, interior=True):
        a_ = area(k_, interior)
        meas = dS(k_) if interior else ds(k_)
        return fem.assemble_scalar(fem.form((T("+") if interior else T) * meas)) / a_

    dxt = ufl.Measure("dx", domain=msh, subdomain_data=ct)
    bodies = {}
    V2c = V.dofmap.list
    for name in ("base", "cover", "pcb", "chip"):
        cells = ct.find(TAG[name])
        dofs = np.unique(V2c[cells])
        vol = fem.assemble_scalar(fem.form(one * dxt(TAG[name])))
        bodies[name] = dict(min=float(T.x.array[dofs].min()), max=float(T.x.array[dofs].max()),
                            mean=float(fem.assemble_scalar(fem.form(T * dxt(TAG[name]))) / vol))
    P_in = P_chip + len(A_coax) * P_coax
    P_out = fem.assemble_scalar(fem.form(q_cp * ds(1)))
    s = dict(
        T_coldface=fmean(1, False), T_cover_seam=fmean(41), T_base_seam=fmean(42),
        T_chip_bottom_glued=fmean(21), T_pedestal=fmean(22), T_chip_top_mean=fmean(2, False),
        bodies=bodies, P_in_W=P_in, P_to_bath_W=P_out, energy_balance_rel=(P_out - P_in) / P_in,
        newton_iters=itn + 1, newton_s=round(newton_s, 1),
        mesh=dict(scale=scale, degree=degree, dofs=int(nvert), tets=int(ncell), tets_per_body=counts),
        contact_areas_mm2={k_: v_ * 1e6 for k_, v_ in A.items()}, body_overlaps=overlaps,
    )
    s["T_chip_max"] = bodies["chip"]["max"]
    s["dT_breakdown"] = {
        "cold_plate_contact": s["T_coldface"] - Tb,
        "back_shell_bulk": s["T_cover_seam"] - s["T_coldface"],
        "seam_contact": s["T_base_seam"] - s["T_cover_seam"],
        "base_bulk": s["T_pedestal"] - s["T_base_seam"],
        "ge_glue_interface": s["T_chip_bottom_glued"] - s["T_pedestal"],
        "chip_bulk_to_hottest": s["T_chip_max"] - s["T_chip_bottom_glued"],
    }
    say(f"  T_chip_max = {s['T_chip_max'] * 1e3:.6f} mK, PCB max dT = {(bodies['pcb']['max'] - Tb) * 1e6:.3f} uK, "
        f"balance {s['energy_balance_rel']:.1e}, {s['newton_iters']} it")
    return s, msh, T, ct


def analytic_glue(cfg, T_ped, area_m2):
    """1D check: chip temperature from the GE law alone, P = kA * A * (Tc^n - Tp^n)."""
    g = cfg["chip_mounts"][cfg["interfaces"]["chip_glue"]["mount"]]
    P = cfg["loads"]["report_case"]["P_chip_W"]
    return (P / (g["k_per_area_W_m2Kn"] * area_m2) + T_ped ** g["n"]) ** (1.0 / g["n"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--levels", nargs="+", default=["1.0:1", "0.7:1"],
                    help="scale:degree pairs; scale = mesh size factor vs the run_design6 sizes, degree = Lagrange order")
    args = ap.parse_args()
    cfg = json.loads(CFG_PATH.read_text(encoding="utf-8"))
    par = json.loads((HERE / cfg["geometry"]["package_params"]).read_text(encoding="utf-8"))
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run = HERE / "results" / f"{stamp}_design6_fenicsx_crosscheck"
    for d in ("inputs", "code", "raw", "summaries", "figures", "logs"):
        (run / d).mkdir(parents=True, exist_ok=True)
    shutil.copy(CFG_PATH, run / "inputs" / CFG_PATH.name)
    for f in ("fenicsx_steady_crosscheck.py", "fenicsx_win_mingw.py"):
        shutil.copy(SCRIPTS / f, run / "code" / f)
    log = open(run / "logs" / "solve.log", "w", encoding="utf-8")

    def say(*a):
        msg = " ".join(str(x) for x in a)
        print(msg, flush=True)
        log.write(msg + "\n")
        log.flush()

    t0 = time.time()
    levels = {}
    for lv in args.levels:
        sc, deg = float(lv.split(":")[0]), int(lv.split(":")[1])
        say(f"== level {lv}: mesh scale {sc}, P{deg}")
        s, msh, T, ct = solve_level(cfg, par, sc, say, deg)
        s["analytic_glue_T_chip_K"] = analytic_glue(cfg, s["T_pedestal"], s["contact_areas_mm2"]["chip_glue"] * 1e-6)
        levels[lv] = s
        np.savez_compressed(run / "raw" / f"field_s{sc}_P{deg}.npz", dof_xyz=T.function_space.tabulate_dof_coordinates(),
                            T=T.x.array, cells=msh.geometry.dofmap, cell_tags=ct.values, cell_tag_idx=ct.indices)

    Tb = cfg["bath"]["T_mxc_K"]
    ref = next(c for c in json.loads(REF_CASES.read_text(encoding="utf-8")) if c["tag"] == "report_case")
    fine = levels[args.levels[-1]]
    keys = ["T_chip_max", "T_chip_top_mean", "T_chip_bottom_glued", "T_pedestal", "T_base_seam", "T_cover_seam",
            "T_coldface"]
    comp = {}
    for k_ in keys:
        r_, f_ = ref[k_], fine[k_]
        comp[k_] = dict(cryo_thermal_K=r_, fenicsx_K=f_, rise_above_mxc_rel_diff=((f_ - Tb) - (r_ - Tb)) / (r_ - Tb))
    for b in ("base", "cover", "pcb", "chip"):
        r_, f_ = ref["bodies"][b]["max"], fine["bodies"][b]["max"]
        comp[f"{b}_max"] = dict(cryo_thermal_K=r_, fenicsx_K=f_, rise_above_mxc_rel_diff=((f_ - Tb) - (r_ - Tb)) / (r_ - Tb))
    comp["dT_breakdown"] = {k_: dict(cryo_thermal_K=ref["dT_breakdown"][k_], fenicsx_K=fine["dT_breakdown"][k_],
                                     rel_diff=(fine["dT_breakdown"][k_] - ref["dT_breakdown"][k_]) / ref["dT_breakdown"][k_])
                            for k_ in ref["dT_breakdown"]}
    comp["T_chip_max_by_level_K"] = {lv: levels[lv]["T_chip_max"] for lv in args.levels}
    comp["T_chip_rise_rel_diff_vs_cryo_thermal_by_level"] = {
        lv: ((levels[lv]["T_chip_max"] - Tb) - (ref["T_chip_max"] - Tb)) / (ref["T_chip_max"] - Tb) for lv in args.levels}
    comp["analytic_glue_T_chip_K"] = dict(
        cryo_thermal_area=analytic_glue(cfg, ref["T_pedestal"], 37.35e-6),
        fenicsx_area=analytic_glue(cfg, fine["T_pedestal"], fine["contact_areas_mm2"]["chip_glue"] * 1e-6))
    out = dict(reference_run="20261205T132626Z_design6 (report_case)", levels=levels, comparison_finest=comp)
    (run / "summaries" / "crosscheck.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    say("T_chip_max by level:", {lv: round(v * 1e3, 6) for lv, v in comp["T_chip_max_by_level_K"].items()}, "mK")
    say("analytic 1D glue check:", {k_: round(v * 1e3, 6) for k_, v in comp["analytic_glue_T_chip_K"].items()}, "mK")
    say(f"comparison (last level {args.levels[-1]}):")
    for k_, c in comp.items():
        if isinstance(c, dict) and "fenicsx_K" in c:
            say(f"  {k_}: cryo_thermal {c['cryo_thermal_K'] * 1e3:.6f} mK, fenicsx {c['fenicsx_K'] * 1e3:.6f} mK, "
                f"rise diff {c['rise_above_mxc_rel_diff'] * 100:+.2f} %")
    for k_, c in comp["dT_breakdown"].items():
        say(f"  dT {k_}: cryo_thermal {c['cryo_thermal_K']:.4e} K, fenicsx {c['fenicsx_K']:.4e} K, {c['rel_diff'] * 100:+.2f} %")

    runinfo = dict(
        run_id=run.name, created_utc=stamp, status="test_sandbox_not_adopted",
        purpose="independent FEniCSx cross-check of the cryo_thermal.py steady report case (design6, 1 pW chip, 0.1 nW/port coax)",
        parent_run="20261205T132626Z_design6",
        method=("conformal gmsh mesh of all bodies; interfaces as thin anisotropic slabs with k_z = t*h(T) (exact integrated "
                "power-law flux in 1D); nonlinear Robin cold-plate; P1 Lagrange; Newton with UFL Jacobian; scipy spsolve"),
        slab_thickness_mm=SLAB_T_MM, slab_lateral_ratio=LATERAL,
        geometry_differences=["vacuum moats: 0.15 mm of shelf ring outside the chip footprint and a 0.04 mm ring around the PCB slab, both in the slab band, are removed from the Cu base",
                              "chip and PCB slabs replace the top 0.40 mm of the shelf ring (chip) / 100 um of the island (PCB) of the Cu base",
                              "seam slab fills the 20 um CAD gap; cryo_thermal couples the faces across it directly"],
        environment=dict(python=sys.version.split()[0], platform=platform.platform(), dolfinx=dolfinx.__version__,
                         ufl=ufl.__version__, gmsh=gmsh.__version__, linear_solver="scipy spsolve (SuperLU)", numpy=np.__version__, scipy=scipy.__version__,
                         conda_env="fenicsx (conda-forge fenics-dolfinx 0.10.0, no PETSc on win-64)",
                         jit_compiler="MinGW-w64 gcc via scripts/fenicsx_win_mingw.py (no MSVC on this machine)"),
        validation=dict(energy_balance="reported per level", mesh_convergence="mesh scale x element degree levels, see summaries/crosscheck.json"),
        wall_time_s=round(time.time() - t0, 1),
    )
    (run / "run.json").write_text(json.dumps(runinfo, indent=1), encoding="utf-8")
    say(f"done in {time.time() - t0:.1f} s -> {run}")


if __name__ == "__main__":
    main()
