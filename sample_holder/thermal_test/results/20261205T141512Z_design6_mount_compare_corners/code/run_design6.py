"""Run the design6 cryogenic thermal test: steady report case and sweeps (transients: run_transient_design6.py).

Usage (qmetal env):  python sample_holder/thermal_test/run_design6.py [--quick]
Writes results/<UTC timestamp>_design6/{run.json, inputs/, code/, raw/, summaries/, figures/, logs/}.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import pickle
import platform
import shutil
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]  # thermal_test/
SCRIPTS = HERE / "scripts"
sys.path.insert(0, str(SCRIPTS))
import cryo_thermal as ct  # noqa: E402

CFG_PATH = HERE / "config_design6.json"
BODIES = ("base", "cover", "pcb", "chip")


def screw_force(c):
    return c["screws"] * c["torque_Nm"] / (c["nut_factor_K"] * c["screw_d_m"])


def pcb_builder(pc, par):
    def build(occ):
        sx, sy = pc["size_mm"]
        t = pc["thickness_mm"]
        r = occ.addRectangle(-sx / 2, -sy / 2, -t, sx, sy, roundedRadius=pc["corner_r_mm"])
        ext = occ.extrude([(2, r)], 0, 0, t)
        vol = [e for e in ext if e[0] == 3]
        cx, cy = pc["cutout_mm"]
        tools = [(3, occ.addBox(-cx / 2, -cy / 2, -t - 0.1, cx, cy, t + 0.2))]
        for hx, hy in par["pcb"]["mounting_holes"]["positions_mm"]:
            tools.append((3, occ.addCylinder(hx, hy, -t - 0.1, 0, 0, t + 0.2, pc["hole_d_mm"] / 2)))
        for bx in (-8.05, 8.05):
            for by in (-8.05, 8.05):
                tools.append((3, occ.addCylinder(bx, by, -t - 0.1, 0, 0, t + 0.2, pc["cap_bolt_hole_d_mm"] / 2)))
        occ.cut(vol, tools)
        occ.synchronize()
    return build


def set_material_laws(bodies, mat):
    """Low-T power laws k = k0*T^n, C = c0*T^cn from config `materials` (v2, sourced)."""
    cu, si, pc = mat["cu_ofhc"], mat["si"], mat["ro4350b"]
    laws = {"base": (cu["k0_W_mK2"], 1.0, cu["gamma_v_J_m3K2"], 1.0),
            "cover": (cu["k0_W_mK2"], 1.0, cu["gamma_v_J_m3K2"], 1.0),
            "pcb": (pc["k0_W_mK"], pc["n"], pc["c0_J_m3K"], pc["cn"]),
            "chip": (si["k0_W_mK"], si["n"], si["C3_J_m3K4"], 3.0)}
    for b in bodies:
        b.k0, b.n, b.c0, b.cn = laws[b.name]
    return bodies


def build_model(cfg, mesh_cache: Path):
    g = cfg["geometry"]
    m = g["mesh_mm"]
    mat = cfg["materials"]
    g = {k: v for k, v in g.items() if k != "chip_contact"}   # contact footprint does not change the mesh
    key = json.dumps(g, sort_keys=True)          # mesh depends on geometry only; laws are set below
    if mesh_cache.exists():
        with open(mesh_cache, "rb") as f:
            k, bodies = pickle.load(f)
        if k == key or (isinstance(k, str) and k.startswith("[") and json.loads(k)[0] == g):
            return ct.Model(set_material_laws(bodies, mat))
    par = json.loads((HERE / g["package_params"]).read_text(encoding="utf-8"))
    hw = m["fine_box_halfwidth"]
    fine = (-hw, hw, -hw, hw, m.get("fine_box_zmin", -3.0), 0.5)
    base = ct.mesh_body("base", 1.0, 1.0, step_path=(HERE / g["base_step"]).resolve(),
                        size_coarse=m["coarse"], size_fine=m["fine"], fine_box_mm=fine, c0=1.0, cn=1.0)
    cover = ct.mesh_body("cover", 1.0, 1.0, step_path=(HERE / g["cover_step"]).resolve(),
                         size_coarse=m["coarse"], size_fine=m["fine"], fine_box_mm=fine, c0=1.0, cn=1.0)
    pcb = ct.mesh_body("pcb", 1.0, 1.0, builder=pcb_builder(g["pcb"], par),
                       size_coarse=g["pcb"]["mesh_mm"], c0=1.0, cn=1.0)
    cb = g["chip_box_mm"]
    chip = ct.mesh_body("chip", 1.0, 1.0,
                        box_mm=(-cb["x"] / 2, -cb["y"] / 2, cb["z_bottom"], cb["x"], cb["y"],
                                cb["z_top"] - cb["z_bottom"]),
                        size_coarse=m["chip"], c0=1.0, cn=1.0)
    bodies = [base, cover, pcb, chip]
    mesh_cache.parent.mkdir(parents=True, exist_ok=True)
    with open(mesh_cache, "wb") as f:
        pickle.dump((key, bodies), f)
    return ct.Model(set_material_laws(bodies, mat))


def mount_layers(cfg, mount, area, F=None, scale=1.0):
    """chip-to-Cu link from config `chip_mounts` (measured laws, see interface_sources).
    measured_glue: P/A = k_A (Tc^n - Tb^n)  ->  h = n k_A T^(n-1).
    dry_point_contacts: G = g_N F T^m on the bottom face, spread over its nominal area."""
    mt = cfg["chip_mounts"][mount]
    if mt["kind"] == "measured_glue":
        cc = cfg["geometry"].get("chip_contact", {"type": "ring"})
        if cc["type"] == "corners":
            # solid square islands: glued area 4*s^2; the STEP ring only covers part of each square (L-shape),
            # so scale the per-area law up to the full island area
            scale *= 4 * (cc["corner_island_mm"] * 1e-3) ** 2 / area
        return [(mt["n"] * mt["k_per_area_W_m2Kn"] * scale, mt["n"] - 1.0)]
    bc = mt["bottom_on_Cu"]
    F = mt["force_N"] if F is None else F
    return [(bc["G_per_N_W_K"] * F * scale / area, bc["m"])]


def layers_for(cfg, areas, scale_force=1.0, scale_kapitza=1.0, ge_um=None, mount=None):
    """scale_kapitza now scales the chip-mount conductance by 1/scale (kept name for the sweep API);
    ge_um is ignored in v2 (the measured glue law is boundary dominated, n ~ 4)."""
    it = cfg["interfaces"]
    mount = mount or it["chip_glue"]["mount"]
    out = {"chip_glue": mount_layers(cfg, mount, areas["chip_glue"], scale=1.0 / scale_kapitza)}
    for name in ("seam", "cold_plate"):
        c = it[name]
        out[name] = [(c["c_F_W_NK2"] * screw_force(c) * scale_force / areas[name], 1.0)]
    c = it["pcb_base"]
    out["pcb_base"] = [(1.0 / c["A_K_m2K4_W"], 3.0),
                       (c["c_F_W_NK2"] * screw_force(c) * scale_force / areas["pcb_base"], 1.0)]
    return out


def chip_contact_filter(cfg):
    """Footprint where the chip bottom touches (or is glued to) the Cu island.
    ring: whole shelf ring of the design6 STEP (37.35 mm^2); corners: 4 square islands at the chip corners."""
    cc = cfg["geometry"].get("chip_contact", {"type": "ring"})
    if cc["type"] == "ring":
        return None
    s = cc["corner_island_mm"]
    hx, hy = cfg["geometry"]["chip_box_mm"]["x"] / 2, cfg["geometry"]["chip_box_mm"]["y"] / 2
    return lambda x, y: (np.abs(x) > hx - s) & (np.abs(y) > hy - s)


def setup_interfaces(model, cfg):
    dummy = [(1.0, 1.0)]
    model.add_contact("chip_glue", "chip", -0.5, -1, "base", -0.5, +1, dummy, xy_filter=chip_contact_filter(cfg))
    model.add_contact("seam", "cover", -0.488, -1, "base", -0.508, +1, dummy)
    model.add_contact("pcb_base", "pcb", -0.508, -1, "base", -0.508, +1, dummy)
    model.add_bath("cold_plate", "cover", 3.3, +1, dummy, cfg["bath"]["T_mxc_K"])
    return {c["name"]: c["area_total"] for c in model.contacts + model.baths}


def apply_case(model, cfg, areas, scale_force=1.0, scale_kapitza=1.0, ge_um=None,
               P_chip=None, P_coax=None, mount=None):
    for name, lay in layers_for(cfg, areas, scale_force, scale_kapitza, ge_um, mount).items():
        model.set_layers(name, lay)
    model.clear_loads()
    P_chip = cfg["loads"]["P_chip_W"] if P_chip is None else P_chip
    P_coax = cfg["loads"]["P_coax_per_port_W"] if P_coax is None else P_coax
    model.add_surface_power("chip", ct.plane_tris(model.body("chip"), 0.0, +1), P_chip)
    if P_coax > 0:
        base = model.body("base")
        tris = ct.plane_tris(base, -2.8, -1)
        cen = base.xyz[tris].mean(axis=1) * 1e3
        par = json.loads((HERE / cfg["geometry"]["package_params"]).read_text(encoding="utf-8"))
        for p in par["chip"]["ports"]:
            r = np.hypot(cen[:, 0] - p["smp_pos_mm"][0], cen[:, 1] - p["smp_pos_mm"][1])
            model.add_surface_power("base", tris[(r > 2.7) & (r < 4.0)], P_coax)
    return P_chip + 8 * P_coax


def wmean(T, c, side="a"):
    if side == "a":
        return float((T[c["ia"]] * c["A"]).sum() / c["A"].sum())
    Tb = (T[c["ib"]] * c["w"]).sum(axis=1)
    return float((Tb * c["A"]).sum() / c["A"].sum())


def body_stats(model, T):
    out = {}
    for b in model.bodies:
        v = T[b.offset:b.offset + len(b.xyz)]
        V = model.Vn[b.offset:b.offset + len(b.xyz)]
        out[b.name] = dict(min=float(v.min()), mean=float((v * V).sum() / V.sum()), max=float(v.max()))
    return out


def summarize(model, T, Tb):
    con = {c["name"]: c for c in model.contacts}
    bath = model.baths[0]
    chip = model.body("chip")
    top = np.unique(ct.plane_tris(chip, 0.0, +1)) + chip.offset
    s = dict(
        T_bath=Tb, T_coldface=wmean(T, bath),
        T_cover_seam=wmean(T, con["seam"], "a"), T_base_seam=wmean(T, con["seam"], "b"),
        T_pedestal=wmean(T, con["chip_glue"], "b"),
        T_chip_bottom_glued=wmean(T, con["chip_glue"], "a"),
        T_chip_top_mean=float(T[top].mean()),
        bodies=body_stats(model, T),
    )
    s["T_chip_max"] = s["bodies"]["chip"]["max"]
    s["T_chip_min"] = s["bodies"]["chip"]["min"]
    s["dT_breakdown"] = {
        "cold_plate_contact": s["T_coldface"] - Tb,
        "back_shell_bulk": s["T_cover_seam"] - s["T_coldface"],
        "seam_contact": s["T_base_seam"] - s["T_cover_seam"],
        "base_bulk": s["T_pedestal"] - s["T_base_seam"],
        "ge_glue_interface": s["T_chip_bottom_glued"] - s["T_pedestal"],
        "chip_bulk_to_hottest": s["T_chip_max"] - s["T_chip_bottom_glued"],
    }
    return s


def save_field(path, model, T, extra=None):
    np.savez_compressed(path, T=T, Vn=model.Vn,
                        **{f"{b.name}_xyz": b.xyz for b in model.bodies},
                        **{f"{b.name}_tets": b.tets for b in model.bodies},
                        offsets=np.array([b.offset for b in model.bodies]),
                        names=np.array([b.name for b in model.bodies]), **(extra or {}))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="report case only (no sweeps)")
    args = ap.parse_args()
    cfg = json.loads(CFG_PATH.read_text(encoding="utf-8"))
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run = HERE / "results" / f"{stamp}_design6"
    for d in ("inputs", "code", "raw", "summaries", "figures", "logs"):
        (run / d).mkdir(parents=True, exist_ok=True)
    shutil.copy(CFG_PATH, run / "inputs" / CFG_PATH.name)
    for f in ("cryo_thermal.py", "run_design6.py", "plot_design6.py", "render_design6_3d.py"):
        if (SCRIPTS / f).exists():
            shutil.copy(SCRIPTS / f, run / "code" / f)
    log = open(run / "logs" / "solve.log", "w", encoding="utf-8")

    def say(*a):
        msg = " ".join(str(x) for x in a)
        print(msg, flush=True)
        log.write(msg + "\n")
        log.flush()

    t0 = time.time()
    model = build_model(cfg, HERE / "results" / "_mesh_cache" / "design6_mesh.pkl")
    for b in model.bodies:
        say(f"mesh {b.name}: {len(b.xyz)} nodes, {len(b.tets)} tets")
    say(f"mesh/setup {time.time() - t0:.1f} s, total DOF {model.N}")
    areas = setup_interfaces(model, cfg)
    say("contact areas mm^2:", {k: round(v * 1e6, 2) for k, v in areas.items()})
    forces = {n: screw_force(cfg["interfaces"][n]) for n in ("seam", "cold_plate", "pcb_base")}
    say("clamp forces N:", {k: round(v, 1) for k, v in forces.items()})
    Tb = cfg["bath"]["T_mxc_K"]
    results = []

    def run_case(tag, T_init, **kw):
        P_in = apply_case(model, cfg, areas, **kw)
        t1 = time.time()
        Tsol, nit = model.solve(T_init, tol=1e-9)
        Pout = sum(model.bath_power(Tsol).values())
        s = summarize(model, Tsol, Tb)
        s.update(tag=tag, params=kw, P_in_W=P_in, P_to_bath_W=Pout,
                 energy_balance_rel=(Pout - P_in) / P_in, newton_iters=nit,
                 wall_s=round(time.time() - t1, 1))
        results.append(s)
        say(f"[{tag}] {kw} -> T_chip_max={s['T_chip_max'] * 1e3:.6f} mK "
            f"(dT={(s['T_chip_max'] - Tb) * 1e6:.4g} uK), PCB max dT={(s['bodies']['pcb']['max'] - Tb) * 1e6:.3g} uK, "
            f"balance {s['energy_balance_rel']:.1e}, {nit} it, {s['wall_s']} s")
        return Tsol

    rc = cfg["loads"]["report_case"]
    T_rep = run_case("report_case", np.full(model.N, Tb), P_chip=rc["P_chip_W"], P_coax=rc["P_coax_per_port_W"])
    save_field(run / "raw" / "report_field.npz", model, T_rep)
    T_base = run_case("baseline", T_rep)
    save_field(run / "raw" / "baseline_field.npz", model, T_base)
    with open(run / "raw" / "mesh_surfaces.pkl", "wb") as f:
        pickle.dump({b.name: b.surfaces for b in model.bodies}, f)

    if not args.quick:
        sw = cfg["sweeps"]
        variants = [("baseline", {}),
                    ("force_x0.1", dict(scale_force=0.1)), ("force_x10", dict(scale_force=10.0)),
                    ("kapitza_x0.1", dict(scale_kapitza=0.1)), ("kapitza_x10", dict(scale_kapitza=10.0)),
                    ("ge_2nd_cooldown", dict(mount="ge7031_2nd_cooldown")),
                    ("apiezon_n", dict(mount="apiezon_n_1st_cooldown"))]
        for name, kw in variants:
            Ti = np.full(model.N, Tb)
            for P in sw["P_chip_W"]:
                Ti = run_case(f"Psweep:{name}", Ti, P_chip=P, **kw)
        Ti = np.full(model.N, Tb)
        for fs in sw["force_scale"]:
            Ti = run_case("force_sweep", Ti, scale_force=fs)
        for fs in sw["force_scale"]:
            Ti = run_case("force_sweep_coax1nW", Ti, scale_force=fs, P_coax=1e-9)
        for pc in sw["P_coax_per_port_W"]:
            Tc = run_case("coax_load", np.full(model.N, Tb), P_coax=pc)
            save_field(run / "raw" / "coax_field.npz", model, Tc)

    (run / "summaries" / "cases.json").write_text(json.dumps(results, indent=1), encoding="utf-8")

    runinfo = dict(
        run_id=run.name, created_utc=stamp, status="test_sandbox_not_adopted",
        purpose="cryogenic vacuum steady thermal conduction, design6 holder + PCB + chip: report case and sweeps",
        geometry_revision="design6_8port/output STEP files as found locally (hash not recorded by builder); PCB and chip rebuilt from package_params.json",
        solver="cryo_thermal.py: P1 tetra FEM, Newton, scipy spsolve; independent body meshes + node-to-surface interface coupling",
        environment=dict(python=sys.version.split()[0], platform=platform.platform(), numpy=np.__version__),
        mesh={b.name: dict(nodes=len(b.xyz), tets=len(b.tets)) for b in model.bodies},
        contact_areas_mm2={k: v * 1e6 for k, v in areas.items()},
        clamp_forces_N=forces,
        validation=dict(energy_balance="reported per case",
                        mesh_convergence="earlier holder+chip model: 1.8 % between 35.6k and 12.6k DOF; not repeated with PCB",
                        material_and_interface_coefficients="assumed, not measured"),
        wall_time_s=round(time.time() - t0, 1),
    )
    (run / "run.json").write_text(json.dumps(runinfo, indent=1), encoding="utf-8")
    say(f"done in {time.time() - t0:.1f} s -> {run}")
    print(run)


if __name__ == "__main__":
    main()
