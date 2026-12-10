"""FEniCSx (dolfinx 0.10) transients of the design6 holder, independent of cryo_thermal.py: the movie runs re-solved.

  --case pulse : steady report case, then the microwave heat pulse on the chip (config transient.microwave_pulse);
                 power-law materials, as run_transient_design6.py. Movie: make_movies_design6.py <run>.
  --case rt    : 300 K -> 10 mK cooldown driven by the reconstructed XLD MXC profile (transient.room_temperature_cooldown);
                 full-range tabulated k(T), C(T), as run_rt_cooldown_design6.py (GE 7031 ring mount only).
                 Movie: make_rt_cooldown_movie.py <run>.

Discretization: the conformal slab mesh of fenicsx_steady_crosscheck.py (setup_level), P1, backward Euler in enthalpy
form  (H(T) - H_old)/dt + div(-k grad T) = 0  with consistent quadrature (degree 2). Bulk k, dk/dT, H, C are evaluated
at quadrature points each Newton iteration (quadrature-element functions), so tabulated materials work; the contact
slabs keep their power laws in UFL and have no heat capacity (as the interfaces in cryo_thermal.py). Newton with the
exact Jacobian; linear solves by GMRES preconditioned with a SuperLU factorization that is reused until GMRES struggles.

Outputs are written in the layout the existing movie scripts read (per-body node fields; the contact slabs are left
out of the display bodies), plus raw/mesh_all_bodies.npz for plot_fenicsx_mesh.py.

Run (fenicsx env):  python sample_holder/thermal_test/scripts/fenicsx_transient.py --case pulse|rt [--scale 1.0]
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import platform
import shutil
import sys
import time
from pathlib import Path

import fenicsx_steady_crosscheck as fx  # sets I_MPI_FABRICS and the MinGW JIT patch first
import basix.ufl
import dolfinx
import numpy as np
import scipy.sparse.linalg as spla
import ufl
from dolfinx import fem

import cryo_thermal as ct_mod  # MaterialTable / LogTable only (input interpolation, no solver code)

HERE = fx.HERE
SCRIPTS = fx.SCRIPTS
BULK = ("base", "cover", "pcb", "chip")
SLABS = ("chip_slab", "pcb_kapitza", "pcb_pressed", "seam")
QDEG = 2


class PowerMat:
    """k = k0 T^n, C = c0 T^cn (volumetric)."""

    def __init__(self, k0, n, c0, cn):
        self.k0, self.n, self.c0, self.cn = k0, n, c0, cn

    def kdk(self, T):
        k = self.k0 * T ** self.n
        return k, self.n * k / T

    def H(self, T):
        return self.c0 * T ** (self.cn + 1.0) / (self.cn + 1.0)

    def C(self, T):
        return self.c0 * T ** self.cn


class TableMat:
    def __init__(self, tab):
        self.t = tab

    def kdk(self, T):
        return self.t.k.with_slope(T)

    def H(self, T):
        return self.t.H(T)

    def C(self, T):
        return self.t.C(T)


def power_materials(cfg):
    m = cfg["materials"]
    cu, si, ro = m["cu_ofhc"], m["si"], m["ro4350b"]
    return {"base": PowerMat(cu["k0_W_mK2"], 1.0, cu["gamma_v_J_m3K2"], 1.0),
            "cover": PowerMat(cu["k0_W_mK2"], 1.0, cu["gamma_v_J_m3K2"], 1.0),
            "pcb": PowerMat(ro["k0_W_mK"], ro["n"], ro["c0_J_m3K"], ro["cn"]),
            "chip": PowerMat(si["k0_W_mK"], si["n"], si["C3_J_m3K4"], 3.0)}


def table_materials(cfg):
    fr = cfg["full_range_materials"]
    out = {}
    for body, key in (("base", "cu_ofhc"), ("cover", "cu_ofhc"), ("chip", "si"), ("pcb", "ro4350b")):
        mm = fr[key]
        out[body] = TableMat(ct_mod.MaterialTable(mm["k_T_K"], mm["k_W_mK"], mm["c_T_K"],
                                                  np.asarray(mm["c_J_kgK"]) * mm["density_kg_m3"]))
    return out


class TransientModel:
    def __init__(self, L, mats, say):
        self.L, self.mats, self.say = L, mats, say
        msh, ctg = L.msh, L.ct
        self.V = fem.functionspace(msh, ("Lagrange", 1))
        self.n = self.V.dofmap.index_map.size_local
        self.T = fem.Function(self.V)
        qel = basix.ufl.quadrature_element(msh.topology.cell_name(), value_shape=(), degree=QDEG)
        self.Q = fem.functionspace(msh, qel)
        self.kq, self.dkq, self.Hq, self.Cq, self.Hold = (fem.Function(self.Q) for _ in range(5))
        self.cells = {b: ctg.find(fx.TAG[b]) for b in BULK}
        self.qdofs = {b: self.Q.dofmap.list[self.cells[b]] for b in BULK}
        self.Texpr = fem.Expression(self.T, self.Q.element.interpolation_points)
        self.Tb = fem.Constant(msh, L.Tb)
        self.inv_dt = fem.Constant(msh, 0.0)
        self.f_chip = fem.Constant(msh, 0.0)   # W/m^2 on the chip top
        self.f_coax = {i: fem.Constant(msh, 0.0) for i in L.A_coax}
        self._build_forms()

    def _build_forms(self):
        L, T = self.L, self.T
        msh = L.msh
        v, du = ufl.TestFunction(self.V), ufl.TrialFunction(self.V)
        md = {"quadrature_degree": QDEG, "quadrature_rule": "default"}
        dxq = ufl.Measure("dx", domain=msh, subdomain_data=L.ct, metadata=md)
        dxs = ufl.Measure("dx", domain=msh, subdomain_data=L.ct, metadata={"quadrature_degree": 6})
        bulk = sum((dxq(fx.TAG[b]) for b in BULK[1:]), dxq(fx.TAG[BULK[0]]))
        gT, gv = ufl.grad(T), ufl.grad(v)
        F = self.kq * ufl.inner(gT, gv) * bulk + self.inv_dt * (self.Hq - self.Hold) * v * bulk
        J = (self.kq * ufl.inner(ufl.grad(du), gv) + self.dkq * du * ufl.inner(gT, gv)
             + self.inv_dt * self.Cq * du * v) * bulk
        Fs = 0
        for name in SLABS:
            k0, n, lat = L.laws[name]
            k = k0 * T ** n
            Fs += k * (lat * (gT[0] * gv[0] + gT[1] * gv[1]) + gT[2] * gv[2]) * dxs(fx.TAG[name])
        Fs += L.a_cp / 2.0 * (T ** 2 - self.Tb ** 2) * v * L.ds(1)
        Fs -= self.f_chip * v * L.ds(2)
        for i, c in self.f_coax.items():
            Fs -= c * v * L.ds(100 + i)
        self.Fform = fem.form(F + Fs)
        self.Jform = fem.form(J + ufl.derivative(Fs, T, du))
        self.qbath = fem.form(L.a_cp / 2.0 * (T ** 2 - self.Tb ** 2) * L.ds(1))

    def set_loads(self, P_chip, P_coax):
        self.f_chip.value = P_chip / self.L.A["chip_top"]
        for i, c in self.f_coax.items():
            c.value = P_coax / self.L.A_coax[i]

    def update_q(self, with_H=True):
        Tq_all = self.Texpr.eval(self.L.msh, np.arange(self.L.ncell, dtype=np.int32))
        for b in BULK:
            Tq = np.maximum(Tq_all[self.cells[b]], 1e-6)
            d = self.qdofs[b]
            k, dk = self.mats[b].kdk(Tq)
            self.kq.x.array[d], self.dkq.x.array[d] = k, dk
            if with_H:
                self.Hq.x.array[d], self.Cq.x.array[d] = self.mats[b].H(Tq), self.mats[b].C(Tq)

    def store_H_old(self):
        self.update_q()
        self.Hold.x.array[:] = self.Hq.x.array

    def step(self, dt, tol=1e-8, maxit=40):
        """One backward-Euler step (dt = inf: steady). Returns Newton iterations."""
        self.inv_dt.value = 0.0 if not np.isfinite(dt) else 1.0 / dt
        n = self.n
        for it in range(maxit):
            self.update_q()
            R = fem.assemble_vector(self.Fform).array[:n]
            J = fem.assemble_matrix(self.Jform).to_scipy()[:n, :n].tocsc()
            dT = None
            if self.lu is not None:
                cnt = [0]
                x, info = spla.gmres(J, -R, M=spla.LinearOperator(J.shape, self.lu.solve), rtol=1e-11, atol=0.0,
                                     restart=40, maxiter=1, callback=lambda r: cnt.__setitem__(0, cnt[0] + 1),
                                     callback_type="pr_norm")
                if info == 0:
                    dT = x
                if info != 0 or cnt[0] > 25:
                    self.lu = None
            if dT is None:
                self.lu = spla.splu(J, permc_spec="COLAMD")
                self.n_factor += 1
                dT = self.lu.solve(-R)
            x = self.T.x.array[:n]
            lim = np.min(np.where(dT < 0, -0.5 * x / np.minimum(dT, -1e-300), np.inf))
            a = min(1.0, lim)
            self.T.x.array[:n] = x + a * dT
            self.T.x.scatter_forward()
            if np.max(np.abs(a * dT) / self.T.x.array[:n]) < tol:
                return it + 1
        self.say(f"    warning: Newton hit maxit (dt={dt:.3g})")
        return maxit

    lu = None
    n_factor = 0


# ------------------------------------------------------------------ output in the movie-script layout


def display_layout(model):
    """Per-body node sets (bulk bodies only; slabs left out) in the npz layout of run_design6.save_field."""
    L, V = model.L, model.V
    xyz = V.tabulate_dof_coordinates()
    names, offs, parts, idx = [], [], {}, []
    off = 0
    for b in BULK:
        cd = V.dofmap.list[L.ct.find(fx.TAG[b])]
        u, inv = np.unique(cd, return_inverse=True)
        parts[f"{b}_xyz"] = xyz[u]
        parts[f"{b}_tets"] = inv.reshape(cd.shape)
        names.append(b)
        offs.append(off)
        off += len(u)
        idx.append(u)
    return dict(names=np.array(names), offsets=np.array(offs), **parts), np.concatenate(idx)


def save_mesh_all(path, model):
    L, V = model.L, model.V
    xyz = V.tabulate_dof_coordinates()
    out = {}
    for b in fx.TAG:
        cd = V.dofmap.list[L.ct.find(fx.TAG[b])]
        u, inv = np.unique(cd, return_inverse=True)
        out[f"{b}_xyz"], out[f"{b}_tets"] = xyz[u], inv.reshape(cd.shape)
    np.savez_compressed(path, names=np.array(list(fx.TAG)), **out)


_DOFS = {}


def body_stats(model, T):
    """Node min / max / mean per bulk body (mean = plain node mean, for logging and curves)."""
    if not _DOFS:
        _DOFS.update({b: np.unique(model.V.dofmap.list[model.L.ct.find(fx.TAG[b])]) for b in BULK})
    return {b: dict(min=float(T[d].min()), max=float(T[d].max()), mean=float(T[d].mean())) for b, d in _DOFS.items()}


def settle_time(times, y, y_ref, tol, t_from=0.0):
    y = np.asarray(y)
    bad = np.flatnonzero((np.abs(y - y_ref) >= tol) & (times >= t_from))
    if len(bad) == 0:
        return float(t_from)
    k = bad[-1]
    return None if k + 1 >= len(times) else float(times[k + 1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=["pulse", "rt"], required=True)
    ap.add_argument("--scale", type=float, default=1.0, help="mesh size factor vs the run_design6 sizes")
    args = ap.parse_args()
    cfg = json.loads(fx.CFG_PATH.read_text(encoding="utf-8"))
    par = json.loads((HERE / cfg["geometry"]["package_params"]).read_text(encoding="utf-8"))
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    kind = "transient" if args.case == "pulse" else "rt_cooldown"
    run = HERE / "results" / f"{stamp}_design6_fenicsx_{kind}"
    for d in ("inputs", "code", "raw", "summaries", "figures", "logs"):
        (run / d).mkdir(parents=True, exist_ok=True)
    shutil.copy(fx.CFG_PATH, run / "inputs" / fx.CFG_PATH.name)
    for f in ("fenicsx_transient.py", "fenicsx_steady_crosscheck.py", "fenicsx_win_mingw.py", "cryo_thermal.py"):
        shutil.copy(SCRIPTS / f, run / "code" / f)
    log = open(run / "logs" / "solve.log", "w", encoding="utf-8")

    def say(*a):
        msg = " ".join(str(x) for x in a)
        print(msg, flush=True)
        log.write(msg + "\n")
        log.flush()

    t0 = time.time()
    L = fx.setup_level(cfg, par, args.scale, say)
    rc = cfg["loads"]["report_case"]
    mats = power_materials(cfg) if args.case == "pulse" else table_materials(cfg)
    model = TransientModel(L, mats, say)
    layout, disp = display_layout(model)
    save_mesh_all(run / "raw" / "mesh_all_bodies.npz", model)
    Tb = L.Tb
    model.set_loads(rc["P_chip_W"], rc["P_coax_per_port_W"])
    env = dict(python=sys.version.split()[0], platform=platform.platform(), dolfinx=dolfinx.__version__,
               ufl=ufl.__version__, numpy=np.__version__, conda_env="fenicsx",
               jit_compiler="MinGW-w64 gcc via scripts/fenicsx_win_mingw.py")
    common = dict(created_utc=stamp, status="test_sandbox_not_adopted", run_id=run.name,
                  solver=("dolfinx P1, conformal slab-interface mesh (fenicsx_steady_crosscheck.setup_level), backward Euler "
                          "in enthalpy form, consistent quadrature (degree 2), Newton + GMRES/SuperLU"),
                  mesh=dict(scale=args.scale, dofs=int(model.n), tets=int(L.ncell), tets_per_body=L.counts),
                  slab_heat_capacity="none (as the interfaces in cryo_thermal.py)",
                  environment=env, validation=dict(time_step_convergence="not checked (same time grid as the cryo_thermal run)"))

    if args.case == "pulse":
        model.T.x.array[:] = Tb
        model.step(np.inf, tol=1e-10, maxit=60)
        T_ss = model.T.x.array[:model.n].copy()
        ss = body_stats(model, T_ss)
        say("steady report case: chip max", round(ss["chip"]["max"] * 1e3, 6), "mK")
        mp = cfg["transient"]["microwave_pulse"]
        tp = mp["duration_s"]
        t_on = np.geomspace(mp["t_first_s"], tp, mp["steps_on"])
        t_off = tp + np.geomspace(mp["t_first_s"], mp["t_end_s"] - tp, mp["steps_off"])
        times = np.r_[0.0, t_on, t_off]
        F = [T_ss.copy()]
        t1 = time.time()
        for i in range(1, len(times)):
            on = times[i] <= tp * (1 + 1e-12)
            model.set_loads(rc["P_chip_W"] + (mp["P_pulse_W"] if on else 0.0), rc["P_coax_per_port_W"])
            model.store_H_old()
            nit = model.step(times[i] - times[i - 1])
            F.append(model.T.x.array[:model.n].copy())
            if i % 10 == 0:
                say(f"  pulse step {i}/{len(times) - 1} t={times[i]:.3g} s chip max {body_stats(model, F[-1])['chip']['max'] * 1e3:.4f} mK, {nit} it")
        say(f"pulse done in {time.time() - t1:.1f} s ({model.n_factor} factorizations)")
        F = np.array(F)
        series = {b: [body_stats(model, f)[b] for f in F] for b in BULK}
        sB = {b: {k: [s[k] for s in series[b]] for k in ("min", "mean", "max")} for b in BULK}
        settle = {b: dict(after_pulse_s=(lambda t: None if t is None else t - tp)(
            settle_time(times, sB[b]["max"], ss[b]["max"], mp["settle_criterion_K"], t_from=tp)),
            peak_dT_K=float(max(np.array(sB[b]["max"]) - ss[b]["max"]))) for b in BULK}
        say("settling:", json.dumps(settle))
        np.savez_compressed(run / "raw" / "pulse.npz", times=times, F=F[:, disp], t_pulse=tp)
        np.savez_compressed(run / "raw" / "steady_report_field.npz", T=T_ss[disp], **layout)
        (run / "summaries" / "transient.json").write_text(json.dumps(dict(
            T_mxc_K=Tb, steady=ss, report_loads=rc, pulse=dict(times_s=times.tolist(), bodies=sB, **mp),
            settle=settle)), encoding="utf-8")
        common.update(purpose="microwave heat pulse on the chip from the report-case steady state (FEniCSx re-solve of the movie run)",
                      parent_run="20261205T132630Z_design6_transient (cryo_thermal.py)",
                      materials="power laws from config materials (as run_transient_design6.py)")
    else:
        rt = cfg["transient"]["room_temperature_cooldown"]
        th = np.asarray(rt["mxc_profile_h"], float) * 3600.0
        lT = np.log(np.asarray(rt["mxc_profile_K"], float))

        def Tmxc(t):
            return float(np.exp(np.interp(t, th, lT)))

        t_sw = rt["phases_h"]["condensing"][0] * 3600.0
        t_pre = np.arange(0, t_sw + 1, rt["steps_precool_dt_min"] * 60.0)
        t_dil = np.arange(t_pre[-1] + rt["steps_dilution_dt_min"] * 60.0, rt["mxc_profile_h"][-1] * 3600 + 1,
                          rt["steps_dilution_dt_min"] * 60.0)
        times = np.r_[t_pre, t_dil]
        model.T.x.array[:] = Tmxc(0.0)
        F = [model.T.x.array[:model.n].copy()]
        say(f"DOF {model.n}, {len(times)} time points, MXC {Tmxc(0):.1f} K -> {Tmxc(times[-1]) * 1e3:.2f} mK")
        t1 = time.time()
        for i in range(1, len(times)):
            model.Tb.value = Tmxc(times[i])
            model.store_H_old()
            nit = model.step(times[i] - times[i - 1])
            F.append(model.T.x.array[:model.n].copy())
            if i % 20 == 0:
                say(f"  step {i}/{len(times) - 1} t={times[i] / 3600:.2f} h MXC={Tmxc(times[i]):.5g} K "
                    f"chip max={body_stats(model, F[-1])['chip']['max']:.6g} K, {nit} it")
        say(f"cooldown solved in {time.time() - t1:.1f} s ({model.n_factor} factorizations)")
        F = np.array(F)
        mx = np.array([Tmxc(t) for t in times])
        stats = {b: {k: [body_stats(model, f)[b][k] for f in F] for k in ("min", "mean", "max")} for b in BULK}
        lag = {b: float(np.max(np.array(stats[b]["max"]) - mx)) for b in BULK}
        final = {b: stats[b]["max"][-1] for b in BULK}
        say("max lag above MXC (K):", json.dumps(lag))
        say("final max T (K):", json.dumps(final))
        np.savez_compressed(run / "raw" / "rt_cooldown.npz", times=times, T_mxc=mx, F=F[:, disp])
        np.savez_compressed(run / "raw" / "mesh_field_template.npz", T=F[-1][disp], **layout)
        (run / "summaries" / "rt_cooldown.json").write_text(json.dumps(dict(
            mount=cfg["interfaces"]["chip_glue"]["mount"], mount_label="GE 7031 glue (FEniCSx)",
            times_s=times.tolist(), T_mxc=mx.tolist(), bodies=stats, max_lag_K=lag, final_max_K=final,
            profile=rt, loads=rc)), encoding="utf-8")
        common.update(purpose="300 K -> 10 mK cooldown, reconstructed XLD MXC profile (FEniCSx re-solve of the movie run)",
                      parent_run="20261205T132633Z_design6_rt_cooldown (cryo_thermal.py)",
                      materials="full_range_materials tables (MaterialTable interpolation from cryo_thermal.py)",
                      mxc_profile=rt["status"])
    common["wall_time_s"] = round(time.time() - t0, 1)
    (run / "run.json").write_text(json.dumps(common, indent=1), encoding="utf-8")
    say(f"done in {time.time() - t0:.1f} s -> {run}")


if __name__ == "__main__":
    main()
