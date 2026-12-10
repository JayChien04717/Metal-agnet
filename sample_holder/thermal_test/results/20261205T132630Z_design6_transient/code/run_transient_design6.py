"""Transient runs for the design6 thermal test: (A) cooldown from 100 mK, (B) microwave heat pulse on the chip.

Usage (qmetal env):  python sample_holder/thermal_test/run_transient_design6.py
Writes results/<UTC>_design6_transient/{run.json, inputs/, code/, raw/{cooldown,pulse}.npz, summaries/transient.json, logs/}.
The movies and figures are made by make_movies_design6.py from this run.
"""
from __future__ import annotations

import datetime as dt
import json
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
import run_design6 as rd  # noqa: E402


def stats_series(model, fields):
    out = {}
    for b in model.bodies:
        sl = slice(b.offset, b.offset + len(b.xyz))
        V = model.Vn[sl]
        v = fields[:, sl]
        out[b.name] = dict(min=v.min(axis=1).tolist(), mean=((v * V).sum(axis=1) / V.sum()).tolist(),
                           max=v.max(axis=1).tolist())
    return out


def settle_time(times, y, y_ref, tol, t_from=0.0):
    """First time >= t_from after which |y - y_ref| stays below tol (linear interpolation in log t)."""
    y = np.asarray(y)
    bad = np.flatnonzero((np.abs(y - y_ref) >= tol) & (times >= t_from))
    if len(bad) == 0:
        return float(t_from)
    k = bad[-1]
    if k + 1 >= len(times):
        return None
    return float(times[k + 1])


def main():
    cfg = json.loads(rd.CFG_PATH.read_text(encoding="utf-8"))
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run = HERE / "results" / f"{stamp}_design6_transient"
    for d in ("inputs", "code", "raw", "summaries", "figures", "logs"):
        (run / d).mkdir(parents=True, exist_ok=True)
    shutil.copy(rd.CFG_PATH, run / "inputs" / rd.CFG_PATH.name)
    for f in ("cryo_thermal.py", "run_design6.py", "run_transient_design6.py", "make_movies_design6.py"):
        if (SCRIPTS / f).exists():
            shutil.copy(SCRIPTS / f, run / "code" / f)
    log = open(run / "logs" / "solve.log", "w", encoding="utf-8")

    def say(*a):
        msg = " ".join(str(x) for x in a)
        print(msg, flush=True)
        log.write(msg + "\n")
        log.flush()

    t0 = time.time()
    model = rd.build_model(cfg, HERE / "results" / "_mesh_cache" / "design6_mesh.pkl")
    areas = rd.setup_interfaces(model, cfg)
    Tb = cfg["bath"]["T_mxc_K"]
    rc = cfg["loads"]["report_case"]
    rd.apply_case(model, cfg, areas, P_chip=rc["P_chip_W"], P_coax=rc["P_coax_per_port_W"])
    f_rep = model.f.copy()
    T_ss, _ = model.solve(np.full(model.N, Tb), tol=1e-9)
    ss = rd.body_stats(model, T_ss)
    say("steady report case:", {k: round((v["max"] - Tb) * 1e6, 4) for k, v in ss.items()}, "uK above MXC (max)")

    # ---------------- (A) cooldown
    cd = cfg["transient"]["cooldown"]
    tA = np.r_[0.0, np.geomspace(cd["t_start_s"], cd["t_end_s"], cd["steps"])]
    t1 = time.time()
    FA = model.solve_transient(np.full(model.N, cd["T_initial_K"]), tA,
                               callback=lambda i, t, T: say(f"  cooldown step {i}/{len(tA) - 1} t={t:.3g} s chip max {T[model.body('chip').offset:].max() * 1e3:.4f} mK") if i % 10 == 0 else None)
    say(f"cooldown done in {time.time() - t1:.1f} s")
    sA = stats_series(model, FA)

    # ---------------- (B) microwave pulse on the chip
    mp = cfg["transient"]["microwave_pulse"]
    chip = model.body("chip")
    model.clear_loads()
    model.add_surface_power("chip", ct.plane_tris(chip, 0.0, +1), mp["P_pulse_W"])
    f_pulse = model.f.copy()
    model.f = f_rep.copy()
    tp = mp["duration_s"]
    t_on = np.geomspace(mp["t_first_s"], tp, mp["steps_on"])
    t_off = tp + np.geomspace(mp["t_first_s"], mp["t_end_s"] - tp, mp["steps_off"])
    tB = np.r_[0.0, t_on, t_off]

    def load_fn(t):
        return f_rep + (f_pulse if t <= tp * (1 + 1e-12) else 0.0)

    t1 = time.time()
    FB = model.solve_transient(T_ss.copy(), tB, load_fn=load_fn,
                               callback=lambda i, t, T: say(f"  pulse step {i}/{len(tB) - 1} t={t:.3g} s chip max {T[chip.offset:].max() * 1e3:.4f} mK") if i % 10 == 0 else None)
    say(f"pulse done in {time.time() - t1:.1f} s")
    sB = stats_series(model, FB)

    tol = mp["settle_criterion_K"]
    settle = {}
    for b in sB:
        settle[b] = dict(
            cooldown_s=settle_time(tA, sA[b]["max"], ss[b]["max"], tol),
            after_pulse_s=(lambda t: None if t is None else t - tp)(settle_time(tB, sB[b]["max"], ss[b]["max"], tol, t_from=tp)),
            peak_dT_K=float(max(np.array(sB[b]["max"]) - ss[b]["max"])),
        )
    say("settling (within", tol * 1e6, "uK of steady):", json.dumps(settle))

    np.savez_compressed(run / "raw" / "cooldown.npz", times=tA, F=FA.astype(np.float64))
    np.savez_compressed(run / "raw" / "pulse.npz", times=tB, F=FB.astype(np.float64), t_pulse=tp)
    rd.save_field(run / "raw" / "steady_report_field.npz", model, T_ss)
    import pickle
    with open(run / "raw" / "mesh_surfaces.pkl", "wb") as f:
        pickle.dump({b.name: b.surfaces for b in model.bodies}, f)
    summ = dict(T_mxc_K=Tb, steady=ss, report_loads=rc, cooldown=dict(times_s=tA.tolist(), bodies=sA, **cd),
                pulse=dict(times_s=tB.tolist(), bodies=sB, **mp), settle=settle)
    (run / "summaries" / "transient.json").write_text(json.dumps(summ), encoding="utf-8")
    runinfo = dict(
        run_id=run.name, created_utc=stamp, status="test_sandbox_not_adopted",
        purpose="cryogenic transient: cooldown from 100 mK and microwave heat pulse on chip, design6 holder + PCB + chip",
        solver="cryo_thermal.py implicit Euler, exact enthalpy, modified Newton (splu COLAMD)",
        heat_capacities="Cu electronic gamma*T, Si Debye C3*T^3, RO4350B c1*T (assumed); GE layer and Kapitza interfaces have no heat capacity; Cu nuclear heat capacity ignored",
        environment=dict(python=sys.version.split()[0], platform=platform.platform(), numpy=np.__version__),
        validation=dict(time_step_convergence="not checked", energy_conservation="enthalpy-exact per step"),
        wall_time_s=round(time.time() - t0, 1))
    (run / "run.json").write_text(json.dumps(runinfo, indent=1), encoding="utf-8")
    say(f"done in {time.time() - t0:.1f} s -> {run}")
    print(run)


if __name__ == "__main__":
    main()
