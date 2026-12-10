"""Room-temperature -> 10 mK cooldown of the design6 holder + PCB + chip, driven by an MXC temperature profile.

Usage (qmetal env):  python sample_holder/thermal_test/scripts/run_rt_cooldown_design6.py [--mount KEY] [--force N]
  --mount: a chip_mounts key (default: interfaces.chip_glue.mount, i.e. GE 7031); dry_clip adds the corner clip pads
Writes results/<UTC>_design6_rt_cooldown/{run.json, inputs/, code/, raw/rt_cooldown.npz, summaries/rt_cooldown.json, logs/}.
Movie: make_rt_cooldown_movie.py.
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
import run_design6 as rd  # noqa: E402


def tables_from_cfg(cfg):
    fr = cfg["full_range_materials"]
    out = {}
    for body, key in (("base", "cu_ofhc"), ("cover", "cu_ofhc"), ("chip", "si"), ("pcb", "ro4350b")):
        m = fr[key]
        rho = m["density_kg_m3"]
        out[body] = ct.MaterialTable(m["k_T_K"], m["k_W_mK"], m["c_T_K"], np.asarray(m["c_J_kgK"]) * rho)
    return out


def mxc_profile(cfg):
    rt = cfg["transient"]["room_temperature_cooldown"]
    th = np.asarray(rt["mxc_profile_h"], float) * 3600.0
    lT = np.log(np.asarray(rt["mxc_profile_K"], float))
    return lambda t: float(np.exp(np.interp(t, th, lT))), rt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mount", default=None)
    ap.add_argument("--force", type=float, default=None)
    ap.add_argument("--contact", choices=["ring", "corners"], default=None)
    args = ap.parse_args()
    cfg = json.loads(rd.CFG_PATH.read_text(encoding="utf-8"))
    if args.contact:
        cfg["geometry"]["chip_contact"]["type"] = args.contact
    mount = args.mount or cfg["interfaces"]["chip_glue"]["mount"]
    F_clip = args.force if args.force is not None else cfg["chip_mounts"]["dry_clip"]["force_N"]
    tag = "" if args.mount is None else ("_" + mount + (f"_{F_clip:g}N" if mount == "dry_clip" else ""))
    if cfg["geometry"]["chip_contact"]["type"] != "ring":
        tag += "_" + cfg["geometry"]["chip_contact"]["type"]
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run = HERE / "results" / f"{stamp}_design6_rt_cooldown{tag}"
    for d in ("inputs", "code", "raw", "summaries", "figures", "logs"):
        (run / d).mkdir(parents=True, exist_ok=True)
    (run / "inputs" / rd.CFG_PATH.name).write_text(json.dumps(cfg, indent=1, ensure_ascii=False), encoding="utf-8")
    for f in ("cryo_thermal.py", "run_design6.py", "run_rt_cooldown_design6.py", "make_rt_cooldown_movie.py", "viz3d.py"):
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
    model.set_tables(tables_from_cfg(cfg))
    rc = cfg["loads"]["report_case"]
    if mount == "dry_clip":
        pad = cfg["chip_mounts"]["dry_clip"]["pad_mm"]
        corner = lambda x, y: (np.abs(x) > 5.0 - pad) & (np.abs(y) > 5.0 - pad)  # noqa: E731
        clip = model.add_bath("clip", "chip", 0.0, +1, [(1.0, 3.0)], cfg["bath"]["T_mxc_K"], xy_filter=corner)
    rd.apply_case(model, cfg, areas, P_chip=rc["P_chip_W"], P_coax=rc["P_coax_per_port_W"],
                  mount=None if mount == "dry_clip" else mount)
    if mount == "dry_clip":       # dry bottom contact + clip pads (clip follows the MXC via bath_fn)
        cs = cfg["chip_mounts"]["dry_clip"]["clip_on_Si"]
        model.set_layers("chip_glue", rd.mount_layers(cfg, "dry_clip", areas["chip_glue"], F=F_clip))
        model.set_layers("clip", [(cs["G_per_N_W_K"] * F_clip / clip["area_total"], cs["m"])])
    mount_label = {"ge7031_1st_cooldown": "GE 7031 glue", "ge7031_2nd_cooldown": "GE 7031 glue (after 1 cycle)",
                   "apiezon_n_1st_cooldown": "Apiezon N grease", "apiezon_n_2nd_cooldown": "Apiezon N grease (2nd cooldown)",
                   "dry_clip": f"dry chip pressed by spring clip, F = {F_clip:g} N"}[mount]
    cc = cfg["geometry"]["chip_contact"]
    if cc["type"] == "corners":
        mount_label += f", Cu corner islands 4 x {cc['corner_island_mm']:g}x{cc['corner_island_mm']:g} mm"
    say(f"chip mount: {mount_label}; contact area {areas['chip_glue'] * 1e6:.2f} mm^2")
    Tmxc, rt = mxc_profile(cfg)
    t_sw = rt["phases_h"]["condensing"][0] * 3600.0   # fine steps from condensing on
    t_pre = np.arange(0, t_sw + 1, rt["steps_precool_dt_min"] * 60.0)
    t_dil = np.arange(t_pre[-1] + rt["steps_dilution_dt_min"] * 60.0, rt["mxc_profile_h"][-1] * 3600 + 1,
                      rt["steps_dilution_dt_min"] * 60.0)
    times = np.r_[t_pre, t_dil]
    T0 = np.full(model.N, Tmxc(0.0))
    say(f"DOF {model.N}, {len(times)} time points, MXC {Tmxc(0):.1f} K -> {Tmxc(times[-1]) * 1e3:.2f} mK")

    def cb(i, t, T):
        if i % 20 == 0:
            ch = model.body("chip")
            say(f"  step {i}/{len(times) - 1} t={t / 3600:.2f} h MXC={Tmxc(t):.5g} K chip max={T[ch.offset:ch.offset + len(ch.xyz)].max():.6g} K")

    t1 = time.time()
    F = model.solve_transient(T0, times, bath_fn=Tmxc, callback=cb)
    say(f"cooldown solved in {time.time() - t1:.1f} s ({model.n_factor} factorizations)")
    mx = np.array([Tmxc(t) for t in times])
    stats = {}
    for b in model.bodies:
        sl = slice(b.offset, b.offset + len(b.xyz))
        V = model.Vn[sl]
        v = F[:, sl]
        stats[b.name] = dict(min=v.min(axis=1).tolist(), mean=((v * V).sum(axis=1) / V.sum()).tolist(),
                             max=v.max(axis=1).tolist())
    lag = {b: float(np.max(np.array(stats[b]["max"]) - mx)) for b in stats}
    final = {b: stats[b]["max"][-1] for b in stats}
    say("max lag above MXC during cooldown (K):", json.dumps(lag))
    say("final max T (K):", json.dumps(final))
    np.savez_compressed(run / "raw" / "rt_cooldown.npz", times=times, T_mxc=mx, F=F)
    rd.save_field(run / "raw" / "mesh_field_template.npz", model, F[-1])
    (run / "summaries" / "rt_cooldown.json").write_text(json.dumps(dict(
        mount=mount, mount_label=mount_label, clip_force_N=F_clip if mount == "dry_clip" else None,
        times_s=times.tolist(), T_mxc=mx.tolist(), bodies=stats, max_lag_K=lag, final_max_K=final,
        profile=rt, loads=rc)), encoding="utf-8")
    (run / "run.json").write_text(json.dumps(dict(
        run_id=run.name, created_utc=stamp, status="test_sandbox_not_adopted",
        purpose="room-temperature to 10 mK cooldown driven by a Bluefors XLD-class MXC profile reconstructed from the BF-XLD manual + spec (not a measured log)", references=cfg["references"],
        materials="full_range_materials v2 (computed by materials_v2.py from NIST / JPCRD / arXiv sources)",
        mxc_profile=rt["status"],
        solver="cryo_thermal.py implicit Euler, exact tabulated enthalpy, Newton + GMRES/LU",
        environment=dict(python=sys.version.split()[0], platform=platform.platform(), numpy=np.__version__),
        validation=dict(time_step_convergence="not checked"),
        wall_time_s=round(time.time() - t0, 1)), indent=1), encoding="utf-8")
    say(f"done in {time.time() - t0:.1f} s -> {run}")
    print(run)


if __name__ == "__main__":
    main()
