"""Chip mounting comparison: (A) Apiezon N grease, no clamp  vs  (B) dry chip pressed by a spring clip.

Usage (qmetal env):  python sample_holder/thermal_test/scripts/run_mount_compare_design6.py
Writes results/<UTC>_design6_mount_compare/{run.json, inputs/, code/, raw/*.npz, summaries/cases.json, figures/, logs/}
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

import numpy as np

HERE = Path(__file__).resolve().parents[1]
SCRIPTS = HERE / "scripts"
sys.path.insert(0, str(SCRIPTS))
import cryo_thermal as ct  # noqa: E402
import run_design6 as rd  # noqa: E402


GLUES = ["ge7031_1st_cooldown", "ge7031_2nd_cooldown", "apiezon_n_1st_cooldown", "apiezon_n_2nd_cooldown"]


def build(cfg, variant, F=None):
    """variant: a chip_mounts key. dry_clip also adds the 4 corner clip pads (Si top -> clip at T_MXC)."""
    model = rd.build_model(cfg, HERE / "results" / "_mesh_cache" / "design6_mesh.pkl")
    areas = rd.setup_interfaces(model, cfg)
    for name, lay in rd.layers_for(cfg, areas, mount=variant if variant in GLUES else None).items():
        model.set_layers(name, lay)
    if variant == "dry_clip":
        mt = cfg["chip_mounts"]["dry_clip"]
        model.set_layers("chip_glue", rd.mount_layers(cfg, "dry_clip", areas["chip_glue"], F=F))
        pad = mt["pad_mm"]
        corner = lambda x, y: (np.abs(x) > 5.0 - pad) & (np.abs(y) > 5.0 - pad)  # noqa: E731
        c = model.add_bath("clip", "chip", 0.0, +1, [(1.0, 3.0)], cfg["bath"]["T_mxc_K"], xy_filter=corner)
        cs = mt["clip_on_Si"]
        model.set_layers("clip", [(cs["G_per_N_W_K"] * F / c["area_total"], cs["m"])])
    return model, areas


def loads(model, cfg, areas, P_chip):
    """report-case coax load + chosen chip power, without resetting the interface layers."""
    rc = cfg["loads"]["report_case"]
    keep = {c["name"]: c["layers"] for c in model.contacts + model.baths}
    rd.apply_case(model, cfg, areas, P_chip=P_chip, P_coax=rc["P_coax_per_port_W"])
    for n, lay in keep.items():
        model.set_layers(n, lay)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--contact", choices=["ring", "corners"], default=None)
    args = ap.parse_args()
    cfg = json.loads(rd.CFG_PATH.read_text(encoding="utf-8"))
    if args.contact:
        cfg["geometry"]["chip_contact"]["type"] = args.contact
    mv = cfg["chip_mounts"]
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    ctype = cfg["geometry"]["chip_contact"]["type"]
    run = HERE / "results" / (f"{stamp}_design6_mount_compare" + ("" if ctype == "ring" else f"_{ctype}"))
    for d in ("inputs", "code", "raw", "summaries", "figures", "logs"):
        (run / d).mkdir(parents=True, exist_ok=True)
    (run / "inputs" / rd.CFG_PATH.name).write_text(json.dumps(cfg, indent=1, ensure_ascii=False), encoding="utf-8")
    for f in ("cryo_thermal.py", "run_design6.py", "run_mount_compare_design6.py", "plot_mount_compare_design6.py", "viz3d.py"):
        if (SCRIPTS / f).exists():
            shutil.copy(SCRIPTS / f, run / "code" / f)
    log = open(run / "logs" / "solve.log", "w", encoding="utf-8")

    def say(*a):
        msg = " ".join(str(x) for x in a)
        print(msg, flush=True)
        log.write(msg + "\n")
        log.flush()

    t0 = time.time()
    Tb = cfg["bath"]["T_mxc_K"]
    P_ref = cfg["loads"]["report_case"]["P_chip_W"]
    variants = [(g, None) for g in GLUES] + [("dry_clip", F) for F in mv["dry_clip"]["force_sweep_N"]]
    cases = []
    for var, F in variants:
        model, areas = build(cfg, var, F)
        tag = var if F is None else f"{var}_{F:g}N"
        T = np.full(model.N, Tb)
        for P in sorted(set(mv["P_chip_compare_W"] + [P_ref])):
            loads(model, cfg, areas, P)
            T, nit = model.solve(T, tol=1e-9)
            st = rd.body_stats(model, T)
            Pout = sum(model.bath_power(T).values())
            Pin = P + 8 * cfg["loads"]["report_case"]["P_coax_per_port_W"]
            cases.append(dict(variant=var, force_N=F, tag=tag, P_chip_W=P, bodies=st,
                              bath_power_W=model.bath_power(T), energy_balance_rel=(Pout - Pin) / Pin, newton_iters=nit))
            say(f"[{tag}] P_chip={P:.0e} W -> chip max {st['chip']['max'] * 1e3:.4f} mK, mean {st['chip']['mean'] * 1e3:.4f} mK, "
                f"balance {(Pout - Pin) / Pin:.1e}, clip share {model.bath_power(T).get('clip', 0) / Pin:.2f}")
            if P == P_ref:
                rd.save_field(run / "raw" / f"field_{tag}.npz", model, T)
    (run / "summaries" / "cases.json").write_text(json.dumps(cases, indent=1), encoding="utf-8")
    (run / "run.json").write_text(json.dumps(dict(
        run_id=run.name, created_utc=stamp, status="test_sandbox_not_adopted",
        purpose="chip mounting comparison (v2 measured laws): GE 7031, Apiezon N grease, dry spring clip",
        assumptions={k: mv[k]["status"] for k in GLUES + ["dry_clip"]},
        sources=cfg["interface_sources"], references=cfg["references"],
        environment=dict(python=sys.version.split()[0], platform=platform.platform(), numpy=np.__version__),
        wall_time_s=round(time.time() - t0, 1)), indent=1), encoding="utf-8")
    say(f"done in {time.time() - t0:.1f} s -> {run}")
    print(run)


if __name__ == "__main__":
    main()
