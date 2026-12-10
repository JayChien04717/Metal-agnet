"""Figures for a run_design6.py run.  Usage: python plot_design6.py [results/<run>]"""
from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.tri as mtri  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parents[1]  # thermal_test/
SCRIPTS = HERE / "scripts"


def latest_run():
    runs = sorted(p for p in (HERE / "results").glob("*_design6") if (p / "summaries" / "cases.json").exists())
    return runs[-1]


def load(run):
    cases = json.loads((run / "summaries" / "cases.json").read_text(encoding="utf-8"))
    f = np.load(run / "raw" / "baseline_field.npz")
    surf = pickle.load(open(run / "raw" / "mesh_surfaces.pkl", "rb"))
    return cases, f, surf


def plane(surf, body, z, nz):
    return np.vstack([s["tris"] for s in surf[body] if s["z_mm"] is not None and abs(s["z_mm"] - z) < 1e-3 and s["nz"] == nz])


def fig_chip_and_3d(run, f, surf, cases):
    Tb = cases[0]["T_bath"]
    off = dict(zip([str(n) for n in f["names"]], f["offsets"]))
    T = f["T"]
    fig = plt.figure(figsize=(15, 5.2))
    # (a) chip top ΔT map, (b) chip bottom with glue footprint
    for i, (z, nz, title) in enumerate([(0.0, 1, "Chip top (circuit side)"), (-0.5, -1, "Chip bottom (glue side)")]):
        ax = fig.add_subplot(1, 3, i + 1)
        xyz = f["chip_xyz"] * 1e3
        tr = plane(surf, "chip", z, nz)
        dT = (T[off["chip"]:off["chip"] + len(xyz)] - Tb) * 1e6
        tri = mtri.Triangulation(xyz[:, 0], xyz[:, 1], tr)
        cs = ax.tripcolor(tri, dT, shading="gouraud", cmap="inferno")
        ax.tricontour(tri, dT, levels=8, colors="w", linewidths=0.5, alpha=0.6)
        # glue ring: chip footprint minus 8x8 R1 relief
        ax.plot([-5, 5, 5, -5, -5], [-5, -5, 5, 5, -5], "c-", lw=1)
        th = np.linspace(0, np.pi / 2, 20)
        rel = []
        for cx, cy, a0 in [(3, 3, 0), (-3, 3, np.pi / 2), (-3, -3, np.pi), (3, -3, 1.5 * np.pi)]:
            rel.append(np.c_[cx + np.cos(th + a0), cy + np.sin(th + a0)])
        rel = np.vstack(rel + [rel[0][:1]])
        ax.plot(rel[:, 0], rel[:, 1], "c--", lw=1)
        ax.set_aspect("equal"); ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)")
        ax.set_title(f"{title}: T - T_MXC (µK)\nP_chip = {cases[0]['P_in_W']:.0e} W, dashed = backside relief (no glue)", fontsize=9)
        fig.colorbar(cs, ax=ax, shrink=0.8)
    # (c) line profile along x at y=0: chip top, chip bottom, Cu pedestal/base top
    ax = fig.add_subplot(1, 3, 3)
    xs = np.linspace(-5, 5, 401)
    for body, z, nz, lab, st in (("chip", 0.0, 1, "chip top", "C3-"), ("chip", -0.5, -1, "chip bottom", "C1--")):
        xyz = f[f"{body}_xyz"] * 1e3
        tr = plane(surf, body, z, nz)
        tri = mtri.Triangulation(xyz[:, 0], xyz[:, 1], tr)
        v = T[off[body]:off[body] + len(xyz)] - Tb
        ax.plot(xs, mtri.LinearTriInterpolator(tri, v * 1e6)(xs, np.zeros_like(xs)), st, label=lab)
    xyz = f["base_xyz"] * 1e3
    m = (np.abs(xyz[:, 1]) < 0.4) & (np.abs(xyz[:, 2] + 0.5) < 1e-6)
    vb = (T[off["base"]:off["base"] + len(xyz)] - Tb)[m]
    ax.plot(xyz[m, 0], vb * 1e6, "k.", ms=3, label="Cu pedestal top (glue ring)")
    for x0 in (-5, 4):
        ax.axvspan(x0, x0 + 1, color="c", alpha=0.15)
    ax.set_xlabel("x (mm), y = 0"); ax.set_ylabel("T - T_MXC (µK)")
    ax.set_title("Profile across chip; shaded = glued 1 mm shelf\n(Cu side is ~nK: drop is across GE interface)", fontsize=9)
    ax.grid(alpha=0.3); ax.legend(fontsize=8)
    fig.tight_layout()
    out = run / "figures" / "fig1_temperature_maps.png"
    fig.savefig(out, dpi=160); plt.close(fig)
    return out


def fig_breakdown(run, cases):
    picks = [c for c in cases if c["tag"] == "baseline"][:1]
    picks += [c for c in cases if c["tag"] == "Psweep:baseline" and abs(c["params"].get("P_chip", 0) - 1e-10) < 1e-20][:1]
    picks += [c for c in cases if c["tag"] == "coax_load"][:1]
    labels = ["P_chip = 1 pW", "P_chip = 100 pW", "1 pW chip + 1 nW/port coax (8 ports)"]
    stages = list(picks[0]["dT_breakdown"].keys())
    nice = {"cold_plate_contact": "Cold-plate contact (pressed)", "back_shell_bulk": "Cu back shell bulk",
            "seam_contact": "Base/shell seam (pressed)", "base_bulk": "Cu base bulk",
            "ge_glue_interface": "GE glue interface\n(Kapitza×2 + GE)", "chip_bulk_to_hottest": "Si chip bulk"}
    fig, axes = plt.subplots(1, len(picks), figsize=(5.2 * len(picks), 4.2), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, c, lab in zip(axes, picks, labels):
        vals = np.array([max(abs(c["dT_breakdown"][s]), 1e-15) for s in stages])
        colors = ["#d62728" if s in ("cold_plate_contact", "seam_contact") else "#1f77b4" if "glue" in s else "#7f7f7f" for s in stages]
        ax.barh([nice[s] for s in stages], vals, color=colors)
        ax.set_xscale("log"); ax.set_xlim(1e-12, 1e-2)
        ax.set_xlabel("ΔT across stage (K)")
        ax.set_title(f"{lab}\nT_chip,max - T_MXC = {(c['T_chip_max'] - c['T_bath']) * 1e6:.3g} µK", fontsize=9)
        ax.grid(axis="x", alpha=0.3)
    axes[0].invert_yaxis()
    fig.suptitle("Temperature-drop breakdown, chip -> MXC (red = pressed contacts, blue = GE glue)", fontsize=10)
    fig.tight_layout()
    out = run / "figures" / "fig2_breakdown.png"
    fig.savefig(out, dpi=160); plt.close(fig)
    return out


def fig_sweeps(run, cases):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 6.2))
    names = ["baseline", "force_x0.1", "force_x10", "kapitza_x0.1", "kapitza_x10", "ge_2nd_cooldown", "apiezon_n"]
    lab = {"baseline": "baseline", "force_x0.1": "clamp force ×0.1", "force_x10": "clamp force ×10",
           "kapitza_x0.1": "chip-mount G ×10", "kapitza_x10": "chip-mount G ×0.1", "ge_2nd_cooldown": "GE after 1 thermal cycle", "apiezon_n": "Apiezon N instead of GE"}
    sty = {"baseline": "k-o", "force_x0.1": "r--", "force_x10": "r:", "kapitza_x0.1": "b--", "kapitza_x10": "b:", "ge_2nd_cooldown": "g--", "apiezon_n": "g:"}
    for n in names:
        cs = [c for c in cases if c["tag"] == f"Psweep:{n}"]
        if not cs:
            continue
        P = [c["params"]["P_chip"] for c in cs]
        a1.loglog(P, [c["T_chip_max"] * 1e3 for c in cs], sty[n], label=lab[n], ms=4)
    a1.axhline(10, color="0.6", lw=0.8)
    a1.set_xlabel("Chip dissipation P_chip (W)"); a1.set_ylabel("Hottest chip temperature (mK)")
    a1.set_title("Chip temperature vs dissipated power (T_MXC = 10 mK)", fontsize=10)
    a1.grid(True, which="both", alpha=0.3); a1.legend(fontsize=8)
    for tag, mk in (("force_sweep", "o"), ("force_sweep_coax1nW", "s")):
        cs = [c for c in cases if c["tag"] == tag]
        if not cs:
            continue
        fsc = [c["params"]["scale_force"] for c in cs]
        lab = "chip 1 pW only" if tag == "force_sweep" else "chip 1 pW + coax 1 nW/port"
        for key, col, ln in (("seam_contact", "r", "seam"), ("cold_plate_contact", "m", "cold plate")):
            a2.loglog(fsc, [max(c["dT_breakdown"][key], 1e-14) for c in cs], col + "-" + mk, ms=4, label=f"ΔT {ln} contact ({lab})")
        a2.loglog(fsc, [max(c["bodies"]["pcb"]["max"] - c["T_bath"], 1e-14) for c in cs], "g-" + mk, ms=4, label=f"PCB max ΔT ({lab})")
        a2.loglog(fsc, [c["dT_breakdown"]["ge_glue_interface"] for c in cs], "b-" + mk, ms=4, label=f"ΔT GE glue ({lab})")
    a2.set_xlabel("Clamp force scale (1 = 1.25 kN seam, 5 kN cold plate, 2 kN PCB)")
    a2.set_ylabel("ΔT (K)"); a2.grid(True, which="both", alpha=0.3)
    a2.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
    a2.set_title("Pressed-contact ΔT vs clamp force", fontsize=10)
    fig.tight_layout()
    out = run / "figures" / "fig3_sweeps.png"
    fig.savefig(out, dpi=160); plt.close(fig)
    return out


def main():
    run = Path(sys.argv[1]) if len(sys.argv) > 1 else latest_run()
    cases, f, surf = load(run)
    for fn in (fig_chip_and_3d(run, f, surf, cases), fig_breakdown(run, cases), fig_sweeps(run, cases)):
        print(fn)


if __name__ == "__main__":
    main()
