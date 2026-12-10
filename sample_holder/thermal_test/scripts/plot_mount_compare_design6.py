"""Figures for the chip-mount comparison, v2 measured laws: GE 7031 / Apiezon N / dry spring clip (linear, absolute T).

Usage (qmetal env):  python plot_mount_compare_design6.py [results/<run>_design6_mount_compare]
Outputs in <run>/figures/: fig8_mount_compare_3d.png, fig9_mount_compare_bars.png, fig10_mount_force.png
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "scripts"))
from make_movies_design6 import abs_frame, body_slices  # noqa: E402
from viz3d import SectionScene  # noqa: E402

NAME = {"ge7031_1st_cooldown": "GE 7031 (1st cooldown)", "ge7031_2nd_cooldown": "GE 7031 (after 1 thermal cycle)",
        "apiezon_n_1st_cooldown": "Apiezon N grease (1st cooldown)", "apiezon_n_2nd_cooldown": "Apiezon N grease (2nd cooldown)"}
COLOR = {"ge7031_1st_cooldown": "#2ca02c", "ge7031_2nd_cooldown": "#98df8a",
         "apiezon_n_1st_cooldown": "#1f77b4", "apiezon_n_2nd_cooldown": "#aec7e8"}
GLUES = list(NAME)
SRC = ("glue/grease: D'Andrea et al., JLTP 2024, arXiv:2401.11846 Tab.1 (area-scaled);  dry contact: Pinckney et al., "
       "JLTP 2022, arXiv:2111.05217 Tab.1 (per newton)")


def label(tag):
    if tag in NAME:
        return NAME[tag]
    return f"Dry, spring clip {tag.split('_')[-1].replace('N', ' N')}"


def latest():
    return sorted((HERE / "results").glob("*_design6_mount_compare"))[-1]


def main():
    run = Path(sys.argv[1]) if len(sys.argv) > 1 else latest()
    cases = json.loads((run / "summaries" / "cases.json").read_text(encoding="utf-8"))
    cfg = json.loads((run / "inputs" / "config_design6.json").read_text(encoding="utf-8"))
    Tb = cfg["bath"]["T_mxc_K"]
    tags = list(dict.fromkeys(c["tag"] for c in cases))
    powers = sorted(set(c["P_chip_W"] for c in cases))
    get = {(c["tag"], c["P_chip_W"]): c for c in cases}
    P_ref = cfg["loads"]["report_case"]["P_chip_W"]
    F_main = cfg["chip_mounts"]["dry_clip"]["force_N"]
    dry_main = f"dry_clip_{F_main:g}N"

    # ---- fig 8: chip close-up, face-on. Row 1: one fixed scale (compare levels). Row 2: own scale (see pattern)
    show = ["ge7031_1st_cooldown", "apiezon_n_1st_cooldown", dry_main]
    fields = {t: np.load(run / "raw" / f"field_{t}.npz") for t in show}
    sl = body_slices(fields[show[0]])
    hi = max(f["T"][sl["chip"]].max() for f in fields.values()) * 1e3
    fig, axes = plt.subplots(2, 3, figsize=(21, 13))
    for col, tag in enumerate(show):
        f = fields[tag]
        ch = f["T"][sl["chip"]] * 1e3
        for row, (lo_, hi_, fmt_, what) in enumerate((
                (Tb * 1e3, hi, "%.1f", f"common scale {Tb * 1e3:.0f}-{hi:.1f} mK"),
                (ch.min(), ch.max(), "%.3f" if ch.max() - ch.min() < 1 else "%.2f", "own scale (chip min-max)"))):
            sc = SectionScene(f, clim=(lo_, hi_), bar_title="T (mK)", fmt=fmt_, zoom_chip=True, window=(1250, 950))
            ax = axes[row, col]
            ax.imshow(abs_frame(sc, f["T"], 1e-3)); ax.axis("off")
            sc.close()
            ax.set_title(f"{label(tag)}  [{what}]\nchip max {ch.max():.3f} mK, min {ch.min():.3f} mK, "
                         f"mean {f['T'][sl['chip']].mean() * 1e3:.3f} mK", fontsize=12)
    fig.suptitle(f"Chip close-up at P_chip = {P_ref:.0e} W, T_MXC = {Tb * 1e3:.0f} mK (linear, absolute T), measured interface laws\n"
                 "top row: all on the same scale -> compare levels;  bottom row: each on its own scale -> see the pattern",
                 fontsize=14)
    fig.text(0.5, 0.005, SRC, ha="center", fontsize=10, color="0.3")
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(run / "figures" / "fig8_mount_compare_3d.png", dpi=100)
    plt.close(fig)

    # ---- fig 9: grouped bars, chip max T (absolute, linear) for each power
    fig, ax = plt.subplots(figsize=(12, 5.2))
    w = 0.8 / len(tags)
    ndry = len([t for t in tags if t not in NAME])
    reds = list(plt.cm.Reds(np.linspace(0.85, 0.35, ndry)))
    cols = [COLOR[t] if t in COLOR else reds.pop(0) for t in tags]
    for j, tag in enumerate(tags):
        v = [get[(tag, P)]["bodies"]["chip"]["max"] * 1e3 for P in powers]
        x = np.arange(len(powers)) + (j - (len(tags) - 1) / 2) * w
        ax.bar(x, v, w * 0.95, color=cols[j], label=label(tag))
        for xi, vi in zip(x, v):
            ax.text(xi, vi + 1, f"{vi:.1f}", ha="center", fontsize=7, rotation=90)
    ax.axhline(Tb * 1e3, color="k", ls="--", lw=1, label=f"MXC {Tb * 1e3:.0f} mK")
    ax.set_xticks(range(len(powers)), [f"{P * 1e12:g} pW" for P in powers])
    ax.set_xlabel("Power dissipated on the chip"); ax.set_ylabel("Hottest chip temperature (mK)")
    ax.set_title("Chip mount comparison (measured interface laws): hottest chip temperature (linear)", fontsize=12)
    fig.text(0.5, 0.005, SRC, ha="center", fontsize=8, color="0.3")
    ax.grid(axis="y", alpha=0.3); ax.legend(fontsize=8, ncol=2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(run / "figures" / "fig9_mount_compare_bars.png", dpi=160)
    plt.close(fig)

    # ---- fig 10: chip T vs clip force at P_ref (linear), grease as reference line
    fig, ax = plt.subplots(figsize=(8, 4.8))
    dry = [t for t in tags if t not in NAME]
    Fs = [get[(t, P_ref)]["force_N"] for t in dry]
    for P, mk in ((P_ref, "o-"), (max(powers), "s-")):
        ax.plot(Fs, [get[(t, P)]["bodies"]["chip"]["max"] * 1e3 for t in dry], mk, color="#d62728",
                label=f"dry + clip, P_chip = {P * 1e12:g} pW")
        for g in ("ge7031_1st_cooldown", "apiezon_n_1st_cooldown"):
            ax.axhline(get[(g, P)]["bodies"]["chip"]["max"] * 1e3, color=COLOR[g], ls="--" if P == P_ref else ":",
                       label=f"{NAME[g]}, P_chip = {P * 1e12:g} pW")
    ax.axhline(Tb * 1e3, color="k", lw=0.8)
    ax.set_xlabel("Spring-clip force (N)"); ax.set_ylabel("Hottest chip temperature (mK)")
    ax.set_title("How much clip force a dry contact needs (linear)", fontsize=11)
    ax.grid(alpha=0.3); ax.legend(fontsize=7)
    fig.text(0.5, 0.005, SRC, ha="center", fontsize=6, color="0.3")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(run / "figures" / "fig10_mount_force.png", dpi=160)
    plt.close(fig)
    for f in ("fig8_mount_compare_3d.png", "fig9_mount_compare_bars.png", "fig10_mount_force.png"):
        print(run / "figures" / f)


if __name__ == "__main__":
    main()
