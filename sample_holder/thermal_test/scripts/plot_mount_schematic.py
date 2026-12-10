"""Schematic of how the chip mounts are modelled (not to scale vertically).

Usage (qmetal env):  python sample_holder/thermal_test/scripts/plot_mount_schematic.py
Output: report/11_mount_schematic.png
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
CU, SI, GLUE, CLIP, PCB = "#d8a25e", "#7f8fa6", "#3cb371", "#8e44ad", "#2e8b57"


def arrow(ax, x0, y0, x1, y1, c, lw=2.0, ms=14):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=ms, color=c, lw=lw))


def cross_section(ax, dry, cfg):
    mt = cfg["chip_mounts"]
    # Cu base with shelf ring and 8x8 mm backside relief (x in mm, z exaggerated)
    ax.add_patch(Polygon([(-9, -3), (9, -3), (9, -0.5), (6.2, -0.5), (6.2, -1.5), (-6.2, -1.5), (-6.2, -0.5),
                          (-9, -0.5)], closed=True, fc=CU, ec="k"))
    ax.add_patch(Rectangle((-6.2, -1.5), 12.4, 1.0, fc="white", ec="none"))
    ax.add_patch(Polygon([(-5, -1.5), (-4.0, -1.5), (-4.0, -0.5), (-5, -0.5)], fc=CU, ec="k"))   # shelf ring
    ax.add_patch(Polygon([(4.0, -1.5), (5, -1.5), (5, -0.5), (4.0, -0.5)], fc=CU, ec="k"))
    ax.add_patch(Rectangle((-6.2, -1.5), 1.2, 1.0, fc=CU, ec="k"))
    ax.add_patch(Rectangle((5.0, -1.5), 1.2, 1.0, fc=CU, ec="k"))
    ax.text(0, -1.05, "8 x 8 mm backside relief (no contact)", ha="center", fontsize=8, color="0.35")
    ax.add_patch(Rectangle((-9, -0.5), 3.8, 0.5, fc=PCB, ec="k"))
    ax.add_patch(Rectangle((5.2, -0.5), 3.8, 0.5, fc=PCB, ec="k"))
    ax.text(-7.1, -0.25, "PCB", ha="center", va="center", color="w", fontsize=8)
    ax.add_patch(Rectangle((-5, -0.5), 10, 0.5, fc=SI, ec="k"))
    ax.text(0, -0.25, "Si chip 10 x 10 x 0.5 mm", ha="center", va="center", color="w", fontsize=9)
    ax.text(0, -2.4, "Cu base (Au-plated OFHC), held near T_MXC", ha="center", fontsize=9)
    if not dry:
        for x0 in (-5, 4.0):
            ax.add_patch(Rectangle((x0, -0.58), 1.0, 0.08, fc=GLUE, ec=GLUE))
        g = mt["ge7031_1st_cooldown"]
        ax.set_title("A) GE 7031 / Apiezon N (no clamp)\nlayer on the 1 mm shelf ring (37.35 mm²)", fontsize=11)
        ax.text(0, 1.55, f"P = k·A·(Tc^n − Tb^n), measured on a 2×2 mm chip (arXiv:2401.11846 Tab. 1)\n"
                         f"GE: k/A = {g['k_per_area_W_m2Kn']:.2f} W/m²/K^{g['n']},  "
                         f"N grease: k/A = {mt['apiezon_n_1st_cooldown']['k_per_area_W_m2Kn']:.2f} W/m²/K^3.95",
                ha="center", fontsize=8)
        for x in (-4.5, 4.5):
            arrow(ax, x, -0.1, x, -1.4, "#c0392b")
        ax.text(5.8, -1.2, "heat", color="#c0392b", fontsize=8)
    else:
        d = mt["dry_clip"]
        # spring clip: leaf springs anchored on the base, tips on the chip corners
        for s in (-1, 1):
            xa, xt = 8.2 * s, 4.5 * s
            ax.plot([xa, xa, xt + 0.6 * s, xt], [-0.5, 1.2, 1.2, 0.0], color=CLIP, lw=4, solid_capstyle="round")
            ax.add_patch(Rectangle((xt - 0.5, 0.0), 1.0, 0.12, fc=CLIP, ec="k"))
            arrow(ax, xt, 0.95, xt, 0.2, "k", lw=1.6)
            ax.text(xt + 0.25 * s, 0.6, "F/4", fontsize=8, ha="left" if s > 0 else "right")
            arrow(ax, xt, -0.4, xt, -1.4, "#c0392b")
            arrow(ax, xt - 0.3 * s, 0.25, xt - 0.3 * s, 1.0, "#c0392b", lw=1.4, ms=10)
            ax.plot([xa - 0.4, xa + 0.4], [-0.5, -0.5], color="k", lw=1)
        ax.set_title(f"B) Dry chip pressed by a spring clip (F = {d['force_N']:g} N total, swept 1-100 N)\n"
                     "no grease: the chip touches Cu only at a few asperities", fontsize=11)
        bc, cs = d["bottom_on_Cu"], d["clip_on_Si"]
        ax.text(0, 1.55, f"bottom (Si on Cu ring): G = {bc['G_per_N_W_K'] * 1e9:.0f} nW/(K·N) · F · T^{bc['m']}\n"
                         f"top (clip on 4 corner pads, clip at T_MXC): G = {cs['G_per_N_W_K'] * 1e9:.0f} nW/(K·N) · F · T^{cs['m']}\n"
                         "per-newton laws from sapphire-ball clamps, arXiv:2111.05217 Tab. 1",
                ha="center", fontsize=8)
    ax.set_xlim(-9.5, 9.5); ax.set_ylim(-3.2, 2.4); ax.set_aspect("auto"); ax.axis("off")


def top_view(ax, cfg):
    pad = cfg["chip_mounts"]["dry_clip"]["pad_mm"]
    ax.add_patch(Rectangle((-5.2, -5.2), 10.4, 10.4, fc=PCB, ec="k", alpha=0.35))
    ax.add_patch(Rectangle((-5, -5), 10, 10, fc=SI, ec="k"))
    ax.add_patch(Rectangle((-4.03, -4.03), 8.06, 8.06, fc="white", ec="k", ls="--", alpha=0.55))
    ax.text(0, 0, "8 x 8 mm relief\nunder the chip\n(no contact)", ha="center", va="center", fontsize=9)
    ax.text(0, -4.55, "contact / glue ring on the shelf (37.35 mm²)", ha="center", fontsize=8, color="w")
    for sx in (-1, 1):
        for sy in (-1, 1):
            ax.add_patch(Rectangle((sx * 5 - (pad if sx > 0 else 0), sy * 5 - (pad if sy > 0 else 0)), pad, pad,
                                   fc=CLIP, ec="k"))
    ax.text(5.3, 5.3, f"clip pads {pad:g} x {pad:g} mm\n(dry case only)", fontsize=8, color=CLIP)
    ax.set_title("Top view of the chip (what the clip touches)", fontsize=11)
    ax.set_xlim(-6.5, 9); ax.set_ylim(-6.5, 7); ax.set_aspect("equal"); ax.axis("off")


def main():
    cfg = json.loads((HERE / "config_design6.json").read_text(encoding="utf-8"))
    fig = plt.figure(figsize=(18, 9.5))
    a1 = fig.add_axes([0.0, 0.5, 0.62, 0.45]); cross_section(a1, False, cfg)
    a2 = fig.add_axes([0.0, 0.02, 0.62, 0.45]); cross_section(a2, True, cfg)
    a3 = fig.add_axes([0.63, 0.12, 0.36, 0.75]); top_view(a3, cfg)
    fig.text(0.81, 0.06, "Not to scale vertically. Same force F goes through the clip pads and the bottom contact.\n"
                         "Red arrows: heat flow from the chip to the cold Cu (and the clip).", ha="center", fontsize=9)
    out = HERE / "report" / "11_mount_schematic.png"
    fig.savefig(out, dpi=130)
    print(out)


if __name__ == "__main__":
    main()
