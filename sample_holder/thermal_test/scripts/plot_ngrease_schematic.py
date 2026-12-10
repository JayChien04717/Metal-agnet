"""Schematic of the Apiezon N grease chip mount as modelled (cross-section + zoom of the interface).

Usage (qmetal env):  python sample_holder/thermal_test/scripts/plot_ngrease_schematic.py
Output: report/12_ngrease_mount_schematic.png
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import ConnectionPatch, FancyArrowPatch, Polygon, Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
CU, SI, GR, PCB = "#d8a25e", "#7f8fa6", "#f1c40f", "#2e8b57"


def arrow(ax, x0, y0, x1, y1, c="#c0392b", lw=2.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=14, color=c, lw=lw))


def main():
    cfg = json.loads((HERE / "config_design6.json").read_text(encoding="utf-8"))
    g = cfg["chip_mounts"]["apiezon_n_1st_cooldown"]
    fig = plt.figure(figsize=(18, 9))

    # ---- left: cross-section of the holder centre
    ax = fig.add_axes([0.01, 0.08, 0.55, 0.8])
    ax.add_patch(Polygon([(-9, -3), (9, -3), (9, -0.5), (6.2, -0.5), (6.2, -1.5), (-6.2, -1.5), (-6.2, -0.5),
                          (-9, -0.5)], closed=True, fc=CU, ec="k"))
    ax.add_patch(Rectangle((-6.2, -1.5), 12.4, 1.0, fc="white", ec="none"))
    for x0 in (-6.2, 4.0):
        ax.add_patch(Rectangle((x0, -1.5), 2.2, 1.0, fc=CU, ec="k"))
    ax.text(0, -1.05, "8 x 8 mm backside relief: NO grease, no contact", ha="center", fontsize=9, color="0.35")
    for x0 in (-9, 5.2):
        ax.add_patch(Rectangle((x0, -0.5), 3.8, 0.5, fc=PCB, ec="k"))
    ax.text(-7.1, -0.25, "PCB", ha="center", va="center", color="w", fontsize=9)
    ax.add_patch(Rectangle((-5, -0.5), 10, 0.5, fc=SI, ec="k"))
    ax.text(0, -0.25, "Si chip 10 x 10 x 0.5 mm (just sits on the grease, no clamp)", ha="center", va="center",
            color="w", fontsize=9)
    for x0 in (-5, 4.0):
        ax.add_patch(Rectangle((x0, -0.62), 1.0, 0.12, fc=GR, ec="k", lw=0.6))
    ax.text(-4.5, -0.85, "N grease", ha="center", fontsize=8)
    ax.text(4.5, -0.85, "N grease", ha="center", fontsize=8)
    for x in (-4.5, 4.5):
        arrow(ax, x, -0.1, x, -1.45)
    arrow(ax, 0, 0.9, 0, 0.05, "k", 1.4)
    ax.text(0.2, 0.55, "P_chip (1 pW) dissipated on the chip top", fontsize=9)
    ax.text(0, -2.4, "Cu base (Au-plated OFHC) -> back shell -> MXC plate (10 mK)", ha="center", fontsize=10)
    ax.set_title("How the N-grease mount is modelled (vertical not to scale)", fontsize=13)
    ax.set_xlim(-9.5, 9.5); ax.set_ylim(-3.2, 1.3); ax.axis("off")
    box = Rectangle((3.85, -0.75), 1.3, 0.4, fill=False, ec="r", lw=2)
    ax.add_patch(box)

    # ---- right: zoom of the interface
    az = fig.add_axes([0.6, 0.1, 0.38, 0.75])
    az.add_patch(Rectangle((0, 3.0), 10, 2.0, fc=SI, ec="k")); az.text(5, 4.0, "Si chip (bottom, unpolished)", ha="center", va="center", color="w", fontsize=11)
    az.add_patch(Rectangle((0, 1.6), 10, 1.4, fc=GR, ec="k")); az.text(5, 2.3, "Apiezon N grease\n(~50 µm in the measurement)", ha="center", va="center", fontsize=10)
    az.add_patch(Rectangle((0, -0.5), 10, 2.1, fc=CU, ec="k")); az.text(5, 0.5, "Au-plated Cu shelf ring (1 mm wide)", ha="center", va="center", fontsize=11)
    for y, t in ((3.0, "boundary R (Si / grease)"), (1.6, "boundary R (grease / Au-Cu)")):
        az.plot([0, 10], [y, y], color="r", lw=3)
        az.text(10.2, y, t, va="center", fontsize=9, color="r")
    az.annotate("", xy=(-0.4, 1.4), xytext=(-0.4, 3.2), arrowprops=dict(arrowstyle="<->", lw=1.5))
    az.text(-0.6, 2.3, "one lumped,\nmeasured link", ha="right", va="center", fontsize=10)
    az.text(5, 6.4, "Model: P = (k/A)·A·(T_chip^n − T_Cu^n)\n"
                    f"k/A = {g['k_per_area_W_m2Kn']:.2f} W/(m²K^{g['n']}),  n = {g['n']},  A = 37.35 mm² (shelf ring)\n"
                    f"measured: k = {g['measured_k_uW_Kn']} µW/K^n on a 2 x 2 mm Si chip, G(100 mK) = {g['G_100mK_nW_K']} nW/K\n"
                    "source: D'Andrea et al., JLTP 2024, arXiv:2401.11846, Tab. 1\n"
                    "n ≈ 4 -> the two boundaries dominate, the grease bulk hardly matters",
            ha="center", va="center", fontsize=10, bbox=dict(fc="white", ec="0.6"))
    az.set_xlim(-3.2, 14.5); az.set_ylim(-0.8, 7.6); az.axis("off")
    az.set_title("Zoom of the red box: what one grease joint contains", fontsize=12)
    fig.add_artist(ConnectionPatch((5.15, -0.55), (-3.0, 2.3), "data", "data", axesA=ax, axesB=az, color="r", lw=1.2))
    out = HERE / "report" / "12_ngrease_mount_schematic.png"
    fig.savefig(out, dpi=130)
    print(out)


if __name__ == "__main__":
    main()
