"""Top view + cross-section of the corner-island chip support (4 x 2x2 mm Cu islands under the chip corners).

Usage (qmetal env):  python sample_holder/thermal_test/scripts/plot_corner_schematic.py
Output: report/13_corner_islands_schematic.png
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
CU, SI, GR, CLIP = "#d8a25e", "#7f8fa6", "#f1c40f", "#8e44ad"


def arrow(ax, x0, y0, x1, y1, c="#c0392b", lw=2.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=14, color=c, lw=lw))


def main():
    cfg = json.loads((HERE / "config_design6.json").read_text(encoding="utf-8"))
    s = cfg["geometry"].get("chip_contact", {}).get("corner_island_mm", 2.0)
    fig = plt.figure(figsize=(17, 8))

    # ---- top view
    ax = fig.add_axes([0.02, 0.08, 0.42, 0.8])
    ax.add_patch(Rectangle((-5, -5), 10, 10, fc=SI, ec="k", alpha=0.45))
    for sx in (-1, 1):
        for sy in (-1, 1):
            x0 = 5 - s if sx > 0 else -5
            y0 = 5 - s if sy > 0 else -5
            ax.add_patch(Rectangle((x0, y0), s, s, fc=CU, ec="k", lw=1.5))
            ax.add_patch(Rectangle((x0 + 0.15, y0 + 0.15), s - 0.3, s - 0.3, fc=GR, ec="none", alpha=0.7))
    ax.text(0, 0, "no contact under the chip\nexcept the 4 corner islands", ha="center", va="center", fontsize=11)
    ax.text(0, -5.7, f"4 Cu islands {s:g} x {s:g} mm = {4 * s * s:g} mm² total contact\n"
                     "(ring model: 37.35 mm²)", ha="center", va="top", fontsize=10)
    ax.text(5.2, 4, "Cu island\n+ N grease\n(or dry, clip\npressing above)", fontsize=9, va="center")
    ax.set_title("Top view: chip 10 x 10 mm on 4 corner islands", fontsize=13)
    ax.set_xlim(-6.5, 8.5); ax.set_ylim(-7.3, 6.5); ax.set_aspect("equal"); ax.axis("off")

    # ---- cross-section through two corners
    az = fig.add_axes([0.48, 0.12, 0.5, 0.72])
    az.add_patch(Rectangle((-7, -3), 14, 1.5, fc=CU, ec="k"))
    for x0 in (-5, 5 - s):
        az.add_patch(Rectangle((x0, -1.5), s, 1.0, fc=CU, ec="k"))
        az.add_patch(Rectangle((x0, -0.58), s, 0.08, fc=GR, ec="k", lw=0.5))
        arrow(az, x0 + s / 2, -0.1, x0 + s / 2, -2.6)
    az.add_patch(Rectangle((-5, -0.5), 10, 0.5, fc=SI, ec="k"))
    az.text(0, -0.25, "Si chip 0.5 mm", ha="center", va="center", color="w", fontsize=10)
    az.text(0, -1.0, "gap (vacuum)", ha="center", fontsize=9, color="0.35")
    for x in (-5 + s / 2, 5 - s / 2):
        az.add_patch(Rectangle((x - 0.5, 0.0), 1.0, 0.12, fc=CLIP, ec="k", alpha=0.6))
    az.text(0, 0.35, "dry case: spring-clip pads press the corners (F = 5 N total)", ha="center", fontsize=9, color=CLIP)
    arrow(az, 0, 1.3, 0, 0.6, "k", 1.4)
    az.text(0.2, 1.0, "P_chip on top", fontsize=9)
    az.text(0, -2.3, "Cu base -> back shell -> MXC plate", ha="center", fontsize=10)
    az.text(0, 2.0, "Grease: glue law scaled to the island area (16 mm²) -> ~2.3x less conductance than the ring.\n"
                    "Dry: G ∝ force F only (Ricochet laws), so the island area does not change it.\n"
                    "Si in-plane spreading to the corners is included in the 3D FEM.",
            ha="center", fontsize=10, bbox=dict(fc="white", ec="0.6"))
    az.set_title("Cross-section through two corners (vertical not to scale)", fontsize=13)
    az.set_xlim(-7.5, 7.5); az.set_ylim(-3.3, 2.8); az.axis("off")
    out = HERE / "report" / "13_corner_islands_schematic.png"
    fig.savefig(out, dpi=130)
    print(out)


if __name__ == "__main__":
    main()
