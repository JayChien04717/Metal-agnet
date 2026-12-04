"""Render studio-grade engineering figures for Design6 (8-Port) v3 (YQuantum 37.5x45.7 mm, 51.65 g):
  1. sample_holder/design6_8port/fig/design6_v2_3d_exploded_views.png
     (Top Cold-Plate View, Bottom 4+4 Non-Mag SMP View, Exploded 3D Labyrinth & Skirt View)
  2. sample_holder/design6_8port/fig/design6_v2_cross_section_detail.png
     (Clean X-Z Cross-Section of ONLY the Sample Holder — no external cold-plate bar, no bottom strap)
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Polygon, Rectangle
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
from build123d import Pos

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "fig"
FIG_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import cad_utils as cu  # noqa: E402
import build_sample_holder as d6  # noqa: E402


def add_solid(ax, solid, fc, ec="#222222", lw=0.06, alpha=0.96, tol=0.20, zorder=1):
    tris = cu.mesh_part_for_plot(solid, tol)
    if tris:
        coll = Poly3DCollection(tris, facecolor=fc, edgecolor=ec, lw=lw, alpha=alpha)
        coll.set_zorder(zorder)
        ax.add_collection3d(coll)


def render_3d_views():
    par = d6.load_params()
    base = d6.build_base(par, for_em=False)
    shell = d6.build_clamp_frame(par, for_em=False)
    cap = d6.build_superconducting_qubit_cap(par, for_em=False)
    pcb_s, chip_s = d6.build_pcb_and_chip(par)
    smp_v = cu.build_vertical_smp(par["pcb"]["smp_connector"], facing_down=True)
    pcb_t = par["pcb"]["thickness_mm"]
    smps = [smp_v.moved(Pos(p["smp_pos_mm"][0], p["smp_pos_mm"][1], -pcb_t)) for p in par["chip"]["ports"]]

    fig = plt.figure(figsize=(19.5, 6.8), facecolor="#10151e")

    # 1. Top (+Z Cold-Plate Side)
    ax1 = fig.add_subplot(1, 3, 1, projection="3d", computed_zorder=False)
    ax1.set_facecolor("#10151e")
    for s in smps:
        add_solid(ax1, s, fc="#e0b83c", ec="#5c480d", alpha=0.90, tol=0.35, zorder=1)
    add_solid(ax1, base, fc="#b86526", ec="#4a2409", alpha=0.95, tol=0.20, zorder=2)
    add_solid(ax1, shell, fc="#dc954a", ec="#4e2a0c", alpha=0.98, tol=0.20, zorder=5)
    add_solid(ax1, cap, fc="#c8dcf0", ec="#37474f", alpha=0.96, tol=0.22, zorder=7)
    ax1.set_xlim(-25, 25); ax1.set_ylim(-25, 25); ax1.set_zlim(-10, 10)
    ax1.view_init(elev=36, azim=-42)
    ax1.set_title("(A) Top (+Z Cold-Plate Side)\n37.5×45.7 mm Seamless Cu Back + 3 mm YQ Flanges + Al 1100 Cap",
                  color="white", fontsize=9.8, fontweight="bold", pad=6)

    # 2. Bottom (-Z 4+4 SMP Side)
    ax2 = fig.add_subplot(1, 3, 2, projection="3d", computed_zorder=False)
    ax2.set_facecolor("#10151e")
    add_solid(ax2, shell, fc="#dc954a", ec="#4e2a0c", alpha=0.72, tol=0.20, zorder=1)
    add_solid(ax2, base, fc="#c87533", ec="#4a2409", alpha=0.96, tol=0.20, zorder=3)
    for s in smps:
        add_solid(ax2, s, fc="#e5be42", ec="#5c480d", alpha=0.98, tol=0.35, zorder=7)
    ax2.set_xlim(-25, 25); ax2.set_ylim(-25, 25); ax2.set_zlim(-10, 10)
    ax2.view_init(elev=-46, azim=-36)
    ax2.set_title("(B) Bottom (-Z SMP Side)\nYQuantum-Style 4+4 Non-Mag SMP Columns (6.0 mm Pitch) + 4× M1.6 Clamp",
                  color="white", fontsize=9.8, fontweight="bold", pad=6)

    # 3. Exploded 3D Assembly
    ax3 = fig.add_subplot(1, 3, 3, projection="3d", computed_zorder=False)
    ax3.set_facecolor("#10151e")
    add_solid(ax3, base.moved(Pos(0, 0, -14.0)), fc="#b86526", ec="#4a2409", alpha=0.95, tol=0.20, zorder=1)
    for s in smps:
        add_solid(ax3, s.moved(Pos(0, 0, -4.5)), fc="#e5be42", ec="#5c480d", alpha=0.96, tol=0.35, zorder=2)
    add_solid(ax3, pcb_s.moved(Pos(0, 0, -4.5)), fc="#2e7d32", ec="#1b5e20", alpha=0.95, tol=0.22, zorder=3)
    add_solid(ax3, chip_s.moved(Pos(0, 0, -4.5)), fc="#546e7a", ec="#111827", alpha=0.98, tol=0.22, zorder=4)
    add_solid(ax3, cap.moved(Pos(0, 0, 5.5)), fc="#c8dcf0", ec="#37474f", alpha=0.96, tol=0.22, zorder=6)
    add_solid(ax3, shell.moved(Pos(0, 0, 15.0)), fc="#dc954a", ec="#4e2a0c", alpha=0.94, tol=0.20, zorder=8)
    ax3.set_xlim(-25, 25); ax3.set_ylim(-25, 25); ax3.set_zlim(-20, 22)
    ax3.view_init(elev=22, azim=-40)
    ax3.set_title("(C) Exploded 3D Assembly\nStepped IR Labyrinth Lip + Al 1100 Skirt + Central IR Baffle",
                  color="white", fontsize=9.8, fontweight="bold", pad=6)

    for ax in (ax1, ax2, ax3):
        ax.xaxis.pane.fill = ax.yaxis.pane.fill = ax.zaxis.pane.fill = False
        ax.tick_params(colors="#94a3b8", labelsize=7.5)
        ax.set_xlabel("X (mm)", color="#cbd5e1", fontsize=8)
        ax.set_ylabel("Y (mm)", color="#cbd5e1", fontsize=8)
        ax.set_zlabel("Z (mm)", color="#cbd5e1", fontsize=8)

    legend_items = [
        Patch(fc="#dc954a", ec="#4e2a0c", label="1-Piece Monolithic OFHC Cu Back Shell (28.63 g, 37.5×45.7 mm, 6 Holes + 4 Slots)"),
        Patch(fc="#b86526", ec="#4a2409", label="Bottom OFHC Cu Base Plate (21.15 g, 37.5×35.6 mm, Labyrinth Groove)"),
        Patch(fc="#c8dcf0", ec="#37474f", label="High-Purity Al 1100 Cap (1.87 g, 0.50 mm IR Skirt + 4× Eccosorb Pockets)"),
        Patch(fc="#2e7d32", ec="#1b5e20", label="RO4350B PCB (29.5×27.0 mm, Ni-Free ImAg)"),
        Patch(fc="#e5be42", ec="#5c480d", label="Non-Magnetic SMP (4+4 Columns)"),
    ]
    fig.legend(handles=legend_items, loc="lower center", ncol=3,
               frameon=True, facecolor="#1a2230", edgecolor="#334155", labelcolor="white", fontsize=8.3)
    fig.suptitle(
        "Design6 (8-Port) — YQuantum-Size (37.5×45.7×6.1 mm, 51.65 g, -66.4%) IR-Tight Monolithic-Back Sample Holder (0 Issues)",
        color="white", fontsize=13.0, fontweight="bold", y=0.97,
    )
    plt.tight_layout(rect=[0, 0.08, 1, 0.92])
    out = FIG_DIR / "design6_v2_3d_exploded_views.png"
    fig.savefig(str(out), dpi=220, facecolor="#10151e")
    plt.close(fig)
    print(f"Saved {out}")
    return out


def render_cross_section():
    """Clean X-Z cross-section of ONLY the 37.5 mm Sample Holder (no external cold plate, no bottom strap)."""
    fig, ax = plt.subplots(figsize=(15.5, 6.8), facecolor="#0f141c")
    ax.set_facecolor("#111827")

    # 1-Piece Monolithic OFHC Cu Back Shell (X = ±18.75, Z = -0.508 .. +3.30)
    for sgn in (-1, 1):
        # Outer wall (±14.90 .. ±18.75, Z = -0.508 .. +3.30)
        x0 = 14.90 if sgn > 0 else -18.75
        ax.add_patch(Rectangle((x0, -0.508), 3.85, 3.808, fc="#d89248", ec="#4e2a0c", lw=1.0))
        # Continuous 0.60 mm roof (±9.10 .. ±14.90, Z = +2.70 .. +3.30)
        xr = 9.10 if sgn > 0 else -14.90
        ax.add_patch(Rectangle((xr, 2.70), 5.80, 0.60, fc="#d89248", ec="#4e2a0c", lw=1.0))
        # Downward Central IR Baffle Lip (±9.10 .. ±9.80, Z = +0.95 .. +2.70)
        xb = 9.10 if sgn > 0 else -9.80
        ax.add_patch(Rectangle((xb, 0.95), 0.70, 1.75, fc="#e8a458", ec="#fef08a", lw=1.1))

    # Bottom OFHC Cu Base Plate (X = ±18.75, Z = -2.80 .. -0.508)
    ax.add_patch(Rectangle((-18.75, -2.80), 37.50, 2.292, fc="#b86526", ec="#4a2409", lw=1.0))

    # Perimeter Stepped IR Labyrinth Groove (±15.05..±15.85, Z = -1.13..-0.508) + Tongue (±15.10..±15.80, Z = -1.08..-0.508)
    for sgn in (-1, 1):
        xg = 15.05 if sgn > 0 else -15.85
        ax.add_patch(Rectangle((xg, -1.13), 0.80, 0.622, fc="#0f172a", ec="#fef08a", lw=0.8, ls="--"))
        xt = 15.10 if sgn > 0 else -15.80
        ax.add_patch(Rectangle((xt, -1.08), 0.70, 0.572, fc="#e8a458", ec="#fef08a", lw=1.1))

    # Chip backside relief cavity (±4.0, Z = -1.50 .. -0.50)
    ax.add_patch(Rectangle((-4.0, -1.50), 8.0, 1.00, fc="#0b1120", ec="#f59e0b", lw=1.0, ls=":"))
    ax.text(0, -1.02, "8×8×1.0 mm Backside Relief\n+ 4× R 0.6 mm Corner Reliefs", color="#fde68a", fontsize=8.2, ha="center", va="center", fontweight="bold")

    # PCB RO4350B (±5.2 .. ±14.75, Z = -0.508 .. 0.0)
    for sgn in (-1, 1):
        xp = 5.20 if sgn > 0 else -14.75
        ax.add_patch(Rectangle((xp, -0.508), 9.55, 0.508, fc="#2e7d32", ec="#86efac", lw=1.0))

    # Si Chip (±5.0, Z = -0.50 .. 0.0)
    ax.add_patch(Rectangle((-5.0, -0.50), 10.0, 0.50, fc="#64748b", ec="#e2e8f0", lw=1.1))
    ax.text(0, -0.25, "10×10 mm Si Chip (εr = 11.45)", color="white", fontsize=8.2, fontweight="bold", ha="center", va="center")

    # Wirebonds
    for sgn in (-1, 1):
        wx = np.linspace(sgn * 4.5, sgn * 5.5, 20)
        wz = 0.25 * np.sin(np.pi * np.linspace(0, 1, 20))
        ax.plot(wx, wz, color="#f8fafc", lw=1.8)

    # High-Purity Al 1100 Qubit Cap (main ±9.0, cavity ±6.1 x 2.2, IR skirt ±9.5 x 0.80, top Z = +3.20)
    cap_poly = [
        (-9.50, 0.0), (-6.10, 0.0), (-6.10, 2.20), (6.10, 2.20), (6.10, 0.0), (9.50, 0.0),
        (9.50, 0.80), (9.00, 0.80), (9.00, 3.20), (-9.00, 3.20), (-9.00, 0.80), (-9.50, 0.80),
    ]
    ax.add_patch(Polygon(cap_poly, closed=True, fc="#cbd5e1", ec="#334155", lw=1.2))
    ax.text(0, 2.72, "High-Purity Al 1100 Cap (0.10 mm Recessed)", color="#0f172a", fontsize=8.6, fontweight="bold", ha="center", va="center")

    # Indium gasket dots at ±6.8, Z = 0..0.28
    for sgn in (-1, 1):
        ax.add_patch(Rectangle((sgn * 6.8 - 0.25, 0.0), 0.50, 0.28, fc="#38bdf8", ec="#0284c7", lw=0.8))

    # Corner Eccosorb pockets (projected at ±5.1, Z = 2.20..2.55)
    for sgn in (-1, 1):
        ax.add_patch(Rectangle((sgn * 5.1 - 0.8, 2.20), 1.6, 0.35, fc="#1f2937", ec="#a855f7", lw=1.0))

    # Bottom Non-Mag SMPs at X = ±11.60 (4+4 columns)
    for sgn in (-1, 1):
        xs = sgn * 11.60
        ax.add_patch(Rectangle((xs - 2.5, -1.80), 5.0, 1.29, fc="#e0b83c", ec="#713f12", lw=0.9, alpha=0.80))
        ax.add_patch(Rectangle((xs - 2.1, -4.60), 4.2, 2.80, fc="#eab308", ec="#713f12", lw=0.9, alpha=0.80))

    # Callouts
    ax.annotate("Stepped IR Labyrinth Lip\n(0.70×0.57 mm Tongue, 0.05 mm Gap)\nDouble-90° Light Trap + Auto-Align",
                xy=(-15.45, -0.80), xytext=(-19.2, -3.95),
                color="#fef08a", fontsize=8.3, fontweight="bold", ha="left",
                arrowprops=dict(arrowstyle="->", color="#fef08a", lw=1.3))
    ax.annotate("Non-Mag Vertical SMD SMP\n(X = ±11.6 mm, 4+4 Columns @ 6 mm Pitch)",
                xy=(11.60, -3.40), xytext=(3.8, -4.25),
                color="#fde047", fontsize=8.3, fontweight="bold", ha="left",
                arrowprops=dict(arrowstyle="->", color="#fde047", lw=1.2))
    ax.annotate("Double-90° Central IR Trap:\nAl 1100 Skirt (0.5×0.8 mm)\n+ Cu Baffle Lip (0.15 mm Gap)",
                xy=(9.35, 0.88), xytext=(10.4, 1.55),
                color="#fde047", fontsize=8.2, fontweight="bold", ha="left",
                arrowprops=dict(arrowstyle="->", color="#fde047", lw=1.2))
    ax.annotate("Corner Eccosorb CR-110\nPockets (Ø1.8×0.35 mm)",
                xy=(-5.1, 2.38), xytext=(-14.5, 1.75),
                color="#d8b4fe", fontsize=8.2, fontweight="bold", ha="left",
                arrowprops=dict(arrowstyle="->", color="#d8b4fe", lw=1.2))
    ax.annotate("Indium Gasket Seal",
                xy=(-6.8, 0.14), xytext=(-13.2, 0.65),
                color="#38bdf8", fontsize=8.0, fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="->", color="#38bdf8", lw=1.1))
    ax.annotate("1-Piece Seamless OFHC Cu Cold-Plate Face (Z = +3.30 mm, Ni-Free Soft Au)",
                xy=(0.0, 3.30), xytext=(0.0, 3.85),
                color="#f8fafc", fontsize=9.2, fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="->", color="#f8fafc", lw=1.1))

    ax.set_xlim(-20.0, 20.0)
    ax.set_ylim(-4.9, 4.35)
    ax.set_xlabel("X (mm) — Exact YQuantum 37.5 mm Width (Total Height = 6.10 mm)", color="#e2e8f0", fontsize=10, fontweight="bold")
    ax.set_ylabel("Z (mm)", color="#e2e8f0", fontsize=10, fontweight="bold")
    ax.set_title(
        "Design6 (8-Port) — YQuantum-Size (37.5×45.7 mm, 51.65 g) Precision X–Z Cross-Section",
        color="white", fontsize=13.0, fontweight="bold", pad=10,
    )
    ax.tick_params(colors="#cbd5e1")
    ax.grid(True, ls=":", alpha=0.18, color="#94a3b8")
    plt.tight_layout()
    out = FIG_DIR / "design6_v2_cross_section_detail.png"
    fig.savefig(str(out), dpi=220, facecolor="#0f141c")
    plt.close(fig)
    print(f"Saved {out}")
    return out


if __name__ == "__main__":
    render_3d_views()
    render_cross_section()
