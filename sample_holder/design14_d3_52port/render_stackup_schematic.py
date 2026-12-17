"""Generate a publication-quality 4-layer RO4350B stackup & coaxial-via transition schematic
for Design14 d=3 (52-Port SMD Vertical SMP PCB)."""

from __future__ import annotations

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np

OUT_PATH = Path(__file__).resolve().parent / "fig" / "stackup_4layer_schematic.png"
OUT_PATH.parent.mkdir(parents=True, exist_ok=True)


def draw_schematic():
    fig = plt.figure(figsize=(16.5, 9.2), facecolor="#0f141c")
    gs = fig.add_gridspec(2, 1, height_ratios=[1.35, 1.0], hspace=0.28)

    # =========================================================================
    # PANEL 1: Longitudinal X-Z Cross-Section (Chip -> L1 Inner SMP & L3 Outer SMP)
    # =========================================================================
    ax1 = fig.add_subplot(gs[0])
    ax1.set_facecolor("#161c26")
    ax1.set_xlim(0, 100)
    ax1.set_ylim(-6, 46)
    ax1.axis("off")

    ax1.text(
        50, 44.2,
        "Design14 (52-Port) 4-Layer Rogers RO4350B Stackup & Dual-Row SMD SMP Signal Routing (Not to Scale in Z)",
        color="white", fontsize=13.5, fontweight="bold", ha="center", va="center",
    )

    # Z-levels (visual units)
    z_base_bot, z_base_top = 0.0, 6.0
    z_l4_bot, z_l4_top = 6.0, 7.6
    z_d3_bot, z_d3_top = 7.6, 13.0
    z_l3_bot, z_l3_top = 13.0, 14.6
    z_d2_bot, z_d2_top = 14.6, 20.0
    z_l2_bot, z_l2_top = 20.0, 21.8
    z_d1_bot, z_d1_top = 21.8, 27.2
    z_l1_bot, z_l1_top = 27.2, 28.8

    # OFHC Cu Base (x=2..98)
    ax1.add_patch(patches.Rectangle((2, z_base_bot), 96, z_base_top - z_base_bot, fc="#b86528", ec="#5c3010", lw=1.2, zorder=1))
    ax1.text(50, 2.8, "OFHC Copper Base (Au-plated, 10 mK Thermalization & RF Ground) — Flush Contact with L4 Bottom GND",
             color="#fff7ed", fontsize=9.5, fontweight="bold", ha="center", va="center", zorder=5)

    # Chip pedestal + C-tier Si Chip + Q-tier Flip-Chip (x=4..20)
    ax1.add_patch(patches.Rectangle((4, z_base_top), 15.5, 16.0, fc="#b86528", ec="#5c3010", lw=1.0, zorder=2))
    ax1.add_patch(patches.Rectangle((4, 22.0), 15.5, 6.8, fc="#475569", ec="#94a3b8", lw=1.2, zorder=3))
    ax1.text(11.7, 25.4, "C-tier Si Chip\n(24×24 mm)", color="white", fontsize=8.5, fontweight="bold", ha="center", va="center", zorder=5)
    # Q-tier flip-chip
    ax1.add_patch(patches.Rectangle((5.2, 29.6), 9.0, 4.4, fc="#2563eb", ec="#93c5fd", lw=1.1, alpha=0.85, zorder=3))
    ax1.text(9.7, 31.8, "Q-tier (12×12)", color="white", fontsize=8.0, fontweight="bold", ha="center", va="center", zorder=5)
    # Indium bumps
    for bx in (6.5, 8.5, 10.5, 12.5):
        ax1.add_patch(patches.Circle((bx, 29.2), 0.35, fc="#ef4444", ec="#fecaca", lw=0.6, zorder=6))

    # 4-Layer PCB (x=21.5..96)
    x_pcb0, x_pcb1 = 21.5, 96.0
    # Dielectrics (RO4350B / RO4450F)
    ax1.add_patch(patches.Rectangle((x_pcb0, z_d1_bot), x_pcb1 - x_pcb0, z_d1_top - z_d1_bot, fc="#1e4620", ec="#14532d", lw=0.8, zorder=1))
    ax1.add_patch(patches.Rectangle((x_pcb0, z_d2_bot), x_pcb1 - x_pcb0, z_d2_top - z_d2_bot, fc="#1b3e1d", ec="#14532d", lw=0.8, zorder=1))
    ax1.add_patch(patches.Rectangle((x_pcb0, z_d3_bot), x_pcb1 - x_pcb0, z_d3_top - z_d3_bot, fc="#1e4620", ec="#14532d", lw=0.8, zorder=1))

    # L4 Bottom GND (continuous solid Cu)
    ax1.add_patch(patches.Rectangle((x_pcb0, z_l4_bot), x_pcb1 - x_pcb0, z_l4_top - z_l4_bot, fc="#d97706", ec="#78350f", lw=0.9, zorder=2))
    # L2 Mid GND Shield Plane (continuous solid Cu, with tiny anti-pads ONLY at the two L3 signal vias x=28 and x=83)
    ax1.add_patch(patches.Rectangle((x_pcb0, z_l2_bot), 26.2 - x_pcb0, z_l2_top - z_l2_bot, fc="#d97706", ec="#78350f", lw=0.9, zorder=2))
    ax1.add_patch(patches.Rectangle((29.8, z_l2_bot), 81.2 - 29.8, z_l2_top - z_l2_bot, fc="#d97706", ec="#78350f", lw=0.9, zorder=2))
    ax1.add_patch(patches.Rectangle((84.8, z_l2_bot), x_pcb1 - 84.8, z_l2_top - z_l2_bot, fc="#d97706", ec="#78350f", lw=0.9, zorder=2))

    # L1 Top GND regions + Yellow CPWG trace (x=22.5 -> 58.0 inner SMP)
    ax1.add_patch(patches.Rectangle((x_pcb0, z_l1_bot), x_pcb1 - x_pcb0, z_l1_top - z_l1_bot, fc="#a16207", ec="#713f12", lw=0.7, alpha=0.55, zorder=2))
    # Yellow L1 CPWG signal trace (to Inner Row SMP at x=58)
    ax1.add_patch(patches.Rectangle((22.5, z_l1_bot), 36.5, z_l1_top - z_l1_bot, fc="#facc15", ec="#854d0e", lw=1.2, zorder=4))
    ax1.text(41.0, z_l1_top + 1.1, "L1 (F.Cu) Yellow 50.25 Ω CPWG → Inner SMP", color="#fde047", fontsize=8.5, fontweight="bold", ha="center", zorder=6)

    # Purple L3 Buried Stripline signal trace (x=28.0 -> 83.0 Outer Row SMP)
    ax1.add_patch(patches.Rectangle((27.4, z_l3_bot), 56.2, z_l3_top - z_l3_bot, fc="#a855f7", ec="#f3e8ff", lw=1.2, zorder=4))
    ax1.text(55.5, z_l3_bot - 2.3, "L3 (In2.Cu) Purple 50.33 Ω Buried Stripline → Outer SMP (100% Shielded Beneath L2 GND!)",
             color="#d8b4fe", fontsize=8.8, fontweight="bold", ha="center", zorder=6)

    # Signal Vias (Chip-side transition x=28.0, Outer SMP transition x=83.0)
    for vx in (28.0, 83.0):
        ax1.add_patch(patches.Rectangle((vx - 0.55, z_l3_bot), 1.10, z_l1_top - z_l3_bot, fc="#c084fc", ec="#faf5ff", lw=1.0, zorder=5))
        # Flanking Coaxial GND Via Cage (x = vx ± 2.8) connecting L1 -> L2 -> L4!
        for sgn in (-1, 1):
            ax1.add_patch(patches.Rectangle((vx + sgn * 2.8 - 0.4, z_l4_bot), 0.8, z_l1_top - z_l4_bot, fc="#f59e0b", ec="#78350f", lw=0.8, zorder=4))

    # Wirebond from C-tier chip (x=18.5) to PCB launchpad (x=23.0)
    t = np.linspace(0, 1, 30)
    ax1.plot(18.5 + 4.5 * t, z_l1_top + 2.6 * 4 * t * (1 - t), color="#f8fafc", lw=2.2, zorder=8)
    ax1.text(20.6, 33.0, "GSG Al\nWirebond", color="#f8fafc", fontsize=7.8, fontweight="bold", ha="center")

    # Inner-Row SMD Vertical SMP (x=58.0) & Outer-Row SMD Vertical SMP (x=83.0)
    for sx, lbl, col_lbl in [(58.0, "Inner-Row SMD SMP\n(Fed by L1 CPWG)", "#fde047"), (83.0, "Outer-Row SMD SMP\n(Fed by L3 Stripline via Coax Via)", "#d8b4fe")]:
        # Square base
        ax1.add_patch(patches.Rectangle((sx - 4.0, z_l1_top), 8.0, 2.2, fc="#eab308", ec="#713f12", lw=1.0, zorder=5))
        # Shroud barrel
        ax1.add_patch(patches.Rectangle((sx - 2.8, z_l1_top + 2.2), 5.6, 7.2, fc="#eab308", ec="#713f12", lw=1.0, zorder=5))
        ax1.add_patch(patches.Rectangle((sx - 1.7, z_l1_top + 3.0), 3.4, 6.5, fc="#1e293b", ec="#713f12", lw=0.7, zorder=6))
        # Center pin
        ax1.add_patch(patches.Rectangle((sx - 0.45, z_l1_top), 0.90, 8.0, fc="#fef08a", ec="#854d0e", lw=0.8, zorder=7))
        ax1.text(sx, z_l1_top + 11.4, lbl, color=col_lbl, fontsize=8.5, fontweight="bold", ha="center", va="center")

    # OFHC Cu Clamp Frame sections clamping down to z=0 (with micro-tunnel over L1!)
    ax1.add_patch(patches.Rectangle((63.0, z_l1_top), 15.0, 5.5, fc="#d98a4e", ec="#fef3c7", lw=1.0, alpha=0.55, zorder=4))
    ax1.text(70.5, z_l1_top + 2.8, "Solid Cu Frame\nClamped to GND\n(0 Cutout over L3!)", color="#fff7ed", fontsize=7.5, fontweight="bold", ha="center", va="center", zorder=6)

    # Layer labels on the right margin
    layer_notes = [
        ((z_l1_bot + z_l1_top) / 2, "L1 (F.Cu) 35 µm", "#fde047"),
        ((z_d1_bot + z_d1_top) / 2, "RO4350B 0.254 mm", "#86efac"),
        ((z_l2_bot + z_l2_top) / 2, "L2 (In1.Cu) GND Shield", "#fb923c"),
        ((z_d2_bot + z_d2_top) / 2, "Core/Prepreg 0.254 mm", "#86efac"),
        ((z_l3_bot + z_l3_top) / 2, "L3 (In2.Cu) Stripline", "#d8b4fe"),
        ((z_d3_bot + z_d3_top) / 2, "RO4350B 0.254 mm", "#86efac"),
        ((z_l4_bot + z_l4_top) / 2, "L4 (B.Cu) Bottom GND", "#fb923c"),
    ]
    for zy, txt, col in layer_notes:
        ax1.text(96.6, zy, txt, color=col, fontsize=7.8, fontweight="bold", ha="left", va="center")

    # Callout for Coaxial Via Cage
    ax1.annotate(
        "Coaxial Via Cage\n(1 Signal + 4 GND Vias\n+ L2 Anti-pad)",
        xy=(83.0, 17.5), xytext=(69.0, 16.5),
        color="#f8fafc", fontsize=7.8, fontweight="bold", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.3", fc="#312e81", ec="#a855f7", lw=1.0),
        arrowprops=dict(arrowstyle="->", color="#e9d5ff", lw=1.4),
        zorder=9,
    )
    ax1.text(55.5, (z_l2_bot + z_l2_top) / 2, "SOLID 35 µm COPPER GND SHIELD (> 40 Skin Depths @ 6 GHz  ⇒  > 60 dB Vertical Isolation)",
             color="#111827", fontsize=8.0, fontweight="bold", ha="center", va="center", zorder=6)

    # =========================================================================
    # PANEL 2: Transverse Cross-Section (Why L1 Yellow & L3 Purple Have Zero Crosstalk)
    # =========================================================================
    ax2 = fig.add_subplot(gs[1])
    ax2.set_facecolor("#161c26")
    ax2.set_xlim(0, 100)
    ax2.set_ylim(-2.8, 34)
    ax2.axis("off")

    ax2.text(
        50, 32.2,
        "Transverse Cross-Section (Where L1 Yellow CPWG & L3 Purple Stripline Overlap in 2D Plan View — Zero Crosstalk Mechanism)",
        color="white", fontsize=12.5, fontweight="bold", ha="center", va="center",
    )

    # Draw transverse stackup centered at x=36 (width 56: x=8..64)
    x0, x1 = 8.0, 64.0
    xc = 36.0
    # Cu Clamp Frame ceiling with 2.0x0.50 mm waveguide-below-cutoff micro-tunnel over L1!
    ax2.add_patch(patches.Rectangle((x0, 23.5), 21.0, 6.0, fc="#b86528", ec="#fed7aa", lw=1.0, alpha=0.85, zorder=2))
    ax2.add_patch(patches.Rectangle((43.0, 23.5), 21.0, 6.0, fc="#b86528", ec="#fed7aa", lw=1.0, alpha=0.85, zorder=2))
    ax2.add_patch(patches.Rectangle((29.0, 27.5), 14.0, 2.0, fc="#b86528", ec="#fed7aa", lw=1.0, alpha=0.85, zorder=2))
    ax2.text(xc, 28.5, "Cu Frame Micro-Tunnel (2.0×0.5 mm, fc = 75 GHz)", color="#fff7ed", fontsize=7.8, fontweight="bold", ha="center", va="center", zorder=5)

    # Dielectrics
    ax2.add_patch(patches.Rectangle((x0, 16.5), x1 - x0, 5.5, fc="#1e4620", ec="#14532d", lw=0.8, zorder=1))
    ax2.add_patch(patches.Rectangle((x0, 4.5), x1 - x0, 10.5, fc="#1b3e1d", ec="#14532d", lw=0.8, zorder=1))

    # L1 GND + Yellow CPWG Center Trace (x=33..39, gaps 30.5..33 & 39..41.5)
    ax2.add_patch(patches.Rectangle((x0, 22.0), 30.5 - x0, 1.5, fc="#d97706", ec="#78350f", lw=0.8, zorder=2))
    ax2.add_patch(patches.Rectangle((41.5, 22.0), x1 - 41.5, 1.5, fc="#d97706", ec="#78350f", lw=0.8, zorder=2))
    ax2.add_patch(patches.Rectangle((33.0, 22.0), 6.0, 1.5, fc="#facc15", ec="#854d0e", lw=1.2, zorder=4))
    ax2.text(xc, 24.8, "L1 CPWG Signal (50.25 Ω)", color="#fde047", fontsize=8.2, fontweight="bold", ha="center")

    # L2 Solid GND Plane (COMPLETELY UNBROKEN!)
    ax2.add_patch(patches.Rectangle((x0, 15.0), x1 - x0, 1.6, fc="#f59e0b", ec="#fef3c7", lw=1.2, zorder=4))
    ax2.text(xc, 15.8, "L2 UNBROKEN 35 µm COPPER GND SHIELD (δ = 0.85 µm @ 6 GHz ⇒ 41× Skin Depth)",
             color="#111827", fontsize=8.0, fontweight="bold", ha="center", va="center", zorder=6)

    # L3 Purple Stripline Trace centered at xc, y=9.2..10.5
    ax2.add_patch(patches.Rectangle((34.2, 9.2), 3.6, 1.4, fc="#a855f7", ec="#faf5ff", lw=1.2, zorder=4))
    ax2.text(xc, 7.2, "L3 Buried Stripline (50.33 Ω)", color="#d8b4fe", fontsize=8.2, fontweight="bold", ha="center")

    # L4 Bottom GND Plane + Cu Base
    ax2.add_patch(patches.Rectangle((x0, 3.0), x1 - x0, 1.5, fc="#d97706", ec="#78350f", lw=0.9, zorder=2))
    ax2.add_patch(patches.Rectangle((x0, 0.8), x1 - x0, 2.2, fc="#b86528", ec="#5c3010", lw=1.0, zorder=2))
    ax2.text(xc, 1.9, "OFHC Copper Base (Bottom Thermal + RF Ground)", color="#fff7ed", fontsize=7.8, fontweight="bold", ha="center", va="center")

    # GND Stitching Vias on both sides (x=24 and x=48) connecting L1 -> L2 -> L4
    for vx in (24.0, 48.0):
        ax2.add_patch(patches.Rectangle((vx - 0.7, 3.0), 1.4, 20.5, fc="#f59e0b", ec="#78350f", lw=0.9, zorder=3))
        ax2.text(vx, 12.2, "GND\nVia", color="#111827", fontsize=6.5, fontweight="bold", ha="center", va="center", zorder=5)

    # Schematic E-field lines (confined strictly above L2 for L1, strictly between L2 & L4 for L3!)
    for dx_e in (-2.2, -1.0, 0.0, 1.0, 2.2):
        # L1 E-field to L2
        ax2.annotate("", xy=(xc + dx_e * 1.4, 16.7), xytext=(xc + dx_e, 21.9),
                     arrowprops=dict(arrowstyle="->", color="#fef08a", lw=1.1, ls="--"), zorder=5)
        # L3 E-field up to L2 & down to L4
        ax2.annotate("", xy=(xc + dx_e * 1.1, 14.9), xytext=(xc + dx_e * 0.6, 10.7),
                     arrowprops=dict(arrowstyle="->", color="#e9d5ff", lw=1.1, ls="--"), zorder=5)
        ax2.annotate("", xy=(xc + dx_e * 1.1, 4.6), xytext=(xc + dx_e * 0.6, 9.1),
                     arrowprops=dict(arrowstyle="->", color="#e9d5ff", lw=1.1, ls="--"), zorder=5)

    # Summary Callout Box on Right Side (x=67..98)
    box = FancyBboxPatch((67.5, -1.8), 30.5, 30.3, boxstyle="round,pad=0.6", fc="#1e293b", ec="#38bdf8", lw=1.3, zorder=3)
    ax2.add_patch(box)
    summary_txt = (
        "Why Vertical Overlap Has ~0 Crosstalk:\n\n"
        "1. L2 Solid Copper Shield (35 µm):\n"
        "   • Skin depth δ ≈ 0.85 µm @ 6 GHz\n"
        "   • 35 µm = 41× skin depths\n"
        "   • Field attenuation > 300 dB through Cu\n"
        "   • Practical isolation: > 60 dB\n\n"
        "2. Strictly Confined E-Fields:\n"
        "   • Yellow L1 CPWG returns ONLY to\n"
        "     L1 side GND + L2 top surface.\n"
        "   • Purple L3 Stripline returns ONLY to\n"
        "     L2 bottom surface + L4 top surface.\n\n"
        "3. Zero Bottom-Side RF Exposure:\n"
        "   • L4 is 100% solid GND resting flat\n"
        "     on the 10 mK OFHC Copper Base."
    )
    ax2.text(69.0, 27.2, summary_txt, color="#f1f5f9", fontsize=8.4, va="top", ha="left", linespacing=1.35, zorder=5)

    fig.savefig(str(OUT_PATH), dpi=210, facecolor="#0f141c", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {OUT_PATH}")


if __name__ == "__main__":
    draw_schematic()
