"""Generate 2 publication-grade engineering detail figures:
  1. sample_holder/fig/optionB_exploded_cutaway_detail.png  (Annotated X-Z Cross-Section + Thermal Flow + Internal Isogrid Detail)
  2. sample_holder/fig/design14_flipchip_bump_detail.png    (Flip-Chip Indium Micro-Bump Map + 10 um Gap Micro-Cross-Section)
"""

from __future__ import annotations

import json
from pathlib import Path
import gdstk
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, Circle, Polygon as MplPoly
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT / "sample_holder" / "fig"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def render_exploded_and_thermal_cross_section(out_path: Path):
    """Detailed engineering X-Z cross-section of Option B + Internal Underside Isogrid + 10 mK Heat-Flow Path."""
    fig = plt.figure(figsize=(17.0, 9.4), facecolor="#0f141c")
    gs = fig.add_gridspec(2, 1, height_ratios=[1.25, 1.0], hspace=0.25)

    # -------------------------------------------------------------------------
    # PANEL 1: Design14 52-Port Option B Full X-Z Mechanical & Thermal Cross-Section
    # -------------------------------------------------------------------------
    ax1 = fig.add_subplot(gs[0])
    ax1.set_facecolor("#161c26")
    ax1.set_xlim(-58, 58)
    ax1.set_ylim(-10.5, 9.5)
    ax1.axis("off")

    ax1.text(
        0, 8.7,
        "Design14 (52-Port) Option B — Precision X–Z Mechanical, RF & 10 mK Thermal Contact Cross-Section",
        color="white", fontsize=13.5, fontweight="bold", ha="center", va="center",
    )

    # Cold Plate / Breadboard (10 mK) on TOP (+Z = 3.10..5.20 mm)
    ax1.add_patch(patches.Rectangle((-56, 3.15), 112, 2.2, fc="#d4af37", ec="#78350f", lw=1.3, alpha=0.85, zorder=1))
    ax1.text(0, 4.25, "10 mK Dilution Refrigerator Cold Plate / QMC-CRYOBRD-03 / Bluefors MXC Plate (100% Full-Area Flush Contact!)",
             color="#111827", fontsize=9.5, fontweight="bold", ha="center", va="center", zorder=5)

    # OFHC Cu Clamp Frame (Z = 0.00..3.10 mm, X = -54..+54 mm)
    # Continuous 1.1 mm flat back thermal skin (Z = 2.00..3.10 mm) outside CAP_W (±17.6)
    ax1.add_patch(patches.Rectangle((-54, 2.00), 54 - 17.6, 1.10, fc="#d98a4e", ec="#fef3c7", lw=1.0, zorder=3))
    ax1.add_patch(patches.Rectangle((17.6, 2.00), 54 - 17.6, 1.10, fc="#d98a4e", ec="#fef3c7", lw=1.0, zorder=3))
    # Outer perimeter walls (X = ±43..±54, Z = 0..2.0) + 2.5 mm solid cavity-clamping walls (X = ±14..±20, Z = 0..1.5)
    for sgn in (-1, 1):
        ax1.add_patch(patches.Rectangle((sgn * 43.0 if sgn > 0 else -54.0, 0.0), 11.0, 2.00, fc="#d98a4e", ec="#7c2d12", lw=0.9, zorder=3))
        ax1.add_patch(patches.Rectangle((sgn * 14.0 if sgn > 0 else -20.0, 0.0), 6.0, 1.50, fc="#d98a4e", ec="#7c2d12", lw=0.9, zorder=3))
        # Internal underside CNC isogrid weight-relief pocket (X = ±20..±43, Z = 0..2.00)
        x_pkt = 20.0 if sgn > 0 else -43.0
        ax1.add_patch(patches.Rectangle((x_pkt, 0.0), 23.0, 2.00, fc="#0f172a", ec="#38bdf8", lw=1.0, ls="--", zorder=2))
        ax1.text(sgn * 31.5, 1.00, "Internal Underside\nCNC Isogrid Pocket\n(-258 g Saved!)", color="#7dd3fc", fontsize=7.8, fontweight="bold", ha="center", va="center", zorder=5)

    # Flush-Recessed Superconducting Al 6061-T6 Qubit Cap (X = -17.5..+17.5, Z = 1.50..3.00 mm — 0.10 mm recessed!)
    ax1.add_patch(patches.Rectangle((-17.5, 2.00), 35.0, 1.00, fc="#cbd5e1", ec="#475569", lw=1.2, zorder=4))
    ax1.add_patch(patches.Rectangle((-17.5, 1.50), 3.5, 0.50, fc="#cbd5e1", ec="#475569", lw=1.0, zorder=4))
    ax1.add_patch(patches.Rectangle((14.0, 1.50), 3.5, 0.50, fc="#cbd5e1", ec="#475569", lw=1.0, zorder=4))
    ax1.text(0, 2.50, "Superconducting Al 6061 Cap (0.10 mm Recessed Flush)", color="#0f172a", fontsize=8.0, fontweight="bold", ha="center", va="center", zorder=6)
    # Indium wire gasket circles at ±14.8, z=1.50
    for sgn in (-1, 1):
        ax1.add_patch(Circle((sgn * 14.8, 1.50), 0.28, fc="#38bdf8", ec="#0284c7", lw=0.9, zorder=7))
    # 8 Grounded Al Mode-Suppression Posts at ±8.2, z=0..2.0
    for sgn in (-1, 1):
        ax1.add_patch(patches.Rectangle((sgn * 8.2 - 1.1, 0.0), 2.2, 2.00, fc="#94a3b8", ec="#334155", lw=0.9, zorder=4))

    # 4-Layer RO4350B PCB (Z = -1.05..0.00 mm, X = ±12.35..±44.0)
    for sgn in (-1, 1):
        x_p = 12.35 if sgn > 0 else -44.0
        ax1.add_patch(patches.Rectangle((x_p, -1.05), 31.65, 1.05, fc="#1e6b2b", ec="#86efac", lw=1.0, zorder=3))
        # Purple L3 buried stripline line inside PCB
        ax1.plot([sgn * 13.5, sgn * 38.5], [-0.65, -0.65], color="#c084fc", lw=2.2, zorder=5)

    # C-tier (24x24, Z=-0.5..0) + Q-tier (12x12, Z=0.05..0.55) + Indium Bumps + Wirebonds
    ax1.add_patch(patches.Rectangle((-12.0, -0.50), 24.0, 0.50, fc="#64748b", ec="#e2e8f0", lw=1.0, zorder=4))
    ax1.add_patch(patches.Rectangle((-6.0, 0.12), 12.0, 0.50, fc="#2563eb", ec="#93c5fd", lw=1.0, zorder=5))
    ax1.text(0, 0.37, "Q-tier (12×12)", color="white", fontsize=7.0, fontweight="bold", ha="center", va="center", zorder=6)
    for bx in (-4.8, -2.4, 0.0, 2.4, 4.8):
        ax1.add_patch(Circle((bx, 0.06), 0.14, fc="#ef4444", ec="#fecaca", lw=0.5, zorder=6))
    # Wirebonds
    t = np.linspace(0, 1, 20)
    for sgn in (-1, 1):
        ax1.plot(sgn * (11.35 + 1.50 * t), 0.02 + 0.40 * 4 * t * (1 - t), color="#ffffff", lw=1.8, zorder=7)

    # OFHC Cu Base (Z = -4.20..0.00 mm)
    # Outer walls (-54..-44.15 & +44.15..+54)
    for sgn in (-1, 1):
        ax1.add_patch(patches.Rectangle((sgn * 44.15 if sgn > 0 else -54.0, -4.20), 9.85, 4.20, fc="#b86528", ec="#5c3010", lw=1.0, zorder=3))
        ax1.add_patch(patches.Rectangle((sgn * 12.25 if sgn > 0 else -44.15, -4.20), 31.90, 3.15, fc="#b86528", ec="#5c3010", lw=0.9, zorder=2))
    # Central chip pedestal (X=-12.25..+12.25, Z=-4.20..-0.50) with 18x18x2.8 mm backside relief (-9..+9, Z=-3.30..-0.50)
    ax1.add_patch(patches.Rectangle((-12.25, -4.20), 24.5, 3.70, fc="#b86528", ec="#5c3010", lw=1.0, zorder=2))
    ax1.add_patch(patches.Rectangle((-9.0, -3.30), 18.0, 2.80, fc="#0f172a", ec="#fbbf24", lw=1.0, ls="--", zorder=3))
    ax1.text(0, -1.90, "18×18×2.8 mm Backside Relief\n(Pushes Si Substrate Mode > 7.5 GHz)", color="#fde68a", fontsize=7.5, fontweight="bold", ha="center", va="center", zorder=5)
    ax1.text(0, -3.78, "0.90 mm Solid Cu Floor", color="#fff7ed", fontsize=7.0, fontweight="bold", ha="center", va="center", zorder=5)

    # Bottom-mounted JyeBao SMP34TM-SB00 (8335) at ±30.5 & ±38.5 (Z = -1.05 .. -5.15 mm)
    for sx in (-38.5, -30.5, 30.5, 38.5):
        # Stepped pocket cutout in base
        ax1.add_patch(patches.Rectangle((sx - 2.70, -2.37), 5.40, 1.32, fc="#0f172a", ec="#94a3b8", lw=0.6, zorder=3))
        ax1.add_patch(patches.Rectangle((sx - 2.70, -4.25), 5.40, 1.88, fc="#0f172a", ec="none", zorder=3))
        # SMP square base (5.0x1.1 mm) + barrel (Ø4.2x3.0 mm)
        ax1.add_patch(patches.Rectangle((sx - 2.50, -2.15), 5.00, 1.10, fc="#eab308", ec="#713f12", lw=0.9, zorder=5))
        ax1.add_patch(patches.Rectangle((sx - 2.10, -5.15), 4.20, 3.00, fc="#eab308", ec="#713f12", lw=0.9, zorder=5))
        ax1.add_patch(patches.Rectangle((sx - 0.35, -4.80), 0.70, 3.75, fc="#fef08a", ec="#854d0e", lw=0.6, zorder=6))
    ax1.text(34.5, -6.5, "JyeBao SMP34TM-SB00 (8335)\n5.0×5.0 mm SMD, H=4.1 mm\n(Protrudes Cleanly Outward!)",
             color="#fde047", fontsize=8.0, fontweight="bold", ha="center", va="center")

    # M3 Through-Holes at ±50.0 (Ø3.4 mm straight through Base + Frame into 10 mK Cold Plate!)
    for sgn in (-1, 1):
        ax1.add_patch(patches.Rectangle((sgn * 50.0 - 1.7, -4.3), 3.4, 9.6, fc="#1e293b", ec="#38bdf8", lw=1.0, zorder=6))
        ax1.text(sgn * 50.0, -6.0, "Ø3.4 mm M3\nThru-Hole\n(100×60 Grid)", color="#38bdf8", fontsize=7.5, fontweight="bold", ha="center")

    # Thermal heat-flow red/orange arrows from chip -> Cu pedestal -> Cu walls -> 100% flat back face -> 10 mK plate!
    for sgn in (-1, 1):
        ax1.annotate("", xy=(sgn * 47.0, 3.3), xytext=(sgn * 47.0, 1.6),
                     arrowprops=dict(arrowstyle="->", color="#ef4444", lw=2.2), zorder=8)
        ax1.annotate("", xy=(sgn * 25.0, 3.3), xytext=(sgn * 25.0, 2.2),
                     arrowprops=dict(arrowstyle="->", color="#ef4444", lw=2.2), zorder=8)
    ax1.text(-31.5, -6.5, "10 mK Thermal Path:\nChip → 3 mm Cu Shelf → Base → M2/M3 Bolts\n→ 100% Full-Area Flat Back Face → Cold Plate",
             color="#fca5a5", fontsize=8.0, fontweight="bold", ha="center", va="center")

    # -------------------------------------------------------------------------
    # PANEL 2: Engineering Comparison Table (Mass, Thermal Contact, Box Mode, M3 Grid)
    # -------------------------------------------------------------------------
    ax2 = fig.add_subplot(gs[1])
    ax2.set_facecolor("#161c26")
    ax2.set_xlim(0, 100)
    ax2.set_ylim(0, 32)
    ax2.axis("off")

    ax2.text(50, 29.8, "Complete Engineering Specification Matrix — All 4 Audited Option B Packages (0.00000 mm³ Interference)",
             color="white", fontsize=12.5, fontweight="bold", ha="center", va="center")

    cols = [
        (2, "Package"), (17, "Chip Size"), (28, "Outer Box\n(Zero-Ear)"), (41, "M3 Thru-Hole\n(Bluefors/QMC)"),
        (55, "Back Cu Thermal\nContact Area"), (70, "Total Mass\n(vs Solid Cu)"), (84, "SC Al Cap\nMass"), (93, "3D Audit"),
    ]
    ax2.add_patch(patches.Rectangle((1.5, 22.8), 97.0, 4.8, fc="#1e3a5f", ec="#38bdf8", lw=1.0))
    for cx, lbl in cols:
        ax2.text(cx + 0.5, 25.2, lbl, color="#e0f2fe", fontsize=8.8, fontweight="bold", va="center", ha="left")

    rows = [
        ("Design5 (2-Port)", "10×10 mm", "48×30×6.1 mm", "40×20 mm (QMC+BF)", "~1,000 mm² (100%)", "58.19 g (-48.2%)", "1.15 g", "PASS (0)"),
        ("Design6 (8-Port)", "10×10 mm", "50×50×6.1 mm", "40×40 mm (QMC+BF)", "~1,970 mm² (100%)", "98.30 g (-52.9%)", "1.52 g", "PASS (0)"),
        ("Chip10mm (24-Port)", "10×10 mm", "68×64×6.5 mm", "60×20 mm (QMC+BF)", "~3,800 mm² (100%)", "163.16 g (-68.1%)", "1.53 g", "PASS (0)"),
        ("Design14 (52-Port)", "24×24+12×12", "108×98×7.3 mm", "100×60 mm (Bluefors)", "~9,150 mm² (100%)", "440.03 g (-65.9%)", "3.92 g", "PASS (0)"),
    ]
    for r_i, row in enumerate(rows):
        y0 = 17.5 - r_i * 4.7
        bg = "#1e293b" if r_i % 2 == 0 else "#172030"
        ax2.add_patch(patches.Rectangle((1.5, y0), 97.0, 4.4, fc=bg, ec="#334155", lw=0.7))
        for (cx, _), val in zip(cols, row):
            col = "#4ade80" if "PASS" in val else ("#fde047" if "100%" in val else ("#93c5fd" if "g (" in val else "#f8fafc"))
            ax2.text(cx + 0.5, y0 + 2.2, val, color=col, fontsize=8.5, fontweight="bold" if col != "#f8fafc" else "normal", va="center", ha="left")

    ax2.text(50, 1.3,
             "Key Features:  • Pure SMD JyeBao SMP34TM-SB00 (8335, 18 GHz, -30.6 dB @ 6 GHz)  • All Buried L3 Stripline (ZERO Top RF Channels)  • Removable Local Al 6061 Cap (Indium Gasket)",
             color="#cbd5e1", fontsize=8.6, ha="center", va="center")

    fig.savefig(str(out_path), dpi=210, facecolor="#0f141c", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def render_design14_bump_detail(out_path: Path):
    """2-Panel Engineering Visual of Design14 Flip-Chip Indium Micro-Bumps & 10 um Vacuum Gap Architecture."""
    gds_q = ROOT / "Design14_FlipChipSurface17" / "gds" / "Design14_2026-11-29_r4_d3_qtier_sim.gds"
    par14 = json.loads((ROOT / "pcb" / "design14_d3_52port" / "package_params.json").read_text(encoding="utf-8"))
    lib = gdstk.read_gds(str(gds_q))
    top = lib.top_level()[0]

    fig = plt.figure(figsize=(16.5, 7.6), facecolor="#0f141c")

    # Panel 1: Exact Design14 d=3 Flip-Chip Indium Bump & Mode-Post Clearance Map
    ax1 = fig.add_subplot(1, 2, 1)
    ax1.set_facecolor("#161c26")
    # C-tier (24x24) & Q-tier (12x12)
    ax1.add_patch(patches.Rectangle((-12, -12), 24, 24, fc="#1e293b", ec="#94a3b8", lw=1.4, zorder=1))
    ax1.add_patch(patches.Rectangle((-6, -6), 12, 12, fc="#1e3a8a", ec="#60a5fa", lw=1.5, alpha=0.55, zorder=2))

    # Plot Q-tier metal (L1), Ground Indium Bumps (L30), and Flux Signal Indium Bumps (L31)
    gnd_xy, sig_xy = [], []
    for p in top.get_polygons():
        pts = p.points * 1e-3
        if (p.layer, p.datatype) == (1, 0):
            ax1.add_patch(MplPoly(pts, closed=True, fc="#38bdf8", ec="none", alpha=0.45, zorder=3))
        elif (p.layer, p.datatype) == (30, 0):
            gnd_xy.append(pts.mean(axis=0))
        elif (p.layer, p.datatype) == (31, 0):
            sig_xy.append(pts.mean(axis=0))

    if gnd_xy:
        gnd_xy = np.array(gnd_xy)
        ax1.scatter(gnd_xy[:, 0], gnd_xy[:, 1], s=14, c="#10b981", edgecolors="#064e3b", lw=0.4, zorder=5, label=f"L30 Ground Indium Bumps ({len(gnd_xy)}×, Ø25 µm)")
    if sig_xy:
        sig_xy = np.array(sig_xy)
        ax1.scatter(sig_xy[:, 0], sig_xy[:, 1], s=36, c="#ef4444", edgecolors="#fef2f2", lw=0.7, zorder=6, label=f"L31 Flux-Signal GSG Bumps ({len(sig_xy)}×, Ø25 µm)")

    # Overlay the 8 Grounded Superconducting Al Mode-Suppression Posts on C-tier!
    pr = par14["sample_holder"]["mode_post_diameter_mm"] / 2.0
    for idx_p, (px, py) in enumerate(par14["sample_holder"]["mode_post_positions_mm"]):
        ax1.add_patch(Circle((px, py), pr, fc="#cbd5e1", ec="#f8fafc", lw=1.3, alpha=0.88, zorder=7,
                             label="8× Grounded Al Mode Posts (Ø2.2 mm)" if idx_p == 0 else None))

    ax1.set_xlim(-13.2, 13.2)
    ax1.set_ylim(-13.2, 13.2)
    ax1.set_aspect("equal")
    ax1.set_xlabel("X (mm)", color="#e2e8f0")
    ax1.set_ylabel("Y (mm)", color="#e2e8f0")
    ax1.tick_params(colors="#cbd5e1")
    ax1.set_title("Design14 d=3 Flip-Chip Indium Bump & Mode-Post Map\n17 Qubits + 24 Couplers | 24 Signal + 459 GND Bumps | 8 Al Posts Clear Q-tier",
                  color="white", fontsize=10.2, fontweight="bold", pad=8)
    ax1.legend(loc="lower center", fontsize=8.0, frameon=True, facecolor="#0f172a", edgecolor="#334155", labelcolor="white", ncol=1)
    ax1.grid(True, ls=":", alpha=0.25, color="#94a3b8")

    # Panel 2: Micro-Cross-Section of the 10 um Flip-Chip Vacuum Gap (GSG Indium Bump + Vertical Readout + Across-Gap XY)
    ax2 = fig.add_subplot(1, 2, 2)
    ax2.set_facecolor("#161c26")
    ax2.set_xlim(0, 100)
    ax2.set_ylim(0, 76)
    ax2.axis("off")

    ax2.text(50, 72.5, "Flip-Chip 10 µm Vacuum-Gap Architecture (Method 2: Flux-Only Bumps)",
             color="white", fontsize=11.5, fontweight="bold", ha="center")

    # Q-tier Silicon (top, y = 50..66)
    ax2.add_patch(patches.Rectangle((4, 50), 92, 16, fc="#1e3a8a", ec="#60a5fa", lw=1.4, zorder=2))
    ax2.text(50, 59.5, "Q-tier High-R Silicon Chip (12×12×0.50 mm, εr = 11.45)\nClean Quantum Plane: ZERO Airbridges, ZERO Control Routing!",
             color="#e0f2fe", fontsize=9.0, fontweight="bold", ha="center", va="center", zorder=4)

    # C-tier Silicon (bottom, y = 10..26)
    ax2.add_patch(patches.Rectangle((4, 10), 92, 16, fc="#334155", ec="#94a3b8", lw=1.4, zorder=2))
    ax2.text(50, 17.5, "C-tier High-R Silicon Interposer (24×24×0.50 mm)\nAll 41 Control Lines, 17 λ/4 Readout Resonators, 5 Purcell Buses & L20/L22 Airbridges",
             color="#f1f5f9", fontsize=8.8, fontweight="bold", ha="center", va="center", zorder=4)

    # 10 um Vacuum Gap label
    ax2.annotate("", xy=(97.5, 50), xytext=(97.5, 26), arrowprops=dict(arrowstyle="<->", color="#fde047", lw=1.6))
    ax2.text(98.5, 38, "10 µm\nGap", color="#fde047", fontsize=8.2, fontweight="bold", ha="left", va="center")

    # --- Zone 1 (Left, x=8..44): Design15-Validated g78 GSG Flux Indium Micro-Bump ---
    # UBM pads + Indium bumps: GND (x=14), Signal (x=26), GND (x=38)
    for bx, col, ec, lbl in [
        (14, "#10b981", "#a7f3d0", "L30 GND\nBump"),
        (26, "#ef4444", "#fecaca", "L31 Flux\nSignal"),
        (38, "#10b981", "#a7f3d0", "L30 GND\nBump"),
    ]:
        # Top & Bottom UBM (Ø38 um)
        ax2.add_patch(patches.Rectangle((bx - 3.6, 48.2), 7.2, 1.8, fc="#f59e0b", ec="#78350f", lw=0.8, zorder=4))
        ax2.add_patch(patches.Rectangle((bx - 3.6, 26.0), 7.2, 1.8, fc="#f59e0b", ec="#78350f", lw=0.8, zorder=4))
        # Indium micro-bump pillar (Ø25 um)
        ax2.add_patch(FancyBboxPatch((bx - 2.6, 28.0), 5.2, 20.0, boxstyle="round,pad=0.3", fc=col, ec=ec, lw=1.1, zorder=5))
        ax2.text(bx, 38.0, lbl, color="white", fontsize=7.0, fontweight="bold", ha="center", va="center", zorder=6)

    ax2.annotate("", xy=(26, 46.5), xytext=(14, 46.5), arrowprops=dict(arrowstyle="<->", color="#cbd5e1", lw=1.0))
    ax2.text(20, 44.5, "78 µm GSG", color="#e2e8f0", fontsize=7.0, ha="center")
    ax2.text(26, 4.2, "1. Galvanic GSG Flux Bump (g78)\nØ25 µm In | Ø38 µm UBM | |S11| < -22 dB",
             color="#fca5a5", fontsize=8.0, fontweight="bold", ha="center", va="center")

    # --- Zone 2 (Middle, x=50..72): Across-Gap Capacitive XY Drive (ZERO Bumps!) ---
    ax2.add_patch(patches.Rectangle((53, 48.5), 14, 1.5, fc="#38bdf8", ec="#e0f2fe", lw=0.8, zorder=4))
    ax2.add_patch(patches.Rectangle((57, 26.0), 6, 1.5, fc="#0284c7", ec="#bae6fd", lw=0.8, zorder=4))
    for ex in (58, 60, 62):
        ax2.annotate("", xy=(ex, 48.0), xytext=(ex, 28.0), arrowprops=dict(arrowstyle="->", color="#38bdf8", lw=1.2, ls="--"), zorder=5)
    ax2.text(60, 38.0, "Capacitive\nXY Coupling\n(0 Bumps!)", color="#7dd3fc", fontsize=7.4, fontweight="bold", ha="center", va="center",
             bbox=dict(boxstyle="round,pad=0.25", fc="#0f172a", ec="#0284c7", lw=0.8), zorder=6)
    ax2.text(60, 4.2, "2. Across-Gap XY Drive\nØ22 µm C-tier Pad → High Qi",
             color="#7dd3fc", fontsize=8.0, fontweight="bold", ha="center", va="center")

    # --- Zone 3 (Right, x=76..94): Vertical Capacitive Readout Coupling (ZERO Bumps!) ---
    ax2.add_patch(patches.Rectangle((77, 48.5), 16, 1.5, fc="#a78bfa", ec="#ede9fe", lw=0.8, zorder=4))
    ax2.add_patch(patches.Rectangle((80, 26.0), 10, 1.5, fc="#0d9488", ec="#99f6e4", lw=0.8, zorder=4))
    for ex in (82, 85, 88):
        ax2.annotate("", xy=(ex, 48.0), xytext=(ex, 28.0), arrowprops=dict(arrowstyle="<->", color="#5eead4", lw=1.2, ls="--"), zorder=5)
    ax2.text(85, 38.0, "Vertical\nReadout Pad\n(Ø110 µm)", color="#5eead4", fontsize=7.4, fontweight="bold", ha="center", va="center",
             bbox=dict(boxstyle="round,pad=0.25", fc="#0f172a", ec="#0d9488", lw=0.8), zorder=6)
    ax2.text(85, 4.2, "3. Vertical Readout\nExact λ/4 Meander on C-tier",
             color="#5eead4", fontsize=8.0, fontweight="bold", ha="center", va="center")

    plt.tight_layout()
    fig.savefig(str(out_path), dpi=210, facecolor="#0f141c", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    render_exploded_and_thermal_cross_section(FIG_DIR / "optionB_exploded_cutaway_detail.png")
    render_design14_bump_detail(FIG_DIR / "design14_flipchip_bump_detail.png")
    print("ALL DETAIL FIGURES GENERATED SUCCESSFULLY.")
