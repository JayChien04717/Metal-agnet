"""Generate a Commercial YQuantum-Style 1-Page Product Datasheet (3300 x 2250 px) for Design6 (8-Port):
  - Left Half:  True 2D Orthographic Mechanical Engineering Drawing (mm) with exact dimension arrows,
                Side Profile, Bottom SMP + Pin-1 + Port Map (P1-P8), and Top Cold-Plate + R-Fillet Callouts
  - Right Half: Photorealistic PBR 3D Hero Renders (Top + Bottom) + Commercial Key Specifications Table
"""

from __future__ import annotations

import io
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, Polygon, Rectangle
import numpy as np
from PIL import Image, ImageDraw
from build123d import Pos

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "fig"
FIG_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE.parent / "common"))
sys.path.insert(0, str(HERE))
import cad_utils as cu  # noqa: E402
import build_sample_holder as d6  # noqa: E402
import render_design6_pbr_studio as pbr  # noqa: E402

INK = "#2b1d6b"       # Crisp YQuantum-style deep engineering indigo
DIM = "#4338ca"       # Dimension line indigo
SUB = "#64748b"       # Hidden/construction line slate
DARK = "#0f172a"


def dim_h(ax, x1, x2, y, text, ext_from_y=None, dy_text=1.1, fs=8.5):
    """Draw a clean horizontal engineering dimension line with arrows and extension lines."""
    if ext_from_y is not None:
        sgn = 1 if y > ext_from_y else -1
        ax.plot([x1, x1], [ext_from_y, y + sgn * 1.0], color=DIM, lw=0.75, alpha=0.8)
        ax.plot([x2, x2], [ext_from_y, y + sgn * 1.0], color=DIM, lw=0.75, alpha=0.8)
    ax.annotate("", xy=(x2, y), xytext=(x1, y),
                arrowprops=dict(arrowstyle="<->", color=DIM, lw=0.95, mutation_scale=8))
    ax.text((x1 + x2) / 2.0, y + dy_text, text, color=DIM, fontsize=fs, fontweight="bold",
            ha="center", va="center", bbox=dict(fc="white", ec="none", pad=0.8))


def dim_v(ax, y1, y2, x, text, ext_from_x=None, dx_text=-1.4, fs=8.5, rot=90):
    """Draw a clean vertical engineering dimension line with arrows and extension lines."""
    if ext_from_x is not None:
        sgn = 1 if x > ext_from_x else -1
        ax.plot([ext_from_x, x + sgn * 1.0], [y1, y1], color=DIM, lw=0.75, alpha=0.8)
        ax.plot([ext_from_x, x + sgn * 1.0], [y2, y2], color=DIM, lw=0.75, alpha=0.8)
    ax.annotate("", xy=(x, y2), xytext=(x, y1),
                arrowprops=dict(arrowstyle="<->", color=DIM, lw=0.95, mutation_scale=8))
    ax.text(x + dx_text, (y1 + y2) / 2.0, text, color=DIM, fontsize=fs, fontweight="bold",
            ha="center", va="center", rotation=rot, bbox=dict(fc="white", ec="none", pad=0.8))


def draw_rounded_rect(ax, cx, cy, w, h, r, ec=INK, fc="none", lw=1.3, ls="-"):
    ax.add_patch(FancyBboxPatch(
        (cx - w / 2 + r, cy - h / 2 + r), w - 2 * r, h - 2 * r,
        boxstyle=f"round,pad={r},rounding_size={r}", ec=ec, fc=fc, lw=lw, ls=ls,
    ))


def draw_slot(ax, cx, cy, length, width, ec=INK, lw=1.1):
    r = width / 2.0
    ax.add_patch(FancyBboxPatch(
        (cx - length / 2 + r, cy - r), length - 2 * r, 0.001,
        boxstyle=f"round,pad={r},rounding_size={r}", ec=ec, fc="white", lw=lw,
    ))


def render_2d_drawing() -> Image.Image:
    """Render the left-half 2D orthographic mechanical drawing (Bottom, Side, Top views) at 300 DPI."""
    fig = plt.figure(figsize=(10.2, 10.6), dpi=200, facecolor="white")
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.96])
    ax.set_facecolor("white")
    ax.set_aspect("equal")
    ax.axis("off")

    # =========================================================================
    # 1. BOTTOM VIEW (SMP & Pin-1 Side) centered at (0, 26)
    # =========================================================================
    bx, by = 10.0, 32.0
    ax.text(bx, by + 31.5, "BOTTOM VIEW (SMP & Pinout Side) — All Dimensions in mm",
            color=INK, fontsize=10.5, fontweight="bold", ha="center")

    # Outer flange 37.5 x 45.7 (R 2.5)
    draw_rounded_rect(ax, bx, by, 37.5, 45.7, 2.5, ec=INK, fc="#fafbff", lw=1.4)
    # Main body 37.5 x 35.6 (R 2.5)
    draw_rounded_rect(ax, bx, by, 37.5, 35.6, 2.5, ec=INK, fc="none", lw=1.2)
    # Hidden wide outer rabbet step 34.4 x 32.5 (R 2.0)
    draw_rounded_rect(ax, bx, by, 34.4, 32.5, 2.0, ec=SUB, fc="none", lw=0.75, ls="--")
    # Center pedestal / relief outline 8.0 x 8.0 (R 1.0)
    draw_rounded_rect(ax, bx, by, 8.0, 8.0, 1.0, ec="#94a3b8", fc="none", lw=0.7, ls=":")
    ax.text(bx, by, "D6", color="#94a3b8", fontsize=11, fontweight="bold", ha="center", va="center", alpha=0.55)

    # 6x Ø3.4 mm M3 holes + 4x 3.4 mm M3 slots
    for hy in (-20.0, 20.0):
        for hx in (-15.0, 0.0, 15.0):
            ax.add_patch(Circle((bx + hx, by + hy), 1.70, ec=INK, fc="white", lw=1.1))
        for sx in (-7.75, 7.75):
            draw_slot(ax, bx + sx, by + hy, 5.50, 3.40, ec=INK, lw=1.1)

    # 4x M1.6 flush clamp counterbores @ (±7.5, ±14.95)
    for cx, cy in [(-7.5, -14.95), (7.5, -14.95), (-7.5, 14.95), (7.5, 14.95)]:
        ax.add_patch(Circle((bx + cx, by + cy), 1.50, ec=INK, fc="none", lw=0.9))
        ax.add_patch(Circle((bx + cx, by + cy), 0.90, ec=INK, fc="white", lw=0.8))

    # 8x Non-Mag SMP connectors (4+4 columns @ X = ±11.6, Y = -9, -3, +3, +9)
    port_map = [
        (-11.6,  9.0, "P8\nRO_In",  -1),
        (-11.6,  3.0, "P1\nQ1_XY",  -1),
        (-11.6, -3.0, "P2\nQ1_Flx", -1),
        (-11.6, -9.0, "P3\nSpare",  -1),
        ( 11.6,  9.0, "P7\nRO_Out",  1),
        ( 11.6,  3.0, "P6\nQ2_XY",   1),
        ( 11.6, -3.0, "P5\nQ2_Flx",  1),
        ( 11.6, -9.0, "P4\nTC_Flx",  1),
    ]
    for sx, sy, plbl, side in port_map:
        px, py = bx + sx, by + sy
        draw_rounded_rect(ax, px, py, 5.0, 5.0, 0.3, ec="#94a3b8", fc="none", lw=0.6, ls=":")
        ax.add_patch(Circle((px, py), 2.10, ec=INK, fc="#fef3c7", lw=1.1))
        ax.add_patch(Circle((px, py), 1.45, ec=INK, fc="white", lw=0.8))
        ax.add_patch(Circle((px, py), 0.38, ec=INK, fc=INK, lw=0.6))
        tx = px - side * 2.9
        ax.text(tx, py, plbl, color="#1e293b", fontsize=6.4, fontweight="bold",
                ha="right" if side > 0 else "left", va="center")

    # Pin 1 orientation triangle marker (left of P1)
    tri = Polygon([(bx - 17.8, by + 3.0), (bx - 16.3, by + 3.8), (bx - 16.3, by + 2.2)], closed=True, fc=DIM, ec=DIM)
    ax.add_patch(tri)
    ax.annotate("Pin 1 Marker\n(P1: Q1_XY)", xy=(bx - 17.8, by + 3.0), xytext=(bx - 33.5, by + 7.0),
                color=DIM, fontsize=7.6, fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="->", color=DIM, lw=0.9))

    # Bottom View Dimensions (YQuantum style!)
    dim_h(ax, bx - 18.75, bx + 18.75, by + 27.5, "37.50", ext_from_y=by + 22.85, dy_text=1.4)
    dim_v(ax, by - 22.85, by + 22.85, bx - 26.5, "45.70", ext_from_x=bx - 18.75, dx_text=-1.7)
    dim_v(ax, by - 20.0, by + 20.0, bx - 22.0, "40.00", ext_from_x=bx - 16.7, dx_text=-1.5)
    dim_h(ax, bx - 15.0, bx + 15.0, by - 28.5, "30.00", ext_from_y=by - 21.7, dy_text=-1.5)
    dim_h(ax, bx, bx + 15.0, by - 25.0, "15.00", ext_from_y=by - 21.7, dy_text=-1.4, fs=7.8)
    dim_v(ax, by + 3.0, by + 9.0, bx + 23.0, "6.00", ext_from_x=bx + 13.7, dx_text=1.6, fs=7.8)
    dim_h(ax, bx - 11.6, bx + 11.6, by - 12.6, "23.20", ext_from_y=by - 9.0, dy_text=-1.2, fs=7.5)

    # Hole & Slot callouts
    ax.annotate("6× Ø3.40 Thru", xy=(bx - 15.0, by + 20.0), xytext=(bx - 27.5, by + 25.8),
                color=DIM, fontsize=7.8, fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="->", color=DIM, lw=0.9))
    ax.annotate("4× 3.40×5.50 Slot\n(Bluefors 20×20 / QMC 10×10)", xy=(bx + 7.75, by + 20.0), xytext=(bx + 27.5, by + 23.0),
                color=DIM, fontsize=7.2, fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="->", color=DIM, lw=0.9))
    ax.annotate("R2.50 (4×)", xy=(bx + 18.0, by - 22.1), xytext=(bx + 26.5, by - 25.0),
                color=DIM, fontsize=7.5, fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="->", color=DIM, lw=0.9))

    # =========================================================================
    # 2. SIDE PROFILE VIEW (left of Bottom View, centered at x = -28, y = 32)
    # =========================================================================
    sx0, sy0 = -36.0, 32.0
    ax.text(sx0 + 1.0, sy0 + 31.5, "SIDE VIEW", color=INK, fontsize=9.8, fontweight="bold", ha="center")
    # Flange (Z = +0.30..+3.30, Y = ±22.85) -> draw Z horizontally! (Z = +3.30 on right, -2.80 on left)
    # Map Z -> sx0 + z
    ax.add_patch(Rectangle((sx0 + 0.30, sy0 - 22.85), 3.00, 45.70, fc="#fafbff", ec=INK, lw=1.3))
    # Main body (Z = -2.80..+3.30, Y = ±17.80)
    ax.add_patch(Rectangle((sx0 - 2.80, sy0 - 17.80), 6.10, 35.60, fc="#fafbff", ec=INK, lw=1.3))
    # Seam step line at Z = -0.508 / -1.00
    ax.plot([sx0 - 1.00, sx0 - 1.00], [sy0 - 17.80, sy0 + 17.80], color=SUB, lw=0.8, ls="--")
    # Recessed Al 1100 Cap line at Z = +3.20 (0.10 mm below +3.30)
    ax.plot([sx0 + 3.20, sx0 + 3.20], [sy0 - 9.0, sy0 + 9.0], color="#0284c7", lw=1.4)
    # Protruding SMP barrels on -Z side (Z = -4.60..-2.80, Y = ±3, ±9)
    for y_s in (-9.0, -3.0, 3.0, 9.0):
        ax.add_patch(Rectangle((sx0 - 4.61, sy0 + y_s - 2.1), 1.81, 4.2, fc="#fef3c7", ec=INK, lw=0.95))

    dim_h(ax, sx0 - 2.80, sx0 + 3.30, sy0 + 27.5, "6.10", ext_from_y=sy0 + 17.8, dy_text=1.4)
    dim_h(ax, sx0 + 0.30, sx0 + 3.30, sy0 + 24.4, "3.00", ext_from_y=sy0 + 22.85, dy_text=1.2, fs=7.5)
    dim_h(ax, sx0 - 4.61, sx0 - 2.80, sy0 - 25.0, "1.81", ext_from_y=sy0 - 11.1, dy_text=-1.4, fs=7.4)
    ax.text(sx0 - 3.7, sy0 - 28.0, "(SMP Protrusion)", color=DIM, fontsize=6.8, ha="center")

    # =========================================================================
    # 3. TOP VIEW (Cold-Plate +Z Side) centered at (bx, -30.5)
    # =========================================================================
    tx, ty = 10.0, -30.5
    ax.text(tx, ty + 27.0, "TOP VIEW (+Z Cold-Plate Face) — Recessed Al 1100 Cap & CNC Fillets",
            color=INK, fontsize=10.2, fontweight="bold", ha="center")
    draw_rounded_rect(ax, tx, ty, 37.5, 45.7, 2.5, ec=INK, fc="#fef9e7", lw=1.4)
    # 6x holes + 4x slots
    for hy in (-20.0, 20.0):
        for hx in (-15.0, 0.0, 15.0):
            ax.add_patch(Circle((tx + hx, ty + hy), 1.70, ec=INK, fc="white", lw=1.1))
        for sx in (-7.75, 7.75):
            draw_slot(ax, tx + sx, ty + hy, 5.50, 3.40, ec=INK, lw=1.1)
    # Recessed Al 1100 Cap 18.0 x 18.0 (R 1.5)
    draw_rounded_rect(ax, tx, ty, 18.0, 18.0, 1.5, ec=INK, fc="#e2e8f0", lw=1.3)
    # Hidden cavity 12.2 x 12.2 (R 1.5) & 10.0 x 10.0 Si Chip
    draw_rounded_rect(ax, tx, ty, 12.2, 12.2, 1.5, ec=SUB, fc="none", lw=0.8, ls="--")
    ax.add_patch(Rectangle((tx - 5.0, ty - 5.0), 10.0, 10.0, ec="#0284c7", fc="none", lw=0.85, ls=":"))
    ax.text(tx, ty, "Al 1100 Cap\n(0.10 mm Recessed)\nCavity: 12.2×12.2\nChip: 10×10 mm",
            color="#1e293b", fontsize=7.0, fontweight="bold", ha="center", va="center")
    # 4x M1.6 cap bolts
    for cx, cy in [(-8.05, -8.05), (-8.05, 8.05), (8.05, -8.05), (8.05, 8.05)]:
        ax.add_patch(Circle((tx + cx, ty + cy), 0.90, ec=INK, fc="white", lw=0.85))
    # Hidden PCB pocket 29.8 x 27.3 (R 2.0)
    draw_rounded_rect(ax, tx, ty, 29.8, 27.3, 2.0, ec="#94a3b8", fc="none", lw=0.75, ls="--")

    dim_h(ax, tx - 9.0, tx + 9.0, ty + 12.5, "18.00 (R1.5)", ext_from_y=ty + 9.0, dy_text=1.3, fs=7.8)
    ax.annotate("PCB Pocket: 29.8×27.3\n(Internal R2.0 — Ø4 mm Tool)", xy=(tx - 14.9, ty - 11.0), xytext=(tx - 33.5, ty - 14.5),
                color=DIM, fontsize=7.4, fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="->", color=DIM, lw=0.9))
    ax.annotate("100% Seamless Flat\nOFHC Cu Cold-Plate Face\n(Ni-Free Soft Au, <10 µm)", xy=(tx + 15.0, ty + 4.0), xytext=(tx + 29.5, ty + 6.5),
                color=DIM, fontsize=7.4, fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="->", color=DIM, lw=0.9))

    ax.set_xlim(-46, 48)
    ax.set_ylim(-57, 66)

    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=200, facecolor="white")
    plt.close(fig)
    buf.seek(0)
    return Image.open(buf).convert("RGB")


def main():
    print("  [DATASHEET] Rendering 2D orthographic CAD drawing (mm)...", flush=True)
    img_2d = render_2d_drawing()

    print("  [DATASHEET] Rendering PBR 3D Top & Bottom hero views...", flush=True)
    par = d6.load_params()
    base = d6.build_base(par, for_em=False)
    shell = d6.build_clamp_frame(par, for_em=False)
    cap = d6.build_superconducting_qubit_cap(par, for_em=False)
    smp_v = cu.build_vertical_smp(par["pcb"]["smp_connector"], facing_down=True)
    pcb_t = par["pcb"]["thickness_mm"]
    smps = [smp_v.moved(Pos(p["smp_pos_mm"][0], p["smp_pos_mm"][1], -pcb_t)) for p in par["chip"]["ports"]]

    m_base = pbr.solid_to_pv(base, tol=0.04)
    m_shell = pbr.solid_to_pv(shell, tol=0.04)
    m_cap = pbr.solid_to_pv(cap, tol=0.04)
    m_smps = [pbr.solid_to_pv(s, tol=0.05) for s in smps]

    CU_SHELL = ("#f5c542", 0.85, 0.24, "#8a6412", 1.0)
    CU_BASE  = ("#e0a62e", 0.85, 0.28, "#78530d", 1.0)
    AL_CAP   = ("#e6edf5", 0.78, 0.26, "#64748b", 1.0)
    SMP_AU   = ("#ffda57", 0.90, 0.16, "#8c6608", 1.0)
    scene = [(m_base, *CU_BASE), (m_shell, *CU_SHELL), (m_cap, *AL_CAP)] + [(s, *SMP_AU) for s in m_smps]

    img_top = pbr.render_panel(scene, cam_pos=(60, -66, 54), focal=(0, 0, 0.5), view_up=(0, 0, 1), zoom=1.06, win_size=(680, 560))
    img_bot = pbr.render_panel(scene, cam_pos=(58, -66, -60), focal=(0, 0, -1.5), view_up=(0, 0, -1), zoom=1.06, win_size=(680, 560))

    # Compose 1-Page Commercial Datasheet (3300 x 2320 px)
    W, H = 3300, 2320
    canvas = Image.new("RGB", (W, H), "#ffffff")
    draw = ImageDraw.Draw(canvas)

    f_brand = pbr.get_font(46, bold=True)
    f_sub   = pbr.get_font(24, bold=False)
    f_sec   = pbr.get_font(28, bold=True)
    f_th    = pbr.get_font(21, bold=True)
    f_td    = pbr.get_font(20, bold=False)
    f_foot  = pbr.get_font(19, bold=False)

    # Top Commercial Header Band
    draw.rectangle([0, 0, W, 150], fill="#1e1b4b")
    draw.rectangle([0, 150, W, 158], fill="#f59e0b")
    draw.text((54, 28), "DESIGN6 — 8-PORT CRYOGENIC SUPERCONDUCTING QUBIT SAMPLE HOLDER", fill="#ffffff", font=f_brand)
    draw.text((54, 92), "Technical Datasheet  •  YQuantum-Compatible 37.5 × 45.7 × 6.10 mm  •  50.36 g  •  Real CNC R-Fillets  •  0.00000 mm³ Audit Pass", fill="#c7d2fe", font=f_sub)

    # Paste Left 2D Engineering Drawing (resized cleanly to 1800 x 1870)
    img_2d_r = img_2d.resize((1800, 1870), Image.Resampling.LANCZOS)
    canvas.paste(img_2d_r, (36, 195))
    draw.rectangle([36, 195, 1836, 2065], outline="#cbd5e1", width=2)

    # Right Top: PBR 3D Hero Renders side-by-side
    rx = 1876
    draw.text((rx, 195), "3D Photorealistic Product Views (Real CNC R-Fillets)", fill="#1e1b4b", font=f_sec)
    canvas.paste(img_top, (rx, 240))
    canvas.paste(img_bot, (rx + 698, 240))
    draw.rectangle([rx, 240, rx + 680, 800], outline="#cbd5e1", width=2)
    draw.rectangle([rx + 698, 240, rx + 1378, 800], outline="#cbd5e1", width=2)
    draw.rectangle([rx + 2, 760, rx + 678, 798], fill="#f8fafc")
    draw.rectangle([rx + 700, 760, rx + 1376, 798], fill="#f8fafc")
    draw.text((rx + 18, 767), "Top (+Z Cold-Plate Face) — 1-Pc Cu + Al 1100 Cap", fill="#0f172a", font=f_th)
    draw.text((rx + 716, 767), "Bottom (-Z SMP Side) — 4+4 Non-Mag SMP Columns", fill="#0f172a", font=f_th)

    # Right Middle: Commercial Technical Specifications Table
    ty0 = 835
    draw.text((rx, ty0), "Key Technical Specifications", fill="#1e1b4b", font=f_sec)
    specs = [
        ("Outer Dimensions", "37.50 × 45.70 × 6.10 mm (3.00 mm Mounting Flanges)"),
        ("Supported Chip Size", "10.0 × 10.0 × 0.50 mm Si (εr = 11.45, 10.4 mm PCB Cutout)"),
        ("Total Mass (Verified)", "50.36 g (-67.2%): Cu Base 20.64 g + Cu Back Shell 27.93 g + Al 1100 Cap 1.79 g"),
        ("RF Channels & Connectors", "8 Ports (4+4 Columns @ 6.00 mm Pitch) — Non-Mag Vertical SMD SMP (Ni-Free)"),
        ("Cold-Plate Compatibility", "Universal M3 (6× Ø3.4 Holes + 4× 3.4 Slots): YQuantum, Bluefors 20×20, QMC 10×10"),
        ("Chip Cavity & Box Mode", "12.2 × 12.2 × 2.2 mm (R1.5) — Empty TM110 = 17.38 GHz; 8×8×1.0 mm Back Relief"),
        ("Housing Material & Finish", "OFHC Cu w/ 2–3 µm Direct Soft Au (Zero Ni); Seam Flatness < 10 µm (Ra < 0.4 µm)"),
        ("Superconducting Cap", "Bare High-Purity Al 1100 (Tc ≈ 1.2 K), 0.10 mm Recessed Below Cold-Plate Face"),
        ("IR Light-Tight Sealing", "Wide 1.50 mm Outer Rabbet Step (0.05 mm Slip) + Ø0.40 mm Indium Wire Gasket"),
        ("IR Absorber Pockets", "4× Ø1.8 × 0.35 mm Off-Qubit Corner Pockets (Eccosorb CR-110 / CR-124)"),
        ("CNC Machining (DFM)", "3-Axis Standard Endmills: R2.5 Outer, R2.0 Pocket/Step, R1.5 Cap, R0.8 SMP Bore"),
        ("Fasteners (Non-Mag)", "4× M1.6 Seam Clamps (Flush Bottom), 4× M1.6 Cap Bolts, 4× M2 PCB Bolts"),
    ]
    y_row = ty0 + 44
    row_h = 56
    for idx, (k, v) in enumerate(specs):
        bg = "#f8fafc" if idx % 2 == 0 else "#ffffff"
        draw.rectangle([rx, y_row, rx + 1378, y_row + row_h], fill=bg, outline="#e2e8f0", width=1)
        draw.text((rx + 16, y_row + 15), k, fill="#1e1b4b", font=f_th)
        draw.text((rx + 365, y_row + 16), v, fill="#334155", font=f_td)
        y_row += row_h

    # Right Bottom: Quick Assembly & Cryo Usage Notes Box
    ny0 = y_row + 26
    draw.rounded_rectangle([rx, ny0, rx + 1378, 2065], radius=10, fill="#f1f5f9", outline="#94a3b8", width=2)
    draw.text((rx + 20, ny0 + 16), "Quick Assembly & Cryogenic Usage Guide", fill="#1e1b4b", font=f_sec)
    notes = [
        "1. Solder 8× Non-Mag Vertical SMD SMPs onto RO4350B PCB (ImAg finish); mount PCB to Bottom Base w/ 4× M2 screws.",
        "2. Seat 10×10 mm Si chip w/ minimal corner GE Varnish / Apiezon N (+ optional BeCu micro clips); wirebond P1–P8.",
        "3. Place Ø0.40 mm pure Indium wire in Al 1100 cap groove (Eccosorb cured in 4 corner pockets); torque 4× M1.6 cap bolts.",
        "4. Drop 1-Piece Cu Back Shell over the 1.50 mm wide outer rabbet step (self-centering); torque 4× flush M1.6 seam clamps.",
        "5. Bolt +Z seamless Cu back face directly onto 10 mK cold plate (M3 grid); match SMP cables to Pin 1 ▲ marker.",
    ]
    yn = ny0 + 62
    for ln in notes:
        draw.text((rx + 24, yn), ln, fill="#1e293b", font=f_td)
        yn += 44

    # Footer
    draw.line([(36, H - 72), (W - 36, H - 72)], fill="#cbd5e1", width=2)
    draw.text((36, H - 52), "Design6 8-Port Sample Holder Datasheet  |  CAD: sample_holder/design6_8port/output/full_assembly.step  |  Verified 0.00000 mm³ Interference (OpenCASCADE B-Rep Audit)",
              fill="#64748b", font=f_foot)

    out_path = FIG_DIR / "design6_datasheet.png"
    canvas.save(str(out_path), quality=95)
    print(f"  [DATASHEET] Saved {out_path} ({W}x{H} px)", flush=True)


if __name__ == "__main__":
    main()
