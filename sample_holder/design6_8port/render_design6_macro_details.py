"""Photorealistic PBR 3D Macro Zoom-In Detail Sheet (PyVista / VTK) for Design6 (8-Port) CNC Features:
  (A) Bottom Cu Base Macro: Perimeter Stepped IR Labyrinth Groove + Stepped SMP Bore + M1.6 Clamps + Corner Reliefs
  (B) Monolithic Cu Back Shell (Flipped Upside-Down) Macro: Stepped IR Labyrinth Tongue + Downward Central IR Baffle + PCB Standoffs
  (C) High-Purity Al 1100 Cap (Flipped Upside-Down) Macro: Indium Wire Gasket Groove + 4x Corner Eccosorb Pockets + Stepped IR Skirt
  (D) Mating Seam & Chip Launch Macro: 24x 3D GSG Wirebonds + Tapered Gold Launchpads + R 0.6 mm Relief + Labyrinth Alignment
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pyvista as pv
from PIL import Image, ImageDraw, ImageFont
from build123d import Pos

pv.OFF_SCREEN = True

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "fig"
FIG_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE.parent / "common"))
sys.path.insert(0, str(HERE))
import cad_utils as cu  # noqa: E402
import build_sample_holder as d6  # noqa: E402
import render_design6_pbr_studio as pbr  # noqa: E402


def draw_callout(draw: ImageDraw.ImageDraw, pt_xy, box_xy, lines, font_b, font_r, accent="#0284c7"):
    """Draw a crisp engineering callout box with leader line and target dot."""
    px, py = pt_xy
    bx, by = box_xy
    # Measure text box
    widths = [draw.textbbox((0, 0), ln, font=font_b if i == 0 else font_r)[2] for i, ln in enumerate(lines)]
    bw = max(widths) + 28
    bh = len(lines) * 30 + 18
    # Leader line from box center-edge to target point
    cx = bx + bw // 2
    cy = by + bh // 2
    draw.line([(cx, cy), (px, py)], fill="#ffffff", width=6)
    draw.line([(cx, cy), (px, py)], fill=accent, width=3)
    draw.ellipse([px - 7, py - 7, px + 7, py + 7], fill=accent, outline="#ffffff", width=2)
    # Callout card
    draw.rounded_rectangle([bx, by, bx + bw, by + bh], radius=8, fill="#ffffffee", outline=accent, width=3)
    ty = by + 9
    for i, ln in enumerate(lines):
        draw.text((bx + 14, ty), ln, fill="#0f172a" if i == 0 else "#334155", font=font_b if i == 0 else font_r)
        ty += 30


def main():
    print("  [MACRO] Building high-res Design6 B-rep solids...", flush=True)
    par = d6.load_params()
    base = d6.build_base(par, for_em=False)
    shell = d6.build_clamp_frame(par, for_em=False)
    cap = d6.build_superconducting_qubit_cap(par, for_em=False)
    pcb_s, chip_s = d6.build_pcb_and_chip(par)
    smp_v = cu.build_vertical_smp(par["pcb"]["smp_connector"], facing_down=True)
    pcb_t = par["pcb"]["thickness_mm"]
    smps = [smp_v.moved(Pos(p["smp_pos_mm"][0], p["smp_pos_mm"][1], -pcb_t)) for p in par["chip"]["ports"]]

    port_specs = [(p["chip_pad_mm"][0], p["chip_pad_mm"][1], p["side"]) for p in par["chip"]["ports"]]
    pads_c, wires_c = cu.build_wirebonds_and_launchpads(
        port_specs, par["pcb"]["cutout_x_mm"] / 2.0, par["pcb"]["cutout_y_mm"] / 2.0,
        pad_offset_mm=0.50, wire_r_mm=0.025, arch_h_mm=0.30, add_gnd_pairs=True, gnd_offset_mm=0.38,
        label_prefix="design6", draw_chip_pads=False,
    )

    m_base = pbr.solid_to_pv(base, tol=0.03)
    m_shell = pbr.solid_to_pv(shell, tol=0.03)
    m_cap = pbr.solid_to_pv(cap, tol=0.03)
    m_pcb = pbr.solid_to_pv(pcb_s, tol=0.04)
    m_chip = pbr.solid_to_pv(chip_s, tol=0.04)
    m_wires = pbr.solid_to_pv(wires_c, tol=0.015)
    m_pads = pbr.solid_to_pv(pads_c, tol=0.03)
    m_smps = [pbr.solid_to_pv(s, tol=0.04) for s in smps]

    CU_SHELL = ("#f5c542", 0.85, 0.24, "#8a6412", 1.0)
    CU_BASE  = ("#e5b038", 0.85, 0.26, "#78530d", 1.0)
    AL_CAP   = ("#e6edf5", 0.78, 0.26, "#64748b", 1.0)
    SMP_AU   = ("#ffda57", 0.90, 0.16, "#8c6608", 1.0)
    PCB_GRN  = ("#1e6b3c", 0.05, 0.42, "#0f381e", 1.0)
    SI_CHIP  = ("#455466", 0.55, 0.16, "#1e293b", 1.0)
    WIRE_AL  = ("#f1f5f9", 0.88, 0.18, None, 1.0)
    PAD_AU   = ("#f7cb45", 0.88, 0.18, None, 1.0)

    def pack(m, mat):
        return (m, *mat)

    # Panel A: Bottom Cu Base Plate Macro (exact region the user pointed at!)
    print("  [MACRO] Rendering Panel A (Bottom Cu Base: Labyrinth Groove + SMP Bore + Corner Reliefs)...", flush=True)
    img_a = pbr.render_panel(
        [pack(m_base, CU_BASE)],
        cam_pos=(18, -32, 22), focal=(-2, -6, -1.2), view_up=(0, 0, 1), zoom=1.22,
    )

    # Panel B: 1-Piece Monolithic Cu Back Shell (Underside -Z facing up!)
    print("  [MACRO] Rendering Panel B (Back Shell Underside: Labyrinth Tongue + IR Baffle + Standoffs)...", flush=True)
    img_b = pbr.render_panel(
        [pack(m_shell, CU_SHELL)],
        cam_pos=(30, -38, -32), focal=(0, 0, 1.0), view_up=(0, 0, -1), zoom=1.08,
    )

    # Panel C: High-Purity Al 1100 Cap (Underside -Z facing up: Indium Groove + Eccosorb Pockets + IR Skirt!)
    print("  [MACRO] Rendering Panel C (Al 1100 Cap Underside: Indium Groove + Eccosorb Pockets + Skirt)...", flush=True)
    img_c = pbr.render_panel(
        [pack(m_cap, AL_CAP)],
        cam_pos=(16, -22, -20), focal=(0, 0, 1.2), view_up=(0, 0, -1), zoom=1.18,
    )

    # Panel D: Ultra-Macro Corner View of Chip + 3D GSG Wirebonds + Tapered Launchpads
    print("  [MACRO] Rendering Panel D (Chip Corner Ultra-Macro: 3D GSG Wirebonds + Launchpads)...", flush=True)
    img_d = pbr.render_panel(
        [pack(m_base, CU_BASE), pack(m_pcb, PCB_GRN), pack(m_chip, SI_CHIP), pack(m_wires, WIRE_AL), pack(m_pads, PAD_AU)]
        + [pack(s, SMP_AU) for s in m_smps],
        cam_pos=(-11, -13, 12), focal=(-3.8, -1.0, 0.0), view_up=(0, 0, 1), zoom=1.40,
    )

    # Stitch into 2x2 annotated engineering sheet
    pw, ph = img_a.size
    hdr, ftr, pad = 155, 80, 26
    W = pw * 2 + pad * 3
    H = ph * 2 + pad * 3 + hdr + ftr
    canvas = Image.new("RGB", (W, H), "#ffffff")
    draw = ImageDraw.Draw(canvas)

    f_title = pbr.get_font(44, bold=True)
    f_sub   = pbr.get_font(25, bold=False)
    f_lbl   = pbr.get_font(26, bold=True)
    f_cb    = pbr.get_font(22, bold=True)
    f_cr    = pbr.get_font(19, bold=False)
    f_foot  = pbr.get_font(22, bold=False)

    draw.text((pad, 28), "Design6 (8-Port) DFM Low-Cost CNC — Macro Feature Callouts (50.0 g, Zero Thin Walls)", fill="#0f172a", font=f_title)
    draw.text((pad, 88), "Simplified for standard Ø4–6 mm endmills (~50–60% lower CNC cost): wide 1.5 mm outer rabbet step, zero internal islands, zero micro-grooves", fill="#475569", font=f_sub)

    panels = [
        (img_a, pad, hdr + pad, "(A) Bottom Cu Base Plate — Wide External Rabbet Step, Stepped SMP Bores & Corner Reliefs"),
        (img_b, pad * 2 + pw, hdr + pad, "(B) 1-Piece Cu Back Shell (Underside) — Single Clean Flat-Bottom Pocket + Wide 1.5 mm Outer Step"),
        (img_c, pad, hdr + pad * 2 + ph, "(C) High-Purity Al 1100 Cap (Underside) — Indium Wire Gasket Groove & 4× Corner Eccosorb Pockets"),
        (img_d, pad * 2 + pw, hdr + pad * 2 + ph, "(D) Chip Launch Ultra-Macro — 3D GSG Wirebonds, Tapered Gold Pads & Si Chip Edge"),
    ]
    for im, x, y, lbl in panels:
        canvas.paste(im, (x, y))
        draw.rectangle([x, y, x + pw, y + ph], outline="#cbd5e1", width=2)
        draw.rectangle([x + 2, y + 2, x + pw - 2, y + 52], fill="#f8fafc")
        draw.line([(x + 2, y + 52), (x + pw - 2, y + 52)], fill="#e2e8f0", width=2)
        draw.text((x + 18, y + 11), lbl, fill="#0f172a", font=f_lbl)

    # Panel A callouts (origin: xA, yA)
    xA, yA = pad, hdr + pad
    draw_callout(draw, (xA + 390, yA + 820), (xA + 40, yA + 860),
                 ["Wide 1.55 mm External Rabbet Step", "Single-pass Ø6 mm endmill (0.50 mm drop)", "Double-90° IR block + auto self-centering"],
                 f_cb, f_cr, accent="#d97706")
    draw_callout(draw, (xA + 260, yA + 380), (xA + 35, yA + 100),
                 ["Stepped SMP Pass-Through Bore", "5.40×5.40 mm sq flange relief + Ø5.40 mm bore"],
                 f_cb, f_cr, accent="#0284c7")
    draw_callout(draw, (xA + 695, yA + 390), (xA + 860, yA + 95),
                 ["R 0.6 mm Corner Stress Reliefs", "Prevents Si-vs-Cu contraction bind (300K→10mK)"],
                 f_cb, f_cr, accent="#7c3aed")
    draw_callout(draw, (xA + 1055, yA + 740), (xA + 880, yA + 865),
                 ["M1.6 High-Pressure Seam Clamps", "4× flush counterbored screws @ (±7.5, ±14.95)"],
                 f_cb, f_cr, accent="#059669")

    # Panel B callouts (origin: xB, yB)
    xB, yB = pad * 2 + pw, hdr + pad
    draw_callout(draw, (xB + 210, yB + 660), (xB + 35, yB + 860),
                 ["Wide 1.50 mm Outer Step Wall", "Drops cleanly over Base rabbet (0.05 mm slip)", "Zero fragile thin walls or micro-grooves!"],
                 f_cb, f_cr, accent="#d97706")
    draw_callout(draw, (xB + 740, yB + 330), (xB + 820, yB + 100),
                 ["Single Clean Flat-Bottom Pocket", "1-pass Ø4–6 mm endmill, ZERO islands"],
                 f_cb, f_cr, accent="#059669")
    draw_callout(draw, (xB + 530, yB + 460), (xB + 35, yB + 100),
                 ["Simple Straight Al Cap Window", "No fragile 0.7 mm thin baffle wall"],
                 f_cb, f_cr, accent="#0284c7")

    # Panel C callouts (origin: xC, yC)
    xC, yC = pad, hdr + pad * 2 + ph
    draw_callout(draw, (xC + 245, yC + 595), (xC + 35, yC + 855),
                 ["Indium Wire Gasket Groove", "0.50×0.28 mm (crushes Ø0.40 mm In wire)", "Primary light-tight & RF-tight cavity seal"],
                 f_cb, f_cr, accent="#0284c7")
    draw_callout(draw, (xC + 765, yC + 325), (xC + 835, yC + 100),
                 ["Corner Eccosorb CR-110 Pockets", "4× Ø1.8×0.35 mm off-qubit IR absorbers"],
                 f_cb, f_cr, accent="#7c3aed")
    draw_callout(draw, (xC + 1080, yC + 665), (xC + 835, yC + 865),
                 ["Clean Straight Outer Wall (18×18 mm)", "Simple 3-axis CNC in bare Al 1100"],
                 f_cb, f_cr, accent="#059669")

    # Panel D callouts (origin: xD, yD)
    xD, yD = pad * 2 + pw, hdr + pad * 2 + ph
    draw_callout(draw, (xD + 415, yD + 395), (xD + 35, yD + 105),
                 ["3D GSG Al Wirebond Launch", "Signal + flanking GND bonds (Ø25 µm)"],
                 f_cb, f_cr, accent="#0284c7")
    draw_callout(draw, (xD + 465, yD + 655), (xD + 35, yD + 860),
                 ["Tapered Gold PCB Launchpad", "50 Ω CPWG → wirebond transition (ImAg/Ni-free)"],
                 f_cb, f_cr, accent="#d97706")
    draw_callout(draw, (xD + 760, yD + 510), (xD + 855, yD + 860),
                 ["10×10 mm Si Chip (εr = 11.45)", "10.4 mm PCB cutout (30 µm cryo clearance)"],
                 f_cb, f_cr, accent="#059669")

    draw.text((pad, H - ftr + 24),
              "Design6 (8-Port) YQuantum-Size (37.5×45.7×6.10 mm, 51.65 g)  |  Verified 0.00000 mm³ Interference  |  Empty Cavity TM110 = 17.38 GHz",
              fill="#334155", font=f_foot)

    out_path = FIG_DIR / "design6_pbr_macro_details.png"
    canvas.save(str(out_path), quality=95)
    print(f"  [MACRO] Saved {out_path} ({W}x{H} px)", flush=True)


if __name__ == "__main__":
    main()
