"""Generate Standardized Per-Holder Visual Documentation for ALL 4 Cryogenic Sample Holders:
  - design5_2port
  - design6_8port
  - chip10mm_24port_lighttight
  - design14_d3_52port

For EACH holder folder `sample_holder/<pkg>/fig/`, generates:
  1. `exploded_view.png`  — High-res PyVista PBR Dual-Side (+Z Top-Down & -Z Bottom-Up) Exploded 3D View
  2. `cross_section.png`  — Annotated Mechanical & Cryogenic X-Z Cross-Section with exact mm dimensions
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as patches
import matplotlib.pyplot as plt
from PIL import Image, ImageDraw

from build123d import Pos

ROOT = Path(__file__).resolve().parents[2]
CAD_DIR = ROOT / "sample_holder"
sys.path.insert(0, str(CAD_DIR / "common"))
sys.path.insert(0, str(CAD_DIR / "scripts"))

import cad_utils as cu  # noqa: E402
import render_all4_pbr_studio as pbr  # noqa: E402

HOLDERS = [
    ("design5_2port",              "Design5 — 2-Port Cryogenic Sample Holder",              62.0,  0.06, 9.5),
    ("design6_8port",              "Design6 — 8-Port Cryogenic Sample Holder (YQuantum)",   66.0,  0.06, 9.5),
    ("chip10mm_24port_lighttight", "Chip10mm — 24-Port Light-Tight Cryogenic Sample Holder", 96.0, 0.08, 12.0),
    ("design14_d3_52port",         "Design14 (d=3) — 52-Port Flip-Chip Sample Holder",      146.0, 0.12, 16.0),
]


def load_mod(folder: str):
    p = CAD_DIR / folder / "build_sample_holder.py"
    spec = importlib.util.spec_from_file_location(f"std_{folder}", str(p))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_holder_parts(folder: str, tol: float):
    """Build and tessellate all solids of a sample holder into PyVista PolyData."""
    mod = load_mod(folder)
    par = mod.load_params()
    pcb, chip = par["pcb"], par["chip"]
    pcb_t = pcb["thickness_mm"]

    if folder == "design14_d3_52port":
        smp_pos = mod.load_smp_positions(par)
        base = mod.build_base(par, smp_pos, for_em=False)
        cover = mod.build_clamp_frame(par, smp_pos, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        pcb_s, ctier_s, qtier_s = mod.build_pcb_and_flipchip(par)
        chip_ms = [pbr.solid_to_pv(ctier_s, 0.10), pbr.solid_to_pv(qtier_s, 0.10)]
    elif folder == "chip10mm_24port_lighttight":
        ports = mod.load_ports()
        smp_pos = [p["smp_pos_mm"] for p in ports]
        base = mod.build_base(par, ports, for_em=False)
        cover = mod.build_clamp_frame(par, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        pcb_s, chip_s = mod.build_pcb_and_chip(par)
        chip_ms = [pbr.solid_to_pv(chip_s, 0.08)]
    else:
        smp_pos = [p["smp_pos_mm"] for p in chip["ports"]]
        base = mod.build_base(par, for_em=False)
        cover = mod.build_clamp_frame(par, for_em=False)
        cap = mod.build_superconducting_qubit_cap(par, for_em=False)
        pcb_s, chip_s = mod.build_pcb_and_chip(par)
        chip_ms = [pbr.solid_to_pv(chip_s, 0.06)]

    smp_v = cu.build_vertical_smp(pcb["smp_connector"], facing_down=True)
    m_smp0 = pbr.solid_to_pv(smp_v, 0.08 if folder == "design14_d3_52port" else 0.06)
    smp_ms = [m_smp0.translate((sx, sy, -pcb_t), inplace=False) for sx, sy in smp_pos]

    return {
        "base": pbr.solid_to_pv(base, tol),
        "cover": pbr.solid_to_pv(cover, tol) if cover is not None else None,
        "cap": pbr.solid_to_pv(cap, tol),
        "pcb": pbr.solid_to_pv(pcb_s, tol),
        "chips": chip_ms,
        "smps": smp_ms,
    }


def render_exploded_view(folder: str, title: str, dist: float, tol: float, z_step: float):
    """Render a clean 2-panel (Top-Down +Z and Bottom-Up -Z) PBR Studio Exploded View for one holder."""
    parts = load_holder_parts(folder, tol=tol)
    base_m = parts["base"]
    cover_m = parts["cover"]
    cap_m = parts["cap"]
    pcb_m = parts["pcb"]
    chip_ms = parts["chips"]
    smp_ms = parts["smps"]

    # Build vertical exploded offsets
    def shifted(mesh, dz):
        m = mesh.copy()
        m.translate((0, 0, dz), inplace=True)
        return m

    items = [
        (shifted(base_m, -z_step * 1.15), "#d49b3b", 0.92, 0.22, "#7a5210"),
        (shifted(pcb_m,  0.0),            "#226b36", 0.12, 0.55, "#103b1c"),
        (shifted(cap_m,  +z_step * 1.15), "#cbd5e1", 0.88, 0.24, "#475569"),
    ]
    if cover_m is not None:
        items.append((shifted(cover_m, +z_step * 2.15), "#e0aa4b", 0.92, 0.20, "#7a5210"))
    for idx, cm in enumerate(chip_ms):
        col = "#475569" if idx == 0 else "#3949ab"
        items.append((shifted(cm, +z_step * (0.45 + 0.25 * idx)), col, 0.55, 0.25, "#1e293b"))
    for sm in smp_ms:
        items.append((shifted(sm, -z_step * 0.45), "#f2c629", 0.95, 0.18, "#8a6d0b"))

    z_mid = z_step * (0.50 if cover_m is not None else 0.15)
    cam_top = (dist * 1.12, -dist * 1.12, z_mid + dist * 0.82)
    cam_bot = (dist * 1.12,  dist * 1.12, z_mid - dist * 0.82)

    img_top = pbr.render_view(items, cam_top, focal=(0, 0, z_mid), view_up=(0, 0, 1), zoom=0.88, win_size=(1080, 920))
    img_bot = pbr.render_view(items, cam_bot, focal=(0, 0, z_mid), view_up=(0, 0, -1), zoom=0.88, win_size=(1080, 920))

    W, H = 2240, 1140
    canvas = Image.new("RGB", (W, H), "#ffffff")
    draw = ImageDraw.Draw(canvas)
    f_hdr = pbr.get_font(34, bold=True)
    f_sub = pbr.get_font(22, bold=True)
    f_cap = pbr.get_font(19, bold=False)

    draw.rectangle([0, 0, W, 94], fill="#0f172a")
    draw.text((36, 18), f"{title} — 3D PBR Exploded View", fill="#ffffff", font=f_hdr)
    draw.text((36, 60), "Top-Down (+Z Cold-Plate & Cavity) and Bottom-Up (-Z Pockets, Indium Groove & SMD SMPs)", fill="#cbd5e1", font=f_cap)

    canvas.paste(img_top, (30, 145))
    canvas.paste(img_bot, (1130, 145))
    draw.text((30, 108), "A. Top-Down Exploded View (+Z Cold-Plate Side)", fill="#0f172a", font=f_sub)
    draw.text((1130, 108), "B. Bottom-Up Exploded View (-Z SMP & Internal Cavity Side)", fill="#0f172a", font=f_sub)

    # Bottom part legend strip
    draw.rectangle([30, H - 62, W - 30, H - 14], fill="#f8fafc", outline="#cbd5e1", width=2)
    legend = "Stackup (Top → Bottom):  "
    if cover_m is not None:
        legend += "[Au-OFHC Cu Flush Cover]  →  "
    legend += "[Bare Al 1100 SC Qubit Cap + Indium Groove]  →  [Si Qubit Chip]  →  [RO4350B RF PCB (ImAg)]  →  [Gold Vertical SMD SMPs]  →  [Au-OFHC Cu Monoblock Base]"
    draw.text((48, H - 48), legend, fill="#1e293b", font=f_cap)

    out_dir = CAD_DIR / folder / "fig"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "exploded_view.png"
    canvas.save(str(out_path), quality=95)
    print(f"  [EXPLODED] Saved {out_path}", flush=True)


def render_cross_section(folder: str, title: str):
    """Render a crisp, annotated 2D X-Z mechanical & cryogenic cross-section with exact mm dimensions."""
    mod = load_mod(folder)
    par = mod.load_params()
    sh, pcb, chip = par["sample_holder"], par["pcb"], par["chip"]

    ox = sh["outer_x_mm"]
    bz = sh["base_thickness_mm"]
    rim_h = getattr(mod, "RIM_H", 3.1)
    cap_w = getattr(mod, "CAP_W", getattr(mod, "CAP_WX", 21.0))
    cap_z_top = getattr(mod, "CAP_Z_TOP", rim_h - 0.10)
    tot_h = bz + rim_h

    px = pcb["size_x_mm"]
    pt = pcb["thickness_mm"]
    cut_x = pcb["cutout_x_mm"]
    chip_x = chip.get("ctier_x_mm", chip.get("size_x_mm"))
    chip_t = chip.get("ctier_thickness_mm", chip.get("thickness_mm"))
    ped_shrink = sh.get("pedestal_shrink_mm", 0.10)
    ped_x = cut_x - ped_shrink
    rel_x = chip_x - 2.0 * sh["chip_shelf_width_mm"]
    rel_d = sh["chip_backside_relief_depth_mm"]
    cav_x = sh["chip_cavity_x_mm"]
    cav_h = sh["chip_cavity_height_mm"]
    smp_cfg = pcb["smp_connector"]
    smp_r = smp_cfg["barrel_od_mm"] / 2.0
    smp_h = smp_cfg.get("body_height_above_pcb_mm", 4.10)

    # Representative SMP x coordinates along section
    if folder == "design14_d3_52port":
        smp_xs = [-smp_cfg["outer_row_r_mm"], -smp_cfg["inner_row_r_mm"], smp_cfg["inner_row_r_mm"], smp_cfg["outer_row_r_mm"]]
    elif folder == "chip10mm_24port_lighttight":
        ports = mod.load_ports()
        xs_pos = sorted(set(round(abs(p["smp_pos_mm"][0]), 2) for p in ports if abs(p["smp_pos_mm"][0]) > 12))
        smp_xs = [-xs_pos[-1], xs_pos[-1]] if xs_pos else [-22.0, 22.0]
    else:
        xs_pos = sorted(set(round(abs(p["smp_pos_mm"][0]), 2) for p in chip["ports"]))
        smp_xs = [-xs_pos[-1], xs_pos[-1]] if xs_pos else [-14.0, 14.0]

    fig, (ax, ax_z) = plt.subplots(1, 2, figsize=(16.5, 7.2), gridspec_kw={"width_ratios": [1.55, 1.0]})
    fig.patch.set_facecolor("white")
    fig.suptitle(f"{title} — Mechanical & Cryogenic Cross-Section (X–Z Plane, mm)", fontsize=13.5, fontweight="bold", y=0.97)

    def draw_section(a, zoom=False):
        # 1. OFHC Cu Monoblock Base (-bz .. +rim_h on outer wall, -bz .. -pt under PCB)
        a.add_patch(patches.Rectangle((-ox/2, -bz), ox, bz - pt, fc="#d49b3b", ec="#5c3a06", lw=1.2, label="Au-OFHC Cu Base (10 mK)"))
        wall_w = (ox - (px + 2*sh["pcb_recess_clearance_mm"])) / 2.0
        a.add_patch(patches.Rectangle((-ox/2, -pt), wall_w, pt + rim_h, fc="#d49b3b", ec="#5c3a06", lw=1.2))
        a.add_patch(patches.Rectangle((ox/2 - wall_w, -pt), wall_w, pt + rim_h, fc="#d49b3b", ec="#5c3a06", lw=1.2))
        # Flush cover plate if present (24-port lighttight)
        if folder == "chip10mm_24port_lighttight":
            cov_t = 0.60
            a.add_patch(patches.Rectangle((-px/2, rim_h - cov_t), (px - cap_w)/2 - 0.1, cov_t, fc="#e0aa4b", ec="#5c3a06", lw=1.0, label="OFHC Cu Flush Cover (0.60 mm)"))
            a.add_patch(patches.Rectangle((cap_w/2 + 0.1, rim_h - cov_t), (px - cap_w)/2 - 0.1, cov_t, fc="#e0aa4b", ec="#5c3a06", lw=1.0))

        # 2. Central Cu Pedestal & Backside Relief Cavity
        step_h = pt - chip_t
        if step_h > 0:
            a.add_patch(patches.Rectangle((-ped_x/2, -pt), ped_x, step_h, fc="#d49b3b", ec="#5c3a06", lw=1.0))
        a.add_patch(patches.Rectangle((-rel_x/2, -chip_t - rel_d), rel_x, rel_d, fc="#f8fafc", ec="#5c3a06", lw=0.9, ls="--", label=f"Backside Relief ({rel_x:.1f}×{rel_d:.1f} mm)"))

        # 3. RO4350B RF PCB
        pcb_side_w = (px - cut_x) / 2.0
        a.add_patch(patches.Rectangle((-px/2, -pt), pcb_side_w, pt, fc="#2e7d32", ec="#14532d", lw=1.0, label=f"RO4350B PCB (t={pt:.2f} mm, ImAg)"))
        a.add_patch(patches.Rectangle((cut_x/2, -pt), pcb_side_w, pt, fc="#2e7d32", ec="#14532d", lw=1.0))

        # Light-tight double via fence + cutout edge plating (for chip10mm_24port_lighttight!)
        if "light_tight" in pcb:
            for vr in (6.95, 8.05):
                for sgn in (-1, 1):
                    a.add_patch(patches.Rectangle((sgn*vr - 0.125, -pt), 0.25, pt, fc="#facc15", ec="#854d0e", lw=0.7,
                                                  label="Double-Row VIPPO Via Fence (0.25 mm)" if (vr == 6.95 and sgn == -1) else None))
            for sgn in (-1, 1):
                a.add_patch(patches.Rectangle((sgn*cut_x/2 - (0.04 if sgn > 0 else 0.0), -pt), 0.04, pt, fc="#fbbf24", ec="#b45309", lw=0.7,
                                              label="25 µm Plated Cutout Wall (GND)" if sgn == -1 else None))

        # 4. Si Qubit Chip (+ Q-tier for Design14)
        a.add_patch(patches.Rectangle((-chip_x/2, -chip_t), chip_x, chip_t, fc="#64748b", ec="#1e293b", lw=1.0, label=f"Si Chip ({chip_x:.0f}×{chip_t:.2f} mm)"))
        if "qtier_x_mm" in chip:
            qx, qt, gap = chip["qtier_x_mm"], chip["qtier_thickness_mm"], chip["indium_bump_gap_mm"]
            a.add_patch(patches.Rectangle((-qx/2, gap), qx, qt, fc="#3949ab", ec="#1e1b4b", lw=1.0, label=f"Q-tier Flip-Chip ({qx:.0f}×{qt:.2f} mm)"))

        # 5. Bare Al 1100 Superconducting Qubit Cap (0.10 mm recessed below Cu rim!)
        a.add_patch(patches.Rectangle((-cap_w/2, 0.0), cap_w, cap_z_top, fc="#cbd5e1", ec="#334155", lw=1.2, label=f"Al 1100 SC Cap ({cap_w:.1f} mm, -0.10 recessed)"))
        a.add_patch(patches.Rectangle((-cav_x/2, 0.0), cav_x, cav_h, fc="#eff6ff", ec="#1d4ed8", lw=0.9, label=f"RF Qubit Cavity ({cav_x:.1f}×{cav_h:.1f} mm)"))
        # Mode posts on Design14
        if "mode_post_positions_mm" in sh:
            pr = sh["mode_post_diameter_mm"] / 2.0
            for pxp in (-8.2, 8.2):
                a.add_patch(patches.Rectangle((pxp - pr, 0.0), 2*pr, cav_h, fc="#94a3b8", ec="#334155", lw=0.8))

        # 6. Indium wire gasket (at cav_x/2 + 0.7 mm)
        r_in = cav_x / 2.0 + 0.70
        for sgn in (-1, 1):
            a.add_patch(patches.Circle((sgn * r_in, 0.14), 0.22, fc="#38bdf8", ec="#0369a1", lw=0.8,
                                       label="Ø0.40 mm Indium Wire Gasket" if sgn == -1 else None))

        # 7. Bottom Vertical SMD SMP Connectors + Bore Clearances
        for idx, sx in enumerate(smp_xs):
            a.add_patch(patches.Rectangle((sx - 2.7, -bz), 5.4, bz - pt, fc="#ffffff", ec="#94a3b8", lw=0.6))
            a.add_patch(patches.Rectangle((sx - 2.5, -pt - 1.1), 5.0, 1.1, fc="#f2c629", ec="#854d0e", lw=0.8,
                                          label="Bottom Non-Mag SMD SMP (H=4.1 mm)" if idx == 0 else None))
            a.add_patch(patches.Rectangle((sx - smp_r, -pt - smp_h), 2*smp_r, smp_h - 1.1, fc="#f2c629", ec="#854d0e", lw=0.8))

        a.axhline(0.0, color="#94a3b8", lw=0.6, ls=":")
        a.grid(True, ls=":", alpha=0.35)
        a.set_xlabel("X (mm)", fontsize=9.5)
        a.set_ylabel("Z (mm)", fontsize=9.5)

    # Left: Full cross-section
    draw_section(ax, zoom=False)
    ax.set_title(f"A. Full Package Cross-Section (W = {ox:.1f} mm, H = {tot_h:.2f} mm)", fontsize=10.8, fontweight="bold")
    ax.set_xlim(-ox/2 - 5, ox/2 + 5)
    ax.set_ylim(-pt - smp_h - 3.0, rim_h + 4.5)
    ax.set_aspect("equal")
    # Dimension callouts
    ax.annotate("", xy=(-ox/2, rim_h + 2.0), xytext=(ox/2, rim_h + 2.0), arrowprops=dict(arrowstyle="<->", color="#dc2626", lw=1.2))
    ax.text(0, rim_h + 2.4, f"Outer Width = {ox:.2f} mm", color="#dc2626", fontsize=8.8, fontweight="bold", ha="center")
    ax.annotate("", xy=(ox/2 + 2.5, -bz), xytext=(ox/2 + 2.5, rim_h), arrowprops=dict(arrowstyle="<->", color="#dc2626", lw=1.2))
    ax.text(ox/2 + 3.2, (rim_h - bz)/2, f"H={tot_h:.2f}", color="#dc2626", fontsize=8.2, fontweight="bold", va="center")
    ax.legend(loc="lower center", fontsize=7.2, ncol=3, framealpha=0.95)

    # Right: Macro zoom on Chip Edge + Indium Gasket + Light-Tight Fence / Cutout Gap
    draw_section(ax_z, zoom=True)
    ax_z.set_title("B. Macro Zoom: Chip Edge, Pedestal Gap, Indium Gasket & Via Fence", fontsize=10.8, fontweight="bold")
    x_edge = cut_x / 2.0
    ax_z.set_xlim(x_edge - 3.0, x_edge + 5.5)
    ax_z.set_ylim(-bz - 1.2, rim_h + 1.5)
    ax_z.set_aspect("equal")
    gap_side = (cut_x - ped_x) / 2.0
    ax_z.annotate(f"Pedestal-to-Cutout Gap\n= {gap_side*1000:.0f} µm/side", xy=(x_edge - 0.05, -pt + 0.2), xytext=(x_edge - 2.7, -bz + 0.3),
                  arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.0), fontsize=8.0, fontweight="bold", color="#dc2626",
                  bbox=dict(boxstyle="round,pad=0.2", fc="#fef2f2", ec="#dc2626"))
    ax_z.annotate("0.10 mm Cap Recess\n(100% Cu Cold-Plate Contact)", xy=(cap_w/2, cap_z_top), xytext=(x_edge + 0.6, rim_h + 0.5),
                  arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=1.0), fontsize=8.0, fontweight="bold", color="#1d4ed8",
                  bbox=dict(boxstyle="round,pad=0.2", fc="#eff6ff", ec="#1d4ed8"))

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out_dir = CAD_DIR / folder / "fig"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "cross_section.png"
    fig.savefig(str(out_path), dpi=180)
    plt.close(fig)
    print(f"  [SECTION]  Saved {out_path}", flush=True)


def main():
    for folder, title, dist, tol, z_step in HOLDERS:
        print(f"\n>>> Rendering standard figures for {folder} ...", flush=True)
        render_exploded_view(folder, title, dist, tol, z_step)
        render_cross_section(folder, title)
    print("\nALL STANDARD EXPLODED VIEWS & CROSS-SECTIONS GENERATED.", flush=True)


if __name__ == "__main__":
    main()
