"""Build 2-port Surface-Mount (SMD) Vertical SMP RF Qubit PCB for Design5 (10x10 mm Purcell chip).

Microwave features:
  - 30x20x0.508 mm Rogers RO4350B (20 mil) 2-layer PCB (zero connector overhang)
  - Exact 50-ohm CPWG (W=0.88 mm, G=0.22 mm, Z0=49.86 ohm) -> SMD vertical SMP at (+/-11.5, 0) mm
  - 4-pad SMD ground footprint + circular anti-pad + 0.80 mm pitch via fences
  - 2x parallel 25 um Al signal wirebonds per port + perimeter ground wirebonds
  - Automated microwave DRC + Design5 GDS overlay
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import gdstk
import matplotlib.patches as patches
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
import numpy as np
from shapely.geometry import Point, box
from shapely.ops import unary_union

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / " common\))
import rf_pcb_utils as rf  # noqa: E402

OUT_DIR = HERE / "output"
FIG_DIR = HERE / "fig"


def load_params():
    with open(HERE / "package_params.json", "r", encoding="utf-8") as f:
        return json.load(f)


def build_wirebonds(par):
    chip, pcb, wb = par["chip"], par["pcb"], par["wirebonds"]
    cpwg = pcb["cpwg"]
    cx, cy = pcb["cutout_x_mm"] / 2.0, pcb["cutout_y_mm"] / 2.0
    chx, chy = chip["size_x_mm"] / 2.0, chip["size_y_mm"] / 2.0
    x_pcb_pad = cx + cpwg["wb_pullback_from_cutout_mm"] + cpwg["wb_pad_length_mm"] / 2.0

    bonds = []
    n_sig = wb["signal_count_per_port"]
    dy_sig = wb["signal_pitch_um"] / 1000.0
    y_offs = [(i - (n_sig - 1) / 2.0) * dy_sig for i in range(n_sig)]

    for port in chip["ports"]:
        sgn = -1.0 if port["side"] == "W" else 1.0
        px, py = port["chip_pad_mm"]
        for idx, dy in enumerate(y_offs, 1):
            bonds.append({
                "name": f"wb_sig_{port['name']}_{idx}",
                "type": "signal",
                "net": port["name"],
                "start_mm": [round(px, 4), round(py + dy, 4), 0.0],
                "end_mm": [round(sgn * x_pcb_pad, 4), round(py + dy, 4), 0.0],
                "loop_height_mm": wb["signal_loop_height_mm"],
                "diameter_um": wb["diameter_um"],
                "hfss_facets": wb["hfss_signal_facets"],
            })

    pitch = wb["ground_pitch_mm"]
    for side_name, sgn in [("top", 1.0), ("bottom", -1.0)]:
        for i, x in enumerate(np.arange(-chx + 0.8, chx - 0.79, pitch), 1):
            bonds.append({
                "name": f"wb_gnd_{side_name}_{i}",
                "type": "ground",
                "net": "GND",
                "start_mm": [round(float(x), 4), round(sgn * (chy - 0.30), 4), 0.0],
                "end_mm": [round(float(x), 4), round(sgn * (cy + 0.35), 4), 0.0],
                "loop_height_mm": wb["ground_loop_height_mm"],
                "diameter_um": wb["diameter_um"],
                "hfss_style": wb["hfss_ground_style"],
            })
    for side_name, sgn in [("left", -1.0), ("right", 1.0)]:
        idx = 0
        for y in np.arange(-chy + 0.8, chy - 0.79, pitch):
            if abs(y) < 1.05:
                continue
            idx += 1
            bonds.append({
                "name": f"wb_gnd_{side_name}_{idx}",
                "type": "ground",
                "net": "GND",
                "start_mm": [round(sgn * (chx - 0.30), 4), round(float(y), 4), 0.0],
                "end_mm": [round(sgn * (cx + 0.35), 4), round(float(y), 4), 0.0],
                "loop_height_mm": wb["ground_loop_height_mm"],
                "diameter_um": wb["diameter_um"],
                "hfss_style": wb["hfss_ground_style"],
            })
    return bonds


def build_all():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    par = load_params()

    pcb, cpwg, smp, vf, mh = par["pcb"], par["pcb"]["cpwg"], par["pcb"]["smp_connector"], par["pcb"]["via_fence"], par["pcb"]["mounting_holes"]
    hx, hy = pcb["size_x_mm"] / 2.0, pcb["size_y_mm"] / 2.0
    cx, cy = pcb["cutout_x_mm"] / 2.0, pcb["cutout_y_mm"] / 2.0

    z0, eps_eff = rf.cpwg_z0(cpwg["trace_width_mm"], cpwg["gap_mm"], pcb["thickness_mm"], pcb["eps_r"])
    x_wb_start = cx + cpwg["wb_pullback_from_cutout_mm"]

    traces = {}
    smd_footprints = []
    for port in par["chip"]["ports"]:
        sgn = -1.0 if port["side"] == "W" else 1.0
        sx, sy = port["smp_pos_mm"]
        cline = [(sgn * x_wb_start, 0.0), (sx, sy)]
        sig_poly, gap_poly = rf.build_tapered_cpwg_polygons(
            cline,
            w_start=cpwg["wb_pad_width_mm"],
            g_start=cpwg["wb_pad_gap_mm"],
            pad_len_start=cpwg["wb_pad_length_mm"],
            taper_len_start=cpwg["taper_length_mm"],
            w_main=cpwg["trace_width_mm"],
            g_main=cpwg["gap_mm"],
            gap_extend_start=cpwg["wb_pullback_from_cutout_mm"],
        )
        # Union circular SMD center pad + circular GND anti-pad at the vertical SMD SMP
        sig_poly = unary_union([sig_poly, Point(sx, sy).buffer(smp["smd_sig_pad_diam_mm"] / 2.0, resolution=16)])
        gap_poly = unary_union([gap_poly, Point(sx, sy).buffer(smp["smd_antipad_diam_mm"] / 2.0, resolution=16)])
        traces[port["name"]] = {
            "layer": "F.Cu",
            "centerline": cline,
            "length_mm": round(rf.polyline_length(cline), 3),
            "signal_poly": sig_poly,
            "gap_poly": gap_poly,
            "w_main_mm": cpwg["trace_width_mm"],
            "gap_mm": cpwg["gap_mm"],
            "bend_radius_mm": cpwg["bend_radius_mm"],
            "z0_ohm": z0,
            "eps_eff": eps_eff,
        }
        smd_footprints.append({
            "name": f"J_{port['name']}",
            "net": port["name"],
            "x": sx,
            "y": sy,
            "sig_pad_diam_mm": smp["smd_sig_pad_diam_mm"],
            "gnd_pad_size_mm": smp["smd_gnd_pad_size_mm"],
            "gnd_pad_offset_mm": smp["smd_gnd_pad_offset_mm"],
        })

    # Via keepout
    keepout_geoms = [tr["gap_poly"].buffer(vf["pad_mm"] / 2.0 + 0.14) for tr in traces.values()]
    keepout_geoms.append(box(-cx - 0.35, -cy - 0.35, cx + 0.35, cy + 0.35))
    for mx, my in mh["positions_mm"]:
        keepout_geoms.append(Point(mx, my).buffer(mh["pad_mm"] / 2.0 + 0.45))
    keepout_union = unary_union(keepout_geoms)

    raw_vias = []
    # 1. Via fences along CPWG lines
    for tr in traces.values():
        raw_vias.extend(
            rf.generate_via_fence_along_curve(
                tr["centerline"],
                offset_mm=vf["cpw_offset_mm"],
                pitch_mm=vf["pitch_mm"],
                start_s=cpwg["wb_pad_length_mm"] + 0.25,
                end_margin_s=1.0,
                keepout_geom=keepout_union,
            )
        )
    # 2. SMD SMP ground stitching vias (4 corner pads + rear ground return vias)
    goff = smp["smd_gnd_pad_offset_mm"]
    for port in par["chip"]["ports"]:
        sx, sy = port["smp_pos_mm"]
        for dx, dy in [(-goff, -goff), (-goff, goff), (goff, -goff), (goff, goff),
                       (0, -1.72), (0, 1.72), (-1.72 if sx < 0 else 1.72, 0), (-1.72 if sx < 0 else 1.72, 0.85), (-1.72 if sx < 0 else 1.72, -0.85)]:
            p = (round(sx + dx, 3), round(sy + dy, 3))
            if abs(p[0]) < hx - 0.5 and abs(p[1]) < hy - 0.5 and not keepout_union.contains(Point(*p)):
                raw_vias.append(p)
    # 3. Cutout perimeter ring
    rx, ry = cx + vf["cutout_ring_offset_mm"], cy + vf["cutout_ring_offset_mm"]
    for u in np.arange(-rx, rx + 0.01, vf["pitch_mm"]):
        for sgn in (-1.0, 1.0):
            for p in [(float(u), sgn * ry), (sgn * rx, float(u))]:
                if not keepout_union.contains(Point(*p)):
                    raw_vias.append(p)

    vias = rf.deduplicate_points(raw_vias, min_dist=0.58)
    bonds = build_wirebonds(par)

    drc = rf.run_microwave_drc(
        traces=traces, vias=vias, via_pad_mm=vf["pad_mm"], via_pitch_mm=vf["pitch_mm"],
        f_max_ghz=par["chip"]["f_max_design_GHz"], wirebonds=bonds,
    )

    rf.export_kicad_pcb_generic(
        OUT_DIR / "design5_2port_smp.kicad_pcb",
        pcb["size_x_mm"], pcb["size_y_mm"], pcb["cutout_x_mm"], pcb["cutout_y_mm"],
        pcb["thickness_mm"], traces, vias, vf["drill_mm"], vf["pad_mm"],
        mh["positions_mm"], mh["drill_mm"], mh["pad_mm"],
        silk_labels=[
            ("DESIGN5 2-PORT SMD SMP (RO4350B 20mil)", 0.0, hy - 1.5),
            (f"CPWG W=0.88/G=0.22 Z0={z0:.1f}ohm", 0.0, -hy + 1.5),
        ],
        num_layers=2,
        smd_smp_footprints=smd_footprints,
    )

    bw = smp["body_width_mm"] / 2.0
    smp_outlines = [
        [(p["smp_pos_mm"][0] - bw, p["smp_pos_mm"][1] - bw),
         (p["smp_pos_mm"][0] + bw, p["smp_pos_mm"][1] - bw),
         (p["smp_pos_mm"][0] + bw, p["smp_pos_mm"][1] + bw),
         (p["smp_pos_mm"][0] - bw, p["smp_pos_mm"][1] + bw)]
        for p in par["chip"]["ports"]
    ]
    rf.export_dxf_generic(
        OUT_DIR / "design5_2port_smp.dxf",
        pcb["size_x_mm"], pcb["size_y_mm"], pcb["cutout_x_mm"], pcb["cutout_y_mm"],
        par["chip"]["size_x_mm"], par["chip"]["size_y_mm"],
        traces, vias, vf["drill_mm"], mh["positions_mm"], mh["drill_mm"],
        smp_outlines=smp_outlines,
    )
    with open(OUT_DIR / "wirebonds.json", "w", encoding="utf-8") as f:
        json.dump(bonds, f, indent=2)
    with open(OUT_DIR / "drc_report.json", "w", encoding="utf-8") as f:
        json.dump(drc, f, indent=2)

    render_figure(par, traces, vias, bonds, drc, FIG_DIR / "pcb_layout.png")
    print(f"[Design5 2-port SMD SMP] Z0={z0:.2f} ohm, vias={len(vias)}, wb={len(bonds)}, DRC_PASS={drc['pass']}")
    assert drc["pass"], f"DRC failed: {drc['issues']}"


def render_figure(par, traces, vias, bonds, drc, out_path):
    pcb, smp, mh, vf = par["pcb"], par["pcb"]["smp_connector"], par["pcb"]["mounting_holes"], par["pcb"]["via_fence"]
    hx, hy = pcb["size_x_mm"] / 2.0, pcb["size_y_mm"] / 2.0
    cx, cy = pcb["cutout_x_mm"] / 2.0, pcb["cutout_y_mm"] / 2.0
    chx, chy = par["chip"]["size_x_mm"] / 2.0, par["chip"]["size_y_mm"] / 2.0

    gds_path = (HERE / par["chip"]["gds_path"]).resolve()
    chip_polys = []
    if gds_path.exists():
        lib = gdstk.read_gds(str(gds_path))
        chip_polys = [p.points / 1000.0 for p in lib.top_level()[0].get_polygons()]

    fig, (ax, ax_z) = plt.subplots(1, 2, figsize=(15, 6.6), gridspec_kw={"width_ratios": [1.35, 1.0]})
    fig.patch.set_facecolor("white")

    def draw(a, labels=True):
        a.add_patch(patches.Rectangle((-hx, -hy), 2 * hx, 2 * hy, facecolor="#2e6f40", edgecolor="#1a3d24", lw=1.5, zorder=1))
        a.add_patch(patches.Rectangle((-hx + 0.25, -hy + 0.25), 2 * hx - 0.5, 2 * hy - 0.5, facecolor="#d4af37", alpha=0.88, zorder=2))
        for tr in traces.values():
            a.add_patch(patches.Polygon(list(tr["gap_poly"].exterior.coords), closed=True, facecolor="#e8e2c8", edgecolor="#8b7d5b", lw=0.6, zorder=3))
            a.add_patch(patches.Polygon(list(tr["signal_poly"].exterior.coords), closed=True, facecolor="#f2c94c", edgecolor="#8a6d1b", lw=0.9, zorder=4))
        a.add_patch(patches.Rectangle((-cx, -cy), 2 * cx, 2 * cy, facecolor="#b87333", edgecolor="#222", lw=1.2, zorder=5))
        a.add_patch(patches.Rectangle((-chx, -chy), 2 * chx, 2 * chy, facecolor="#cfd8dc", edgecolor="#37474f", lw=1.0, zorder=6))
        if chip_polys:
            a.add_collection(PatchCollection([patches.Polygon(p, closed=True) for p in chip_polys],
                                             facecolor="#1e3a5f", edgecolor="#1e3a5f", linewidths=0.25, alpha=0.85, zorder=7))
        for vx, vy in vias:
            a.add_patch(patches.Circle((vx, vy), vf["pad_mm"] / 2.0, facecolor="#b8860b", edgecolor="#5c4305", lw=0.3, zorder=8))
            a.add_patch(patches.Circle((vx, vy), vf["drill_mm"] / 2.0, facecolor="#333", zorder=9))
        for mx, my in mh["positions_mm"]:
            a.add_patch(patches.Circle((mx, my), mh["pad_mm"] / 2.0, facecolor="#c9a227", edgecolor="#5c4305", lw=0.8, zorder=8))
            a.add_patch(patches.Circle((mx, my), mh["drill_mm"] / 2.0, facecolor="white", edgecolor="#222", lw=0.8, zorder=9))

        # Surface-Mount (SMD) Vertical SMP footprints + translucent shroud outline
        bw, gs, goff = smp["body_width_mm"], smp["smd_gnd_pad_size_mm"], smp["smd_gnd_pad_offset_mm"]
        for port in par["chip"]["ports"]:
            sx, sy = port["smp_pos_mm"]
            for dx in (-goff, goff):
                for dy in (-goff, goff):
                    a.add_patch(patches.Rectangle((sx + dx - gs / 2, sy + dy - gs / 2), gs, gs, facecolor="#e6c34d", edgecolor="#5c4305", lw=0.7, zorder=7))
            a.add_patch(patches.Rectangle((sx - bw / 2, sy - bw / 2), bw, bw, facecolor="none", edgecolor="#263238", lw=1.2, ls="--", zorder=10))
            a.add_patch(patches.Circle((sx, sy), smp["barrel_od_mm"] / 2.0, facecolor="#90a4ae", edgecolor="#263238", lw=1.1, alpha=0.55, zorder=10))
            a.add_patch(patches.Circle((sx, sy), smp["smd_sig_pad_diam_mm"] / 2.0, facecolor="#ffd54f", edgecolor="#795548", lw=0.7, zorder=11))
            if labels:
                a.text(sx, sy + bw / 2 + 0.9, f"SMD SMP\n{port['name']}", ha="center", va="bottom", fontsize=8, fontweight="bold", color="#1a237e")

        for b in bonds:
            x1, y1, _ = b["start_mm"]
            x2, y2, _ = b["end_mm"]
            a.plot([x1, x2], [y1, y2], color="#e53935" if b["type"] == "signal" else "#00acc1",
                   lw=1.4 if b["type"] == "signal" else 0.8, zorder=12 if b["type"] == "signal" else 11)
        a.set_aspect("equal")
        a.set_xlabel("X (mm)")
        a.set_ylabel("Y (mm)")
        a.grid(True, ls=":", alpha=0.35)

    draw(ax, True)
    ax.set_xlim(-17.5, 17.5)
    ax.set_ylim(-14.5, 13.0)
    z0_lo = drc["z0_ohm_range"][0]
    ax.set_title(f"Design5 2-Port SMD Vertical SMP PCB (30×20 mm, RO4350B)\nZ0={z0_lo:.2f} Ω | {len(vias)} Vias | Zero Overhang | DRC: PASS", fontsize=10.5, fontweight="bold")
    ax.legend(handles=[
        patches.Patch(facecolor="#f2c94c", edgecolor="#8a6d1b", label="50 Ω CPWG Signal (W=0.88/G=0.22 mm)"),
        patches.Patch(facecolor="#90a4ae", edgecolor="#263238", label="Vertical SMD SMP (4.75×4.75 mm)"),
        patches.Patch(facecolor="#cfd8dc", edgecolor="#37474f", label="Design5 Purcell Chip (10×10 mm)"),
        plt.Line2D([0], [0], color="#e53935", lw=1.6, label="Signal Wirebonds (2×/port)"),
    ], loc="lower center", ncol=2, fontsize=8, framealpha=0.95)

    draw(ax_z, False)
    ax_z.set_xlim(-15.5, -2.5)
    ax_z.set_ylim(-4.5, 4.5)
    ax_z.set_title("Zoom: P1 Vertical SMD SMP → 50 Ω CPWG → Taper → Wirebonds", fontsize=10, fontweight="bold")
    ax_z.annotate("Vertical SMD SMP\n(Ø0.90 pad + 4 GND pads)", xy=(-11.5, 0.5), xytext=(-14.8, 2.7),
                  arrowprops=dict(arrowstyle="->", color="#1a237e", lw=1.2), fontsize=8.2, color="#1a237e", fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#1a237e", alpha=0.95), zorder=20)
    ax_z.annotate("Signal wirebonds\n(2× 25 µm Al)", xy=(-5.0, 0.10), xytext=(-8.8, 2.7),
                  arrowprops=dict(arrowstyle="->", color="#e53935", lw=1.2), fontsize=8.2, color="#b71c1c", fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#e53935", alpha=0.95), zorder=20)

    plt.tight_layout()
    fig.savefig(str(out_path), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    build_all()
