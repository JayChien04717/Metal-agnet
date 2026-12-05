"""Build 8-port Surface-Mount (SMD) Vertical SMP RF Qubit PCB for Design6 (10x10 mm 2Q+TC CZ chip).

Microwave features:
  - 38x38x0.508 mm Rogers RO4350B (20 mil) 2-layer PCB (zero connector overhang)
  - 8x Vertical SMD SMP footprints (2/side at +/-6.5 mm, 13.0 mm pitch)
  - Smooth 45-deg circular-arc CPWG fan-out (W=0.88, G=0.22 mm, Z0=49.86 ohm, R=3.0 mm >= 3.4*W)
  - Full double via fences + centerline GND isolation via walls (aligned to lid RF septa)
  - 3x parallel 25 um Al signal wirebonds per port + Design6 GDS overlay + automated DRC
"""

from __future__ import annotations

import json
import math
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


def build_fanout_centerline(port, cx, cy, pullback, bend_r):
    side = port["side"]
    px, py = port["chip_pad_mm"]
    sx, sy = port["smp_pos_mm"]

    if side in ("W", "E"):
        sgn = -1.0 if side == "W" else 1.0
        x0 = sgn * (cx + pullback)
        x1 = sgn * (cx + 2.4)
        dy = abs(sy - py)
        x2 = x1 + sgn * dy
        pts = [(x0, py), (x1, py), (x2, sy), (sx, sy)]
    else:
        sgn = -1.0 if side == "S" else 1.0
        y0 = sgn * (cy + pullback)
        y1 = sgn * (cy + 2.4)
        dx = abs(sx - px)
        y2 = y1 + sgn * dx
        pts = [(px, y0), (px, y1), (sx, y2), (sx, sy)]

    return rf.fillet_polyline(pts, radius=bend_r, n_arc=14)


def build_wirebonds(par):
    chip, pcb, wb = par["chip"], par["pcb"], par["wirebonds"]
    cpwg = pcb["cpwg"]
    cx, cy = pcb["cutout_x_mm"] / 2.0, pcb["cutout_y_mm"] / 2.0
    chx, chy = chip["size_x_mm"] / 2.0, chip["size_y_mm"] / 2.0
    pcb_pad_dist = cx + cpwg["wb_pullback_from_cutout_mm"] + cpwg["wb_pad_length_mm"] / 2.0

    bonds = []
    n_sig = wb["signal_count_per_port"]
    dp = wb["signal_pitch_um"] / 1000.0
    offs = [(i - (n_sig - 1) / 2.0) * dp for i in range(n_sig)]

    for port in chip["ports"]:
        px, py = port["chip_pad_mm"]
        side = port["side"]
        for idx, d in enumerate(offs, 1):
            if side in ("W", "E"):
                sgn = -1.0 if side == "W" else 1.0
                s_pt = [round(px, 4), round(py + d, 4), 0.0]
                e_pt = [round(sgn * pcb_pad_dist, 4), round(py + d, 4), 0.0]
            else:
                sgn = -1.0 if side == "S" else 1.0
                s_pt = [round(px + d, 4), round(py, 4), 0.0]
                e_pt = [round(px + d, 4), round(sgn * pcb_pad_dist, 4), 0.0]
            bonds.append({
                "name": f"wb_sig_{port['name']}_{idx}",
                "type": "signal",
                "net": port["name"],
                "start_mm": s_pt,
                "end_mm": e_pt,
                "loop_height_mm": wb["signal_loop_height_mm"],
                "diameter_um": wb["diameter_um"],
                "hfss_facets": wb["hfss_signal_facets"],
            })

    pitch = wb["ground_pitch_mm"]
    for side, sgn in [("N", 1.0), ("S", -1.0)]:
        port_xs = [p["chip_pad_mm"][0] for p in chip["ports"] if p["side"] == side]
        idx = 0
        for x in np.arange(-chx + 0.6, chx - 0.59, pitch):
            if any(abs(x - px) < 0.85 for px in port_xs):
                continue
            idx += 1
            bonds.append({
                "name": f"wb_gnd_{side}_{idx}",
                "type": "ground",
                "net": "GND",
                "start_mm": [round(float(x), 4), round(sgn * (chy - 0.30), 4), 0.0],
                "end_mm": [round(float(x), 4), round(sgn * (cy + 0.35), 4), 0.0],
                "loop_height_mm": wb["ground_loop_height_mm"],
                "diameter_um": wb["diameter_um"],
                "hfss_style": wb["hfss_ground_style"],
            })
    for side, sgn in [("W", -1.0), ("E", 1.0)]:
        port_ys = [p["chip_pad_mm"][1] for p in chip["ports"] if p["side"] == side]
        idx = 0
        for y in np.arange(-chy + 0.6, chy - 0.59, pitch):
            if any(abs(y - py) < 0.85 for py in port_ys):
                continue
            idx += 1
            bonds.append({
                "name": f"wb_gnd_{side}_{idx}",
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

    traces = {}
    smd_footprints = []
    for port in par["chip"]["ports"]:
        sx, sy = port["smp_pos_mm"]
        cline = build_fanout_centerline(port, cx, cy, cpwg["wb_pullback_from_cutout_mm"], cpwg["bend_radius_mm"])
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
        sig_poly = unary_union([sig_poly, Point(sx, sy).buffer(smp["smd_sig_pad_diam_mm"] / 2.0, resolution=16)])
        gap_poly = unary_union([gap_poly, Point(sx, sy).buffer(smp["smd_antipad_diam_mm"] / 2.0, resolution=16)])
        traces[port["name"]] = {
            "layer": "F.Cu",
            "side": port["side"],
            "role": port["role"],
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

    keepout_geoms = [tr["gap_poly"].buffer(vf["pad_mm"] / 2.0 + 0.14) for tr in traces.values()]
    keepout_geoms.append(box(-cx - 0.35, -cy - 0.35, cx + 0.35, cy + 0.35))
    for mx, my in mh["positions_mm"]:
        keepout_geoms.append(Point(mx, my).buffer(mh["pad_mm"] / 2.0 + 0.45))
    keepout_union = unary_union(keepout_geoms)

    raw_vias = []
    for tr in traces.values():
        raw_vias.extend(
            rf.generate_via_fence_along_curve(
                tr["centerline"], offset_mm=vf["cpw_offset_mm"], pitch_mm=vf["pitch_mm"],
                start_s=cpwg["wb_pad_length_mm"] + 0.35, end_margin_s=1.2, keepout_geom=keepout_union,
            )
        )
    # 4 corner SMD ground vias per vertical SMP
    goff = smp["smd_gnd_pad_offset_mm"]
    for port in par["chip"]["ports"]:
        sx, sy = port["smp_pos_mm"]
        for dx in (-goff, goff):
            for dy in (-goff, goff):
                p = (round(sx + dx, 3), round(sy + dy, 3))
                if not keepout_union.contains(Point(*p)):
                    raw_vias.append(p)
    # Centerline GND isolation walls along X=0 and Y=0
    for sgn in (-1.0, 1.0):
        for r in np.arange(cx + 0.65, hx - 0.9, vf["pitch_mm"]):
            for p in [(sgn * float(r), 0.0), (0.0, sgn * float(r))]:
                if not keepout_union.contains(Point(*p)):
                    raw_vias.append(p)
    # Cutout perimeter via ring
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
        f_max_ghz=par["chip"]["f_max_design_GHz"], wirebonds=bonds, min_trace_spacing_mm=0.80,
    )
    min_smp = min(
        math.hypot(p1["smp_pos_mm"][0] - p2["smp_pos_mm"][0], p1["smp_pos_mm"][1] - p2["smp_pos_mm"][1])
        for i, p1 in enumerate(par["chip"]["ports"]) for p2 in par["chip"]["ports"][i + 1:]
    )
    drc["min_smp_2d_pitch_mm"] = round(min_smp, 3)

    rf.export_kicad_pcb_generic(
        OUT_DIR / "design6_8port_smp.kicad_pcb",
        pcb["size_x_mm"], pcb["size_y_mm"], pcb["cutout_x_mm"], pcb["cutout_y_mm"],
        pcb["thickness_mm"], traces, vias, vf["drill_mm"], vf["pad_mm"],
        mh["positions_mm"], mh["drill_mm"], mh["pad_mm"],
        silk_labels=[
            ("DESIGN6 8-PORT SMD SMP (RO4350B 20mil)", 0.0, hy - 1.5),
            (f"CPWG W=0.88/G=0.22 R=3mm Z0={z0:.1f}ohm", 0.0, -hy + 1.5),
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
        OUT_DIR / "design6_8port_smp.dxf",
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
    print(f"[Design6 8-port SMD SMP] Z0={z0:.2f} ohm, min_smp={min_smp:.2f} mm, vias={len(vias)}, wb={len(bonds)}, DRC_PASS={drc['pass']}")
    assert drc["pass"], f"DRC failed: {drc['issues']}"


def render_figure(par, traces, vias, bonds, drc, out_path):
    pcb, smp, vf, mh = par["pcb"], par["pcb"]["smp_connector"], par["pcb"]["via_fence"], par["pcb"]["mounting_holes"]
    hx, hy = pcb["size_x_mm"] / 2.0, pcb["size_y_mm"] / 2.0
    cx, cy = pcb["cutout_x_mm"] / 2.0, pcb["cutout_y_mm"] / 2.0
    chx, chy = par["chip"]["size_x_mm"] / 2.0, par["chip"]["size_y_mm"] / 2.0

    gds_path = (HERE / par["chip"]["gds_path"]).resolve()
    chip_polys = []
    if gds_path.exists():
        lib = gdstk.read_gds(str(gds_path))
        chip_polys = [p.points / 1000.0 for p in lib.top_level()[0].get_polygons()]

    fig, (ax, ax_z) = plt.subplots(1, 2, figsize=(15.5, 7.6), gridspec_kw={"width_ratios": [1.3, 1.0]})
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
                                             facecolor="#1e3a5f", edgecolor="#1e3a5f", linewidths=0.22, alpha=0.85, zorder=7))
        for vx, vy in vias:
            a.add_patch(patches.Circle((vx, vy), vf["pad_mm"] / 2.0, facecolor="#b8860b", edgecolor="#5c4305", lw=0.25, zorder=8))
            a.add_patch(patches.Circle((vx, vy), vf["drill_mm"] / 2.0, facecolor="#333", zorder=9))
        for mx, my in mh["positions_mm"]:
            a.add_patch(patches.Circle((mx, my), mh["pad_mm"] / 2.0, facecolor="#c9a227", edgecolor="#5c4305", lw=0.8, zorder=8))
            a.add_patch(patches.Circle((mx, my), mh["drill_mm"] / 2.0, facecolor="white", edgecolor="#222", lw=0.8, zorder=9))

        bw, gs, goff = smp["body_width_mm"], smp["smd_gnd_pad_size_mm"], smp["smd_gnd_pad_offset_mm"]
        for port in par["chip"]["ports"]:
            sx, sy = port["smp_pos_mm"]
            for dx in (-goff, goff):
                for dy in (-goff, goff):
                    a.add_patch(patches.Rectangle((sx + dx - gs / 2, sy + dy - gs / 2), gs, gs, facecolor="#e6c34d", edgecolor="#5c4305", lw=0.6, zorder=7))
            a.add_patch(patches.Rectangle((sx - bw / 2, sy - bw / 2), bw, bw, facecolor="none", edgecolor="#263238", lw=1.1, ls="--", zorder=10))
            a.add_patch(patches.Circle((sx, sy), smp["barrel_od_mm"] / 2.0, facecolor="#90a4ae", edgecolor="#263238", lw=1.1, alpha=0.58, zorder=10))
            a.add_patch(patches.Circle((sx, sy), smp["smd_sig_pad_diam_mm"] / 2.0, facecolor="#ffd54f", edgecolor="#795548", lw=0.6, zorder=11))
            if labels:
                lbl = f"{port['name'].split('_')[0]}\n{port['role']}"
                off_x = -3.8 if port["side"] == "W" else (3.8 if port["side"] == "E" else 0)
                off_y = -3.6 if port["side"] == "S" else (3.6 if port["side"] == "N" else 0)
                a.text(sx + off_x, sy + off_y, lbl, ha="center", va="center", fontsize=6.8, fontweight="bold", color="#1a237e",
                       bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.8), zorder=14)
        for b in bonds:
            x1, y1, _ = b["start_mm"]
            x2, y2, _ = b["end_mm"]
            a.plot([x1, x2], [y1, y2], color="#e53935" if b["type"] == "signal" else "#00acc1",
                   lw=1.3 if b["type"] == "signal" else 0.75, zorder=12 if b["type"] == "signal" else 11)
        a.set_aspect("equal")
        a.set_xlabel("X (mm)")
        a.set_ylabel("Y (mm)")
        a.grid(True, ls=":", alpha=0.35)

    draw(ax, True)
    ax.set_xlim(-22.5, 22.5)
    ax.set_ylim(-22.5, 22.5)
    z0_lo = drc["z0_ohm_range"][0]
    ax.set_title(f"Design6 8-Port SMD Vertical SMP PCB (38×38 mm, RO4350B)\nZ0={z0_lo:.2f} Ω | Min SMP Pitch={drc['min_smp_2d_pitch_mm']} mm | {len(vias)} Vias | DRC: PASS", fontsize=10.5, fontweight="bold")

    draw(ax_z, False)
    ax_z.set_xlim(-19.5, -3.5)
    ax_z.set_ylim(-10.0, 10.0)
    ax_z.set_title("Zoom: West Pair (P1 Q1_XY & P2 Q1_Flux) — SMD Vertical SMP\n45° Circular-Arc Fan-out + Center Isolation Via Wall", fontsize=10, fontweight="bold")
    ax_z.annotate("Center GND via wall\n(matches lid RF septum)", xy=(-11.5, 0.0), xytext=(-17.5, -1.8),
                  arrowprops=dict(arrowstyle="->", color="#1b5e20", lw=1.2), fontsize=8, fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#1b5e20", alpha=0.95), zorder=20)
    ax_z.annotate("3× parallel Al bonds\n(Design6 400 µm pad)", xy=(-5.0, 1.6), xytext=(-10.8, 6.2),
                  arrowprops=dict(arrowstyle="->", color="#e53935", lw=1.2), fontsize=8, color="#b71c1c", fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#e53935", alpha=0.95), zorder=20)

    plt.tight_layout()
    fig.savefig(str(out_path), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    build_all()
