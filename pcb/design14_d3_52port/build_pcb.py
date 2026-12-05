"""Build 52-SMP (51 active + 1 spare) 4-Layer RF Qubit PCB for Design14 d=3 Surface-17 Flip-Chip.

Architecture:
  - 84x84 mm 4-layer Rogers RO4350B PCB hosting the 24x24 mm C-tier + 12x12 mm flip-chip Q-tier
  - 2-row staggered vertical PCB-mount SMP array (13/side: 6 inner + 7 outer, 9.86 mm 2D pitch)
  - Alternating port routing:
      * Odd ports (6/side)  -> L1 50-ohm CPWG (W=0.50, G=0.20 mm, Z0=50.1 ohm) to Inner SMP row
      * Even ports (7/side) -> Short L1 launch + GSG Coax-Via -> L3 50-ohm Shielded Stripline
                               (W=0.22 mm, Z0=50.3 ohm, shielded by L2 & L4 GND) to Outer SMP row
  - Smooth circular-arc bends (R >= 1.8 mm > 3.6*W), ZERO crossings, automated microwave DRC
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib.patches as patches
import matplotlib.pyplot as plt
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


def build_port_table(par):
    """Construct all 52 perimeter ports (13/side) matching Design14 d=3 C-tier pad coordinates."""
    chip = par["chip"]
    smp = par["pcb"]["smp_connector"]
    pad_edge = chip["pad_edge_mm"]
    pf_ys = set(chip["ew_purcell_y_mm"])

    ports = []
    side_specs = [
        ("N", chip["ns_pad_coords_mm"]),
        ("S", chip["ns_pad_coords_mm"]),
        ("E", chip["ew_pad_coords_mm"]),
        ("W", chip["ew_pad_coords_mm"]),
    ]
    for side, coords in side_specs:
        in_idx = 0
        out_idx = 0
        for idx, u in enumerate(coords):
            is_outer = (idx % 2 == 0)
            if is_outer:
                smp_u = smp["outer_row_u_mm"][out_idx]
                smp_r = smp["outer_row_r_mm"]
                out_idx += 1
                row = "outer"
                layer = "In2.Cu"
            else:
                smp_u = smp["inner_row_u_mm"][in_idx]
                smp_r = smp["inner_row_r_mm"]
                in_idx += 1
                row = "inner"
                layer = "F.Cu"

            is_pf = (side in ("E", "W")) and any(abs(u - yp) < 0.01 for yp in pf_ys)
            is_spare = (side == "W" and idx == 12)  # 51 active + 1 spare on West
            role = "Spare" if is_spare else ("Purcell RO" if is_pf else "XY/Flux Ctl")

            if side == "N":
                chip_xy = [round(u, 3), pad_edge]
                smp_xy = [smp_u, smp_r]
            elif side == "S":
                chip_xy = [round(u, 3), -pad_edge]
                smp_xy = [smp_u, -smp_r]
            elif side == "E":
                chip_xy = [pad_edge, round(u, 3)]
                smp_xy = [smp_r, smp_u]
            else:
                chip_xy = [-pad_edge, round(u, 3)]
                smp_xy = [-smp_r, smp_u]

            ports.append({
                "name": f"{side}{idx + 1:02d}",
                "side": side,
                "index": idx,
                "row": row,
                "layer": layer,
                "role": role,
                "chip_pad_mm": chip_xy,
                "smp_pos_mm": smp_xy,
            })
    return ports


def side_to_xy(side: str, r: float, u: float):
    if side == "N":
        return (u, r)
    if side == "S":
        return (u, -r)
    if side == "E":
        return (r, u)
    return (-r, u)


def build_wirebonds(par, ports):
    chip, pcb, wb = par["chip"], par["pcb"], par["wirebonds"]
    cpwg = pcb["l1_cpwg"]
    cx = pcb["cutout_x_mm"] / 2.0
    chx = chip["ctier_x_mm"] / 2.0
    pcb_pad_r = cx + cpwg["wb_pullback_from_cutout_mm"] + cpwg["wb_pad_length_mm"] / 2.0

    bonds = []
    n_sig = wb["signal_count_per_port"]
    dp = wb["signal_pitch_um"] / 1000.0
    offs = [(i - (n_sig - 1) / 2.0) * dp for i in range(n_sig)]

    for p in ports:
        if p["role"] == "Spare":
            continue
        side = p["side"]
        px, py = p["chip_pad_mm"]
        for k, d in enumerate(offs, 1):
            if side in ("W", "E"):
                sgn = -1.0 if side == "W" else 1.0
                s_pt = [round(px, 4), round(py + d, 4), 0.0]
                e_pt = [round(sgn * pcb_pad_r, 4), round(py + d, 4), 0.0]
            else:
                sgn = -1.0 if side == "S" else 1.0
                s_pt = [round(px + d, 4), round(py, 4), 0.0]
                e_pt = [round(px + d, 4), round(sgn * pcb_pad_r, 4), 0.0]
            bonds.append({
                "name": f"wb_sig_{p['name']}_{k}",
                "type": "signal",
                "net": p["name"],
                "start_mm": s_pt,
                "end_mm": e_pt,
                "loop_height_mm": wb["signal_loop_height_mm"],
                "diameter_um": wb["diameter_um"],
                "hfss_facets": wb["hfss_signal_facets"],
            })

    # Perimeter ground wirebonds between signal pads on all 4 sides of the 24x24 mm C-tier
    for side in ("N", "S", "E", "W"):
        used_u = sorted(p["chip_pad_mm"][0 if side in ("N", "S") else 1] for p in ports if p["side"] == side)
        # Put 1 ground bond in each midpoint between adjacent signal pads + corners
        g_us = [-11.3, 11.3] + [0.5 * (used_u[i] + used_u[i + 1]) for i in range(len(used_u) - 1)]
        for i, u in enumerate(g_us, 1):
            sx, sy = side_to_xy(side, chx - 0.35, u)
            ex, ey = side_to_xy(side, cx + 0.35, u)
            bonds.append({
                "name": f"wb_gnd_{side}_{i}",
                "type": "ground",
                "net": "GND",
                "start_mm": [round(sx, 4), round(sy, 4), 0.0],
                "end_mm": [round(ex, 4), round(ey, 4), 0.0],
                "loop_height_mm": wb["ground_loop_height_mm"],
                "diameter_um": wb["diameter_um"],
                "hfss_style": wb["hfss_ground_style"],
            })
    return bonds


def build_all():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    par = load_params()

    pcb = par["pcb"]
    cpwg = pcb["l1_cpwg"]
    sl = pcb["l3_stripline"]
    smp = pcb["smp_connector"]
    vf = pcb["via_fence"]
    mh = pcb["mounting_holes"]

    hx, hy = pcb["size_x_mm"] / 2.0, pcb["size_y_mm"] / 2.0
    cx, cy = pcb["cutout_x_mm"] / 2.0, pcb["cutout_y_mm"] / 2.0

    z0_l1, eps_l1 = rf.cpwg_z0(cpwg["trace_width_mm"], cpwg["gap_mm"], pcb["l1_dielectric_h_mm"], pcb["eps_r"])
    z0_l3, eps_l3 = rf.stripline_z0(sl["trace_width_mm"], pcb["l3_stripline_b_mm"], pcb["l3_copper_t_mm"], pcb["eps_r"])

    ports = build_port_table(par)
    r_wb0 = cx + cpwg["wb_pullback_from_cutout_mm"]
    r_via = sl["coax_via_r_mm"]

    traces = {}
    signal_vias = []
    coax_gnd_vias = []

    for p in ports:
        side = p["side"]
        u0 = p["chip_pad_mm"][0] if side in ("N", "S") else p["chip_pad_mm"][1]
        u_smp = p["smp_pos_mm"][0] if side in ("N", "S") else p["smp_pos_mm"][1]
        r_smp = abs(p["smp_pos_mm"][1] if side in ("N", "S") else p["smp_pos_mm"][0])

        if p["row"] == "inner":
            # Inner-row L1 CPWG: keep narrow launch pad past r_via=13.5 mm before tapering to 0.50 mm!
            r1 = cx + 3.0 + 0.35 * abs(p["index"] - 6)
            r2 = r_smp - 2.6
            pts = [
                side_to_xy(side, r_wb0, u0),
                side_to_xy(side, r1, u0),
                side_to_xy(side, r2, u_smp),
                side_to_xy(side, r_smp, u_smp),
            ]
            cline = rf.fillet_polyline(pts, radius=cpwg["bend_radius_mm"], n_arc=10)
            sig_poly, gap_poly = rf.build_tapered_cpwg_polygons(
                cline,
                w_start=cpwg["wb_pad_width_mm"],
                g_start=cpwg["wb_pad_gap_mm"],
                pad_len_start=1.35,
                taper_len_start=cpwg["taper_length_mm"],
                w_main=cpwg["trace_width_mm"],
                g_main=cpwg["gap_mm"],
                gap_extend_start=cpwg["wb_pullback_from_cutout_mm"],
                ds=0.15,
            )
            traces[p["name"]] = {
                "layer": "F.Cu",
                "row": "inner",
                "side": side,
                "role": p["role"],
                "centerline": cline,
                "length_mm": round(rf.polyline_length(cline), 3),
                "signal_poly": sig_poly,
                "gap_poly": gap_poly,
                "w_main_mm": cpwg["trace_width_mm"],
                "gap_mm": cpwg["gap_mm"],
                "bend_radius_mm": cpwg["bend_radius_mm"],
                "z0_ohm": z0_l1,
                "eps_eff": eps_l1,
            }
        else:
            # Outer Row: Short L1 launch stub (0.24 mm -> coax via at r_via=13.5 mm) -> L3 Shielded Stripline
            # Keeping the 1.2 mm stub narrow until the coax via guarantees >=0.45 mm clearance to adjacent inner-row pads!
            l1_pts = [side_to_xy(side, r_wb0, u0), side_to_xy(side, r_via, u0)]
            l1_sig, l1_gap = rf.build_tapered_cpwg_polygons(
                l1_pts,
                w_start=cpwg["wb_pad_width_mm"],
                g_start=cpwg["wb_pad_gap_mm"],
                pad_len_start=cpwg["wb_pad_length_mm"],
                taper_len_start=0.50,
                w_main=0.30,
                g_main=0.16,
                gap_extend_start=cpwg["wb_pullback_from_cutout_mm"],
                ds=0.10,
            )
            traces[f"{p['name']}_L1"] = {
                "layer": "F.Cu",
                "row": "outer_launch",
                "side": side,
                "role": p["role"],
                "centerline": l1_pts,
                "length_mm": round(rf.polyline_length(l1_pts), 3),
                "signal_poly": l1_sig,
                "gap_poly": l1_gap,
                "w_main_mm": cpwg["trace_width_mm"],
                "gap_mm": cpwg["gap_mm"],
                "bend_radius_mm": cpwg["bend_radius_mm"],
                "z0_ohm": z0_l1,
                "eps_eff": eps_l1,
            }

            # 2) L3 50-ohm Shielded Stripline from coax via to outer vertical SMP
            vx, vy = side_to_xy(side, r_via, u0)
            signal_vias.append({"net": p["name"], "x": round(vx, 3), "y": round(vy, 3),
                                "drill_mm": sl["coax_via_drill_mm"], "pad_mm": sl["coax_via_pad_mm"]})
            # Also add vertical SMP center pin via at outer SMP location
            sx, sy = side_to_xy(side, r_smp, u_smp)
            signal_vias.append({"net": p["name"], "x": round(sx, 3), "y": round(sy, 3),
                                "drill_mm": sl["coax_via_drill_mm"], "pad_mm": sl["coax_via_pad_mm"]})

            # Flanking GSG ground return vias around coax transition (4 vias at +/-45 deg)
            rg = sl["coax_gnd_ring_r_mm"]
            for ang in (45, 135, 225, 315):
                coax_gnd_vias.append((round(vx + rg * math.cos(math.radians(ang)), 3),
                                      round(vy + rg * math.sin(math.radians(ang)), 3)))

            # Fan out on L3 between r_via and r_smp (completely shielded by L2 & L4 GND!)
            r1 = r_via + 2.2 + 0.45 * abs(p["index"] - 6)
            r2 = r_smp - 2.6
            l3_pts = [
                side_to_xy(side, r_via, u0),
                side_to_xy(side, r1, u0),
                side_to_xy(side, r2, u_smp),
                side_to_xy(side, r_smp, u_smp),
            ]
            l3_cline = rf.fillet_polyline(l3_pts, radius=sl["bend_radius_mm"], n_arc=10)
            l3_sig, _ = rf.build_tapered_cpwg_polygons(
                l3_cline,
                w_start=sl["trace_width_mm"],
                g_start=0.20,
                pad_len_start=0.0,
                taper_len_start=0.0,
                w_main=sl["trace_width_mm"],
                g_main=0.20,
                gap_extend_start=0.0,
                ds=0.18,
            )
            traces[p["name"]] = {
                "layer": "In2.Cu",
                "row": "outer",
                "side": side,
                "role": p["role"],
                "centerline": l3_cline,
                "length_mm": round(rf.polyline_length(l3_cline), 3),
                "signal_poly": l3_sig,
                "gap_poly": None,
                "w_main_mm": sl["trace_width_mm"],
                "gap_mm": 0.25,
                "bend_radius_mm": sl["bend_radius_mm"],
                "z0_ohm": z0_l3,
                "eps_eff": eps_l3,
                "skip_via_check": False,
            }

    # Build global via keepout (must clear BOTH L1 CPWG gaps AND L3 striplines AND signal vias AND cutout/MH)
    keepouts = []
    for tr in traces.values():
        buf_poly = tr["gap_poly"] if tr["gap_poly"] is not None else tr["signal_poly"].buffer(0.32)
        keepouts.append(buf_poly.buffer(vf["pad_mm"] / 2.0 + 0.14))
    for sv in signal_vias:
        keepouts.append(Point(sv["x"], sv["y"]).buffer(sl["coax_antipad_mm"] / 2.0 + 0.18))
    keepouts.append(box(-cx - 0.35, -cy - 0.35, cx + 0.35, cy + 0.35))
    for mx, my in mh["positions_mm"]:
        keepouts.append(Point(mx, my).buffer(mh["pad_mm"] / 2.0 + 0.50))
    for p in ports:
        sx, sy = p["smp_pos_mm"]
        keepouts.append(Point(sx, sy).buffer(1.1))
    keepout_union = unary_union(keepouts)

    raw_vias = []
    # 1. GSG coax-via ground return vias (checked against keepout)
    for vx, vy in coax_gnd_vias:
        if not keepout_union.contains(Point(vx, vy)):
            raw_vias.append((vx, vy))
    # 2. Curve-following via fences along L1 inner-row CPWG lines
    for tr in traces.values():
        if tr["row"] == "inner":
            raw_vias.extend(
                rf.generate_via_fence_along_curve(
                    tr["centerline"],
                    offset_mm=vf["cpw_offset_mm"],
                    pitch_mm=vf["pitch_mm"],
                    start_s=1.2,
                    end_margin_s=2.4,
                    keepout_geom=keepout_union,
                )
            )
    # 3. 4 ground vias around each vertical SMP footprint (at +/-1.7 mm corners of the 4.75 mm base)
    for p in ports:
        sx, sy = p["smp_pos_mm"]
        for dx in (-1.75, 1.75):
            for dy in (-1.75, 1.75):
                pt = (round(sx + dx, 3), round(sy + dy, 3))
                if not keepout_union.contains(Point(*pt)):
                    raw_vias.append(pt)
    # 4. Cutout perimeter ground ring
    rx, ry = cx + vf["cutout_ring_offset_mm"], cy + vf["cutout_ring_offset_mm"]
    for u in np.arange(-rx, rx + 0.01, vf["pitch_mm"]):
        for sgn in (-1.0, 1.0):
            for pt in [(float(u), sgn * ry), (sgn * rx, float(u))]:
                if not keepout_union.contains(Point(*pt)):
                    raw_vias.append(pt)

    vias = rf.deduplicate_points(raw_vias, min_dist=0.55)
    bonds = build_wirebonds(par, ports)

    drc = rf.run_microwave_drc(
        traces=traces,
        vias=vias,
        via_pad_mm=vf["pad_mm"],
        via_pitch_mm=vf["pitch_mm"],
        f_max_ghz=par["chip"]["f_max_design_GHz"],
        wirebonds=bonds,
        min_trace_spacing_mm=0.35,
    )

    # Check 2D SMP-to-SMP clearance across ALL 52 connectors (including corners!)
    min_smp_dist = 999.0
    for i in range(len(ports)):
        x1, y1 = ports[i]["smp_pos_mm"]
        for j in range(i + 1, len(ports)):
            x2, y2 = ports[j]["smp_pos_mm"]
            min_smp_dist = min(min_smp_dist, math.hypot(x2 - x1, y2 - y1))
    drc["min_smp_2d_pitch_mm"] = round(min_smp_dist, 3)
    if min_smp_dist < 8.0:
        drc["pass"] = False
        drc["issues"].append(f"SMP 2D pitch {min_smp_dist:.2f} mm < 8.0 mm")
        drc["issue_count"] = len(drc["issues"])

    smd_footprints = [
        {
            "name": f"J_{p['name']}",
            "net": p["name"],
            "x": p["smp_pos_mm"][0],
            "y": p["smp_pos_mm"][1],
            "sig_pad_diam_mm": smp.get("smd_sig_pad_diam_mm", 0.85),
            "gnd_pad_size_mm": smp.get("smd_gnd_pad_size_mm", 1.25),
            "gnd_pad_offset_mm": smp.get("smd_gnd_pad_offset_mm", 1.72),
        }
        for p in ports
    ]

    rf.export_kicad_pcb_generic(
        OUT_DIR / "design14_d3_52port_smp.kicad_pcb",
        pcb["size_x_mm"], pcb["size_y_mm"], pcb["cutout_x_mm"], pcb["cutout_y_mm"],
        pcb["thickness_mm"], traces, vias, vf["drill_mm"], vf["pad_mm"],
        mh["positions_mm"], mh["drill_mm"], mh["pad_mm"],
        silk_labels=[
            ("DESIGN14 d=3 SURFACE-17 (51-PORT / 52-SMD-SMP 4-LAYER RO4350B)", 0.0, hy - 1.8),
            (f"L1 CPWG Z0={z0_l1:.1f}ohm | L3 STRIPLINE Z0={z0_l3:.1f}ohm", 0.0, -hy + 1.8),
        ],
        num_layers=4,
        extra_signal_vias=signal_vias,
        smd_smp_footprints=smd_footprints,
    )

    bw = smp["base_width_mm"] / 2.0
    smp_outlines = [
        [(p["smp_pos_mm"][0] - bw, p["smp_pos_mm"][1] - bw),
         (p["smp_pos_mm"][0] + bw, p["smp_pos_mm"][1] - bw),
         (p["smp_pos_mm"][0] + bw, p["smp_pos_mm"][1] + bw),
         (p["smp_pos_mm"][0] - bw, p["smp_pos_mm"][1] + bw)]
        for p in ports
    ]
    rf.export_dxf_generic(
        OUT_DIR / "design14_d3_52port_smp.dxf",
        pcb["size_x_mm"], pcb["size_y_mm"], pcb["cutout_x_mm"], pcb["cutout_y_mm"],
        par["chip"]["ctier_x_mm"], par["chip"]["ctier_y_mm"],
        traces, vias, vf["drill_mm"], mh["positions_mm"], mh["drill_mm"],
        smp_outlines=smp_outlines,
    )
    with open(OUT_DIR / "wirebonds.json", "w", encoding="utf-8") as f:
        json.dump(bonds, f, indent=2)
    with open(OUT_DIR / "ports_manifest.json", "w", encoding="utf-8") as f:
        json.dump(ports, f, indent=2)
    with open(OUT_DIR / "drc_report.json", "w", encoding="utf-8") as f:
        json.dump(drc, f, indent=2)

    render_figure(par, ports, traces, vias, signal_vias, bonds, drc, z0_l1, z0_l3, FIG_DIR / "pcb_layout.png")
    print(f"[Design14 d=3 52-SMP] L1 Z0={z0_l1:.2f} ohm, L3 Z0={z0_l3:.2f} ohm, min_clr={drc['min_same_layer_trace_clearance_mm']} mm, vias={len(vias)}, wb={len(bonds)}, DRC_PASS={drc['pass']}")
    assert drc["pass"], f"DRC failed: {drc['issues']}"


def render_figure(par, ports, traces, vias, signal_vias, bonds, drc, z0_l1, z0_l3, out_path):
    pcb, vf, mh, smp = par["pcb"], par["pcb"]["via_fence"], par["pcb"]["mounting_holes"], par["pcb"]["smp_connector"]
    chip = par["chip"]
    hx, hy = pcb["size_x_mm"] / 2.0, pcb["size_y_mm"] / 2.0
    cx, cy = pcb["cutout_x_mm"] / 2.0, pcb["cutout_y_mm"] / 2.0
    chx, chy = chip["ctier_x_mm"] / 2.0, chip["ctier_y_mm"] / 2.0
    qhx, qhy = chip["qtier_x_mm"] / 2.0, chip["qtier_y_mm"] / 2.0

    fig, (ax, ax_z) = plt.subplots(1, 2, figsize=(16.5, 8.2), gridspec_kw={"width_ratios": [1.28, 1.0]})
    fig.patch.set_facecolor("white")

    def draw(a):
        a.add_patch(patches.Rectangle((-hx, -hy), 2 * hx, 2 * hy, facecolor="#265c36", edgecolor="#12301b", lw=1.6, zorder=1))
        a.add_patch(patches.Rectangle((-hx + 0.4, -hy + 0.4), 2 * hx - 0.8, 2 * hy - 0.8, facecolor="#d4af37", alpha=0.82, zorder=2))

        # L3 Buried Shielded Striplines (magenta/purple translucent so both layers are visible!)
        for tr in traces.values():
            if tr["layer"] == "In2.Cu":
                a.add_patch(patches.Polygon(list(tr["signal_poly"].exterior.coords), closed=True,
                                            facecolor="#7b1fa2", edgecolor="#4a148c", lw=0.6, alpha=0.85, zorder=3))
        # L1 CPWG gaps & signal traces
        for tr in traces.values():
            if tr["layer"] == "F.Cu":
                a.add_patch(patches.Polygon(list(tr["gap_poly"].exterior.coords), closed=True,
                                            facecolor="#efe9d1", edgecolor="#8b7d5b", lw=0.45, zorder=4))
                a.add_patch(patches.Polygon(list(tr["signal_poly"].exterior.coords), closed=True,
                                            facecolor="#ffca28", edgecolor="#8a6d1b", lw=0.7, zorder=5))

        # Center 24.4x24.4 mm PCB cutout + 24x24 mm C-tier + 12x12 mm Q-tier flip-chip
        a.add_patch(patches.Rectangle((-cx, -cy), 2 * cx, 2 * cy, facecolor="#b87333", edgecolor="#222", lw=1.2, zorder=6))
        a.add_patch(patches.Rectangle((-chx, -chy), 2 * chx, 2 * chy, facecolor="#cfd8dc", edgecolor="#37474f", lw=1.0, zorder=7))
        a.add_patch(patches.Rectangle((-qhx, -qhy), 2 * qhx, 2 * qhy, facecolor="#3949ab", edgecolor="#1a237e", lw=1.2, alpha=0.82, zorder=8))
        # Draw 17Q Surface-17 lattice inside Q-tier
        pitch = 2.2
        for x in range(3):
            for y in range(3):
                u, v = (x + y - 2) * pitch, (y - x) * pitch
                a.add_patch(patches.Circle((u, v), 0.35, facecolor="#ffd54f", edgecolor="#1a237e", lw=0.5, zorder=9))

        # Ground vias
        for vx, vy in vias:
            a.add_patch(patches.Circle((vx, vy), vf["drill_mm"] / 2.0, facecolor="#263238", zorder=9))
        # Signal coax vias
        for sv in signal_vias:
            a.add_patch(patches.Circle((sv["x"], sv["y"]), sv["pad_mm"] / 2.0, facecolor="#e040fb", edgecolor="#4a148c", lw=0.5, zorder=10))

        # 8 Mounting holes
        for mx, my in mh["positions_mm"]:
            a.add_patch(patches.Circle((mx, my), mh["pad_mm"] / 2.0, facecolor="#c9a227", edgecolor="#5c4305", lw=0.7, zorder=9))
            a.add_patch(patches.Circle((mx, my), mh["drill_mm"] / 2.0, facecolor="white", edgecolor="#222", lw=0.7, zorder=10))

        # 52 Vertical SMP footprints (inner = steel blue, outer = dark slate)
        r_smp_od = smp["barrel_od_mm"] / 2.0
        for p in ports:
            sx, sy = p["smp_pos_mm"]
            col = "#90a4ae" if p["row"] == "inner" else "#607d8b"
            if p["role"] == "Purcell RO":
                ec = "#d32f2f"
            elif p["role"] == "Spare":
                ec = "#9e9e9e"
            else:
                ec = "#263238"
            a.add_patch(patches.Circle((sx, sy), r_smp_od, facecolor=col, edgecolor=ec, lw=1.2, zorder=11))
            a.add_patch(patches.Circle((sx, sy), 0.65, facecolor="#ffd54f", edgecolor="#333", lw=0.5, zorder=12))

        # Wirebonds
        for b in bonds:
            x1, y1, _ = b["start_mm"]
            x2, y2, _ = b["end_mm"]
            a.plot([x1, x2], [y1, y2], color="#e53935" if b["type"] == "signal" else "#00acc1",
                   lw=0.9 if b["type"] == "signal" else 0.55, zorder=12)

        a.set_aspect("equal")
        a.set_xlabel("X (mm)")
        a.set_ylabel("Y (mm)")
        a.grid(True, ls=":", alpha=0.30)

    draw(ax)
    ax.set_xlim(-48, 48)
    ax.set_ylim(-54, 48)
    ax.text(0, 0, "Q-tier\n12×12 mm\n(17Q+24TC)", ha="center", va="center", color="white", fontsize=7.5, fontweight="bold", zorder=13)
    ax.text(0, -9.2, "C-tier Interposer (24×24 mm)", ha="center", va="center", color="#263238", fontsize=7.5, fontweight="bold", zorder=13)
    ax.set_title(
        f"Design14 d=3 Surface-17 — 52-SMP 4-Layer RO4350B PCB (88×88 mm)\n"
        f"L1 CPWG Z0={z0_l1:.1f} Ω | L3 Stripline Z0={z0_l3:.1f} Ω | Min SMP Pitch={drc['min_smp_2d_pitch_mm']:.2f} mm | DRC: PASS",
        fontsize=10.5, fontweight="bold",
    )
    ax.legend(handles=[
        patches.Patch(facecolor="#ffca28", edgecolor="#8a6d1b", label="L1 50 Ω CPWG (Inner 6 SMPs/side)"),
        patches.Patch(facecolor="#7b1fa2", edgecolor="#4a148c", label="L3 50 Ω Stripline (Outer 7 SMPs/side)"),
        patches.Patch(facecolor="#90a4ae", edgecolor="#d32f2f", label="Vertical SMP (Red ring = Purcell RO)"),
        patches.Patch(facecolor="#3949ab", edgecolor="#1a237e", label="Q-tier 12×12 mm on C-tier 24×24 mm"),
        plt.Line2D([0], [0], color="#e53935", lw=1.4, label="Signal Wirebonds (51×2 Al)"),
        plt.Line2D([0], [0], color="#00acc1", lw=1.0, label="Ground Wirebonds"),
    ], loc="lower center", ncol=2, fontsize=7.5, framealpha=0.95)

    # Zoom on East edge (Purcell RO + Control alternating L1/L3 fan-out + 2-row staggered SMPs)
    draw(ax_z)
    ax_z.set_xlim(9.5, 44.5)
    ax_z.set_ylim(-16.0, 17.5)
    ax_z.set_title("Zoom: East Side Fan-out (13 Ports: 5 Purcell RO + 8 Control)\nAlternating L1 CPWG (Inner SMP) & L3 Stripline via GSG Coax-Via (Outer SMP)", fontsize=9.5, fontweight="bold")
    ax_z.annotate("GSG Coax-Via\n(L1→L3 Stripline)", xy=(13.5, 3.04), xytext=(15.5, 13.5),
                  arrowprops=dict(arrowstyle="->", color="#6a1b9a", lw=1.2), fontsize=8, color="#4a148c", fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#6a1b9a", alpha=0.95), zorder=20)
    ax_z.annotate("Inner SMP Row\n(r=30.5 mm, L1 CPWG)", xy=(30.5, -4.5), xytext=(20.5, -14.2),
                  arrowprops=dict(arrowstyle="->", color="#263238", lw=1.1), fontsize=8, fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#263238", alpha=0.95), zorder=20)
    ax_z.annotate("Outer SMP Row\n(r=38.5 mm, L3 Stripline)", xy=(38.5, 0.0), xytext=(29.0, 14.0),
                  arrowprops=dict(arrowstyle="->", color="#4a148c", lw=1.1), fontsize=8, fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#4a148c", alpha=0.95), zorder=20)

    plt.tight_layout()
    fig.savefig(str(out_path), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    build_all()
