# -*- coding: utf-8 -*-
r"""Stage 1 draft layout entry point for Design14_FlipChipSurface17 (r2).

Scalable Flip-Chip (Indium micro-bumps) + C-tier Airbridge architecture for
rotated distance-d surface codes (d = 3 Surface-17, d = 5 Surface-49, d = 7 Surface-97).

Inherits the Design13-optimized shared QComponents and octilinear A* router:
  - Q-tier (top quantum chip, ZERO airbridges, ZERO routing):
      * Circular wide-gap `QecQubit` (280 um island, 46 um pocket, vertical Manhattan JJ;
        no keyhole needed because readout couples vertically from C-tier).
      * Floating differential `QecCoupler` (C-arcs, 10/6 um CPW necks, fully filleted
        C2-symmetric dual-rail notched hub, centered 150 um straight T-flux line).
      * Galvanic GSG Indium micro-bumps (L31 signal + L30 flanking ground return) at
        every coupler flux pin and every qubit SE XY corner.
      * Uniform L30 ground-plane stitching Indium micro-bump grid (auto-cleared from
        all Q-tier pockets/necks and C-tier CPWs/resonators).
  - C-tier (bottom interposer, wire-bond perimeter):
      * Vertical capacitive readout pads directly beneath each Q-tier qubit island
        (5-10 um vacuum gap, ZERO signal Indium bumps -> preserves high Q_i).
      * Exact-length lambda/4 DRC-B7 meandered readout resonators (0.000 mm length error
        for 100% of qubits, including all interior qubits in d=3, d=5, d=7!).
      * Horizontal shared-bus Purcell filters along open rows between qubits and
        vertical couplers (ZERO airbridges on resonators or Purcell coupling legs).
      * All XY + flux control lines routed by `FastOctiGrid` (`code/layout/octi_pathfinder.py`)
        with >= 180 um CPW clearance, 90-deg-only 35 um-arch L20/L21 crossover airbridges,
        and L22/L23 ground-stitching airbridges every <= 550 um.

Stage 1 draft only: no fab hooks, no e-beam junction layers, no cheesing, no EM runs.
"""
from __future__ import annotations

import argparse
from collections import OrderedDict
import json
import math
from pathlib import Path
import sys
import time

import gdstk
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Patch, Polygon as MplPolygon, Rectangle
import numpy as np
from shapely.geometry import LineString, MultiPolygon, Point, Polygon, box
from shapely.ops import unary_union

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)
DESIGN = project_paths.design_dir(__file__)

from qiskit_metal import Dict, designs
from fluxline import T_FLUX_OPTIONS
from indium_bump_launch import IndiumBumpLaunch
from octi_pathfinder import (
    ADJACENT_SIDES, DX, DY, FastOctiGrid, RouteFailed, _seg_cross, dir_index,
)
from qec_coupler import QecCoupler
from qec_qubit import QecQubit

REVISION = 'r4'
DATE_TAG = '2026-11-29'
V_PH_MM_GHZ = 119.5  # lambda/4 (mm) = V_PH_MM_GHZ / (4 * f_GHz)
FILLET_RO_MM = 0.045
FILLET_CTL_MM = 0.045
# Design15-validated (g78, max|S11| = -22.10 dB @ 0.1-10 GHz) IndiumBumpLaunch parameters
BUMP_DIAM_UM = 25.0
BUMP_UBM_DIAM_UM = 38.0
BUMP_TAPER_UM = 40.0
BUMP_LEAD_UM = 10.0
BUMP_ANTIPAD_GAP_UM = 34.0
BUMP_GSG_PITCH_MM = 0.078
BUMP_PIN_OFFSET_MM = 0.069  # r_ubm (19) + taper (40) + lead (10) = 69 um
BUMP_LAUNCH_OPT = dict(
    cpw_width='10um',
    cpw_gap='6um',
    taper_length=f'{BUMP_TAPER_UM:.0f}um',
    lead_length=f'{BUMP_LEAD_UM:.0f}um',
    bump_diameter=f'{BUMP_DIAM_UM:.0f}um',
    ubm_diameter=f'{BUMP_UBM_DIAM_UM:.0f}um',
    antipad_gap=f'{BUMP_ANTIPAD_GAP_UM:.0f}um',
    gsg_pitch=f'{BUMP_GSG_PITCH_MM * 1000.0:.0f}um',
    rear_ground_bump='False',
)

# Preset scaling configurations for rotated surface codes d = 3, 5, 7
PRESETS = {
    3: dict(pitch_mm=2.2, qtier_mm=12.0, ctier_mm=24.0, grid_h=0.08, pad_margin_mm=1.6, cross_pen=1.0),
    5: dict(pitch_mm=2.6, qtier_mm=26.0, ctier_mm=44.0, grid_h=0.09, pad_margin_mm=1.6, cross_pen=1.0),
    7: dict(pitch_mm=3.4, qtier_mm=46.0, ctier_mm=74.0, grid_h=0.12, pad_margin_mm=2.0, cross_pen=0.65),
}

QUBIT_OPT = dict(
    pad_diameter='280um',
    pocket_gap='46um',
    jj_corner='SE',
    jj_gap='36um',
    make_readout_pad='False',
    Lj='10.8nH',
)

COUPLER_BASE_OPT = dict(
    qubit_pad_radius='140um',
    c_sep='26um',
    c_width='24um',
    c_span_deg='28',
    c_gap='18um',
    neck_width='10um',
    neck_gap='6um',
    rect_width='240um',
    rect_height='188um',
    rect_corner='26um',
    rect_pocket_gap='14um',
    rect_pocket_gap_y='8um',
    rect_ab_gap='10um',
    rect_island_corner='14um',
    rect_c2_dual_rail='True',
    rect_c2_notch_h='42um',
    squid_gap='20um',
    squid_spacing='60um',
    flux_line_options=Dict(make_fbl='True', mirror='False', **T_FLUX_OPTIONS),
    fbl_t_length='150um',
    fbl_t_x='0um',
    Lj='6.5nH',
)


def rotated_surface_code_graph(d: int):
    """Return `(qubits, edges)` for a rotated distance-d surface code (d odd: 3, 5, 7, ...)."""
    assert d >= 3 and d % 2 == 1
    qubits = OrderedDict()
    for x in range(d):
        for y in range(d):
            u = x + y - (d - 1)
            v = y - x
            qubits[f'D{x * d + y + 1}'] = dict(role='data', i=u, j=v)

    anc_idx = {'X': 0, 'Z': 0}
    for x in range(d - 1):
        for y in range(d - 1):
            role = 'X' if (x + y) % 2 == 0 else 'Z'
            anc_idx[role] += 1
            u = x + y + 1 - (d - 1)
            v = y - x
            qubits[f'{role}{anc_idx[role]}'] = dict(role=role, i=u, j=v)

    for x in range(d - 1):
        if x % 2 == 1:
            anc_idx['X'] += 1
            qubits[f'X{anc_idx["X"]}'] = dict(role='X', i=x - (d - 1), j=-1 - x)
        if (x + d - 1) % 2 == 0:
            anc_idx['X'] += 1
            qubits[f'X{anc_idx["X"]}'] = dict(role='X', i=x + d - (d - 1), j=(d - 1) - x)
    for y in range(d - 1):
        if y % 2 == 0:
            anc_idx['Z'] += 1
            qubits[f'Z{anc_idx["Z"]}'] = dict(role='Z', i=y - (d - 1), j=y + 1)
        if (y + d - 1) % 2 == 1:
            anc_idx['Z'] += 1
            qubits[f'Z{anc_idx["Z"]}'] = dict(role='Z', i=(d - 1) + y + 1 - (d - 1), j=y - (d - 1))

    by_ij = {(q['i'], q['j']): nm for nm, q in qubits.items()}
    edges = []
    seen = set()
    for nm, q in qubits.items():
        if q['role'] != 'data':
            continue
        i, j = q['i'], q['j']
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nb = by_ij.get((i + di, j + dj))
            if nb and qubits[nb]['role'] != 'data':
                key = tuple(sorted((nm, nb)))
                if key not in seen:
                    seen.add(key)
                    qa, qb = qubits[nm], qubits[nb]
                    edges.append((nm, nb) if (qa['i'], qa['j']) <= (qb['i'], qb['j']) else (nb, nm))
    return qubits, edges


def _poly_filleted_length(verts: list[tuple[float, float]], fillet_mm: float) -> float:
    """Exact filleted centre-line length of a polyline."""
    total = 0.0
    for k in range(len(verts) - 1):
        total += math.hypot(verts[k + 1][0] - verts[k][0], verts[k + 1][1] - verts[k][1])
    for k in range(1, len(verts) - 1):
        v1 = np.array(verts[k]) - np.array(verts[k - 1])
        v2 = np.array(verts[k + 1]) - np.array(verts[k])
        n1, n2 = float(np.linalg.norm(v1)), float(np.linalg.norm(v2))
        if n1 < 1e-6 or n2 < 1e-6:
            continue
        cos_t = np.clip(float(np.dot(v1, v2) / (n1 * n2)), -1.0, 1.0)
        turn = math.acos(cos_t)
        if turn > 1e-4:
            total -= fillet_mm * (2.0 * math.tan(0.5 * turn) - turn)
    return total


def _solve_resonator_meander(qx: float, qy: float, y_pf: float, target_len_mm: float,
                             pitch_mm: float, fillet_mm: float = FILLET_RO_MM):
    """Build a compact 4-leg exact-length lambda/4 DRC-B7 meander inside one C-tier unit cell.

    Compact ~0.95 x 0.99 mm footprint leaves >= 1.36 mm (d=5) to 1.76 mm (d=7) wide open
    vertical routing highways between adjacent resonators, while maintaining >= 322 um
    center-to-center meander pitch (DRC B7: >= 300 um trench-to-trench).
    Returns `(verts, drawn_len, coupling_leg_x0, coupling_leg_x1)`.
    """
    y1 = qy - 0.18
    y2 = qy + 0.15   # dy = 330 um >= 322 um (DRC B7)
    y3 = qy + 0.48   # dy = 330 um >= 322 um (DRC B7)
    y4 = y_pf - 0.032  # 32 um center-to-center coupling gap to Purcell bus (y4 - y3 = 330 um)
    assert (y2 - y1) >= 0.322 and (y3 - y2) >= 0.322 and (y4 - y3) >= 0.322, (
        f'DRC B7 violated: dy={(y2-y1, y3-y2, y4-y3)}'
    )
    x_l = qx + 0.14
    l_cpl = 0.45  # coupling leg length along Purcell bus

    def _verts(w_leg: float):
        xr = x_l + w_leg
        return [
            (qx, qy),
            (qx, y1),
            (xr, y1),
            (xr, y2),
            (x_l, y2),
            (x_l, y3),
            (xr, y3),
            (xr, y4),
            (xr - l_cpl, y4),
        ]

    # Binary search on W_leg for exact filleted lambda/4 length
    lo, hi = 0.55, min(1.30, pitch_mm - 0.85)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if _poly_filleted_length(_verts(mid), fillet_mm) < target_len_mm:
            lo = mid
        else:
            hi = mid
    w_opt = 0.5 * (lo + hi)
    pts = _verts(w_opt)
    drawn = _poly_filleted_length(pts, fillet_mm)
    xr_opt = x_l + w_opt
    return pts, drawn, xr_opt - l_cpl, xr_opt


def _shapely_to_gdstk(geom, layer: int, datatype: int = 0) -> list[gdstk.Polygon]:
    """Convert Shapely Polygon / MultiPolygon (in mm) to gdstk Polygons (in um)."""
    out = []
    if geom is None or geom.is_empty:
        return out
    polys = [geom] if isinstance(geom, Polygon) else (list(geom.geoms) if isinstance(geom, MultiPolygon) else [])
    for poly in polys:
        if poly.area < 1e-10:
            continue
        ext = [(x * 1000.0, y * 1000.0) for x, y in list(poly.exterior.coords)[:-1]]
        if not poly.interiors:
            out.append(gdstk.Polygon(ext, layer=layer, datatype=datatype))
        else:
            holes = [[(x * 1000.0, y * 1000.0) for x, y in list(r.coords)[:-1]] for r in poly.interiors]
            res = gdstk.boolean([gdstk.Polygon(ext)], [gdstk.Polygon(h) for h in holes], 'not',
                                layer=layer, datatype=datatype)
            out.extend(res)
    return out


def _build_master_qtier_cells(lib: gdstk.Library, pitch_mm: float):
    """Instantiate real Qiskit Metal `QecQubit` and `QecCoupler` (0, 90 & 270 deg) into GDS master cells."""
    d_metal = designs.DesignPlanar()
    d_metal.overwrite_enabled = True
    q = QecQubit(d_metal, 'Q_MASTER', Dict(**QUBIT_OPT))
    c_opt = dict(COUPLER_BASE_OPT, qubit_distance=f'{0.5 * pitch_mm * 1000.0:.1f}um')
    c0 = QecCoupler(d_metal, 'C0_MASTER', Dict(orientation='0', **c_opt))
    c90 = QecCoupler(d_metal, 'C90_MASTER', Dict(orientation='90', **c_opt))
    c270 = QecCoupler(d_metal, 'C270_MASTER', Dict(orientation='270', **c_opt))

    pin_c0 = tuple(float(v) for v in c0.pins['flux_bias_line'].middle)
    pin_c270 = tuple(float(v) for v in c270.pins['flux_bias_line'].middle)

    cells = {}
    hard_hulls = {}
    for comp, cname in ((q, 'QEC_QUBIT'), (c0, 'QEC_COUPLER_H'), (c90, 'QEC_COUPLER_VE'), (c270, 'QEC_COUPLER_VW')):
        cell = lib.new_cell(cname)
        poly_tbl = d_metal.qgeometry.tables['poly']
        sub_df = poly_tbl[poly_tbl['component'] == comp.id]
        etch_geoms = []
        for _, row in sub_df.iterrows():
            lay = 2 if bool(row['subtract']) else 1
            for gp in _shapely_to_gdstk(row['geometry'], layer=lay):
                cell.add(gp)
            if bool(row['subtract']):
                etch_geoms.append(row['geometry'])
        jj_tbl = d_metal.qgeometry.tables['junction']
        jj_df = jj_tbl[jj_tbl['component'] == comp.id]
        for _, row in jj_df.iterrows():
            pts = [(x * 1000.0, y * 1000.0) for x, y in row['geometry'].coords]
            w_um = float(row['width']) * 1000.0
            cell.add(gdstk.FlexPath(pts, max(w_um, 1.0), layer=50))
        cells[cname] = cell
        hard_hulls[cname] = unary_union(etch_geoms) if etch_geoms else Point(0, 0).buffer(0.01)

    return cells, hard_hulls, pin_c0, pin_c270


def _assign_side(x: float, y: float) -> str:
    if abs(x) >= abs(y):
        return 'E' if x >= 0 else 'W'
    return 'N' if y >= 0 else 'S'


def _check_angle_and_crossings(routed_poly: dict[str, list[tuple[float, float]]],
                               purcell_lines: list[list[tuple[float, float]]]):
    """Find all crossings among control lines and Purcell buses; verify 0 oblique (<85 deg) & 0 acute bends."""
    acute = 0
    for nm, poly in routed_poly.items():
        for k in range(1, len(poly) - 1):
            v1 = (poly[k - 1][0] - poly[k][0], poly[k - 1][1] - poly[k][1])
            v2 = (poly[k + 1][0] - poly[k][0], poly[k + 1][1] - poly[k][1])
            n1, n2 = math.hypot(*v1), math.hypot(*v2)
            if n1 > 1e-6 and n2 > 1e-6:
                ang = math.degrees(math.acos(max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / (n1 * n2)))))
                if ang < 88.0:
                    acute += 1

    ctl_names = list(routed_poly.keys())
    all_lines = [routed_poly[nm] for nm in ctl_names] + purcell_lines
    n_ctl = len(ctl_names)
    crossings = []  # (cx, cy, overpass_name, overpass_angle_deg, crossing_angle_deg)
    oblique = 0
    for i in range(n_ctl):
        pa = all_lines[i]
        for j in range(i + 1, len(all_lines)):
            pb = all_lines[j]
            for si in range(len(pa) - 1):
                a0, a1 = pa[si], pa[si + 1]
                for sj in range(len(pb) - 1):
                    b0, b1 = pb[sj], pb[sj + 1]
                    if _seg_cross(a0, a1, b0, b1):
                        ax, ay = a1[0] - a0[0], a1[1] - a0[1]
                        bx, by = b1[0] - b0[0], b1[1] - b0[1]
                        den = ax * by - ay * bx
                        t = ((b0[0] - a0[0]) * by - (b0[1] - a0[1]) * bx) / den
                        cx, cy = a0[0] + t * ax, a0[1] + t * ay
                        dot = abs(ax * bx + ay * by) / (math.hypot(ax, ay) * math.hypot(bx, by))
                        ang = math.degrees(math.acos(min(1.0, dot)))
                        if ang < 85.0:
                            oblique += 1
                        # Control line i is overpass (priority >= 1; Purcell buses at j >= n_ctl are priority 0!)
                        ov_ang = math.degrees(math.atan2(ay, ax))
                        crossings.append((cx, cy, ctl_names[i], ov_ang, ang))
    return acute, oblique, crossings


def _place_ground_bridges(routed_poly: dict[str, list[tuple[float, float]]],
                          crossings: list[tuple[float, float, str, float, float]],
                          pitch_mm: float = 0.36):
    """Place L22/L23 ground-stitching airbridges every ~360 um along all C-tier control lines."""
    cross_pts = [(c[0], c[1]) for c in crossings]
    bridges = []  # (bx, by, tang_angle_deg)
    max_unstitched = 0.0
    for nm, poly in routed_poly.items():
        seg_lens = [math.hypot(poly[k + 1][0] - poly[k][0], poly[k + 1][1] - poly[k][1])
                    for k in range(len(poly) - 1)]
        total_len = sum(seg_lens)
        if total_len < 0.25:
            continue
        # Collect arc-length positions of L20 crossings along this route (exempt per skill/airbridge.md 4)
        s_anchors = [0.0, total_len]
        s_acc = 0.0
        for k, slen in enumerate(seg_lens):
            p0, p1 = poly[k], poly[k + 1]
            ang = math.degrees(math.atan2(p1[1] - p0[1], p1[0] - p0[0]))
            dx, dy = (p1[0] - p0[0]) / max(slen, 1e-9), (p1[1] - p0[1]) / max(slen, 1e-9)
            for cx, cy in cross_pts:
                proj = (cx - p0[0]) * dx + (cy - p0[1]) * dy
                if -0.02 <= proj <= slen + 0.02:
                    perp = abs((cx - p0[0]) * (-dy) + (cy - p0[1]) * dx)
                    if perp < 0.03:
                        s_anchors.append(s_acc + max(0.0, min(slen, proj)))
            margin = 0.055
            if slen >= 2.0 * margin + 0.01:
                usable = slen - 2.0 * margin
                n_cand = max(1, int(math.ceil(usable / pitch_mm)))
                for c_idx in range(n_cand):
                    u = margin + (c_idx + 0.5) * usable / n_cand
                    bx = p0[0] + u * dx
                    by = p0[1] + u * dy
                    if any(math.hypot(bx - cx, by - cy) < 0.080 for cx, cy in cross_pts):
                        continue
                    if any(math.hypot(bx - gx, by - gy) < 0.050 for gx, gy, _ in bridges):
                        continue
                    bridges.append((bx, by, ang))
                    s_anchors.append(s_acc + u)
            s_acc += slen
        s_anchors.sort()
        for a, b in zip(s_anchors[:-1], s_anchors[1:]):
            # Subtract 0.12 mm exemption around crossing/pin anchors per skill/airbridge.md 4
            gap = max(0.0, (b - a) - 0.12)
            max_unstitched = max(max_unstitched, gap)
    return bridges, max_unstitched


def _add_airbridge_gds(cell: gdstk.Cell, cx_mm: float, cy_mm: float, ang_deg: float,
                       arch_um: float, total_um: float, width_um: float, pier_um: float,
                       arch_layer: int, pier_layer: int):
    """Add an oriented airbridge arch + two piers to a gdstk cell."""
    cx, cy = cx_mm * 1000.0, cy_mm * 1000.0
    rad = math.radians(ang_deg)
    arch = gdstk.rectangle((-0.5 * total_um, -0.5 * width_um), (+0.5 * total_um, +0.5 * width_um), layer=arch_layer)
    arch.rotate(rad).translate(cx, cy)
    cell.add(arch)
    px_off = 0.5 * arch_um + 0.5 * pier_um
    for sgn in (-1.0, +1.0):
        pier = gdstk.rectangle((sgn * px_off - 0.5 * pier_um, -0.5 * pier_um),
                               (sgn * px_off + 0.5 * pier_um, +0.5 * pier_um), layer=pier_layer)
        pier.rotate(rad).translate(cx, cy)
        cell.add(pier)


def _build_bump_launch_cell(lib: gdstk.Library, cell_name: str = 'INDIUM_BUMP_LAUNCH_G78',
                            draw_bumps: bool = True) -> gdstk.Cell:
    """Build a gdstk master cell from the shared Design15-validated IndiumBumpLaunch (g78)."""
    d_m = designs.DesignPlanar()
    d_m.overwrite_enabled = True
    ibl = IndiumBumpLaunch(d_m, 'IBL_MASTER', Dict(
        pos_x='0um', pos_y='0um', orientation='0',
        draw_bumps='True' if draw_bumps else 'False',
        **BUMP_LAUNCH_OPT,
    ))
    cell = lib.new_cell(cell_name)
    poly_tbl = d_m.qgeometry.tables['poly']
    sub_df = poly_tbl[poly_tbl['component'] == ibl.id]
    for _, row in sub_df.iterrows():
        lay = int(row['layer'])
        if lay == 1 and bool(row['subtract']):
            lay = 2  # Design14 convention: L1 = positive base metal, L2 = etch cutouts
        for gp in _shapely_to_gdstk(row['geometry'], layer=lay):
            cell.add(gp)
    return cell


def _flux_bump_orientations(is_horiz: bool, d_s: int) -> tuple[float, float]:
    """Return (q_ori_deg, c_ori_deg) for Q-tier (inward to T-bar) and C-tier (outward to route)."""
    if is_horiz:
        # Horizontal coupler (ori=0): flux pin at -y -> Q-tier launch points +y (+90), C-tier points -y (-90)
        return 90.0, -90.0
    if d_s == 0:
        # Vertical East coupler (ori=90): flux pin at +x -> Q-tier points -x (180), C-tier points +x (0)
        return 180.0, 0.0
    # Vertical West coupler (ori=270): flux pin at -x -> Q-tier points +x (0), C-tier points -x (180)
    return 0.0, 180.0


def build_flipchip_surface_d(d: int, overrides: dict | None = None,
                             export_gds: bool = True, render_figs: bool = True) -> dict:
    """Build rotated distance-d Flip-Chip + Airbridge layout, verify DRC, export GDS & PNG."""
    t0 = time.perf_counter()
    cfg = dict(PRESETS[d])
    if overrides:
        cfg.update(overrides)
    pitch_mm = float(cfg['pitch_mm'])
    qtier_mm = float(cfg['qtier_mm'])
    ctier_mm = float(cfg['ctier_mm'])
    grid_h = float(cfg['grid_h'])
    q_half = 0.5 * qtier_mm
    c_half = 0.5 * ctier_mm

    qubits, edges = rotated_surface_code_graph(d)
    n_q, n_tc = len(qubits), len(edges)
    n_ctl = n_q + n_tc
    print(f'\n=== Design14 Flip-Chip + Airbridge d={d}: {n_q}Q + {n_tc}TC = {n_ctl} control lines + {n_q} readout ===', flush=True)
    print(f'    Q-tier={qtier_mm:.0f}x{qtier_mm:.0f} mm | C-tier={ctier_mm:.0f}x{ctier_mm:.0f} mm | pitch={pitch_mm:.2f} mm', flush=True)

    # 1. Build Qiskit Metal master cells (exact Design13 QecQubit + QecCoupler)
    lib_q = gdstk.Library(unit=1e-6, precision=1e-9)
    master_cells, master_hulls, pin_c0, pin_c270 = _build_master_qtier_cells(lib_q, pitch_mm)
    flux_off_mm = abs(pin_c0[1])  # 0.275 mm exact from QecCoupler

    # 2. Group qubits by horizontal row j for shared-bus Purcell filters on C-tier
    rows_by_j: dict[int, list[str]] = {}
    for qn, qi in qubits.items():
        rows_by_j.setdefault(qi['j'], []).append(qn)
    for j in rows_by_j:
        rows_by_j[j].sort(key=lambda nm: qubits[nm]['i'])
    sorted_rows = sorted(rows_by_j.keys())

    # Assign readout frequencies cleanly per row (6.80..7.28 GHz)
    ro_data = OrderedDict()
    purcell_buses = OrderedDict()
    c_pad_edge = c_half - 0.65
    for r_idx, j in enumerate(sorted_rows):
        qlist = rows_by_j[j]
        y_pf = j * pitch_mm + 0.842
        purcell_buses[f'PF_row{r_idx:02d}'] = dict(
            j=j, y=y_pf, x0=-c_pad_edge + 0.35, x1=+c_pad_edge - 0.35, qubits=qlist,
        )
        n_r = len(qlist)
        freqs = np.linspace(6.85, 7.28, n_r) if n_r > 1 else [7.00]
        for qn, f_ghz in zip(qlist, freqs):
            qi = qubits[qn]
            qx, qy = qi['i'] * pitch_mm, qi['j'] * pitch_mm
            l_tgt = V_PH_MM_GHZ / (4.0 * float(f_ghz))
            pts, l_drawn, xc0, xc1 = _solve_resonator_meander(qx, qy, y_pf, l_tgt, pitch_mm)
            ro_data[qn] = dict(
                f_GHz=float(f_ghz), l_target=l_tgt, l_drawn=l_drawn,
                delta=l_drawn - l_tgt, pts=pts, cpl_x0=xc0, cpl_x1=xc1, y_pf=y_pf,
            )

    max_ro_err = max(abs(v['delta']) for v in ro_data.values())
    assert max_ro_err < 1e-3, f'Readout lambda/4 length error {max_ro_err:.4f} mm!'
    print(f'  Readout: {n_q} exact lambda/4 resonators on {len(purcell_buses)} horizontal Purcell buses '
          f'(max |dL| = {max_ro_err*1000:.3f} um)', flush=True)

    # 3. Collect all signal Indium bump transitions (flux + XY) and perimeter pad pools
    xy_bumps = []    # (qname, bx, by, d_s)
    flux_bumps = []  # (tc_name, xm, ym, is_horiz, bx, by, d_s)
    raw_nets = []
    side_counts = {'N': 0, 'S': 0, 'E': 0, 'W': 0}

    for qn, qi in qubits.items():
        qx, qy = qi['i'] * pitch_mm, qi['j'] * pitch_mm
        # XY signal Indium bump on -x side (clear of +x readout meander): NW for qy >= 0, SW for qy < 0
        if qy >= 0.0:
            bx, by, d_s = qx - 0.25, qy + 0.25, 3  # NW (-1, +1)
        else:
            bx, by, d_s = qx - 0.25, qy - 0.25, 5  # SW (-1, -1)
        side = _assign_side(bx, by)
        side_counts[side] += 1
        xy_bumps.append((qn, bx, by, d_s))
        raw_nets.append(dict(
            name=f'xy_{qn}', key=f'xy_{qn}', kind='xy', side=side,
            start_xy=(bx, by), d_s=d_s, sort_key=bx if side in ('N', 'S') else by,
        ))

    for na, nb in edges:
        qa, qb = qubits[na], qubits[nb]
        xm = 0.5 * (qa['i'] + qb['i']) * pitch_mm
        ym = 0.5 * (qa['j'] + qb['j']) * pitch_mm
        is_horiz = (qa['j'] == qb['j'])
        # Place IndiumBumpLaunch (g78) so its Q-tier cpw pin lands EXACTLY on QecCoupler.flux_bias_line
        # (0.275 mm from coupler center -> bump center at 0.275 + 0.069 = 0.344 mm, C-tier route starts at 0.413 mm)
        if is_horiz:
            bx, by, d_s = xm, ym - flux_off_mm - BUMP_PIN_OFFSET_MM, 6
            start_xy = (bx, by - BUMP_PIN_OFFSET_MM)
        else:
            if xm >= 0.0:
                bx, by, d_s = xm + flux_off_mm + BUMP_PIN_OFFSET_MM, ym, 0
                start_xy = (bx + BUMP_PIN_OFFSET_MM, by)
            else:
                bx, by, d_s = xm - flux_off_mm - BUMP_PIN_OFFSET_MM, ym, 4
                start_xy = (bx - BUMP_PIN_OFFSET_MM, by)
        side = _assign_side(bx, by)
        side_counts[side] += 1
        tc_nm = f'TC_{na}_{nb}'
        flux_bumps.append((tc_nm, xm, ym, is_horiz, bx, by, d_s))
        raw_nets.append(dict(
            name=f'fl_{tc_nm}', key=f'fl_{tc_nm}', kind='flux', side=side,
            start_xy=start_xy, d_s=d_s, sort_key=bx if side in ('N', 'S') else by,
        ))

    # Balanced perimeter launch pad pools: single-side total ports <= total_ports // 4 + 1 (no wasted pads!)
    pad_span = c_half - float(cfg['pad_margin_mm'])
    pf_ys = sorted(pb['y'] for pb in purcell_buses.values())
    n_total_ports = n_ctl + 2 * len(pf_ys)
    n_per_side = n_total_ports // 4 + 1
    cap_by_side = {
        'N': n_per_side,
        'S': n_per_side,
        'E': n_per_side - len(pf_ys),
        'W': n_per_side - len(pf_ys),
    }

    # Rebalance corner nets if any side exceeds its exact capacity
    by_side = {s: [] for s in ('N', 'S', 'E', 'W')}
    for rn in raw_nets:
        by_side[rn['side']].append(rn)
    for side in ('E', 'W'):
        while len(by_side[side]) > cap_by_side[side]:
            # Spill the net with largest |y| to N or S
            by_side[side].sort(key=lambda it: abs(it['start_xy'][1]))
            moved = by_side[side].pop()
            dst = 'N' if moved['start_xy'][1] >= 0.0 else 'S'
            if len(by_side[dst]) >= cap_by_side[dst]:
                dst = 'S' if dst == 'N' else 'N'
            moved['side'] = dst
            moved['sort_key'] = moved['start_xy'][0]
            by_side[dst].append(moved)
    for side in ('N', 'S'):
        while len(by_side[side]) > cap_by_side[side]:
            by_side[side].sort(key=lambda it: abs(it['start_xy'][0]))
            moved = by_side[side].pop()
            dst = 'E' if moved['start_xy'][0] >= 0.0 else 'W'
            if len(by_side[dst]) >= cap_by_side[dst]:
                dst = 'W' if dst == 'E' else 'E'
            moved['side'] = dst
            moved['sort_key'] = moved['start_xy'][1]
            by_side[dst].append(moved)

    xs_ns = np.linspace(-pad_span, +pad_span, cap_by_side['N'])
    # Place exact cap_by_side['E'] control pads on E/W cleared by >= 0.42 mm from every Purcell bus y_pf
    n_ew_need = cap_by_side['E']
    ys_ew = []
    for mult in range(2, 20):
        cand = np.linspace(-pad_span, +pad_span, n_ew_need * mult)
        valid = [float(y) for y in cand if all(abs(y - yp) > 0.42 for yp in pf_ys)]
        if len(valid) >= n_ew_need:
            pick = np.linspace(0, len(valid) - 1, n_ew_need)
            ys_ew = [valid[int(round(idx))] for idx in pick]
            break
    assert len(ys_ew) == n_ew_need, f'Not enough E/W control pads: {len(ys_ew)} < {n_ew_need}'

    pad_pools_by_side = {
        'N': [((float(x), +c_pad_edge - 0.35), 2, f'LP_N{k:02d}') for k, x in enumerate(xs_ns)],
        'S': [((float(x), -c_pad_edge + 0.35), 6, f'LP_S{k:02d}') for k, x in enumerate(xs_ns)],
        'E': [((+c_pad_edge - 0.35, float(y)), 0, f'LP_E{k:02d}') for k, y in enumerate(ys_ew)],
        'W': [((-c_pad_edge + 0.35, float(y)), 4, f'LP_W{k:02d}') for k, y in enumerate(ys_ew)],
    }
    print(f'  Ports: total={n_total_ports} (ctl={n_ctl} + PF={2*len(pf_ys)}) -> max {n_per_side}/side '
          f'(N={len(by_side["N"])}/{cap_by_side["N"]}, S={len(by_side["S"])}/{cap_by_side["S"]}, '
          f'E={len(by_side["E"])}+{len(pf_ys)}/{n_per_side}, W={len(by_side["W"])}+{len(pf_ys)}/{n_per_side})',
          flush=True)

    # Monotonic initial pad assignment per side
    nets = []
    used_pads = set()
    for side, items in by_side.items():
        items.sort(key=lambda it: it['sort_key'])
        pool = pad_pools_by_side[side]
        n_it = len(items)
        idxs = [int(round(k * (len(pool) - 1) / max(1, n_it - 1))) for k in range(n_it)]
        # Deduplicate indices if dense
        for k in range(1, len(idxs)):
            if idxs[k] <= idxs[k - 1]:
                idxs[k] = min(len(pool) - 1, idxs[k - 1] + 1)
        for it, pi in zip(items, idxs):
            used_pads.add(pool[pi][2])
            nets.append(dict(
                name=it['name'], key=it['key'], side=side,
                prefix=[it['start_xy']], d_s=it['d_s'], fixed_goal=pool[pi],
            ))

    # 4. Populate C-tier FastOctiGrid (NO Q-tier qubit/coupler obstacles on C-tier!)
    t_grid = time.perf_counter()
    r_hard = 0.19   # enforces >= 180 um CPW clearance
    r_soft = 0.25
    grid = FastOctiGrid(-c_half, c_half, -c_half, c_half, h=grid_h)
    grid.add_static_rect_outside(-c_pad_edge + 0.30, c_pad_edge - 0.30, -c_pad_edge + 0.30, c_pad_edge - 0.30)

    # Hard obstacles on C-tier: vertical readout pads + resonator meanders + Purcell coupling-leg zones
    for qn, rd in ro_data.items():
        qi = qubits[qn]
        qx, qy = qi['i'] * pitch_mm, qi['j'] * pitch_mm
        grid.add_static_hard(Point(qx, qy).buffer(0.11, resolution=10))
        ro_line = LineString(rd['pts'])
        grid.add_static_hard(ro_line.buffer(0.13, cap_style=2, join_style=2))
        # Protect Purcell coupling-leg zone (skill/airbridge.md 3.1: never cross a coupling leg!)
        grid.add_static_hard(box(rd['cpl_x0'] - 0.08, rd['y_pf'] - 0.12, rd['cpl_x1'] + 0.08, rd['y_pf'] + 0.12))

    # Horizontal Purcell buses: 90-deg crossable ONLY on open single-CPW segments!
    purcell_polylines = []
    for pb in purcell_buses.values():
        y_pf = pb['y']
        purcell_polylines.append([(pb['x0'], y_pf), (pb['x1'], y_pf)])
        grid.add_static_line([(pb['x0'], y_pf), (pb['x1'], y_pf)], radius=r_hard, soft_radius=r_soft)

    # Reserve short start-pin corridors for all signal Indium bumps
    for n in nets:
        p0 = n['prefix'][0]
        d_res = n['d_s']
        l_res = 0.10 if d_res % 2 == 0 else 0.09
        nrm = math.hypot(DX[d_res], DY[d_res])
        p1 = (p0[0] + l_res * DX[d_res] / nrm, p0[1] + l_res * DY[d_res] / nrm)
        grid.add_static_line([p0, p1], radius=r_hard, soft_radius=r_soft, owner=n['key'])
    print(f'  C-tier grid ({grid.nx}x{grid.ny}) built in {time.perf_counter() - t_grid:.2f} s', flush=True)

    # 5. Route ALL C-tier control lines (innermost first, targeted rip-up + free-pad fallback)
    t_route = time.perf_counter()
    ordered = sorted(nets, key=lambda n: math.hypot(*n['prefix'][0]))
    by_key = {n['key']: n for n in ordered}
    assigned_goal = {n['name']: n['fixed_goal'] for n in ordered}
    routed_poly: dict[str, list[tuple[float, float]]] = {}
    queue = list(ordered)
    rounds = {n['name']: 0 for n in ordered}
    rip_count = 0
    failed = []

    c_pen = float(cfg.get('cross_pen', 1.0))
    while queue:
        n = queue.pop(0)
        try:
            poly, _ = grid.route(
                n['key'], n['prefix'][0], n['d_s'], [assigned_goal[n['name']]],
                cross_pen=c_pen, turn45=0.18, max_expand=250_000,
            )
            grid.set_dynamic_line(n['key'], poly, radius=r_hard, soft_radius=r_soft)
            routed_poly[n['name']] = poly
            continue
        except RouteFailed as exc:
            err = str(exc)
        # Try any free pad on the same side, then adjacent sides, before ripping up neighbors
        cand_sides = (n['side'],) + ADJACENT_SIDES[n['side']]
        free_goals = [g for s in cand_sides for g in pad_pools_by_side[s] if g[2] not in used_pads]
        if free_goals:
            try:
                poly, gid_sel = grid.route(
                    n['key'], n['prefix'][0], n['d_s'], free_goals,
                    cross_pen=c_pen, turn45=0.18, max_expand=250_000,
                )
                goal_by_id = {g[2]: g for g in free_goals}
                used_pads.discard(assigned_goal[n['name']][2])
                used_pads.add(gid_sel)
                assigned_goal[n['name']] = goal_by_id[gid_sel]
                grid.set_dynamic_line(n['key'], poly, radius=r_hard, soft_radius=r_soft)
                routed_poly[n['name']] = poly
                continue
            except RouteFailed:
                pass
        rounds[n['name']] += 1
        max_rips = max(50, len(nets))
        if rounds[n['name']] > 4 or rip_count >= max_rips:
            print(f"    [FAIL] {n['name']} (round={rounds[n['name']]}, goal={assigned_goal[n['name']][2]}): {err}", flush=True)
            failed.append((n['name'], err))
            continue
        rip_keys = sorted(grid.blockers_near([n['prefix'][0], assigned_goal[n['name']][0]], n['key'], radius=0.95))
        print(f"    [RIP #{rip_count+1}] {n['name']} -> {err} | blockers={rip_keys}", flush=True)
        if not rip_keys:
            failed.append((n['name'], err))
            continue
        rip_count += 1
        ripped = []
        for rk in rip_keys:
            grid.remove_dynamic(rk)
            m = by_key[rk]
            if m['name'] in routed_poly:
                routed_poly.pop(m['name'])
                ripped.append(m)
        queue = [n] + ripped + [q for q in queue if q not in ripped]

    dt_route = time.perf_counter() - t_route
    print(f'  Routed {len(routed_poly)}/{len(nets)} C-tier control lines in {dt_route:.2f} s '
          f'(rip-ups={rip_count}, failed={len(failed)})', flush=True)
    assert len(failed) == 0, f'Routing failed for {len(failed)} nets: {failed[:5]}'

    # 6. Hard DRC: crossings, angles, ground-stitching airbridges
    acute, oblique, crossings = _check_angle_and_crossings(routed_poly, purcell_polylines)
    assert acute == 0, f'Acute bends found: {acute}'
    assert oblique == 0, f'Oblique crossings (<85 deg) found: {oblique}'
    gnd_bridges, max_unstitched = _place_ground_bridges(routed_poly, crossings)
    print(f'  C-tier DRC: acute=0, oblique=0, L20 crossovers={len(crossings)} '
          f'({len(crossings)/n_ctl:.2f}/line), L22 ground bridges={len(gnd_bridges)}, '
          f'max_unstitched={max_unstitched*1000:.0f} um', flush=True)

    # 7. Ground-plane stitching Indium micro-bump grid (L30) cleared from BOTH Q-tier & C-tier
    # Method 2: XY is C-tier across-gap capacitive (ZERO XY signal In-bumps); ONLY coupler flux uses GSG In-bumps!
    q_keepouts = []
    for qi in qubits.values():
        qx, qy = qi['i'] * pitch_mm, qi['j'] * pitch_mm
        q_keepouts.append(Point(qx, qy).buffer(0.28, resolution=8))
    for _nm, xm, ym, is_horiz, bx, by, _ds in flux_bumps:
        hx, hy = (0.20, 0.18) if is_horiz else (0.18, 0.20)
        q_keepouts.append(box(xm - hx, ym - hy, xm + hx, ym + hy))
        hs = 0.5 * pitch_mm - 0.14
        if is_horiz:
            q_keepouts.append(box(xm - hs, ym - 0.08, xm + hs, ym + 0.08))
        else:
            q_keepouts.append(box(xm - 0.08, ym - hs, xm + 0.08, ym + hs))
        q_keepouts.append(Point(bx, by).buffer(0.14, resolution=8))
    c_keepouts = []
    for rd in ro_data.values():
        c_keepouts.append(LineString(rd['pts']).buffer(0.09, cap_style=2, join_style=2))
    for pb in purcell_buses.values():
        c_keepouts.append(LineString([(pb['x0'], pb['y']), (pb['x1'], pb['y'])]).buffer(0.09, cap_style=2))
    for poly in routed_poly.values():
        c_keepouts.append(LineString(poly).buffer(0.09, cap_style=2, join_style=2))
    for _qn, bx, by, _ds in xy_bumps:
        c_keepouts.append(Point(bx, by).buffer(0.10, resolution=8))
    all_bump_keepout = unary_union(q_keepouts + c_keepouts)

    bump_pitch = 0.44
    b_coords = np.arange(-q_half + 0.55, q_half - 0.54, bump_pitch)
    gnd_bumps = []
    for bx in b_coords:
        for by in b_coords:
            if not all_bump_keepout.contains(Point(float(bx), float(by))):
                gnd_bumps.append((float(bx), float(by)))
    n_sig_bumps = len(flux_bumps)  # Method 2: Flux-only L31 signal In-bumps!
    n_gsg_gnd_bumps = 2 * n_sig_bumps
    print(f'  Indium micro-bumps (Method 2, Flux-only): {n_sig_bumps} signal (L31) + '
          f'{len(gnd_bumps) + n_gsg_gnd_bumps} ground (L30)', flush=True)

    # 8. Export Stage 1 GDS (Q-tier and C-tier)
    gds_q_path = DESIGN / 'gds' / f'Design14_{DATE_TAG}_{REVISION}_d{d}_qtier_sim.gds'
    gds_c_path = DESIGN / 'gds' / f'Design14_{DATE_TAG}_{REVISION}_d{d}_ctier_sim.gds'
    if export_gds:
        gds_q_path.parent.mkdir(parents=True, exist_ok=True)
        um = 1000.0
        # --- Q-tier GDS ---
        q_bump_cell = _build_bump_launch_cell(lib_q, 'IBL_G78_QTIER', draw_bumps=True)
        q_top = lib_q.new_cell(f'DESIGN14_D{d}_QTIER')
        q_top.add(gdstk.rectangle((-q_half * um, -q_half * um), (q_half * um, q_half * um), layer=99))
        for qi in qubits.values():
            q_top.add(gdstk.Reference(master_cells['QEC_QUBIT'], (qi['i'] * pitch_mm * um, qi['j'] * pitch_mm * um)))
        for _nm, xm, ym, is_horiz, bx, by, d_s in flux_bumps:
            cname = 'QEC_COUPLER_H' if is_horiz else ('QEC_COUPLER_VE' if d_s == 0 else 'QEC_COUPLER_VW')
            q_top.add(gdstk.Reference(master_cells[cname], (xm * um, ym * um)))
            q_ori, _c_ori = _flux_bump_orientations(is_horiz, d_s)
            q_top.add(gdstk.Reference(q_bump_cell, (bx * um, by * um), rotation=math.radians(q_ori)))
        # Method 2: ZERO XY stubs and ZERO XY Indium bumps on Q-tier!
        for gx, gy in gnd_bumps:
            q_top.add(gdstk.ellipse((gx * um, gy * um), 0.5 * BUMP_DIAM_UM, tolerance=0.8, layer=30))
        lib_q.write_gds(str(gds_q_path))

        # --- C-tier GDS ---
        lib_c = gdstk.Library(unit=1e-6, precision=1e-9)
        c_bump_cell = _build_bump_launch_cell(lib_c, 'IBL_G78_CTIER', draw_bumps=True)
        # Build standard Qiskit Metal LaunchpadWirebond cell (pin 'tie' shifted to (0,0), pointing +X inward)
        from qiskit_metal.qlibrary.terminations.launchpad_wb import LaunchpadWirebond
        lp_design = designs.DesignPlanar()
        lp_comp = LaunchpadWirebond(lp_design, 'LP_STD', options=dict(
            pos_x='0mm', pos_y='0mm', orientation='0',
            trace_width='10um', trace_gap='6um',
            pad_width='200um', pad_height='200um', pad_gap='120um',
            taper_height='200um', lead_length='25um',
        ))
        tie_x_um = float(lp_comp.pins['tie']['middle'][0]) * um  # +25.0 um
        lp_cell = lib_c.new_cell('METAL_LAUNCHPAD_WB')
        for _, row in lp_design.qgeometry.tables['poly'].iterrows():
            pts_lp = [(x * um - tie_x_um, y * um) for x, y in row['geometry'].exterior.coords]
            lp_cell.add(gdstk.Polygon(pts_lp, layer=(2 if row['subtract'] else 1)))
        lp_wb_offset_mm = 0.325  # Center of 200x200 um wirebond pad outward from pin 'tie'
        lp_manifest = []
        side_rot_deg = {'W': 0.0, 'E': 180.0, 'S': 90.0, 'N': -90.0}
        side_out_vec = {'W': (-1.0, 0.0), 'E': (1.0, 0.0), 'S': (0.0, -1.0), 'N': (0.0, 1.0)}

        c_top = lib_c.new_cell(f'DESIGN14_D{d}_CTIER')
        c_top.add(gdstk.rectangle((-c_half * um, -c_half * um), (c_half * um, c_half * um), layer=99))
        # Q-tier footprint outline on L98 (reference only)
        c_top.add(gdstk.rectangle((-q_half * um, -q_half * um), (q_half * um, q_half * um), layer=98))
        # Vertical readout coupling pads + exact lambda/4 meanders (ZERO airbridges, ZERO signal bumps)
        for qn, rd in ro_data.items():
            qi = qubits[qn]
            qx, qy = qi['i'] * pitch_mm * um, qi['j'] * pitch_mm * um
            c_top.add(gdstk.ellipse((qx, qy), 55.0, tolerance=1.0, layer=1))
            c_top.add(gdstk.ellipse((qx, qy), 75.0, tolerance=1.0, layer=2))
            pts_um = [(x * um, y * um) for x, y in rd['pts']]
            c_top.add(gdstk.FlexPath(pts_um, 10.0, bend_radius=FILLET_RO_MM * um, layer=1))
            c_top.add(gdstk.FlexPath(pts_um, 22.0, bend_radius=FILLET_RO_MM * um, layer=2))
        # Horizontal Purcell buses + E/W Qiskit Metal LaunchpadWirebond ports
        for pb_name, pb in purcell_buses.items():
            y_mm = pb['y']
            y_um = y_mm * um
            c_top.add(gdstk.FlexPath([(pb['x0'] * um, y_um), (pb['x1'] * um, y_um)], 10.0, layer=1))
            c_top.add(gdstk.FlexPath([(pb['x0'] * um, y_um), (pb['x1'] * um, y_um)], 22.0, layer=2))
            for xp, side in ((pb['x0'], 'W'), (pb['x1'], 'E')):
                c_top.add(gdstk.Reference(lp_cell, (xp * um, y_um), rotation=math.radians(side_rot_deg[side])))
                ox_s, oy_s = side_out_vec[side]
                lp_manifest.append({
                    'name': f'{pb_name}_{side}', 'side': side, 'role': 'Purcell Feedline',
                    'pin_mm': [round(xp, 4), round(y_mm, 4)],
                    'wb_center_mm': [round(xp + ox_s * lp_wb_offset_mm, 4), round(y_mm + oy_s * lp_wb_offset_mm, 4)],
                })
        # Control CPWs + perimeter Qiskit Metal LaunchpadWirebond ports
        for nm, poly in routed_poly.items():
            pts_um = [(x * um, y * um) for x, y in poly]
            c_top.add(gdstk.FlexPath(pts_um, 10.0, bend_radius=FILLET_CTL_MM * um, layer=1))
            c_top.add(gdstk.FlexPath(pts_um, 22.0, bend_radius=FILLET_CTL_MM * um, layer=2))
        for side, pool in pad_pools_by_side.items():
            ox_s, oy_s = side_out_vec[side]
            rot_r = math.radians(side_rot_deg[side])
            for (px, py), _de, pid in pool:
                if pid not in used_pads:
                    continue
                c_top.add(gdstk.Reference(lp_cell, (px * um, py * um), rotation=rot_r))
                lp_manifest.append({
                    'name': pid, 'side': side, 'role': 'XY/Flux Ctl',
                    'pin_mm': [round(px, 4), round(py, 4)],
                    'wb_center_mm': [round(px + ox_s * lp_wb_offset_mm, 4), round(py + oy_s * lp_wb_offset_mm, 4)],
                })
        lp_json_path = DESIGN / 'gds' / f'Design14_d{d}_launchpads.json'
        with open(lp_json_path, 'w', encoding='utf-8') as f_lp:
            json.dump(lp_manifest, f_lp, indent=2)
        # Matching Design15-validated IndiumBumpLaunch (g78) on C-tier: Flux-only L31 signal + L30 GSG ground
        for _nm, _xm, _ym, is_horiz, bx, by, d_s in flux_bumps:
            _q_ori, c_ori = _flux_bump_orientations(is_horiz, d_s)
            c_top.add(gdstk.Reference(c_bump_cell, (bx * um, by * um), rotation=math.radians(c_ori)))
        for qn, bx, by, d_s in xy_bumps:
            qi = qubits[qn]
            qx, qy = qi['i'] * pitch_mm, qi['j'] * pitch_mm
            sy_xy = +1.0 if d_s == 3 else -1.0
            # C-tier across-gap capacitive XY pad (Ø22 um) directly under Q-tier qubit island edge (0 bumps!)
            px, py = qx - 0.105, qy + sy_xy * 0.105
            c_top.add(gdstk.FlexPath([(bx * um, by * um), (px * um, py * um)], 10.0, layer=1))
            c_top.add(gdstk.FlexPath([(bx * um, by * um), (px * um, py * um)], 22.0, layer=2))
            c_top.add(gdstk.ellipse((px * um, py * um), 11.0, tolerance=0.8, layer=1))
            c_top.add(gdstk.ellipse((px * um, py * um), 21.0, tolerance=0.8, layer=2))
        for gx, gy in gnd_bumps:
            c_top.add(gdstk.ellipse((gx * um, gy * um), 0.5 * BUMP_DIAM_UM, tolerance=0.8, layer=30))
        # L20/L21 signal crossover airbridges (35 um suspended arch, 45 um total L20)
        for cx, cy, _nm, ov_ang, _cang in crossings:
            _add_airbridge_gds(c_top, cx, cy, ov_ang, 35.0, 45.0, 8.0, 5.0, 20, 21)
        # L22/L23 ground-stitching airbridges (25 um arch, 35 um total L22, perpendicular to CPW)
        for gx, gy, tang_ang in gnd_bridges:
            _add_airbridge_gds(c_top, gx, gy, tang_ang + 90.0, 25.0, 35.0, 10.0, 5.0, 22, 23)
        lib_c.write_gds(str(gds_c_path))

    # 9. Render high-contrast Stage 1 overview (and unit-cell zoom for d=3)
    fig_paths = []
    if render_figs:
        fig_dir = DESIGN / 'fig'
        fig_dir.mkdir(parents=True, exist_ok=True)
        ov_path = fig_dir / f'd{d}_flipchip_overview.png'
        used_pad_pools = {
            side: [g for g in pool if g[2] in used_pads]
            for side, pool in pad_pools_by_side.items()
        }
        _render_overview_png(
            ov_path, d, pitch_mm, qtier_mm, ctier_mm, qubits, flux_bumps, xy_bumps,
            gnd_bumps, ro_data, purcell_buses, routed_poly, crossings, gnd_bridges,
            used_pad_pools,
        )
        fig_paths.append(str(ov_path))
        if d == 3:
            zm_path = fig_dir / 'd3_unit_cell_zoom.png'
            _render_unit_cell_zoom_png(
                zm_path, pitch_mm, qubits, flux_bumps, xy_bumps, gnd_bumps,
                ro_data, purcell_buses, routed_poly, crossings, gnd_bridges,
            )
            fig_paths.append(str(zm_path))

    summary = dict(
        d=d, qubits=n_q, couplers=n_tc, control_lines=n_ctl,
        readout_resonators=n_q, purcell_buses=len(purcell_buses),
        qtier_mm=qtier_mm, ctier_mm=ctier_mm, pitch_mm=pitch_mm,
        routed=len(routed_poly), failed=len(failed),
        max_ro_length_error_um=round(max_ro_err * 1000.0, 3),
        qtier_airbridges=0,
        l20_crossovers=len(crossings),
        l20_per_line=round(len(crossings) / max(1, n_ctl), 2),
        oblique_crossovers=oblique, acute_bends=acute,
        l22_ground_bridges=len(gnd_bridges),
        max_unstitched_um=round(max_unstitched * 1000.0, 1),
        signal_indium_bumps_l31=n_sig_bumps,
        ground_indium_bumps_l30=len(gnd_bumps) + n_gsg_gnd_bumps,
        route_time_s=round(dt_route, 2),
        total_time_s=round(time.perf_counter() - t0, 2),
        gds_qtier=str(gds_q_path), gds_ctier=str(gds_c_path),
        figures=fig_paths,
    )
    print('  SUMMARY:', {k: v for k, v in summary.items() if k not in ('gds_qtier', 'gds_ctier', 'figures')}, flush=True)
    return summary


def _render_overview_png(path: Path, d: int, pitch_mm: float, qtier_mm: float, ctier_mm: float,
                         qubits, flux_bumps, xy_bumps, gnd_bumps, ro_data, purcell_buses,
                         routed_poly, crossings, gnd_bridges, pad_pools_by_side):
    """Side-by-side Q-tier (clean quantum chip) and C-tier (interposer + airbridges)."""
    q_half, c_half = 0.5 * qtier_mm, 0.5 * ctier_mm
    fig, (axq, axc) = plt.subplots(1, 2, figsize=(16.5, 8.2), dpi=170)

    # --- Left: Q-tier ---
    axq.set_facecolor('#f8fafc')
    axq.add_patch(Rectangle((-q_half, -q_half), qtier_mm, qtier_mm, fc='#ffffff', ec='#0f172a', lw=1.4, zorder=1))
    if gnd_bumps:
        axq.scatter([p[0] for p in gnd_bumps], [p[1] for p in gnd_bumps],
                    s=3.5 if d <= 5 else 1.5, c='#10b981', alpha=0.55, zorder=2,
                    label=f'Ground In-bumps L30 ({len(gnd_bumps) + 2*len(flux_bumps)})')
    for _nm, xm, ym, is_horiz, bx, by, _ds in flux_bumps:
        hs = 0.5 * pitch_mm - 0.16
        if is_horiz:
            axq.plot([xm - hs, xm + hs], [ym, ym], color='#64748b', lw=1.0, zorder=3)
        else:
            axq.plot([xm, xm], [ym - hs, ym + hs], color='#64748b', lw=1.0, zorder=3)
        axq.plot(xm, ym, 's', color='#0f766e', ms=3.5 if d <= 5 else 2.2, zorder=4)
    for qn, qi in qubits.items():
        qx, qy = qi['i'] * pitch_mm, qi['j'] * pitch_mm
        axq.add_patch(Circle((qx, qy), 0.14, fc='#2563eb', ec='#1e3a8a', lw=0.6, zorder=5))
        if d == 3:
            axq.text(qx, qy + 0.24, qn, ha='center', va='bottom', fontsize=7.5, fontweight='bold',
                     color='#1e3a8a', zorder=7)
    sig_xs = [b[4] for b in flux_bumps]
    sig_ys = [b[5] for b in flux_bumps]
    axq.scatter(sig_xs, sig_ys, s=16 if d <= 3 else (11 if d <= 5 else 5), c='#dc2626', edgecolors='#7f1d1d',
                lw=0.4, zorder=6, label=f'Flux Signal In-bumps L31 ({len(sig_xs)}, g78 GSG)')
    axq.set(xlim=(-q_half - 0.8, q_half + 0.8), ylim=(-q_half - 0.8, q_half + 0.8), aspect='equal')
    axq.set_xlabel('x (mm)')
    axq.set_ylabel('y (mm)')
    axq.set_title(f'Q-Tier (Top Quantum Chip, {qtier_mm:.0f}x{qtier_mm:.0f} mm)\n'
                  f'{len(qubits)} QecQubit + {len(flux_bumps)} QecCoupler | ZERO airbridges, ZERO routing',
                  fontsize=10.5, weight='bold')
    axq.legend(loc='upper right', fontsize=8.5, framealpha=0.92)

    # --- Right: C-tier (color-coded by function: Purcell, Resonator, Charge XY, Flux) ---
    axc.set_facecolor('#f8fafc')
    axc.add_patch(Rectangle((-c_half, -c_half), ctier_mm, ctier_mm, fc='#ffffff', ec='#0f172a', lw=1.4, zorder=1))
    axc.add_patch(Rectangle((-q_half, -q_half), qtier_mm, qtier_mm, fc='none', ec='#94a3b8', lw=1.0, ls='--', zorder=2,
                            label='Q-tier footprint'))
    # Purcell buses (Purple) & exact lambda/4 readout resonators (Emerald Green)
    for idx, pb in enumerate(purcell_buses.values()):
        axc.plot([pb['x0'], pb['x1']], [pb['y'], pb['y']], color='#7c3aed', lw=2.0 if d == 3 else 1.3, zorder=3,
                 label=f'Purcell Filter Bus ({len(purcell_buses)})' if idx == 0 else None)
    for idx, rd in enumerate(ro_data.values()):
        axc.plot([p[0] for p in rd['pts']], [p[1] for p in rd['pts']], color='#059669', lw=1.4 if d == 3 else 0.9, zorder=3,
                 label=f'Readout Resonator λ/4 ({len(ro_data)})' if idx == 0 else None)
    # Control lines: Charge XY (Bright Blue) vs Coupler Flux (Crimson Red)
    fl_labeled, xy_labeled = False, False
    for nm, poly in routed_poly.items():
        if nm.startswith('fl_'):
            lbl = f'Flux Line ({len(flux_bumps)})' if not fl_labeled else None
            fl_labeled = True
            axc.plot([p[0] for p in poly], [p[1] for p in poly], color='#dc2626',
                     lw=1.15 if d == 3 else 0.7, alpha=0.90, zorder=4, label=lbl)
        else:
            lbl = f'Charge / XY Line ({len(qubits)})' if not xy_labeled else None
            xy_labeled = True
            axc.plot([p[0] for p in poly], [p[1] for p in poly], color='#0284c7',
                     lw=1.15 if d == 3 else 0.7, alpha=0.90, zorder=4, label=lbl)
    # Signal bumps
    axc.scatter(sig_xs, sig_ys, s=16 if d == 3 else (8 if d <= 5 else 4), c='#991b1b', edgecolors='#fde047',
                lw=0.5, zorder=5, label=f'Flux In-bumps L31 g78 ({len(sig_xs)})')
    # L20 crossover airbridges
    if crossings:
        axc.scatter([c[0] for c in crossings], [c[1] for c in crossings],
                    s=16 if d == 3 else (10 if d <= 5 else 5), marker='s', c='#f59e0b', edgecolors='#92400e',
                    lw=0.4, zorder=6, label=f'90° L20 Crossovers ({len(crossings)})')
    # Launch pads
    for pool in pad_pools_by_side.values():
        axc.scatter([g[0][0] for g in pool], [g[0][1] for g in pool], s=8, marker='s', c='#1e293b', zorder=5)
    axc.set(xlim=(-c_half - 1.0, c_half + 1.0), ylim=(-c_half - 1.0, c_half + 1.0), aspect='equal')
    axc.set_xlabel('x (mm)')
    axc.set_ylabel('y (mm)')
    axc.set_title(f'C-Tier Color-Coded Routing Schematic ({ctier_mm:.0f}x{ctier_mm:.0f} mm)\n'
                  f'Purple=Purcell | Green=Resonator | Blue=Charge(XY) | Red=Flux | L20={len(crossings)}',
                  fontsize=10.5, weight='bold')
    axc.legend(loc='upper right', fontsize=8.0, framealpha=0.94)

    fig.suptitle(f'Design14 Flip-Chip + Airbridge Architecture — Rotated Surface Code d={d} '
                 f'({len(qubits)}Q + {len(flux_bumps)}TC)', fontsize=13, weight='bold', y=0.985)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(str(path), dpi=170, facecolor='white')
    plt.close(fig)


def _render_unit_cell_zoom_png(path: Path, pitch_mm: float, qubits, flux_bumps, xy_bumps,
                               gnd_bumps, ro_data, purcell_buses, routed_poly, crossings, gnd_bridges):
    """High-resolution overlay close-up of the central unit cell (D5 + surrounding couplers, bumps, readout, bridges)."""
    fig, ax = plt.subplots(figsize=(9.5, 9.5), dpi=190)
    ax.set_facecolor('#f8fafc')
    lim = 1.65

    # Q-tier features (semi-transparent blue/teal)
    for qi in qubits.values():
        qx, qy = qi['i'] * pitch_mm, qi['j'] * pitch_mm
        if abs(qx) <= lim + 0.5 and abs(qy) <= lim + 0.5:
            ax.add_patch(Circle((qx, qy), 0.186, fc='#dbeafe', ec='#60a5fa', lw=0.8, ls='--', zorder=1))
            ax.add_patch(Circle((qx, qy), 0.140, fc='#3b82f6', ec='#1d4ed8', lw=1.0, alpha=0.55, zorder=2))
    for _nm, xm, ym, is_horiz, bx, by, _ds in flux_bumps:
        if abs(xm) <= lim + 0.5 and abs(ym) <= lim + 0.5:
            hs = 0.5 * pitch_mm - 0.18
            if is_horiz:
                ax.plot([xm - hs, xm + hs], [ym, ym], color='#64748b', lw=1.6, alpha=0.55, zorder=2)
                ax.add_patch(Rectangle((xm - 0.12, ym - 0.094), 0.24, 0.188, fc='#99f6e4', ec='#0f766e', lw=0.9, alpha=0.65, zorder=2))
            else:
                ax.plot([xm, xm], [ym - hs, ym + hs], color='#64748b', lw=1.6, alpha=0.55, zorder=2)
                ax.add_patch(Rectangle((xm - 0.094, ym - 0.12), 0.188, 0.24, fc='#99f6e4', ec='#0f766e', lw=0.9, alpha=0.65, zorder=2))

    # C-tier readout pads, meanders, Purcell buses
    for qn, rd in ro_data.items():
        qi = qubits[qn]
        qx, qy = qi['i'] * pitch_mm, qi['j'] * pitch_mm
        if abs(qx) <= lim + 1.0 and abs(qy) <= lim + 1.0:
            ax.add_patch(Circle((qx, qy), 0.055, fc='#0d9488', ec='#115e59', lw=0.9, zorder=4))
            ax.plot([p[0] for p in rd['pts']], [p[1] for p in rd['pts']], color='#0d9488', lw=2.0, zorder=4)
    for pb in purcell_buses.values():
        if abs(pb['y']) <= lim + 0.3:
            ax.plot([pb['x0'], pb['x1']], [pb['y'], pb['y']], color='#7c3aed', lw=2.4, zorder=3)

    # C-tier control lines
    for nm, poly in routed_poly.items():
        col = '#334155' if nm.startswith('fl_') else '#0284c7'
        ax.plot([p[0] for p in poly], [p[1] for p in poly], color=col, lw=1.6, zorder=5)

    # Indium bumps (L30 ground + Design15 g78 L31/L30 GSG Flux launches) + Method 2 C-tier XY pads
    gb_in = [(x, y) for x, y in gnd_bumps if abs(x) <= lim and abs(y) <= lim]
    if gb_in:
        ax.scatter([p[0] for p in gb_in], [p[1] for p in gb_in], s=26, c='#10b981', edgecolors='#065f46', lw=0.5, zorder=6)
    for _nm, _xm, _ym, is_horiz, bx, by, d_s in flux_bumps:
        if abs(bx) <= lim and abs(by) <= lim:
            # Concentric anti-pad (R=53 um) + circular UBM (R=19 um) + L31 signal bump + 2x L30 GSG bumps (±78 um)
            ax.add_patch(Circle((bx, by), 0.053, fc='white', ec='#b91c1c', ls='--', lw=0.7, alpha=0.85, zorder=6))
            ax.add_patch(Circle((bx, by), 0.019, fc='#f59e0b', ec='#92400e', lw=0.7, zorder=6.5))
            ax.add_patch(Circle((bx, by), 0.0125, fc='#dc2626', ec='#7f1d1d', lw=0.8, zorder=7))
            px_g, py_g = (BUMP_GSG_PITCH_MM, 0.0) if is_horiz else (0.0, BUMP_GSG_PITCH_MM)
            for sgn in (-1.0, +1.0):
                ax.add_patch(Circle((bx + sgn * px_g, by + sgn * py_g), 0.0125,
                                    fc='#059669', ec='#064e3b', lw=0.7, zorder=7))
            # Draw short stem connecting T-bar pin to bump center and bump center to C-tier route start
            dx_s, dy_s = (0.0, -1.0) if is_horiz else ((+1.0, 0.0) if d_s == 0 else (-1.0, 0.0))
            ax.plot([bx - dx_s * BUMP_PIN_OFFSET_MM, bx + dx_s * BUMP_PIN_OFFSET_MM],
                    [by - dy_s * BUMP_PIN_OFFSET_MM, by + dy_s * BUMP_PIN_OFFSET_MM],
                    color='#334155', lw=1.6, zorder=5)
    for qn, bx, by, d_s in xy_bumps:
        qi = qubits[qn]
        qx, qy = qi['i'] * pitch_mm, qi['j'] * pitch_mm
        if abs(qx) <= lim + 0.4 and abs(qy) <= lim + 0.4:
            sy_xy = +1.0 if d_s == 3 else -1.0
            px, py = qx - 0.105, qy + sy_xy * 0.105
            ax.plot([bx, px], [by, py], color='#0284c7', lw=1.6, zorder=5)
            ax.add_patch(Circle((px, py), 0.018, fc='#0284c7', ec='#0c4a6e', lw=0.7, zorder=7))

    # Airbridges (L20 orange, L22 purple)
    c_in = [c for c in crossings if abs(c[0]) <= lim and abs(c[1]) <= lim]
    if c_in:
        ax.scatter([c[0] for c in c_in], [c[1] for c in c_in], s=75, marker='s',
                   c='#f97316', edgecolors='#7c2d12', lw=0.9, zorder=8)
    g_in = [g for g in gnd_bridges if abs(g[0]) <= lim and abs(g[1]) <= lim]
    if g_in:
        ax.scatter([g[0] for g in g_in], [g[1] for g in g_in], s=22, marker='D',
                   c='#a855f7', edgecolors='#581c87', lw=0.5, zorder=7)

    legend_handles = [
        Patch(fc='#3b82f6', ec='#1d4ed8', alpha=0.55, label='Q-tier: QecQubit circular island (Ø280 um)'),
        Patch(fc='#99f6e4', ec='#0f766e', alpha=0.65, label='Q-tier: QecCoupler C2 dual-rail hub'),
        Patch(fc='#0d9488', ec='#115e59', label='C-tier: Vertical readout pad + exact lambda/4 meander'),
        Patch(fc='#7c3aed', ec='#7c3aed', label='C-tier: Horizontal Purcell filter bus'),
        Patch(fc='#dc2626', ec='#7f1d1d', label='L31 Flux Signal In-bumps (GSG, Flux-only)'),
        Patch(fc='#0284c7', ec='#0c4a6e', label='C-tier: Across-gap capacitive XY pad (0 XY bumps)'),
        Patch(fc='#10b981', ec='#065f46', label='L30 Ground-stitching In-bumps'),
        Patch(fc='#f97316', ec='#7c2d12', label='C-tier: 90-deg L20 Crossover Airbridge (35 um arch)'),
        Patch(fc='#a855f7', ec='#581c87', label='C-tier: L22 Ground-stitching Airbridge (25 um arch)'),
    ]
    ax.set(xlim=(-lim, lim), ylim=(-lim, lim), aspect='equal')
    ax.set_xlabel('x (mm)')
    ax.set_ylabel('y (mm)')
    ax.set_title('Design14 Central Unit-Cell Overlay (Q-tier + C-tier)\n'
                 'Clean Q-tier | Exact lambda/4 C-tier Readout | GSG In-Bumps + 90-deg C-tier Airbridges',
                 fontsize=11, weight='bold')
    ax.legend(handles=legend_handles, loc='upper right', fontsize=8.0, framealpha=0.94)
    fig.tight_layout()
    fig.savefig(str(path), dpi=190, facecolor='white')
    plt.close(fig)


def build_design(variant: str = 'sim', d: int = 3, overrides: dict | None = None):
    """Standard Stage 1 build entry point (variant='sim' only at Stage 1)."""
    if variant != 'sim':
        raise NotImplementedError('Design14 is at Stage 1 (draft layout & visual review): variant="fab" is gated.')
    return build_flipchip_surface_d(d=d, overrides=overrides, export_gds=True, render_figs=True)


def main():
    parser = argparse.ArgumentParser(description='Build Design14 Flip-Chip + Airbridge layouts (d=3, 5, 7).')
    parser.add_argument('--d', type=int, nargs='+', default=[3, 5, 7], help='Surface code distances to build')
    args = parser.parse_args()

    results = []
    for d in args.d:
        results.append(build_flipchip_surface_d(d=d, export_gds=True, render_figs=True))

    print('\n================ DESIGN14 FLIP-CHIP + AIRBRIDGE SCALING SUMMARY ================')
    for r in results:
        print(f"d={r['d']} | {r['qubits']:2d}Q + {r['couplers']:3d}TC = {r['control_lines']:3d} ctl + {r['readout_resonators']:2d} RO | "
              f"Q={r['qtier_mm']:.0f}mm C={r['ctier_mm']:.0f}mm | routed={r['routed']}/{r['control_lines']} | "
              f"max|dL_RO|={r['max_ro_length_error_um']}um | L20={r['l20_crossovers']} ({r['l20_per_line']}/line) | "
              f"oblique={r['oblique_crossovers']} | L31={r['signal_indium_bumps_l31']} L30={r['ground_indium_bumps_l30']} | "
              f"time={r['route_time_s']}s")


if __name__ == '__main__':
    main()
