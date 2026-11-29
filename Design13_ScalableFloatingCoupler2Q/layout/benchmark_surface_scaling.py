# -*- coding: utf-8 -*-
r"""Scalability stress-test of the general octilinear CPW router on Rotated Surface Codes (d=5, d=7).

Programmatically generates any rotated distance-d surface code:
  - d=5: 49 qubits (25 data + 24 ancillas), 80 couplers -> 129 control lines on 30 x 30 mm die (pitch 2.2 mm)
  - d=7: 97 qubits (49 data + 48 ancillas), 168 couplers -> 265 control lines on 48 x 48 mm die (pitch 2.6 mm)

Routes ALL control lines using the general `FastOctiGrid` (`code/general/octilinear_router_fast.py`)
with strict >= 180 um CPW clearance and 90-deg-only crossover airbridges (L20), verifies zero
unbridged/oblique crossings, exports KLayout-ready GDS files, and renders overview PNG figures.
"""
from __future__ import annotations

import math
from pathlib import Path
import sys
import time

import gdstk
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch
import numpy as np
from shapely.geometry import LineString, Point, box

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)
DESIGN = project_paths.design_dir(__file__)

from octilinear_router_fast import (
    DX, DY, FastOctiGrid, RouteFailed, _count_crossings, _poly_bbox, _seg_cross, dir_index,
)


def rotated_surface_code_graph(d: int):
    """Return `(qubits, edges)` for a rotated distance-d surface code (d odd: 3, 5, 7, ...).

    Coordinates are in rotated-lattice units (rotated 45 deg so data-ancilla edges are axis-aligned):
      - Data qubits: (u, v) = (x + y, y - x) for x, y in 0..d-1, centered at (0, 0).
      - Interior ancillas: at (x+0.5, y+0.5) -> (u, v) = (x+y+1, y-x).
      - Boundary weight-2 ancillas on all 4 edges (checkerboard parity).
    Every data-ancilla edge has length 1.0 along global x or y!
    """
    assert d >= 3 and d % 2 == 1
    c0 = 0.5 * (d - 1)
    # Use integer grid coordinates (ix, iy) where data qubits sit at even/even-parity sites
    # Standard axis-aligned rotated surface code coordinates:
    #   Data:    x in 0..d-1, y in 0..d-1 -> u = x + y - (d-1), v = y - x
    #   Ancilla: half-integer (x+0.5, y+0.5) -> u = x + y + 1 - (d-1), v = y - x
    # Notice adjacent data & ancilla differ by (+-1, 0) or (0, +-1) in (u, v)!
    qubits = {}
    data_xy = {}
    for x in range(d):
        for y in range(d):
            u = x + y - (d - 1)
            v = y - x
            nm = f'D{x * d + y + 1}'
            qubits[nm] = dict(role='data', i=u, j=v)
            data_xy[(x, y)] = nm

    anc_idx = {'X': 0, 'Z': 0}
    # Interior plaquettes: (x+0.5, y+0.5) for x in 0..d-2, y in 0..d-2
    for x in range(d - 1):
        for y in range(d - 1):
            role = 'X' if (x + y) % 2 == 0 else 'Z'
            anc_idx[role] += 1
            u = x + y + 1 - (d - 1)
            v = y - x
            qubits[f'{role}{anc_idx[role]}'] = dict(role=role, i=u, j=v)

    # Boundary weight-2 ancillas
    # Top/bottom (y = -1 and y = d-1) -> X or Z alternating
    for x in range(d - 1):
        if x % 2 == 1:  # y = -1 (bottom-left boundary)
            anc_idx['X'] += 1
            qubits[f'X{anc_idx["X"]}'] = dict(role='X', i=x - (d - 1), j=-1 - x)
        if (x + d - 1) % 2 == 0:  # y = d-1 (top-right boundary)
            anc_idx['X'] += 1
            qubits[f'X{anc_idx["X"]}'] = dict(role='X', i=x + d - (d - 1), j=(d - 1) - x)
    # Left/right (x = -1 and x = d-1)
    for y in range(d - 1):
        if y % 2 == 0:  # x = -1 (top-left boundary)
            anc_idx['Z'] += 1
            qubits[f'Z{anc_idx["Z"]}'] = dict(role='Z', i=y - (d - 1), j=y + 1)
        if (y + d - 1) % 2 == 1:  # x = d-1 (bottom-right boundary)
            anc_idx['Z'] += 1
            qubits[f'Z{anc_idx["Z"]}'] = dict(role='Z', i=(d - 1) + y + 1 - (d - 1), j=y - (d - 1))

    # Edges: every nearest-neighbor (|di| + |dj| == 1) between data and ancilla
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
                    edges.append((nm, nb))
    return qubits, edges


def _assign_side(x: float, y: float) -> str:
    if abs(x) >= abs(y):
        return 'E' if x >= 0 else 'W'
    return 'N' if y >= 0 else 'S'


def build_and_route_surface_d(d: int, die_mm: float, pitch_mm: float, grid_h: float = 0.08):
    """Build rotated distance-d surface code, route all control lines with FastOctiGrid, export GDS & PNG."""
    t_total = time.perf_counter()
    qubits, edges = rotated_surface_code_graph(d)
    n_q, n_tc = len(qubits), len(edges)
    n_ctl = n_q + n_tc
    die_half = 0.5 * die_mm
    print(f'\n=== Surface d={d}: {n_q} qubits, {n_tc} couplers, {n_ctl} control lines | '
          f'die={die_mm:.0f}x{die_mm:.0f} mm, pitch={pitch_mm:.2f} mm, h={grid_h:.3f} mm ===', flush=True)

    # 1. Perimeter launch pads (sized to fit cleanly with >= 0.48 mm pitch)
    side_counts = {'N': 0, 'S': 0, 'E': 0, 'W': 0}
    raw_nets = []
    # Qubit XY pins: 45-deg outward diagonal cleanly outside the adjacent 0/90-deg coupler neck buffers
    r_xy = 0.36
    for qn, qi in qubits.items():
        qx, qy = qi['i'] * pitch_mm, qi['j'] * pitch_mm
        sx = 1.0 if qx >= 0 else -1.0
        sy = 1.0 if qy >= 0 else -1.0
        px = qx + sx * r_xy * 0.7071
        py = qy + sy * r_xy * 0.7071
        d_s = dir_index((sx, sy))
        side = _assign_side(qx + 0.01 * sx, qy + 0.01 * sy)
        side_counts[side] += 1
        raw_nets.append(dict(
            name=f'xy_{qn}', key=f'xy_{qn}', kind='xy', side=side,
            start_xy=(px, py), d_s=d_s, sort_key=px if side in ('N', 'S') else py,
        ))

    # Coupler flux pins: perpendicular outward from coupler hub (offset 0.18 mm from hub center)
    coupler_info = []
    for na, nb in edges:
        qa, qb = qubits[na], qubits[nb]
        xm = 0.5 * (qa['i'] + qb['i']) * pitch_mm
        ym = 0.5 * (qa['j'] + qb['j']) * pitch_mm
        is_horiz = (qa['j'] == qb['j'])
        if is_horiz:
            # Necks along x -> flux exits +-y (outward)
            dy = 1.0 if ym >= 0 else -1.0
            ori = 180.0 if dy > 0 else 0.0
            px, py, d_s = xm, ym + dy * 0.22, (2 if dy > 0 else 6)
        else:
            # Necks along y -> flux exits +-x (outward)
            dx = 1.0 if xm >= 0 else -1.0
            ori = 270.0 if dx < 0 else 90.0
            px, py, d_s = xm + dx * 0.22, ym, (0 if dx > 0 else 4)
        side = _assign_side(px, py)
        side_counts[side] += 1
        coupler_info.append((f'TC_{na}_{nb}', xm, ym, is_horiz, ori))
        raw_nets.append(dict(
            name=f'fl_TC_{na}_{nb}', key=f'fl_TC_{na}_{nb}', kind='flux', side=side,
            start_xy=(px, py), d_s=d_s, sort_key=px if side in ('N', 'S') else py,
        ))

    # Allocate perimeter pads (max side count + 4 spare pads per side for relocation!)
    n_pads_per_side = max(side_counts.values()) + 4
    pad_span = die_half - 1.8
    pad_edge = die_half - 0.65
    coords = np.linspace(-pad_span, +pad_span, n_pads_per_side)
    pad_pitch = float(coords[1] - coords[0])
    print(f'  Perimeter pads: {n_pads_per_side}/side (pitch={pad_pitch:.3f} mm), side loads={side_counts}', flush=True)

    pad_pools_by_side = {
        'N': [((float(x), +pad_edge - 0.35), 2, f'LP_N{k:02d}') for k, x in enumerate(coords)],
        'S': [((float(x), -pad_edge + 0.35), 6, f'LP_S{k:02d}') for k, x in enumerate(coords)],
        'E': [((+pad_edge - 0.35, float(y)), 0, f'LP_E{k:02d}') for k, y in enumerate(coords)],
        'W': [((-pad_edge + 0.35, float(y)), 4, f'LP_W{k:02d}') for k, y in enumerate(coords)],
    }

    # Monotonic initial pad assignment per side
    by_side = {s: [] for s in ('N', 'S', 'E', 'W')}
    for rn in raw_nets:
        by_side[rn['side']].append(rn)
    nets = []
    for side, items in by_side.items():
        items.sort(key=lambda it: it['sort_key'])
        pool = pad_pools_by_side[side]
        n_it = len(items)
        idxs = [int(round(k * (len(pool) - 1) / max(1, n_it - 1))) for k in range(n_it)]
        for it, pi in zip(items, idxs):
            nets.append(dict(
                name=it['name'], key=it['key'], side=side,
                prefix=[it['start_xy']], d_s=it['d_s'], fixed_goal=pool[pi],
            ))

    # 2. Populate FastOctiGrid (qubit pockets + coupler hubs as HARD; coupler necks as 90-deg passable CPW!)
    t_grid = time.perf_counter()
    r_hard = 0.19   # enforces >= 180 um CPW clearance
    r_soft = 0.25
    grid = FastOctiGrid(-die_half, die_half, -die_half, die_half, h=grid_h)
    grid.add_static_rect_outside(-pad_edge + 0.30, pad_edge - 0.30, -pad_edge + 0.30, pad_edge - 0.30)

    # Hard obstacles: circular qubit pockets (r = 0.186 + 0.065 = 0.25 mm) & coupler hubs (0.24x0.21 + 0.065)
    for qi in qubits.values():
        qx, qy = qi['i'] * pitch_mm, qi['j'] * pitch_mm
        grid.add_static_hard(Point(qx, qy).buffer(0.24, resolution=12))
    for _nm, xm, ym, is_horiz, _ori in coupler_info:
        hx, hy = (0.16, 0.15) if is_horiz else (0.15, 0.16)
        grid.add_static_hard(box(xm - hx, ym - hy, xm + hx, ym + hy))
        # Coupler 10/6 um CPW necks: 90-deg crossable! (no manual SPAN_* needed!)
        half_span = 0.5 * pitch_mm - 0.22
        if is_horiz:
            grid.add_static_line([(xm - half_span, ym), (xm - 0.12, ym)], radius=r_hard, soft_radius=r_soft)
            grid.add_static_line([(xm + 0.12, ym), (xm + half_span, ym)], radius=r_hard, soft_radius=r_soft)
        else:
            grid.add_static_line([(xm, ym - half_span), (xm, ym - 0.12)], radius=r_hard, soft_radius=r_soft)
            grid.add_static_line([(xm, ym + 0.12), (xm, ym + half_span)], radius=r_hard, soft_radius=r_soft)

    # Reserve short start-pin corridors (owned by each net so others don't park on its pin)
    for n in nets:
        p0 = n['prefix'][0]
        d_res = n['d_s']
        L_res = 0.22 if d_res % 2 == 0 else 0.12
        nrm = math.hypot(DX[d_res], DY[d_res])
        p1 = (p0[0] + L_res * DX[d_res] / nrm, p0[1] + L_res * DY[d_res] / nrm)
        grid.add_static_line([p0, p1], radius=r_hard, soft_radius=r_soft, owner=n['key'])
    print(f'  Grid built ({grid.nx}x{grid.ny}) in {time.perf_counter() - t_grid:.2f} s', flush=True)

    # 3. Route ALL nets (innermost first, strict A* + targeted rip-up)
    t_route = time.perf_counter()
    ordered = sorted(nets, key=lambda n: math.hypot(*n['prefix'][0]))
    by_key = {n['key']: n for n in ordered}
    assigned_goal = {n['name']: n['fixed_goal'] for n in ordered}
    routed_poly: dict[str, list[tuple[float, float]]] = {}
    queue = list(ordered)
    rounds = {n['name']: 0 for n in ordered}
    rip_count = 0
    failed = []

    while queue:
        n = queue.pop(0)
        try:
            poly, _ = grid.route(
                n['key'], n['prefix'][0], n['d_s'], [assigned_goal[n['name']]],
                cross_pen=2.2, turn45=0.18, max_expand=250_000,
            )
            grid.set_dynamic_line(n['key'], poly, radius=r_hard, soft_radius=r_soft)
            routed_poly[n['name']] = poly
            continue
        except RouteFailed as exc:
            err = str(exc)
        rounds[n['name']] += 1
        if rounds[n['name']] > 5:
            failed.append((n['name'], err))
            continue
        rip_keys = grid.blockers_near([n['prefix'][0], assigned_goal[n['name']][0]], n['key'], radius=0.95)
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
    print(f'  Routed {len(routed_poly)}/{len(nets)} nets in {dt_route:.2f} s (rip-ups={rip_count}, failed={len(failed)})', flush=True)
    if failed:
        print('  FAILED SAMPLE:', failed[:5], flush=True)

    # 4. Count exact 90-deg crossings (control-control + control-neck) & verify 0 oblique (<85 deg)
    neck_polys = []
    for _nm, xm, ym, is_horiz, _ori in coupler_info:
        hs = 0.5 * pitch_mm - 0.22
        if is_horiz:
            neck_polys += [[(xm - hs, ym), (xm - 0.12, ym)], [(xm + 0.12, ym), (xm + hs, ym)]]
        else:
            neck_polys += [[(xm, ym - hs), (xm, ym - 0.12)], [(xm, ym + 0.12), (xm, ym + hs)]]

    all_lines = list(routed_poly.values()) + neck_polys
    cross_pts = []
    oblique = 0
    for i in range(len(routed_poly)):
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
                        cross_pts.append((cx, cy))

    # 5. Export KLayout-ready GDS (L1: metal/traces, L20: crossover bridges, L50: JJs)
    lib = gdstk.Library(unit=1e-6, precision=1e-9)
    top = lib.new_cell(f'SURFACE_D{d}_{n_q}Q_{n_tc}TC')
    um = 1000.0
    # Die outline on L99
    top.add(gdstk.rectangle((-die_half * um, -die_half * um), (die_half * um, die_half * um), layer=99))
    # Qubits (circular island Ø280 um on L1)
    for qi in qubits.values():
        qx, qy = qi['i'] * pitch_mm * um, qi['j'] * pitch_mm * um
        top.add(gdstk.ellipse((qx, qy), 140.0, tolerance=2.0, layer=1))
    # Coupler hubs + necks on L1
    for _nm, xm, ym, is_horiz, _ori in coupler_info:
        hx, hy = (120.0, 105.0) if is_horiz else (105.0, 120.0)
        top.add(gdstk.rectangle((xm * um - hx, ym * um - hy), (xm * um + hx, ym * um + hy), layer=1))
        hs = (0.5 * pitch_mm - 0.16) * um
        pts = [(xm * um - hs, ym * um), (xm * um + hs, ym * um)] if is_horiz else [(xm * um, ym * um - hs), (xm * um, ym * um + hs)]
        top.add(gdstk.FlexPath(pts, 10.0, layer=1))
    # Perimeter pads on L1
    for side, pool in pad_pools_by_side.items():
        for (px, py), _de, _pid in pool:
            pw, ph = (110.0, 140.0) if side in ('N', 'S') else (140.0, 110.0)
            top.add(gdstk.rectangle((px * um - pw, py * um - ph), (px * um + pw, py * um + ph), layer=1))
    # Routed control CPWs on L1
    for poly in routed_poly.values():
        top.add(gdstk.FlexPath([(x * um, y * um) for x, y in poly], 10.0, bend_radius=45.0, layer=1))
    # Crossover airbridges on L20 (45x10 um)
    for cx, cy in cross_pts:
        top.add(gdstk.rectangle((cx * um - 22.5, cy * um - 22.5), (cx * um + 22.5, cy * um + 22.5), layer=20))

    gds_path = DESIGN / 'gds' / f'Surface_d{d}_{n_q}Q_{n_tc}TC_{int(die_mm)}mm.gds'
    gds_path.parent.mkdir(parents=True, exist_ok=True)
    lib.write_gds(str(gds_path))

    # 6. Render overview PNG
    fig, ax = plt.subplots(figsize=(10.0, 10.0), dpi=170)
    ax.set_facecolor('#f8fafc')
    # Draw qubits & couplers
    for qi in qubits.values():
        ax.add_patch(plt.Circle((qi['i'] * pitch_mm, qi['j'] * pitch_mm), 0.14, fc='#2563eb', ec='#1e3a8a', lw=0.6, zorder=4))
    for _nm, xm, ym, is_horiz, _ori in coupler_info:
        hs = 0.5 * pitch_mm - 0.16
        if is_horiz:
            ax.plot([xm - hs, xm + hs], [ym, ym], color='#64748b', lw=0.9, zorder=2)
        else:
            ax.plot([xm, xm], [ym - hs, ym + hs], color='#64748b', lw=0.9, zorder=2)
        ax.plot(xm, ym, 's', color='#0f766e', ms=3.2, zorder=3)
    # Draw routed control lines
    for nm, poly in routed_poly.items():
        xs, ys = [p[0] for p in poly], [p[1] for p in poly]
        col = '#475569' if nm.startswith('fl_') else '#0284c7'
        ax.plot(xs, ys, color=col, lw=0.65, alpha=0.88, zorder=3)
    # Draw L20 crossovers
    if cross_pts:
        cxs, cys = [p[0] for p in cross_pts], [p[1] for p in cross_pts]
        ax.scatter(cxs, cys, s=12, c='#ef4444', edgecolors='#991b1b', lw=0.35, zorder=5, label=f'90-deg L20 Crossovers ({len(cross_pts)})')
    # Draw pads
    for pool in pad_pools_by_side.values():
        pxs, pys = [g[0][0] for g in pool], [g[0][1] for g in pool]
        ax.scatter(pxs, pys, s=10, marker='s', c='#1e293b', zorder=4)
    ax.set(xlim=(-die_half, die_half), ylim=(-die_half, die_half), aspect='equal')
    ax.set_xlabel('x (mm)', fontsize=10)
    ax.set_ylabel('y (mm)', fontsize=10)
    ax.set_title(
        f'Rotated Surface Code d={d} ({n_q}Q + {n_tc}TC = {n_ctl} control lines) | '
        f'{die_mm:.0f}x{die_mm:.0f} mm die, pitch={pitch_mm:.1f} mm\n'
        f'Routed={len(routed_poly)}/{n_ctl}, L20 crossovers={len(cross_pts)} ({len(cross_pts)/max(1,len(routed_poly)):.2f}/line), '
        f'oblique={oblique}, time={dt_route:.1f}s',
        fontsize=10.5, weight='bold',
    )
    ax.legend(loc='upper right', fontsize=9, framealpha=0.92)
    fig.tight_layout()
    png_path = DESIGN / 'fig' / f'surface_d{d}_{n_q}Q.png'
    png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(png_path), dpi=170, facecolor='white')
    plt.close(fig)

    summary = dict(
        d=d, qubits=n_q, couplers=n_tc, control_lines=n_ctl, routed=len(routed_poly),
        failed=len(failed), die_mm=die_mm, pitch_mm=pitch_mm, pad_pitch_mm=round(pad_pitch, 3),
        l20_crossovers=len(cross_pts), l20_per_line=round(len(cross_pts) / max(1, len(routed_poly)), 2),
        oblique=oblique, route_time_s=round(dt_route, 2), total_time_s=round(time.perf_counter() - t_total, 2),
        gds=str(gds_path), png=str(png_path),
    )
    print('  SUMMARY:', {k: v for k, v in summary.items() if k not in ('gds', 'png')}, flush=True)
    return summary


def main():
    r5 = build_and_route_surface_d(d=5, die_mm=30.0, pitch_mm=2.2, grid_h=0.075)
    r7 = build_and_route_surface_d(d=7, die_mm=48.0, pitch_mm=2.6, grid_h=0.09)
    print('\n================ SCALING BENCHMARK ================')
    for r in (r5, r7):
        print(f"d={r['d']} | {r['qubits']:2d}Q + {r['couplers']:3d}TC = {r['control_lines']:3d} lines | "
              f"die={r['die_mm']:.0f}x{r['die_mm']:.0f} mm (pitch {r['pitch_mm']:.1f} mm) | "
              f"routed={r['routed']}/{r['control_lines']} | L20={r['l20_crossovers']} ({r['l20_per_line']}/line) | "
              f"oblique={r['oblique']} | route_time={r['route_time_s']}s")


if __name__ == '__main__':
    main()
