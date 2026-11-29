# -*- coding: utf-8 -*-
"""Octilinear CPW Router v4 — Layered Grid + PathFinder + Free-Pad Relocation + Cross-Side Pad-Swap.

General, design-agnostic CPW router (`code/general/octilinear_router_v4.py`) that strictly preserves
the >= 180 um CPW clearance rule while minimizing crossover airbridges beyond v3. Leaves v1, v2,
and v3 untouched for side-by-side review.

Improvements in v4 over v3:
  1. Free-Pad Relocation (Same Side + Adjacent Sides):
     - Uses Multi-Goal A* to test moving high-crossing nets onto any currently unused launch pad
       on the same side or an adjacent side, accepting strictly fewer crossings.
  2. Same-Side AND Adjacent-Side Pairwise Pad-Swap Untangling:
     - Extends v3's same-side pad-swap to also untangle corner crossings between adjacent chip
       edges (e.g. N <-> W, N <-> E, S <-> W, S <-> E).
  3. Multi-round alternation until convergence:
     - Every accepted move runs with `allow_congestion=False` (strict clearance) and strictly
       reduces total geometric crossings.
"""
from __future__ import annotations

import math
import numpy as np

from octilinear_router_v2 import DX, DY, LayeredOctiGrid, RouteFailed, dir_index
from octilinear_router_v3 import _count_crossings, _poly_bbox, _poly_length

ADJACENT_SIDES = {
    'N': ('E', 'W'),
    'S': ('E', 'W'),
    'E': ('N', 'S'),
    'W': ('N', 'S'),
}


def solve_control_nets_v4(
    grid: LayeredOctiGrid,
    nets: list[dict],
    pad_pools_by_side: dict[str, list[tuple[tuple[float, float], int, str]]],
    *,
    fixed_polys: list[list[tuple[float, float]]] = (),
    r_hard: float = 0.19,
    r_soft: float = 0.25,
    base_cross_pen: float = 1.8,
    opt_cross_pen: float = 3.5,
    max_pf_iters: int = 20,
    opt_rounds: int = 3,
) -> tuple[dict[str, list[tuple[float, float]]], dict[str, str]]:
    """Route all control nets with PathFinder + Free-Pad Relocation + Same/Adjacent-Side Pad-Swap."""
    ordered = sorted(nets, key=lambda n: math.hypot(*n['prefix'][-1]))
    by_name = {n['name']: n for n in ordered}
    by_key = {n['key']: n for n in ordered}

    # Track pad -> side lookup and currently used pads
    all_pads: dict[str, tuple[tuple[float, float], int, str]] = {}
    pad_side: dict[str, str] = {}
    for side, pool in pad_pools_by_side.items():
        for g in pool:
            all_pads[g[2]] = g
            pad_side[g[2]] = side

    assigned_goal: dict[str, tuple[tuple[float, float], int, str]] = {}
    assigned_side: dict[str, str] = {}
    routed_poly: dict[str, list[tuple[float, float]]] = {}

    # ---------------- Stage 1: Initial routing + PathFinder congestion resolution ----------------
    for n in ordered:
        grid.remove_dynamic(f'res:{n["key"]}')
        g0 = n['fixed_goal']
        try:
            poly, _ = grid.route_multi_goal(
                n['key'], n['prefix'][-1], n['d_s'], [g0],
                start_is_anchor=len(n['prefix']) >= 2, allow_congestion=False,
                cross_pen=base_cross_pen,
            )
        except RouteFailed:
            poly, _ = grid.route_multi_goal(
                n['key'], n['prefix'][-1], n['d_s'], [g0],
                start_is_anchor=len(n['prefix']) >= 2, allow_congestion=True,
                cong_pen=6.0, cross_pen=base_cross_pen, h_weight=1.05,
            )
        assigned_goal[n['name']] = g0
        assigned_side[n['name']] = n['side']
        grid.set_dynamic_line(n['key'], poly, radius=r_hard, soft_radius=r_soft)
        routed_poly[n['name']] = poly

    for it in range(max_pf_iters):
        bad_cells, conflicting = grid.illegal_overlap_cells()
        print(f'  [v4 PathFinder iter {it}] bad_cells={len(bad_cells)}, conflicting={len(conflicting)}', flush=True)
        if len(bad_cells) == 0:
            break
        grid.history[bad_cells] = np.minimum(grid.history[bad_cells] + 2.5, 12.0)
        cong_pen = min(10.0, 5.0 + 1.0 * it)
        order = sorted(conflicting)
        if it % 2 == 1:
            order.reverse()
        # Break 2-net ping-pong only (removing 4 nets at once causes them to jump onto each other)
        if len(order) <= 2 and it >= 3:
            for key in order:
                grid.remove_dynamic(key)
        for key in order:
            n = by_key[key]
            grid.remove_dynamic(key)
            g_list = [assigned_goal[n['name']]]
            try:
                poly, _ = grid.route_multi_goal(
                    key, n['prefix'][-1], n['d_s'], g_list,
                    start_is_anchor=len(n['prefix']) >= 2, allow_congestion=False,
                    cross_pen=base_cross_pen, max_expand=500_000,
                )
            except RouteFailed:
                poly, _ = grid.route_multi_goal(
                    key, n['prefix'][-1], n['d_s'], g_list,
                    start_is_anchor=len(n['prefix']) >= 2, allow_congestion=True,
                    cong_pen=cong_pen, cross_pen=base_cross_pen, h_weight=1.15, max_expand=1_500_000,
                )
            grid.set_dynamic_line(key, poly, radius=r_hard, soft_radius=r_soft)
            routed_poly[n['name']] = poly

    bad_cells, conflicting = grid.illegal_overlap_cells()
    if len(bad_cells) > 0:
        raise RouteFailed(f'v4 PathFinder did not converge after {max_pf_iters} iters; '
                          f'{len(bad_cells)} bad cells on {sorted(conflicting)}')

    # ---------------- Stage 2: Alternating Free-Pad Relocation + Same/Adjacent-Side Pad-Swap ----------------
    fixed_bb = [(p, _poly_bbox(p)) for p in fixed_polys]
    names = [n['name'] for n in ordered]

    for rnd in range(opt_rounds):
        saved_reloc = 0
        saved_swaps = 0

        # 2A. Free-Pad Relocation (same side + adjacent sides) for high-crossing nets
        used_ids = {g[2] for g in assigned_goal.values()}
        free_by_side = {
            side: [g for g in pool if g[2] not in used_ids]
            for side, pool in pad_pools_by_side.items()
        }
        # Rank nets by crossing count descending
        net_cross = []
        for nm in names:
            others = fixed_bb + [(routed_poly[k], _poly_bbox(routed_poly[k])) for k in routed_poly if k != nm]
            cc = _count_crossings(routed_poly[nm], others)
            if cc >= 2:
                net_cross.append((cc, nm))
        net_cross.sort(key=lambda x: -x[0])

        for old_c, nm in net_cross:
            cur_side = assigned_side[nm]
            cand_sides = (cur_side,) + ADJACENT_SIDES.get(cur_side, ())
            cand_goals = [g for s in cand_sides for g in free_by_side.get(s, ())]
            if not cand_goals:
                continue
            n = by_name[nm]
            old_poly = routed_poly[nm]
            old_len = _poly_length(old_poly)
            old_g = assigned_goal[nm]
            others = fixed_bb + [(routed_poly[k], _poly_bbox(routed_poly[k])) for k in routed_poly if k != nm]
            grid.remove_dynamic(n['key'])
            try:
                cand_poly, new_gid = grid.route_multi_goal(
                    n['key'], n['prefix'][-1], n['d_s'], cand_goals,
                    start_is_anchor=len(n['prefix']) >= 2, allow_congestion=False,
                    cross_pen=opt_cross_pen, max_expand=350_000,
                )
            except RouteFailed:
                grid.set_dynamic_line(n['key'], old_poly, radius=r_hard, soft_radius=r_soft)
                continue
            new_c = _count_crossings(cand_poly, others)
            new_len = _poly_length(cand_poly)
            if new_c < old_c and new_len <= old_len + 6.0:
                new_g = all_pads[new_gid]
                new_side = pad_side[new_gid]
                routed_poly[nm] = cand_poly
                assigned_goal[nm] = new_g
                assigned_side[nm] = new_side
                grid.set_dynamic_line(n['key'], cand_poly, radius=r_hard, soft_radius=r_soft)
                # Update free pad pools
                free_by_side[new_side] = [g for g in free_by_side[new_side] if g[2] != new_gid]
                free_by_side[cur_side].append(old_g)
                saved_reloc += (old_c - new_c)
            else:
                grid.set_dynamic_line(n['key'], old_poly, radius=r_hard, soft_radius=r_soft)

        # 2B. Pairwise Pad-Swap Untangling (SAME side + ADJACENT sides!)
        crossing_pairs = []
        for i in range(len(names)):
            na_nm = names[i]
            sa = assigned_side[na_nm]
            pa, bba = routed_poly[na_nm], _poly_bbox(routed_poly[na_nm])
            for j in range(i + 1, len(names)):
                nb_nm = names[j]
                sb = assigned_side[nb_nm]
                if sb != sa and sb not in ADJACENT_SIDES.get(sa, ()):
                    continue
                pb, bbb = routed_poly[nb_nm], _poly_bbox(routed_poly[nb_nm])
                if _count_crossings(pa, [(pb, bbb)]) > 0:
                    # Prefer same-side swaps first, then adjacent-side corner swaps
                    crossing_pairs.append((0 if sa == sb else 1, na_nm, nb_nm))
        crossing_pairs.sort(key=lambda x: x[0])

        tried = set()
        for _, nm_a, nm_b in crossing_pairs:
            if nm_a in tried or nm_b in tried:
                continue
            na, nb = by_name[nm_a], by_name[nm_b]
            old_pa, old_pb = routed_poly[nm_a], routed_poly[nm_b]
            old_ga, old_gb = assigned_goal[nm_a], assigned_goal[nm_b]
            old_sa, old_sb = assigned_side[nm_a], assigned_side[nm_b]
            others = fixed_bb + [
                (routed_poly[k], _poly_bbox(routed_poly[k]))
                for k in routed_poly if k not in (nm_a, nm_b)
            ]
            old_c = (_count_crossings(old_pa, others)
                     + _count_crossings(old_pb, others)
                     + _count_crossings(old_pa, [(old_pb, _poly_bbox(old_pb))]))
            old_len = _poly_length(old_pa) + _poly_length(old_pb)

            grid.remove_dynamic(na['key'])
            grid.remove_dynamic(nb['key'])
            ok = False
            try:
                cand_pa, _ = grid.route_multi_goal(
                    na['key'], na['prefix'][-1], na['d_s'], [old_gb],
                    start_is_anchor=len(na['prefix']) >= 2, allow_congestion=False,
                    cross_pen=base_cross_pen, max_expand=350_000,
                )
                grid.set_dynamic_line(na['key'], cand_pa, radius=r_hard, soft_radius=r_soft)
                cand_pb, _ = grid.route_multi_goal(
                    nb['key'], nb['prefix'][-1], nb['d_s'], [old_ga],
                    start_is_anchor=len(nb['prefix']) >= 2, allow_congestion=False,
                    cross_pen=base_cross_pen, max_expand=350_000,
                )
                ok = True
            except RouteFailed:
                ok = False

            if ok:
                new_c = (_count_crossings(cand_pa, others)
                         + _count_crossings(cand_pb, others)
                         + _count_crossings(cand_pa, [(cand_pb, _poly_bbox(cand_pb))]))
                new_len = _poly_length(cand_pa) + _poly_length(cand_pb)
                if new_c < old_c and new_len <= old_len + 8.0:
                    routed_poly[nm_a], routed_poly[nm_b] = cand_pa, cand_pb
                    assigned_goal[nm_a], assigned_goal[nm_b] = old_gb, old_ga
                    assigned_side[nm_a], assigned_side[nm_b] = old_sb, old_sa
                    grid.set_dynamic_line(nb['key'], cand_pb, radius=r_hard, soft_radius=r_soft)
                    saved_swaps += (old_c - new_c)
                    tried.add(nm_a)
                    tried.add(nm_b)
                    continue

            grid.set_dynamic_line(na['key'], old_pa, radius=r_hard, soft_radius=r_soft)
            grid.set_dynamic_line(nb['key'], old_pb, radius=r_hard, soft_radius=r_soft)

        print(f'  [v4 Opt round {rnd + 1}] reloc_saved={saved_reloc}, swap_saved={saved_swaps} '
              f'(checked {len(crossing_pairs)} pairs)', flush=True)
        if saved_reloc + saved_swaps == 0:
            break

    anchors = {n['name']: n['prefix'][1:] + routed_poly[n['name']][1:-1] for n in nets}
    pads = {n['name']: assigned_goal[n['name']][2] for n in nets}
    return anchors, pads


def route_qiskit_metal_nets_v4(
    design,
    net_specs: list[dict],
    *,
    die_bounds: tuple[float, float, float, float] | None = None,
    fixed_polylines: list[tuple[list[tuple[float, float]], str | None]] = (),
    fixed_hard_geoms: list = (),
    pad_pools_by_side: dict[str, list[tuple[tuple[float, float], int, str]]] | None = None,
    h: float = 0.05,
    d_min: float = 0.18,
    d_pref: float = 0.25,
    comp_buffer: float = 0.065,
    die_margin_box: tuple[float, float, float, float] | None = None,
    base_cross_pen: float = 1.8,
    opt_cross_pen: float = 3.5,
    opt_rounds: int = 3,
    max_pf_iters: int = 20,
    **_unused,
) -> tuple[dict[str, list[tuple[float, float]]], dict[str, str]]:
    """Design-agnostic Qiskit Metal entry point for Router v4 (strict >= 180 um clearance)."""
    from shapely.ops import unary_union

    if die_bounds is None:
        sz = design.chips.main.size
        sx = float(design.parse_value(sz.size_x))
        sy = float(design.parse_value(sz.size_y))
        cx = float(design.parse_value(sz.get('center_x', '0mm')))
        cy = float(design.parse_value(sz.get('center_y', '0mm')))
        die_bounds = (cx - 0.5 * sx, cx + 0.5 * sx, cy - 0.5 * sy, cy + 0.5 * sy)

    r_hard = d_min + 0.01
    r_soft = d_pref + 0.01
    grid = LayeredOctiGrid(*die_bounds, h=h)

    id_to_name = {c.id: n for n, c in design.components.items()}
    geoms: dict[str, list] = {}
    for tbl in ('poly', 'path', 'junction'):
        if tbl not in design.qgeometry.tables:
            continue
        for row in design.qgeometry.tables[tbl].itertuples():
            if int(row.layer) != 1:
                continue
            nm = id_to_name.get(row.component, '')
            g = row.geometry
            if tbl == 'path':
                g = g.buffer(max(float(row.width), 0.0) / 2.0 + 0.006)
            geoms.setdefault(nm, []).append(g)
    for gl in geoms.values():
        grid.add_static_hard(unary_union(gl).buffer(comp_buffer))

    if die_margin_box is not None:
        grid.add_static_rect_outside(*die_margin_box)

    fixed_only_polys = []
    for poly, own in fixed_polylines:
        grid.add_static_line(poly, radius=r_hard, soft_radius=r_soft, owner=own)
        fixed_only_polys.append(poly)
    for hg in fixed_hard_geoms:
        grid.add_static_hard(hg)

    for n in net_specs:
        p_last = n['prefix'][-1]
        d_res = n['d_s']
        L_res = 0.25 if d_res % 2 == 0 else 0.14
        nrm = math.hypot(DX[d_res], DY[d_res])
        stub = (p_last[0] + L_res * DX[d_res] / nrm, p_last[1] + L_res * DY[d_res] / nrm)
        grid.set_dynamic_line(f'res:{n["key"]}', n['prefix'] + [stub], radius=r_hard, soft_radius=r_soft)

    return solve_control_nets_v4(
        grid, net_specs, pad_pools_by_side or {},
        fixed_polys=fixed_only_polys,
        r_hard=r_hard, r_soft=r_soft,
        base_cross_pen=base_cross_pen, opt_cross_pen=opt_cross_pen,
        opt_rounds=opt_rounds, max_pf_iters=max_pf_iters,
    )
