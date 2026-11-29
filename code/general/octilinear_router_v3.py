# -*- coding: utf-8 -*-
"""Octilinear CPW Router v3 — Layered Grid + PathFinder + Monotonic Crossing-Reduction Pass.

General, design-agnostic CPW router (`code/general/octilinear_router_v3.py`) that leaves both
`octilinear_router.py` (v1) and `octilinear_router_v2.py` (v2) untouched for side-by-side review.

Improvements in v3 over v2:
  1. Higher base crossing penalty (`cross_pen=2.8`) during initial PathFinder routing so nets
     naturally steer around multi-line bundles instead of punching straight through them.
  2. Monotonic Crossing-Reduction Post-Pass (`minimize_crossings=True`):
     - After PathFinder converges with zero illegal overlaps, counts exact geometric crossings
       of every routed net against all fixed and dynamic routes.
     - Iteratively re-routes the highest-crossing nets strictly (`allow_congestion=False`) with
       an elevated crossing penalty (`opt_cross_pen=5.5`).
     - Accepts a new route ONLY if it strictly reduces crossing count (or keeps equal crossings
       while shortening wirelength), guaranteeing monotonic improvement with zero new conflicts.
"""
from __future__ import annotations

import math

from octilinear_router_v2 import (
    DX, DY, LayeredOctiGrid, RouteFailed, dir_index, polyline_ok,
)


def _seg_intersect(a0, a1, b0, b1, eps: float = 1e-9) -> bool:
    """True iff open segments (a0, a1) and (b0, b1) properly cross."""
    ax, ay = a1[0] - a0[0], a1[1] - a0[1]
    bx, by = b1[0] - b0[0], b1[1] - b0[1]
    den = ax * by - ay * bx
    if abs(den) < eps:
        return False
    dx, dy = b0[0] - a0[0], b0[1] - a0[1]
    t = (dx * by - dy * bx) / den
    u = (dx * ay - dy * ax) / den
    return (eps < t < 1.0 - eps) and (eps < u < 1.0 - eps)


def _poly_bbox(poly):
    xs = [p[0] for p in poly]
    ys = [p[1] for p in poly]
    return (min(xs), min(ys), max(xs), max(ys))


def _poly_length(poly) -> float:
    return sum(math.hypot(poly[k + 1][0] - poly[k][0], poly[k + 1][1] - poly[k][1])
               for k in range(len(poly) - 1))


def _count_crossings(poly, other_polys_with_bb) -> int:
    """Count exact geometric crossings between `poly` and a list of `(other_poly, bbox)`."""
    x0, y0, x1, y1 = _poly_bbox(poly)
    total = 0
    for op, (ox0, oy0, ox1, oy1) in other_polys_with_bb:
        if x1 < ox0 or ox1 < x0 or y1 < oy0 or oy1 < y0:
            continue
        for i in range(len(poly) - 1):
            a0, a1 = poly[i], poly[i + 1]
            for j in range(len(op) - 1):
                if _seg_intersect(a0, a1, op[j], op[j + 1]):
                    total += 1
    return total


def solve_control_nets_v3(
    grid: LayeredOctiGrid,
    nets: list[dict],
    pad_pools_by_side: dict[str, list[tuple[tuple[float, float], int, str]]],
    *,
    fixed_polys: list[list[tuple[float, float]]] = (),
    r_hard: float = 0.19,
    r_soft: float = 0.25,
    base_cross_pen: float = 1.8,
    opt_cross_pen: float = 4.5,
    auto_assign_pads: bool = False,
    max_pf_iters: int = 10,
    opt_rounds: int = 3,
    max_opt_nets: int = 20,
) -> tuple[dict[str, list[tuple[float, float]]], dict[str, str]]:
    """Route all control nets with PathFinder + Monotonic Crossing-Reduction Post-Pass."""
    ordered = sorted(nets, key=lambda n: math.hypot(*n['prefix'][-1]))
    free_pads = {side: list(pool) for side, pool in pad_pools_by_side.items()}
    pad_idx_map = {side: {g[2]: idx for idx, g in enumerate(pool)} for side, pool in pad_pools_by_side.items()}
    assigned_goal: dict[str, tuple[tuple[float, float], int, str]] = {}
    routed_poly: dict[str, list[tuple[float, float]]] = {}

    # ---------------- Stage 1: Initial routing + PathFinder congestion resolution ----------------
    for n in ordered:
        grid.remove_dynamic(f'res:{n["key"]}')
        if auto_assign_pads and 'fixed_goal' in n:
            nom_idx = pad_idx_map[n['side']][n['fixed_goal'][2]]
            window_goals = [g for g in free_pads[n['side']]
                            if abs(pad_idx_map[n['side']][g[2]] - nom_idx) <= 1]
            goals = window_goals if window_goals else free_pads[n['side']]
        elif auto_assign_pads:
            goals = free_pads[n['side']]
        else:
            goals = [n['fixed_goal']]
        try:
            poly, gid = grid.route_multi_goal(
                n['key'], n['prefix'][-1], n['d_s'], goals,
                start_is_anchor=len(n['prefix']) >= 2, allow_congestion=False,
                cross_pen=base_cross_pen,
            )
        except RouteFailed:
            poly, gid = grid.route_multi_goal(
                n['key'], n['prefix'][-1], n['d_s'], goals,
                start_is_anchor=len(n['prefix']) >= 2, allow_congestion=True,
                cong_pen=6.0, cross_pen=base_cross_pen, h_weight=1.05,
            )
        chosen = next(g for g in goals if g[2] == gid)
        assigned_goal[n['name']] = chosen
        if auto_assign_pads:
            free_pads[n['side']] = [g for g in free_pads[n['side']] if g[2] != gid]
        grid.set_dynamic_line(n['key'], poly, radius=r_hard, soft_radius=r_soft)
        routed_poly[n['name']] = poly

    by_key = {n['key']: n for n in ordered}
    for it in range(max_pf_iters):
        bad_cells, conflicting = grid.illegal_overlap_cells()
        print(f'  [v3 PathFinder iter {it}] bad_cells={len(bad_cells)}, conflicting={len(conflicting)}', flush=True)
        if len(bad_cells) == 0:
            break
        grid.history[bad_cells] += 4.0 * (it + 1)
        cong_pen = 16.0 + 8.0 * it
        for key in sorted(conflicting):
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
                    cong_pen=cong_pen, cross_pen=base_cross_pen, h_weight=1.05, max_expand=800_000,
                )
            grid.set_dynamic_line(key, poly, radius=r_hard, soft_radius=r_soft)
            routed_poly[n['name']] = poly

    bad_cells, conflicting = grid.illegal_overlap_cells()
    if len(bad_cells) > 0:
        raise RouteFailed(f'v3 PathFinder did not converge after {max_pf_iters} iters; '
                          f'{len(bad_cells)} bad cells on {sorted(conflicting)}')

    # ---------------- Stage 2: Monotonic Crossing-Reduction Post-Pass ----------------
    # 2A. Pairwise same-side pad-swap untangling (Jordan Curve Theorem: two same-side nets that
    #     cross each other in the fanout can often be uncrossed completely by swapping their pads!)
    fixed_bb = [(p, _poly_bbox(p)) for p in fixed_polys]
    by_name = {n['name']: n for n in ordered}
    for rnd in range(opt_rounds):
        saved_swaps = 0
        # Find all pairs of same-side nets whose routed polylines currently cross each other
        names = [n['name'] for n in ordered]
        crossing_pairs = []
        for i in range(len(names)):
            na = by_name[names[i]]
            pa, bba = routed_poly[na['name']], _poly_bbox(routed_poly[na['name']])
            for j in range(i + 1, len(names)):
                nb = by_name[names[j]]
                if na['side'] != nb['side']:
                    continue
                pb, bbb = routed_poly[nb['name']], _poly_bbox(routed_poly[nb['name']])
                if _count_crossings(pa, [(pb, bbb)]) > 0:
                    crossing_pairs.append((na['name'], nb['name']))

        tried = set()
        for nm_a, nm_b in crossing_pairs:
            if nm_a in tried or nm_b in tried:
                continue
            na, nb = by_name[nm_a], by_name[nm_b]
            old_pa, old_pb = routed_poly[nm_a], routed_poly[nm_b]
            old_ga, old_gb = assigned_goal[nm_a], assigned_goal[nm_b]
            others = fixed_bb + [
                (routed_poly[k], _poly_bbox(routed_poly[k]))
                for k in routed_poly if k not in (nm_a, nm_b)
            ]
            old_c = (_count_crossings(old_pa, others)
                     + _count_crossings(old_pb, others)
                     + _count_crossings(old_pa, [(old_pb, _poly_bbox(old_pb))]))

            # Try swapping pads (old_gb -> na, old_ga -> nb) and re-routing both strictly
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
                if new_c < old_c:
                    routed_poly[nm_a], routed_poly[nm_b] = cand_pa, cand_pb
                    assigned_goal[nm_a], assigned_goal[nm_b] = old_gb, old_ga
                    grid.set_dynamic_line(nb['key'], cand_pb, radius=r_hard, soft_radius=r_soft)
                    saved_swaps += (old_c - new_c)
                    tried.add(nm_a)
                    tried.add(nm_b)
                    continue

            # Revert if failed or did not strictly reduce crossings
            grid.set_dynamic_line(na['key'], old_pa, radius=r_hard, soft_radius=r_soft)
            grid.set_dynamic_line(nb['key'], old_pb, radius=r_hard, soft_radius=r_soft)

        print(f'  [v3 Pad-Swap Untangling round {rnd + 1}] pairs={len(crossing_pairs)}, saved={saved_swaps} crossings', flush=True)
        if saved_swaps == 0:
            break

    # 2B. Single-net high-cross-penalty polish on remaining high-crossing nets
    dyn_bb = {nm: (routed_poly[nm], _poly_bbox(routed_poly[nm])) for nm in routed_poly}
    scores = []
    for n in ordered:
        nm = n['name']
        others = fixed_bb + [v for k, v in dyn_bb.items() if k != nm]
        c_cnt = _count_crossings(routed_poly[nm], others)
        if c_cnt >= 3:
            scores.append((c_cnt, nm, n))
    scores.sort(key=lambda x: -x[0])
    saved_single = 0
    for old_c, nm, n in scores[:max_opt_nets]:
        old_poly = routed_poly[nm]
        old_len = _poly_length(old_poly)
        others = fixed_bb + [(routed_poly[k], _poly_bbox(routed_poly[k])) for k in routed_poly if k != nm]
        grid.remove_dynamic(n['key'])
        try:
            cand_poly, _ = grid.route_multi_goal(
                n['key'], n['prefix'][-1], n['d_s'], [assigned_goal[nm]],
                start_is_anchor=len(n['prefix']) >= 2, allow_congestion=False,
                cross_pen=opt_cross_pen, turn45=0.10, max_expand=350_000,
            )
        except RouteFailed:
            grid.set_dynamic_line(n['key'], old_poly, radius=r_hard, soft_radius=r_soft)
            continue
        new_c = _count_crossings(cand_poly, others)
        new_len = _poly_length(cand_poly)
        if (new_c < old_c and new_len <= old_len + 6.0) or (new_c == old_c and new_len < old_len - 0.15):
            routed_poly[nm] = cand_poly
            grid.set_dynamic_line(n['key'], cand_poly, radius=r_hard, soft_radius=r_soft)
            saved_single += (old_c - new_c)
        else:
            grid.set_dynamic_line(n['key'], old_poly, radius=r_hard, soft_radius=r_soft)
    print(f'  [v3 Single-Net Polish] saved={saved_single} crossings', flush=True)

    anchors = {n['name']: n['prefix'][1:] + routed_poly[n['name']][1:-1] for n in nets}
    pads = {n['name']: assigned_goal[n['name']][2] for n in nets}
    return anchors, pads


def route_qiskit_metal_nets_v3(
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
    auto_assign_pads: bool = False,
    base_cross_pen: float = 1.8,
    opt_cross_pen: float = 4.5,
    opt_rounds: int = 3,
    max_pf_iters: int = 10,
) -> tuple[dict[str, list[tuple[float, float]]], dict[str, str]]:
    """Design-agnostic Qiskit Metal entry point for Router v3 (PathFinder + Crossing-Reduction)."""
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

    return solve_control_nets_v3(
        grid, net_specs, pad_pools_by_side or {},
        fixed_polys=fixed_only_polys,
        r_hard=r_hard, r_soft=r_soft,
        base_cross_pen=base_cross_pen, opt_cross_pen=opt_cross_pen,
        auto_assign_pads=auto_assign_pads, opt_rounds=opt_rounds,
        max_pf_iters=max_pf_iters,
    )
