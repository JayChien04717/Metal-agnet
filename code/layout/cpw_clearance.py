# -*- coding: utf-8 -*-
"""CPW centerline clearance / crossing checker (skill/airbridge.md §1, §3, §4a).

All coordinates in mm. A "net" is a list of polylines plus a priority
(0 = readout / Purcell, >= 1 = control).
"""
from __future__ import annotations

import math

from shapely.geometry import LineString, MultiLineString, Point
from shapely.ops import nearest_points, unary_union


def _seg_records(net_polys):
    """Precompute `(x0, y0, x1, y1, dx, dy, angle_rad, bbox)` for non-degenerate segments."""
    recs = []
    for poly in net_polys:
        for k in range(len(poly) - 1):
            x0, y0 = float(poly[k][0]), float(poly[k][1])
            x1, y1 = float(poly[k + 1][0]), float(poly[k + 1][1])
            dx, dy = x1 - x0, y1 - y0
            if math.hypot(dx, dy) > 1e-6:
                recs.append((x0, y0, x1, y1, dx, dy, math.atan2(dy, dx),
                             min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)))
    return recs


def crossings(net_a, net_b, min_angle_parallel=15.0, eps=1e-9):
    """Return [(x, y, angle_deg)] of transverse crossings between two nets without per-segment Shapely allocs."""
    ra = _seg_records(net_a)
    rb = _seg_records(net_b)
    if not ra or not rb:
        return []
    out = []
    for ax0, ay0, _, _, adx, ady, ang_a, alo_x, alo_y, ahi_x, ahi_y in ra:
        for bx0, by0, _, _, bdx, bdy, ang_b, blo_x, blo_y, bhi_x, bhi_y in rb:
            if ahi_x + eps < blo_x or bhi_x + eps < alo_x or ahi_y + eps < blo_y or bhi_y + eps < alo_y:
                continue
            den = adx * bdy - ady * bdx
            if abs(den) < eps:
                continue
            rx, ry = bx0 - ax0, by0 - ay0
            t = (rx * bdy - ry * bdx) / den
            u = (rx * ady - ry * adx) / den
            if -eps <= t <= 1.0 + eps and -eps <= u <= 1.0 + eps:
                d = abs((math.degrees(ang_a - ang_b) + 90.0) % 180.0 - 90.0)
                if d >= min_angle_parallel:
                    out.append((ax0 + t * adx, ay0 + t * ady, d))
    ded = []
    for c in out:
        if not any(math.hypot(c[0] - e[0], c[1] - e[1]) < 1e-4 for e in ded):
            ded.append(c)
    return ded


def _bridge_pairs(nets, geoms, bridges, pin_tol=None, under_tol=None, cpw_width_mm=0.010, cpw_gap_mm=0.006):
    if pin_tol is None:
        pin_tol = max(0.045, 2.0 * (cpw_width_mm + 2.0 * cpw_gap_mm))
    if under_tol is None:
        under_tol = max(0.006, 0.5 * cpw_width_mm)
    out = []
    for bx, by in bridges:
        c = Point(bx, by)
        over = [n for n in nets if any(math.hypot(p[i][0] - bx, p[i][1] - by) < pin_tol
                                       for p in nets[n]['polys'] for i in (0, -1))]
        under = [n for n in nets if n not in over and geoms[n].distance(c) < under_tol]
        for a in over:
            for b in under:
                out.append((bx, by, a, b))
    return out


def _skip_priority0_pair(nets, na, nb, check_priority0_pairs):
    """Return True if a priority-0 / priority-0 pair should be exempted."""
    if nets[na]['priority'] != 0 or nets[nb]['priority'] != 0:
        return False
    ch_a = nets[na].get('channel')
    ch_b = nets[nb].get('channel')
    if ch_a is not None and ch_b is not None:
        return ch_a == ch_b
    return not check_priority0_pairs


def clearance_violations(nets, d_min=0.18, min_cross_deg=85.0, skip_pairs=None, connected=None,
                         bridges=None, check_priority0_pairs=False, cpw_width_mm=0.010, cpw_gap_mm=0.006):
    """Return sorted list of `(dist_um, name_a, name_b, x, y)` violating `d_min` (mm).

    Priority-0 (readout/Purcell) pairs belonging to *different* channels are always checked when
    both nets carry a ``channel`` tag. Pass ``check_priority0_pairs=True`` to also check untagged
    priority-0 pairs (exempt intentional intra-channel pairs via ``skip_pairs``).
    """
    skip_pairs = skip_pairs or set()
    connected = connected or {}
    names = list(nets)
    geoms = {n: MultiLineString([LineString(p) for p in nets[n]['polys'] if len(p) >= 2]) for n in names}
    bboxes = {n: geoms[n].bounds for n in names}
    bpairs = _bridge_pairs(nets, geoms, bridges or [], cpw_width_mm=cpw_width_mm, cpw_gap_mm=cpw_gap_mm)
    bad = []
    for i, na in enumerate(names):
        ga = geoms[na]
        if ga.is_empty:
            continue
        ax0, ay0, ax1, ay1 = bboxes[na]
        for nb in names[i + 1:]:
            if _skip_priority0_pair(nets, na, nb, check_priority0_pairs):
                continue
            if frozenset((na, nb)) in skip_pairs:
                continue
            gb = geoms[nb]
            if gb.is_empty:
                continue
            bx0, by0, bx1, by1 = bboxes[nb]
            if ax1 + d_min < bx0 or bx1 + d_min < ax0 or ay1 + d_min < by0 or by1 + d_min < ay0:
                continue
            if ga.distance(gb) >= d_min:
                continue
            excl = [
                Point(x, y).buffer(d_min / max(math.sin(math.radians(ang)), 0.5) + 0.01)
                for x, y, ang in crossings(nets[na]['polys'], nets[nb]['polys'])
                if ang >= min_cross_deg
            ]
            for bx, by, o, u in bpairs:
                if {o, u} == {na, nb}:
                    excl.append(Point(bx, by).buffer(d_min + 0.01))
            if nb in connected.get(na, set()) or na in connected.get(nb, set()):
                for p in nets[na]['polys']:
                    for e in (p[0], p[-1]):
                        if gb.distance(Point(e)) < 0.02:
                            excl.append(Point(e).buffer(d_min + 0.02))
            ex = unary_union(excl) if excl else None
            ra = ga.difference(ex) if ex is not None else ga
            rb = gb.difference(ex) if ex is not None else gb
            if ra.is_empty or rb.is_empty:
                continue
            d = ra.distance(rb)
            if d < d_min - 1e-6:
                p1, _ = nearest_points(ra, rb)
                bad.append((round(d * 1000.0, 1), na, nb, round(p1.x, 3), round(p1.y, 3)))
    bad.sort()
    return bad


def _arc_position(poly_list, x, y):
    pt = Point(x, y)
    s_acc, best = 0.0, (1e9, 0.0)
    for poly in poly_list:
        ls = LineString(poly)
        d = ls.distance(pt)
        if d < best[0]:
            best = (d, s_acc + ls.project(pt))
        s_acc += ls.length
    return best[1]


def crossing_report(nets, min_cross_deg=85.0, check_priority0_pairs=False):
    names = list(nets)
    allc, obl = [], []
    for i, na in enumerate(names):
        for nb in names[i + 1:]:
            if _skip_priority0_pair(nets, na, nb, check_priority0_pairs):
                continue
            for x, y, ang in crossings(nets[na]['polys'], nets[nb]['polys']):
                rec = (na, nb, round(x, 3), round(y, 3), round(ang, 1))
                allc.append(rec)
                if ang < min_cross_deg:
                    obl.append(rec)
    return allc, obl


def bridge_spacing_violations(nets, all_crossings, min_gap=0.50):
    per = {}
    for na, nb, x, y, _ in all_crossings:
        for n in (na, nb):
            if nets[n]['priority'] >= 1:
                per.setdefault(n, []).append((_arc_position(nets[n]['polys'], x, y), x, y))
    bad = []
    for n, lst in per.items():
        lst.sort()
        for k in range(len(lst) - 1):
            gap = lst[k + 1][0] - lst[k][0]
            if gap < min_gap:
                bad.append((n, round(gap * 1000.0, 0), lst[k][1], lst[k][2]))
    return bad
