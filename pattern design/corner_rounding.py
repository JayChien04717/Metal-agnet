# -*- coding: utf-8 -*-
r"""Default corner rounding shared by the base-metal QComponents (skill/qcomponents.md).

    sharp            rounded (radius R)
    ____               ___
        |                 \        convex and concave corners are both filled / cut
        |____              \___

A component calls ``round_corners(self)`` as the last step of ``make()``. The radius is its ``corner_radius``
option (default 5 um, the same as the fab mask step ``round_mask``); ``'0um'`` keeps the square drawing.

The polygons are not rounded one by one: a grounded electrode ends only about 1 um inside the ground plane, so
rounding its own end would cut a notch at the pocket edge. Instead the bare region (all etches minus all metal)
is rounded, and the difference is written back to the metal and etch polygons.

Kept square:

* junction sites: the electrode edge a junction line ends on, everything within ``JUNCTION_KEEP_UM`` of a
  junction line, and the polygons returned by an optional ``corner_keep()`` method (stem ends, leads, hooks);
* CPW pins (within the CPW gap of the pin line), so the routes still butt-join;
* polygons named in ``skip`` (labels, junction metal).

Corners where the etches of two components cross belong to neither of them. Call ``round_together([...])`` once
after both are placed; it starts again from the square polygons. Corners between a pocket edge and a route's CPW
slot are not covered here. The fab mask step (``round_mask``) still rounds any right angle that is left.
"""
from math import ceil, pi, radians, sqrt, tan

import numpy as np
from shapely import set_precision
from shapely.affinity import scale
from shapely.geometry import LineString, MultiPolygon, Point, Polygon
from shapely.ops import unary_union

DEFAULT_CORNER_RADIUS = '5um'
JUNCTION_KEEP_UM = 6.0
PIN_MARGIN_UM = 1.0
GRID_UM = 1e-4          # 0.1 nm: removes floating-point slivers of the boolean operations
STEP_UM = 1.5e-3       # drawing steps up to 1 nm (overlaps that merge parts) are not corners
OVERLAP_UM = 2e-3       # inside one polygon
GROUND_OVERLAP_UM = 0.5 # ground under a grounded electrode, and crossing etches: nanometre overlaps of two sheets
                        # are bad for the HFSS mesh
TOUCH_UM = 1e-2
MIN_AREA_UM2 = 1e-3


def _parts(geom):
    return [g for g in getattr(geom, 'geoms', [geom]) if isinstance(g, Polygon) and g.area > MIN_AREA_UM2]


def _tidy(geom):
    parts = _parts(set_precision(geom, GRID_UM))
    return parts[0] if len(parts) == 1 else MultiPolygon(parts)


def _round_ring(ring, radius, keep, jj_ends, min_turn):
    """Replace the corners of one ring (um) with arcs; short edges get a smaller radius."""
    pts = np.asarray(ring.coords, dtype=float)[:-1]
    to_prev, to_next = np.roll(pts, 1, axis=0) - pts, np.roll(pts, -1, axis=0) - pts
    len_prev, len_next = np.linalg.norm(to_prev, axis=1), np.linalg.norm(to_next, axis=1)
    to_prev, to_next = to_prev / len_prev[:, None], to_next / len_next[:, None]
    turn = pi - np.arccos(np.clip(np.sum(to_prev * to_next, axis=1), -1, 1))

    square = np.zeros(len(pts), dtype=bool)
    for i in range(len(pts)):                       # both ends of an electrode edge that carries a junction
        j = (i + 1) % len(pts)
        edge = LineString([pts[i], pts[j]])
        if any(edge.distance(end) < TOUCH_UM for end in jj_ends):
            square[[i, j]] = True

    out = []
    for i, p in enumerate(pts):
        corner = min_turn <= turn[i] < radians(179) and not square[i]
        if not corner or (not keep.is_empty and keep.intersects(Point(p))):
            out.append(p)
            continue
        half = tan(turn[i] / 2)
        setback, short = radius * half, min(len_prev[i], len_next[i])
        if short < 2 * setback - 1e-6:
            setback = 0.45 * short                  # leaves room for the fillet at the other end
        if setback < 0.05:
            out.append(p)
            continue
        r = setback / half
        bisector = to_prev[i] + to_next[i]
        centre = p + bisector / np.linalg.norm(bisector) * sqrt(setback ** 2 + r ** 2)
        start, end = p + setback * to_prev[i] - centre, p + setback * to_next[i] - centre
        n = max(2, ceil(turn[i] / (pi / 12)))       # 15 degree segments
        a0 = np.arctan2(start[1], start[0])
        sweep = (np.arctan2(end[1], end[0]) - a0 + pi) % (2 * pi) - pi
        out += [centre + r * np.array([np.cos(a), np.sin(a)]) for a in a0 + sweep * np.linspace(0, 1, n + 1)]
    return out


def _round_region(region, radius, keep, jj_ends, min_turn):
    parts = []
    for part in _parts(region):
        new = Polygon(_round_ring(part.exterior, radius, keep, jj_ends, min_turn),
                      [_round_ring(r, radius, keep, jj_ends, min_turn) for r in part.interiors])
        if not new.is_valid:
            raise ValueError('corner rounding makes the etched region self-intersect; use a smaller corner_radius')
        parts.append(new)
    return unary_union(parts)


def _component_rows(component, skip):
    table = component.design.qgeometry.tables['poly']
    rows = table[table.component == component.id]
    return [i for i in rows.index if not any(rows.at[i, 'name'].startswith(s) for s in skip)]


def _kept_square(component, unit, pins):
    """(keep region, junction end points) of one placed component, in um."""
    def um(geom):
        return scale(geom, 1 / unit, 1 / unit, origin=(0, 0))

    keep, ends = [], []
    table = component.design.qgeometry.tables['junction']
    for line in table[table.component == component.id].geometry:
        line = um(line)
        keep.append(line.buffer(JUNCTION_KEEP_UM, cap_style=3))
        ends += [Point(line.coords[0]), Point(line.coords[-1])]
    for name, pin in component.pins.items():
        if name in pins if pins is not None else not name.startswith('fake_'):   # fake_*: no route there
            line = um(LineString([tuple(q) for q in pin.points]))
            keep.append(line.buffer(float(pin.gap) / unit + PIN_MARGIN_UM, cap_style=3))
    if hasattr(component, 'corner_keep'):
        keep += [um(g) for g in component.corner_keep()]
    return keep, ends


def _round_group(components, radius, min_turn):
    design = components[0].design
    unit = design.parse_value('1um')
    table = design.qgeometry.tables['poly']
    keep, jj_ends, rows = [], [], {}
    for comp in components:
        k, e = _kept_square(comp, unit, comp._corner_pins)
        keep += k
        jj_ends += e
        for i in _component_rows(comp, comp._corner_skip):
            rows[i] = scale(comp._corner_raw[table.at[i, 'name']], 1 / unit, 1 / unit, origin=(0, 0))
    keep = unary_union(keep)

    for layer_key in {(table.at[i, 'chip'], table.at[i, 'layer']) for i in rows}:
        index = [i for i in rows if (table.at[i, 'chip'], table.at[i, 'layer']) == layer_key]
        etch = {i: rows[i] for i in index if table.at[i, 'subtract']}
        metal = {i: rows[i] for i in index if not table.at[i, 'subtract']}
        if not etch:
            continue
        etched = unary_union(list(etch.values()))
        bare = _tidy(_tidy(etched.difference(unary_union(list(metal.values())))).simplify(STEP_UM))
        rounded = _round_region(bare, radius / unit, keep, jj_ends, min_turn)

        new = dict(rows)
        # Every piece is grown, but never across the new outline. Pieces that only touch their
        # neighbour would leave nanometre slits in the GDS.
        # Corners cut away: the metal loses them, and the ground part goes to the etch it touches.
        for piece in _parts(set_precision(rounded.difference(bare), GRID_UM)):
            grown = piece.buffer(OVERLAP_UM, join_style=2).intersection(rounded)
            for i in metal:
                if new[i].intersects(piece):
                    new[i] = new[i].difference(grown)
            for part in _parts(piece.difference(etched)):
                i = min(etch, key=lambda k: etch[k].distance(part))
                new[i] = new[i].union(piece.buffer(GROUND_OVERLAP_UM, join_style=2).intersection(rounded))
        # Corners filled in: they join the ground if they touch it, otherwise the metal they touch most.
        for piece in _parts(set_precision(bare.difference(rounded), GRID_UM)):
            near = piece.buffer(TOUCH_UM)
            on_ground = near.difference(etched).area > TOUCH_UM * 0.1 or not metal
            grown = piece.buffer(GROUND_OVERLAP_UM if on_ground else OVERLAP_UM, join_style=2).difference(rounded)
            if on_ground:
                for i in etch:
                    if new[i].intersects(piece):
                        new[i] = new[i].difference(grown)
            else:
                i = max(metal, key=lambda k: near.intersection(metal[k]).area)
                new[i] = new[i].union(grown)

        for i in index:
            before, after = _parts(rows[i]), _tidy(new[i])
            if len(_parts(after)) != len(before):
                raise ValueError(f"corner rounding changed the number of parts of '{table.at[i, 'name']}' "
                                 f'({len(before)} -> {len(_parts(after))}); use a smaller corner_radius')
            if not after.equals(_tidy(rows[i])):    # untouched polygons keep their exact coordinates
                after = after.simplify(STEP_UM)     # drops the nanometre vertices left by the boolean operations
                table.at[i, 'geometry'] = scale(after, unit, unit, origin=(0, 0))
            else:
                table.at[i, 'geometry'] = scale(rows[i], unit, unit, origin=(0, 0))


def round_corners(component, *, skip=(), pins=None, min_turn_deg=60.0):
    """Round the drawn polygons of one component; call it last in ``make()``.

    skip: name prefixes to leave alone (labels, junction metal).
    pins: names of the pins that must stay square (None = all except ``fake_*``).
    min_turn_deg: smallest change of direction that counts as a corner (arcs turn by much less)."""
    radius = component.p.corner_radius
    component._corner_skip, component._corner_pins = tuple(skip), pins
    component._corner_min_turn = radians(min_turn_deg)
    table = component.design.qgeometry.tables['poly']
    component._corner_raw = {table.at[i, 'name']: table.at[i, 'geometry'] for i in _component_rows(component, skip)}
    if radius > 0:
        _round_group([component], radius, component._corner_min_turn)


def round_together(components):
    """Round components with crossing etches as one shape, from their square polygons.

    Every component must use the same ``corner_radius``. Call it after the last rebuild of these components."""
    components = list(components)
    radii = {round(float(c.p.corner_radius), 9) for c in components}
    if len(radii) != 1:
        raise ValueError(f'round_together needs one corner_radius, got {sorted(radii)}')
    radius = radii.pop()
    if radius > 0:
        _round_group(components, radius, min(c._corner_min_turn for c in components))
