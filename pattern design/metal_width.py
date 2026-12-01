"""Minimum metal-width rule shared by QComponents, layout scripts and GDS checks.

Rule (skill/chip_drc.md, C12a): no base metal narrower than MIN_METAL_WIDTH_UM on the exported mask,
including ground strips left between two etches. Junction metal is drawn by the junction process and
checked separately (`code/ebeam/check_ebeam_junctions.py`). GDS CLI: `code/layout/check_metal_width.py`.
"""
import numpy as np
from shapely import STRtree, maximum_inscribed_circle, points as shapely_points
from shapely.geometry import Polygon
from shapely.ops import unary_union

MIN_METAL_WIDTH_UM = 4.0


def min_metal_width(units_per_um=1e-3):
    """Rule value in design units (qiskit-metal designs use mm: 1 um = 1e-3)."""
    return MIN_METAL_WIDTH_UM * units_per_um


class MetalWidthError(ValueError):
    """An option set or a mask leaves metal narrower than the rule."""


def require_strip(owner, label, width, minimum):
    """Raise if a designed ground/metal strip (same units as ``minimum``) is below the rule."""
    if width + 1e-9 * max(1.0, abs(minimum)) < minimum:
        raise MetalWidthError(
            f'{owner}: {label} is {width:.6g}, below the minimum metal width {minimum:.6g} '
            f'(same units). Change the options so the strip is at least the minimum.')


def _parts(geom):
    if geom.is_empty:
        return []
    return list(geom.geoms) if hasattr(geom, 'geoms') else [geom]


def _all_convex_vertices(polygons):
    """Vectorized convex (outward) vertex extraction across all polygon rings, returned as Shapely Points."""
    coords_list = []
    for polygon in polygons:
        rings = [(polygon.exterior, True)] + [(r, False) for r in polygon.interiors]
        for ring, outer in rings:
            pts = np.asarray(ring.coords, dtype=float)[:-1]
            if len(pts) < 3:
                continue
            v_in = pts - np.roll(pts, 1, axis=0)
            v_out = np.roll(pts, -1, axis=0) - pts
            cross = v_in[:, 0] * v_out[:, 1] - v_in[:, 1] * v_out[:, 0]
            convex = (cross > 0) if (ring.is_ccw == outer) else (cross < 0)
            if np.any(convex):
                coords_list.append(pts[convex])
    if not coords_list:
        return []
    return list(shapely_points(np.vstack(coords_list)))


def thin_metal(metal, min_width, *, tolerance=None, resolution=16):
    """Return [(region, width_estimate)] where ``metal`` is narrower than ``min_width``."""
    if tolerance is None:
        tolerance = 1e-3 * min_width
    r = (min_width - tolerance) / 2
    metal = unary_union(metal) if isinstance(metal, (list, tuple)) else metal
    if metal.is_empty:
        return []
    opened = metal.buffer(-r, quad_segs=resolution).buffer(r, quad_segs=resolution)
    residual = metal.difference(opened)
    pieces = [p for p in _parts(residual) if p.area > tolerance * tolerance]
    if not pieces:
        return []

    polygons = [p for p in _parts(metal) if isinstance(p, Polygon)]
    v_pts = _all_convex_vertices(polygons)
    v_tree = STRtree(v_pts) if v_pts else None
    reach = r * 1.02 + tolerance
    found = []

    for piece in pieces:
        circle = maximum_inscribed_circle(piece, tolerance / 10)
        width = 2 * circle.length if circle.length > 0 else 0.0
        corner = False
        if v_tree is not None:
            near = piece.buffer(tolerance)
            for idx in v_tree.query(near, predicate='contains'):
                v = v_pts[idx]
                if piece.hausdorff_distance(v) <= reach or width < 0.2 * min_width:
                    corner = True
                    break
        if not corner:
            found.append((piece, width))
    return found


def local_ground(window, etches, metal=()):
    """Ground metal inside ``window``: window minus all etches, plus positive metal on top."""
    ground = window.difference(unary_union(list(etches))) if etches else window
    if metal:
        ground = unary_union([ground, *metal])
    return ground


def check_component(component, *, window_margin_um=50.0, ignore_names=()):
    """Raise MetalWidthError if a placed QComponent leaves metal below the rule."""
    design = component.design
    unit = design.parse_value('1um')
    table = design.qgeometry.tables['poly']
    rows = table[table.component == component.id]
    rows = rows[~rows.name.isin(ignore_names)]
    if rows.empty:
        return []
    etches = list(rows[rows['subtract']].geometry)
    metal = list(rows[~rows['subtract']].geometry)
    bounds = unary_union(list(rows.geometry)).bounds
    m = window_margin_um * unit
    window = Polygon.from_bounds(bounds[0] - m, bounds[1] - m, bounds[2] + m, bounds[3] + m)
    ground = local_ground(window, etches, metal)
    inner = window.buffer(-2 * MIN_METAL_WIDTH_UM * unit)
    found = [(g, w) for g, w in thin_metal(ground, min_metal_width(unit)) if g.intersects(inner)]
    if found:
        lines = [f'  width {w / unit:.3f} um at x {g.centroid.x / unit:.1f}, y {g.centroid.y / unit:.1f} um'
                 for g, w in found]
        raise MetalWidthError(f'{component.name}: metal below {MIN_METAL_WIDTH_UM} um\n' + '\n'.join(lines))
    return found
