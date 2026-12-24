"""Minimum base-metal width and etch-gap rules shared by QComponents, layout scripts and GDS checks.

Rules (skill/chip_drc.md, C12a / C12b):
  * Hard minimum (error): ``MIN_METAL_WIDTH_UM = 3.0`` / ``MIN_ETCH_GAP_UM = 3.0``.
  * Recommended target (warning when 3.0 <= w < 4.0): ``RECOMMENDED_METAL_WIDTH_UM = 4.0`` /
    ``RECOMMENDED_ETCH_GAP_UM = 4.0``.

Junction metal is drawn by the junction process and checked separately
(`code/ebeam/check_ebeam_junctions.py`). GDS CLI: `code/layout/check_metal_width.py`.
"""
import warnings

import numpy as np
from shapely import STRtree, points as shapely_points
try:
    from shapely import maximum_inscribed_circle
except ImportError:
    maximum_inscribed_circle = None
from shapely.geometry import Polygon
from shapely.ops import unary_union

MIN_METAL_WIDTH_UM = 3.0
RECOMMENDED_METAL_WIDTH_UM = 4.0
MIN_ETCH_GAP_UM = 3.0
RECOMMENDED_ETCH_GAP_UM = 4.0


def min_metal_width(units_per_um=1e-3):
    """Hard minimum base-metal width rule in design units (qiskit-metal uses mm: 1 um = 1e-3)."""
    return MIN_METAL_WIDTH_UM * units_per_um


def recommended_metal_width(units_per_um=1e-3):
    """Recommended base-metal width target in design units."""
    return RECOMMENDED_METAL_WIDTH_UM * units_per_um


def min_etch_gap(units_per_um=1e-3):
    """Hard minimum etch-gap (metal-to-metal space) rule in design units."""
    return MIN_ETCH_GAP_UM * units_per_um


def recommended_etch_gap(units_per_um=1e-3):
    """Recommended etch-gap target in design units."""
    return RECOMMENDED_ETCH_GAP_UM * units_per_um


class MetalWidthError(ValueError):
    """An option set or a mask leaves metal or etch gap narrower than the hard minimum rule."""


def require_strip(owner, label, width, minimum, *, recommended=None):
    """Raise if a strip/gap is below ``minimum``; warn if below ``recommended`` (when set)."""
    tol = 1e-9 * max(1.0, abs(minimum))
    if width + tol < minimum:
        raise MetalWidthError(
            f'{owner}: {label} is {width:.6g}, below the hard minimum {minimum:.6g} '
            f'(same units). Change the options so the strip/gap is at least the minimum.')
    if recommended is not None and width + tol < recommended:
        warnings.warn(
            f'{owner}: {label} is {width:.6g}, between hard minimum {minimum:.6g} and '
            f'recommended {recommended:.6g} (same units); prefer >= {recommended:.6g}.',
            UserWarning,
            stacklevel=2,
        )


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


def _estimate_inscribed_width(piece, max_width, tolerance, resolution=16):
    """Return estimated inscribed diameter of ``piece`` (uses Shapely 2.1 MIC if available,
    otherwise exact binary-search negative-buffer fallback for Shapely 2.0)."""
    if maximum_inscribed_circle is not None:
        circle = maximum_inscribed_circle(piece, tolerance / 10)
        return 2 * circle.length if circle.length > 0 else 0.0
    lo, hi = 0.0, max_width / 2.0
    if piece.buffer(-hi, quad_segs=resolution).is_empty is False:
        return max_width
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        if not piece.buffer(-mid, quad_segs=resolution).is_empty:
            lo = mid
        else:
            hi = mid
    return 2.0 * lo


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
        width = _estimate_inscribed_width(piece, min_width, tolerance, resolution=resolution)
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


def narrow_gaps(etch, min_gap, *, tolerance=None, resolution=16):
    """Return [(region, gap_estimate)] where etched space ``etch`` is narrower than ``min_gap``."""
    return thin_metal(etch, min_gap, tolerance=tolerance, resolution=resolution)


def local_ground(window, etches, metal=()):
    """Ground metal inside ``window``: window minus all etches, plus positive metal on top."""
    ground = window.difference(unary_union(list(etches))) if etches else window
    if metal:
        ground = unary_union([ground, *metal])
    return ground


def check_component(component, *, window_margin_um=50.0, ignore_names=(), check_gaps=False):
    """Raise MetalWidthError if a placed QComponent leaves metal (or etch gap) below the hard minimum (3 um);
    warn if features fall between 3 um and the recommended 4 um."""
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
    inner = window.buffer(-2 * RECOMMENDED_METAL_WIDTH_UM * unit)

    found = [(g, w) for g, w in thin_metal(ground, min_metal_width(unit)) if g.intersects(inner)]
    if found:
        lines = [f'  width {w / unit:.3f} um at x {g.centroid.x / unit:.1f}, y {g.centroid.y / unit:.1f} um'
                 for g, w in found]
        raise MetalWidthError(f'{component.name}: metal below hard minimum {MIN_METAL_WIDTH_UM} um\n' + '\n'.join(lines))

    rec_hits = [(g, w) for g, w in thin_metal(ground, recommended_metal_width(unit)) if g.intersects(inner)]
    if rec_hits:
        warnings.warn(
            f'{component.name}: {len(rec_hits)} metal region(s) between {MIN_METAL_WIDTH_UM} and '
            f'{RECOMMENDED_METAL_WIDTH_UM} um (prefer >= {RECOMMENDED_METAL_WIDTH_UM} um).',
            UserWarning,
            stacklevel=2,
        )

    if check_gaps and etches:
        etch_geom = window.difference(ground)
        gap_hits = [(g, w) for g, w in narrow_gaps(etch_geom, min_etch_gap(unit)) if g.intersects(inner)]
        if gap_hits:
            lines = [f'  gap {w / unit:.3f} um at x {g.centroid.x / unit:.1f}, y {g.centroid.y / unit:.1f} um'
                     for g, w in gap_hits]
            raise MetalWidthError(f'{component.name}: etch gap below hard minimum {MIN_ETCH_GAP_UM} um\n' + '\n'.join(lines))
        gap_rec = [(g, w) for g, w in narrow_gaps(etch_geom, recommended_etch_gap(unit)) if g.intersects(inner)]
        if gap_rec:
            warnings.warn(
                f'{component.name}: {len(gap_rec)} etch gap(s) between {MIN_ETCH_GAP_UM} and '
                f'{RECOMMENDED_ETCH_GAP_UM} um (prefer >= {RECOMMENDED_ETCH_GAP_UM} um).',
                UserWarning,
                stacklevel=2,
            )
    return found
