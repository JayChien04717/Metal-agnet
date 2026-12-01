# -*- coding: utf-8 -*-
r"""Filleted CPW path-length measurement, segment checks, and target-length solver.

Shared across Designs per ``skill/layout_structure.md`` and ``skill/chip_drc.md``
rules B2 (end segments >= R, interior segments >= 2 * R), B7 (meander trench-to-trench >= 300 um),
and B8 (filleted centre-line length == target).
"""
import math
import re

import numpy as np


def filleted_length(coords, fillet_mm):
    """Vectorized filleted centre-line length [mm] of a polyline with bend radius ``fillet_mm``."""
    pts = np.asarray(coords, dtype=float)
    if len(pts) < 2:
        return 0.0
    segs = np.diff(pts, axis=0)
    lengths = np.linalg.norm(segs, axis=1)
    pts = pts[np.concatenate(([True], lengths > 1e-12))]
    if len(pts) < 2:
        return 0.0
    segs = np.diff(pts, axis=0)
    lens = np.linalg.norm(segs, axis=1)
    total = float(lens.sum())
    r = float(fillet_mm or 0.0)
    if r <= 0.0 or len(segs) < 2:
        return total
    u = segs / lens[:, None]
    cos_t = np.clip(np.einsum('ij,ij->i', u[:-1], u[1:]), -1.0, 1.0)
    t = np.arccos(cos_t)
    valid = t > 1e-9
    if np.any(valid):
        tv = t[valid]
        total -= float(np.sum(2.0 * r * np.tan(0.5 * tv) - r * tv))
    return total


def _route_row(design, comp, name=None):
    t = design.qgeometry.tables['path']
    rows = t[(t['component'] == design.components[comp].id) & (~t['subtract'])]
    if name is not None:
        rows = rows[rows['name'] == name]
    if len(rows) == 0:
        raise KeyError(f'No centre-line path row found for component {comp!r} (name={name!r})')
    return rows.iloc[0]


def path_length(design, comp, name=None):
    """Filleted centre-line length [mm] of a route or tee line in ``design``."""
    row = _route_row(design, comp, name=name)
    fil = row['fillet']
    r = float(fil) if fil is not None and not math.isnan(float(fil)) and float(fil) > 0 else 0.0
    return filleted_length(row.geometry.coords, r)


def check_min_segments(design, comp, name=None, min_factor=2.0, raise_on_violation=True):
    """Check DRC B2: end segments >= fillet (when >= 1 bend) and interior segments >= min_factor * fillet."""
    row = _route_row(design, comp, name=name)
    fil = row['fillet']
    r = float(fil) if fil is not None and not math.isnan(float(fil)) and float(fil) > 0 else 0.0
    pts = np.asarray(row.geometry.coords, dtype=float)
    segs = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    segs = segs[segs > 1e-12]
    if len(segs) == 0:
        return 0.0, min_factor * r
    min_seg = float(segs.min())
    required = float(min_factor * r)
    if r > 0.0 and len(segs) >= 2 and raise_on_violation:
        end_min = float(min(segs[0], segs[-1]))
        if end_min + 1e-9 < r:
            raise ValueError(
                f'{comp}: end straight segment {end_min * 1e3:.2f} um < fillet ({r * 1e3:.2f} um)'
            )
        if len(segs) > 2:
            inner_min = float(segs[1:-1].min())
            if inner_min + 1e-9 < required:
                raise ValueError(
                    f'{comp}: interior straight segment {inner_min * 1e3:.2f} um '
                    f'< {min_factor:g} * fillet ({required * 1e3:.2f} um)'
                )
    return min_seg, required


def _parse_mm(value):
    if isinstance(value, (int, float)):
        return float(value)
    m = re.fullmatch(r'([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*(mm|um|µm|m)?', str(value).strip())
    if not m:
        raise ValueError(f'Cannot parse length {value!r} as mm')
    num, unit = float(m.group(1)), (m.group(2) or 'mm')
    return num * {'mm': 1.0, 'um': 1e-3, 'µm': 1e-3, 'm': 1e3}[unit]


def check_meander_spacing(design, comp, min_trench_um=300.0, raise_on_violation=True):
    """Check DRC B7: adjacent parallel sections (meander pitch AND coupling-leg to first meander turn)
    keep >= ``min_trench_um`` trench-to-trench ground strip width."""
    route = design.components[comp]
    t = design.qgeometry.tables['path']
    cut_rows = t[(t['component'] == route.id) & (t['subtract'])]
    if len(cut_rows) > 0 and cut_rows.iloc[0]['width'] == cut_rows.iloc[0]['width']:
        cut_width_um = float(cut_rows.iloc[0]['width']) * 1e3
    else:
        w = _parse_mm(route.options.get('trace_width', design.variables.get('cpw_width', '10um'))) * 1e3
        g = _parse_mm(route.options.get('trace_gap', design.variables.get('cpw_gap', '6um'))) * 1e3
        cut_width_um = w + 2.0 * g

    gaps_um = []
    meander = route.options.get('meander') if hasattr(route.options, 'get') else None
    spacing_raw = meander.get('spacing') if isinstance(meander, dict) else None
    if spacing_raw is not None:
        gaps_um.append(_parse_mm(spacing_raw) * 1e3 - cut_width_um)

    # Also measure parallel side-by-side straight segments of the route polyline (catches coupling-leg
    # to first meander turn and anchor-drawn meanders).
    row = _route_row(design, comp)
    fil = row['fillet']
    r_mm = float(fil) if fil is not None and not math.isnan(float(fil)) and float(fil) > 0 else 0.05
    pts = np.asarray(row.geometry.coords, dtype=float)
    segs = np.diff(pts, axis=0)
    lens = np.linalg.norm(segs, axis=1)
    min_overlap = max(2.2 * r_mm, 0.15)
    for i in range(len(segs)):
        if lens[i] < min_overlap:
            continue
        ui = segs[i] / lens[i]
        s0, s1 = sorted((float(np.dot(pts[i], ui)), float(np.dot(pts[i + 1], ui))))
        for j in range(i + 2, len(segs)):
            if lens[j] < min_overlap:
                continue
            uj = segs[j] / lens[j]
            if abs(float(np.dot(ui, uj))) < 0.9995:
                continue
            t0, t1 = sorted((float(np.dot(pts[j], ui)), float(np.dot(pts[j + 1], ui))))
            if min(s1, t1) - max(s0, t0) > min_overlap:
                perp_mm = abs((pts[j][0] - pts[i][0]) * (-ui[1]) + (pts[j][1] - pts[i][1]) * ui[0])
                if perp_mm > 1e-4:
                    gaps_um.append(perp_mm * 1e3 - cut_width_um)

    if not gaps_um:
        return None
    worst_um = min(gaps_um)
    if raise_on_violation and worst_um + 1e-6 < float(min_trench_um):
        raise ValueError(
            f'{comp}: parallel resonator trench-to-trench gap {worst_um:.2f} um '
            f'(cut {cut_width_um:.2f} um) < {min_trench_um:g} um (DRC B7)'
        )
    return round(worst_um, 2)


def solve_route_length(design, comp, target_mm, extra_length_fn=None, tol_mm=0.001,
                       max_iter=12, check_segments=True, check_meander=True,
                       min_trench_um=300.0):
    """Iterate ``comp.options.total_length`` until the filleted length matches ``target_mm``."""
    route = design.components[comp]
    target = float(target_mm)

    def measure():
        extra = float(extra_length_fn(design)) if extra_length_fn else 0.0
        return path_length(design, comp) + extra

    actual = measure()
    iters = 0
    for iters in range(1, max_iter + 1):
        err = target - actual
        if abs(err) <= tol_mm:
            break
        cur = _parse_mm(route.options.total_length)
        route.options.total_length = f'{cur + err:.4f}mm'
        route.rebuild()
        actual = measure()

    err = target - actual
    if abs(err) > tol_mm:
        raise RuntimeError(
            f'{comp}: failed to converge to {target:.4f} mm within {tol_mm:.4f} mm '
            f'after {max_iter} iterations (actual={actual:.4f} mm, err={err:+.4f} mm)'
        )

    min_seg = check_min_segments(design, comp, raise_on_violation=True)[0] if check_segments else None
    trench_gap = (check_meander_spacing(design, comp, min_trench_um=min_trench_um, raise_on_violation=True)
                  if check_meander else None)
    return {
        'component': comp,
        'target_mm': round(target, 6),
        'actual_mm': round(actual, 6),
        'error_mm': round(actual - target, 6),
        'option_total_length': str(route.options.total_length),
        'iterations': iters,
        'min_segment_mm': None if min_seg is None else round(min_seg, 6),
        'meander_trench_gap_um': trench_gap,
    }
