# -*- coding: utf-8 -*-
"""Unified automated DRC engine for superconducting qubit chips (``skill/chip_drc.md``).

Supports both **Qiskit Metal ``design`` objects** (Stage 1) and **exported single-die GDS files**
(Stage 3). Outputs structured JSON reports, optional self-contained HTML summaries, and
KLayout ``.lydrc`` rule decks.

Automated checks implemented:
  * **B1**: Fillet radius lower bound (``R > W/2 + S``).
  * **B2**: Straight segments (end ``>= R``, interior ``>= 2R``).
  * **B5**: Cross-net CPW trench overlap check.
  * **B6**: Unbridged crossings (0 when ``allow_airbridges=False``; ``>= 85 deg`` when allowed).
  * **B7a**: Inter-net CPW centerline clearance (via ``cpw_clearance``).
  * **B9**: Isolated ground-island detection (connected components disconnected from die edge)
    with suggested nearest wirebond/airbridge tie coordinates.
  * **B11**: Active etch structures within ``edge_margin_um`` (500 um) of the dicing edge
    (excluding perimeter launch pads / bond pads and corner die marks when exempted).
  * **B13**: Pin outward normal verification (Qiskit Metal design mode).
  * **B14**: Invalid / self-intersecting polygons, degenerate segments, and zero-area slivers.
  * **B15**: GDS units (``1e-6 m``) and exact die bounds check.

Usage::

    python -B code/layout/chip_drc_engine.py path/to/chip_sim.gds --json drc.json --html drc.html
    python -B code/layout/chip_drc_engine.py --write-lydrc rules/sql_chip_drc.lydrc
"""
from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass, field
import html
import json
import math
from pathlib import Path
import sys

import numpy as np
import shapely
from shapely.geometry import Polygon, box
from shapely.ops import nearest_points, unary_union

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import cpw_clearance  # noqa: E402


@dataclass
class DrcIssue:
    rule: str
    severity: str  # 'error' | 'warning'
    message: str
    location_um: tuple[float, float] | None = None
    value: float | None = None
    limit: float | None = None
    extra: dict = field(default_factory=dict)


@dataclass
class DrcReport:
    target: str
    mode: str  # 'design' | 'gds'
    passed: bool
    issues: list[DrcIssue] = field(default_factory=list)
    metrics: dict = field(default_factory=dict)

    def to_dict(self) -> dict:
        return {
            'target': self.target,
            'mode': self.mode,
            'passed': self.passed,
            'error_count': sum(1 for i in self.issues if i.severity == 'error'),
            'warning_count': sum(1 for i in self.issues if i.severity == 'warning'),
            'metrics': self.metrics,
            'issues': [asdict(i) for i in self.issues],
        }


def _union_find_merge(parts: list[Polygon], ties: list[Polygon]) -> list[Polygon]:
    """Merge metal components electrically connected by airbridge/bump tie polygons (Union-Find)."""
    n = len(parts)
    if n <= 1 or not ties:
        return parts
    parent = list(range(n))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(a: int, b: int):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    tree = shapely.STRtree(parts)
    for t in ties:
        hits = tree.query(t, predicate='intersects')
        if len(hits) >= 2:
            first = int(hits[0])
            for h in hits[1:]:
                union(first, int(h))

    groups: dict[int, list[Polygon]] = {}
    for i, p in enumerate(parts):
        groups.setdefault(find(i), []).append(p)
    merged = []
    for polys in groups.values():
        merged.append(polys[0] if len(polys) == 1 else unary_union(polys))
    return merged


def _poly_list_from_cell(top, layer: int, *, min_area: float = 1e-3) -> list[Polygon]:
    out = []
    for p in top.get_polygons():
        if p.layer != layer:
            continue
        pts = np.asarray(p.points, dtype=float)
        if len(pts) < 3:
            continue
        g = Polygon(pts)
        if not g.is_valid:
            g = g.buffer(0)
        if g.area > min_area:
            out.append(g)
    return out


def _reconstruct_tier_metal(all_polys, die_box: Polygon, *, layer: int, etch_layer: int | None, no_cheese_datatype: int):
    raw_polys = [p for p in all_polys if p.layer == layer and p.datatype != no_cheese_datatype]
    if not raw_polys:
        return None, None, 0, 'empty', 0
    invalid_count = 0
    valid_polys = []
    for p in raw_polys:
        pts = np.asarray(p.points, dtype=float)
        if len(pts) < 3:
            invalid_count += 1
            continue
        poly = Polygon(pts)
        if not poly.is_valid:
            invalid_count += 1
            poly = poly.buffer(0)
        if poly.area > 1e-3:
            valid_polys.append(poly)
    raw_metal = unary_union(valid_polys)
    l2_polys = [p for p in all_polys if p.layer == (2 if etch_layer is None else etch_layer)]
    fill_ratio = float(raw_metal.area) / max(float(die_box.area), 1.0)
    use_split_etch = (etch_layer is not None) or (fill_ratio < 0.25 and len(l2_polys) > 0)
    if use_split_etch:
        etch_shapes = []
        for p in l2_polys:
            pts = np.asarray(p.points, dtype=float)
            if len(pts) >= 3:
                ep = Polygon(pts)
                if not ep.is_valid:
                    ep = ep.buffer(0)
                if ep.area > 1e-3:
                    etch_shapes.append(ep)
        etch = unary_union(etch_shapes) if etch_shapes else Polygon()
        metal = die_box.difference(etch).union(raw_metal)
        return metal, etch, invalid_count, 'split_metal_etch', len(raw_polys)
    return raw_metal, die_box.difference(raw_metal), invalid_count, 'ground_filled', len(raw_polys)


def find_isolated_ground_islands(
    metal_geom,
    die_box_um: tuple[float, float, float, float] = (-5000.0, -5000.0, 5000.0, 5000.0),
    *,
    edge_tol_um: float = 5.0,
    min_island_area_um2: float = 100.0,
    ignore_pad_bboxes_um: list[tuple[float, float, float, float]] | None = None,
    tie_polys: list[Polygon] | None = None,
    cross_tier_metal_parts: list[Polygon] | None = None,
    cross_tier_ties: list[Polygon] | None = None,
    other_tier_tie_polys: list[Polygon] | None = None,
) -> list[dict]:
    """Detect ground/metal islands disconnected from the outer die perimeter (DRC B9).

    When ``tie_polys`` (e.g. ``L22`` ground-stitching airbridge arches) are provided, islands
    electrically bridged to the main ground plane are merged via Union-Find before reporting.
    When ``cross_tier_metal_parts`` + ``cross_tier_ties`` (e.g. flip-chip ``L30`` Indium ground
    bumps connecting Q-tier and C-tier) are provided, connectivity propagates across both tiers.

    Returns a list of dicts with ``area_um2``, ``centroid_um``, ``bbox_um``, and a suggested
    ``tie_point_um`` (midpoint of shortest bridge from the island to the main ground plane).
    """
    if metal_geom is None or metal_geom.is_empty:
        return []
    x0, y0, x1, y1 = die_box_um
    die_boundary = box(x0, y0, x1, y1).boundary
    parts = [g for g in shapely.get_parts(metal_geom) if isinstance(g, Polygon) and g.area >= min_island_area_um2]
    if not parts:
        return []

    n_primary = len(parts)
    if cross_tier_metal_parts and cross_tier_ties:
        # Build combined Union-Find over [primary parts | other-tier parts]
        other_parts = [g for g in cross_tier_metal_parts if isinstance(g, Polygon) and g.area >= min_island_area_um2]
        all_parts = parts + other_parts
        parent = list(range(len(all_parts)))

        def find(i: int) -> int:
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        def union(a: int, b: int):
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[rb] = ra

        # Intra-tier airbridge ties on primary tier
        prim_tree = shapely.STRtree(parts)
        for t in (tie_polys or ()):
            hits = prim_tree.query(t, predicate='intersects')
            if len(hits) >= 2:
                first = int(hits[0])
                for h in hits[1:]:
                    union(first, int(h))

        # Cross-tier L30 bump ties between primary and other tier
        if other_parts:
            other_tree = shapely.STRtree(other_parts)
            # Intra-tier airbridge ties on other tier
            for t in (other_tier_tie_polys or ()):
                hits = other_tree.query(t, predicate='intersects')
                if len(hits) >= 2:
                    first = n_primary + int(hits[0])
                    for h in hits[1:]:
                        union(first, n_primary + int(h))
            for bpoly in cross_tier_ties:
                hp = prim_tree.query(bpoly, predicate='intersects')
                ho = other_tree.query(bpoly, predicate='intersects')
                if len(hp) >= 1 and len(ho) >= 1:
                    anchor = int(hp[0])
                    for h in hp[1:]:
                        union(anchor, int(h))
                    for h in ho:
                        union(anchor, n_primary + int(h))
                elif len(ho) >= 2:
                    anchor = n_primary + int(ho[0])
                    for h in ho[1:]:
                        union(anchor, n_primary + int(h))

        # Any component touching either tier's outer boundary (or largest other-tier part = other ground) is grounded
        other_bounds = unary_union(other_parts).bounds if other_parts else die_box_um
        other_boundary = box(*other_bounds).boundary
        grounded_roots = {find(i) for i in range(n_primary) if parts[i].distance(die_boundary) <= edge_tol_um}
        for k, op in enumerate(other_parts):
            if op.distance(other_boundary) <= edge_tol_um:
                grounded_roots.add(find(n_primary + k))
        if other_parts:
            max_other_idx = max(range(len(other_parts)), key=lambda k: other_parts[k].area)
            grounded_roots.add(find(n_primary + max_other_idx))

        main_parts = [parts[i] for i in range(n_primary) if find(i) in grounded_roots]
        candidate_islands = [parts[i] for i in range(n_primary) if find(i) not in grounded_roots]
    else:
        if tie_polys:
            parts = _union_find_merge(parts, tie_polys)
        main_parts = []
        candidate_islands = []
        for p in parts:
            if p.distance(die_boundary) <= edge_tol_um:
                main_parts.append(p)
            else:
                candidate_islands.append(p)

    # Fallback: if nothing touches the die edge (e.g. cropped test polygon), largest part is main ground.
    if not main_parts and candidate_islands:
        candidate_islands.sort(key=lambda g: g.area, reverse=True)
        main_parts = [candidate_islands.pop(0)]

    main_ground = unary_union(main_parts)
    ignore_boxes = [box(*b) for b in (ignore_pad_bboxes_um or ())]
    islands = []
    for isl in candidate_islands:
        if any(isl.intersects(b) and isl.intersection(b).area / max(isl.area, 1e-9) > 0.5 for b in ignore_boxes):
            continue
        p_isl, p_gnd = nearest_points(isl, main_ground)
        gap_um = float(p_isl.distance(p_gnd))
        tie_pt = (round(0.5 * (p_isl.x + p_gnd.x), 2), round(0.5 * (p_isl.y + p_gnd.y), 2))
        islands.append({
            'area_um2': round(float(isl.area), 1),
            'centroid_um': (round(float(isl.centroid.x), 2), round(float(isl.centroid.y), 2)),
            'bbox_um': tuple(round(float(v), 2) for v in isl.bounds),
            'gap_to_ground_um': round(gap_um, 2),
            'tie_point_um': tie_pt,
        })
    islands.sort(key=lambda d: -d['area_um2'])
    return islands


def check_gds(
    gds_path: str | Path,
    *,
    die_size_um: float = 10000.0,
    layer: int = 1,
    etch_layer: int | None = None,
    edge_margin_um: float = 500.0,
    min_island_area_um2: float = 500.0,
    ignore_islands_smaller_than_pad_um2: float = 0.0,
    exempt_edge_regions_um: list[tuple[float, float, float, float]] | None = None,
    no_cheese_datatype: int = 99,
    ground_bridge_layer: int | None = 22,
    ground_bump_layer: int | None = 30,
    paired_tier_gds: str | Path | None = None,
    paired_die_size_um: float | None = None,
) -> DrcReport:
    """Run GDS-level DRC checks (B9, B11, B14, B15) on a single-die or flip-chip tier GDS.

    Supports both ground-filled masks and split metal/etch masks (``L1`` metal + ``L2`` etch).
    When ``ground_bridge_layer`` (default ``22``) is present, ``L22`` ground-stitching airbridges
    electrically connect bridged ground strips before reporting B9 islands. When ``paired_tier_gds``
    is provided alongside ``ground_bump_layer`` (default ``30``), ``L30`` Indium ground bumps also
    stitch ground islands across Q-tier and C-tier.
    """
    import gdstk

    path = Path(gds_path)
    issues: list[DrcIssue] = []
    lib = gdstk.read_gds(str(path))
    if abs(lib.unit - 1e-6) > 1e-12:
        issues.append(DrcIssue('B15', 'error', f'GDS unit is {lib.unit} m, expected 1e-6 (um)', value=lib.unit, limit=1e-6))

    tops = lib.top_level()
    if len(tops) != 1:
        issues.append(DrcIssue('B15', 'warning', f'Expected 1 top cell, found {len(tops)}: {[c.name for c in tops]}'))
    top = tops[0]
    all_polys = top.get_polygons()
    half = die_size_um / 2.0
    die_box = box(-half, -half, half, half)
    metal, etch, invalid_count, gds_mode, poly_count = _reconstruct_tier_metal(
        all_polys, die_box, layer=layer, etch_layer=etch_layer, no_cheese_datatype=no_cheese_datatype
    )
    if metal is None:
        issues.append(DrcIssue('B14', 'error', f'No metal polygons found on layer {layer}'))
        return DrcReport(str(path), 'gds', False, issues)
    if invalid_count:
        issues.append(DrcIssue('B14', 'warning', f'{invalid_count} invalid or degenerate polygon(s) repaired during read',
                               value=float(invalid_count), limit=0.0))

    x0, y0, x1, y1 = metal.bounds
    if max(abs(x0 + half), abs(y0 + half), abs(x1 - half), abs(y1 - half)) > 1.0:
        issues.append(DrcIssue(
            'B15', 'warning',
            f'Die metal bounds ({x0:.1f}, {y0:.1f})..({x1:.1f}, {y1:.1f}) um differ from +-{half:.0f} um',
            extra={'bounds_um': [x0, y0, x1, y1]},
        ))

    # Optional L22 ground-bridge ties (same tier)
    tie_polys = _poly_list_from_cell(top, ground_bridge_layer) if ground_bridge_layer is not None else []
    raw_island_count = len(find_isolated_ground_islands(
        metal, die_box_um=(-half, -half, half, half),
        min_island_area_um2=max(min_island_area_um2, ignore_islands_smaller_than_pad_um2),
    ))

    # Optional cross-tier L30 ground-bump ties
    other_metal_parts = None
    other_tier_tie_polys = None
    cross_ties = None
    if paired_tier_gds is not None and ground_bump_layer is not None:
        plib = gdstk.read_gds(str(paired_tier_gds))
        ptop = plib.top_level()[0]
        p_all = ptop.get_polygons()
        p_half = (paired_die_size_um or die_size_um) / 2.0
        p_die = box(-p_half, -p_half, p_half, p_half)
        p_metal, _, _, _, _ = _reconstruct_tier_metal(
            p_all, p_die, layer=layer, etch_layer=etch_layer, no_cheese_datatype=no_cheese_datatype
        )
        if p_metal is not None:
            other_metal_parts = [g for g in shapely.get_parts(p_metal) if isinstance(g, Polygon)]
            other_tier_tie_polys = _poly_list_from_cell(ptop, ground_bridge_layer) if ground_bridge_layer is not None else []
            cross_ties = _poly_list_from_cell(top, ground_bump_layer)

    # B9: isolated ground islands (after stitching)
    islands = find_isolated_ground_islands(
        metal,
        die_box_um=(-half, -half, half, half),
        min_island_area_um2=max(min_island_area_um2, ignore_islands_smaller_than_pad_um2),
        tie_polys=tie_polys or None,
        cross_tier_metal_parts=other_metal_parts,
        cross_tier_ties=cross_ties,
        other_tier_tie_polys=other_tier_tie_polys,
    )
    for isl in islands:
        issues.append(DrcIssue(
            'B9', 'warning',
            f'Unstitched metal island ({isl["area_um2"]:.0f} um^2), gap {isl["gap_to_ground_um"]:.1f} um to main ground',
            location_um=isl['centroid_um'],
            value=isl['area_um2'],
            extra=isl,
        ))

    # B11: active etches inside edge margin
    inner = die_box.buffer(-edge_margin_um)
    edge_band = die_box.difference(inner)
    if exempt_edge_regions_um:
        exempt_union = unary_union([box(*b) for b in exempt_edge_regions_um])
        edge_band = edge_band.difference(exempt_union)
    edge_etch = etch.intersection(edge_band)
    edge_violations = [g for g in shapely.get_parts(edge_etch) if isinstance(g, Polygon) and g.area > 10.0]
    for ev in edge_violations:
        issues.append(DrcIssue(
            'B11', 'warning',
            f'Etched feature ({ev.area:.0f} um^2) inside {edge_margin_um:.0f} um dicing-edge margin',
            location_um=(round(ev.centroid.x, 1), round(ev.centroid.y, 1)),
            value=round(ev.area, 1),
            limit=edge_margin_um,
        ))

    passed = not any(i.severity == 'error' for i in issues)
    metrics = {
        'gds_mode': gds_mode,
        'polygon_count': poly_count,
        'invalid_polygons': invalid_count,
        'metal_area_mm2': round(float(metal.area) * 1e-6, 4),
        'bounds_um': [round(v, 3) for v in (x0, y0, x1, y1)],
        'raw_isolated_islands': raw_island_count,
        'l22_bridge_ties': len(tie_polys),
        'l30_bump_ties': len(cross_ties) if cross_ties else 0,
        'isolated_islands': len(islands),
        'edge_margin_violations': len(edge_violations),
    }
    return DrcReport(str(path), 'gds', passed, issues, metrics)


def check_design(
    design,
    *,
    allow_airbridges: bool = False,
    clearance_um: float = 180.0,
    min_cross_deg: float = 85.0,
    cpw_width_um: float = 10.0,
    cpw_gap_um: float = 6.0,
    skip_pairs=None,
    connected=None,
    check_priority0_pairs: bool = False,
) -> DrcReport:
    """Run QGeometry-level Stage 1 DRC checks (B1, B2, B5, B6, B7a, B13, B14) on a Qiskit Metal design."""
    issues: list[DrcIssue] = []
    unit_um = float(design.parse_value('1um'))
    min_safe_r_um = 0.5 * cpw_width_um + cpw_gap_um

    path_tbl = design.qgeometry.tables.get('path')
    id_to_name = {c.id: n for n, c in design.components.items()}
    nets = {}
    if path_tbl is not None and len(path_tbl) > 0:
        for row in path_tbl.itertuples():
            if bool(row.subtract):
                continue
            geom = row.geometry
            if geom is None or geom.is_empty:
                continue
            comp_name = id_to_name.get(row.component, f'id_{row.component}')
            coords = list(geom.coords)
            if len(coords) < 2:
                continue

            # B14: degenerate duplicate consecutive points
            pts = np.asarray(coords, dtype=float)
            seg_lens_um = np.linalg.norm(np.diff(pts, axis=0), axis=1) / unit_um
            if np.any(seg_lens_um < 1e-6):
                issues.append(DrcIssue('B14', 'warning', f'{comp_name}: duplicate/zero-length path segment'))
            seg_nz = seg_lens_um[seg_lens_um >= 1e-6]

            # B1 & B2: fillet and segment lengths
            fil = getattr(row, 'fillet', 0.0)
            r_um = float(fil) / unit_um if (fil is not None and not math.isnan(float(fil)) and float(fil) > 0) else 0.0
            if len(seg_nz) >= 2 and r_um > 0:
                if r_um <= min_safe_r_um:
                    issues.append(DrcIssue('B1', 'error',
                                           f'{comp_name}: fillet {r_um:.1f} um <= W/2+S ({min_safe_r_um:.1f} um)',
                                           value=r_um, limit=min_safe_r_um))
                end_min = float(min(seg_nz[0], seg_nz[-1]))
                if end_min + 1e-3 < r_um:
                    issues.append(DrcIssue('B2', 'error',
                                           f'{comp_name}: end segment {end_min:.1f} um < fillet ({r_um:.1f} um)',
                                           value=end_min, limit=r_um))
                if len(seg_nz) > 2:
                    inner_min = float(seg_nz[1:-1].min())
                    if inner_min + 1e-3 < 2.0 * r_um:
                        issues.append(DrcIssue('B2', 'error',
                                               f'{comp_name}: interior segment {inner_min:.1f} um < 2*fillet ({2 * r_um:.1f} um)',
                                               value=inner_min, limit=2.0 * r_um))

            comp_obj = design.components[comp_name] if comp_name in design.components else None
            prio = 0 if (comp_obj is not None and 'purcell' in type(comp_obj).__name__.lower()) else 1
            nets.setdefault(comp_name, {'polys': [], 'priority': prio})['polys'].append(
                [(p[0] / unit_um * 1e-3, p[1] / unit_um * 1e-3) for p in coords]
            )

    # Auto-derive pin-connected neighbor pairs from QRoute pin_inputs AND directly abutted pins (<= 2 um)
    auto_connected: dict[str, set[str]] = {k: set(v) for k, v in (connected or {}).items()}
    pin_pts = []
    for comp_name, comp in design.components.items():
        pi = getattr(comp.options, 'pin_inputs', None) if hasattr(comp, 'options') else None
        if isinstance(pi, dict):
            for key in ('start_pin', 'end_pin'):
                ref = pi.get(key)
                if isinstance(ref, dict) and ref.get('component'):
                    peer = str(ref['component'])
                    auto_connected.setdefault(comp_name, set()).add(peer)
                    auto_connected.setdefault(peer, set()).add(comp_name)
        for pin in getattr(comp, 'pins', {}).values():
            m = pin.middle
            pin_pts.append((comp_name, float(m[0]) / unit_um, float(m[1]) / unit_um))
    for i, (ca, ax, ay) in enumerate(pin_pts):
        for cb, bx, by in pin_pts[i + 1:]:
            if ca != cb and math.hypot(ax - bx, ay - by) <= 2.0:
                auto_connected.setdefault(ca, set()).add(cb)
                auto_connected.setdefault(cb, set()).add(ca)

    # B6: crossings
    all_cross, obl_cross = cpw_clearance.crossing_report(
        nets, min_cross_deg=min_cross_deg, check_priority0_pairs=check_priority0_pairs
    )
    if not allow_airbridges:
        for na, nb, cx, cy, ang in all_cross:
            issues.append(DrcIssue('B6', 'error',
                                   f'Planar crossing (no airbridges): {na} x {nb} at ({cx:.3f}, {cy:.3f}) mm ({ang:.1f} deg)',
                                   location_um=(cx * 1e3, cy * 1e3), value=ang, limit=0.0))
    else:
        for na, nb, cx, cy, ang in obl_cross:
            issues.append(DrcIssue('B6', 'error',
                                   f'Oblique crossing: {na} x {nb} at ({cx:.3f}, {cy:.3f}) mm ({ang:.1f} deg < {min_cross_deg:.0f} deg)',
                                   location_um=(cx * 1e3, cy * 1e3), value=ang, limit=min_cross_deg))

    # B7a: centerline clearance
    cl_bad = cpw_clearance.clearance_violations(
        nets, d_min=clearance_um * 1e-3, min_cross_deg=min_cross_deg,
        skip_pairs=skip_pairs, connected=auto_connected,
        check_priority0_pairs=check_priority0_pairs,
        cpw_width_mm=cpw_width_um * 1e-3, cpw_gap_mm=cpw_gap_um * 1e-3,
    )
    for dist_um, na, nb, cx, cy in cl_bad:
        issues.append(DrcIssue('B7a', 'error',
                               f'Clearance violation: {na} <-> {nb} = {dist_um:.1f} um < {clearance_um:.0f} um',
                               location_um=(cx * 1e3, cy * 1e3), value=dist_um, limit=clearance_um))

    # B13: pin normal unit vector check
    for comp_name, comp in design.components.items():
        for pin_name, pin in getattr(comp, 'pins', {}).items():
            n = np.asarray(pin.normal, dtype=float)
            mag = float(np.linalg.norm(n))
            if abs(mag - 1.0) > 1e-3:
                issues.append(DrcIssue('B13', 'error',
                                       f'{comp_name}.{pin_name}: non-unit pin normal {n.tolist()} (norm={mag:.4f})',
                                       value=mag, limit=1.0))

    # B14: polygon validity
    poly_tbl = design.qgeometry.tables.get('poly')
    if poly_tbl is not None and len(poly_tbl) > 0:
        for row in poly_tbl.itertuples():
            g = row.geometry
            if g is not None and not g.is_empty and not g.is_valid:
                comp_name = id_to_name.get(row.component, f'id_{row.component}')
                issues.append(DrcIssue('B14', 'error', f'{comp_name}.{row.name}: invalid polygon geometry'))

    passed = not any(i.severity == 'error' for i in issues)
    metrics = {
        'net_count': len(nets),
        'crossing_count': len(all_cross),
        'oblique_crossings': len(obl_cross),
        'clearance_violations': len(cl_bad),
        'allow_airbridges': allow_airbridges,
    }
    return DrcReport(getattr(design, 'name', 'design'), 'design', passed, issues, metrics)


def write_html_report(report: DrcReport, out_html: str | Path) -> Path:
    """Write a clean self-contained HTML DRC summary."""
    d = report.to_dict()
    badge = '#16a34a' if d['passed'] else '#dc2626'
    status = 'PASS' if d['passed'] else 'FAIL'
    rows = []
    for iss in d['issues']:
        col = '#dc2626' if iss['severity'] == 'error' else '#d97706'
        loc = f'({iss["location_um"][0]:.1f}, {iss["location_um"][1]:.1f})' if iss['location_um'] else '-'
        rows.append(
            f'<tr><td><b>{html.escape(iss["rule"])}</b></td>'
            f'<td style="color:{col};font-weight:600">{html.escape(iss["severity"].upper())}</td>'
            f'<td>{html.escape(loc)}</td>'
            f'<td>{html.escape(iss["message"])}</td></tr>'
        )
    metric_cards = ''.join(
        f'<div class="card"><div class="k">{html.escape(str(k))}</div><div class="v">{html.escape(str(v))}</div></div>'
        for k, v in d['metrics'].items()
    )
    doc = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>DRC Report - {html.escape(d['target'])}</title>
<style>
body {{ font-family: system-ui, -apple-system, sans-serif; margin: 28px; color: #0f172a; background: #f8fafc; }}
.hdr {{ display:flex; align-items:center; gap:14px; margin-bottom:18px; }}
.badge {{ background:{badge}; color:#fff; padding:4px 12px; border-radius:999px; font-weight:700; font-size:14px; }}
.cards {{ display:flex; flex-wrap:wrap; gap:10px; margin-bottom:20px; }}
.card {{ background:#fff; border:1px solid #e2e8f0; border-radius:8px; padding:10px 14px; min-width:140px; }}
.card .k {{ font-size:11px; color:#64748b; text-transform:uppercase; }}
.card .v {{ font-size:16px; font-weight:600; margin-top:2px; }}
table {{ width:100%; border-collapse:collapse; background:#fff; border:1px solid #e2e8f0; border-radius:8px; overflow:hidden; }}
th, td {{ text-align:left; padding:9px 12px; border-bottom:1px solid #e2e8f0; font-size:13px; }}
th {{ background:#f1f5f9; font-weight:600; }}
</style></head><body>
<div class="hdr"><h1 style="margin:0;font-size:20px">DRC Report: {html.escape(d['target'])}</h1>
<span class="badge">{status}</span></div>
<div class="cards">{metric_cards}</div>
<table><thead><tr><th>Rule</th><th>Severity</th><th>Location (µm)</th><th>Message</th></tr></thead>
<tbody>{''.join(rows) if rows else '<tr><td colspan="4">No DRC issues reported.</td></tr>'}</tbody></table>
</body></html>"""
    out = Path(out_html)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(doc, encoding='utf-8')
    return out


def write_klayout_drc(
    out_path: str | Path,
    *,
    min_metal_um: float = 3.0,
    recommended_metal_um: float = 4.0,
    min_gap_um: float = 3.0,
    recommended_gap_um: float = 4.0,
    edge_margin_um: float = 500.0,
    layer: int = 1,
    die_size_um: float = 10000.0,
) -> Path:
    """Export a ready-to-run KLayout ``.lydrc`` rule deck matching ``skill/chip_drc.md``."""
    half = die_size_um / 2.0
    deck = f"""# Auto-generated KLayout DRC deck (sql-qeda / skill/chip_drc.md)
report("SQL Superconducting Qubit Chip DRC")

metal = input({layer}, 0) | input({layer}, 10) | input({layer}, 11) | input({layer}, 100)
metal = metal.merged
die = polygon_layer
die.insert(box(-{half:.1f}, -{half:.1f}, {half:.1f}, {half:.1f}))
etch = die - metal

# C12a: base-metal width (hard min {min_metal_um:.2f} um error; {recommended_metal_um:.2f} um recommended warning)
metal.width({min_metal_um:.2f}.um, euclidian).output("C12a_min_metal_width_ERROR", "Base metal narrower than hard min {min_metal_um:.2f} um")
metal.width({recommended_metal_um:.2f}.um, euclidian).output("C12a_min_metal_width_WARN", "Base metal below recommended {recommended_metal_um:.2f} um")

# C12b: etch gap / metal-to-metal space (hard min {min_gap_um:.2f} um error; {recommended_gap_um:.2f} um recommended warning)
metal.space({min_gap_um:.2f}.um, euclidian).output("C12b_min_etch_gap_ERROR", "Etch gap narrower than hard min {min_gap_um:.2f} um")
metal.space({recommended_gap_um:.2f}.um, euclidian).output("C12b_min_etch_gap_WARN", "Etch gap below recommended {recommended_gap_um:.2f} um")

# B11: active structures inside dicing-edge margin
inner = die.sized(-{edge_margin_um:.1f}.um)
edge_band = die - inner
(etch & edge_band).output("B11_edge_margin", "Etch feature within {edge_margin_um:.0f} um of dicing edge")

# B9: isolated ground islands (not touching the die perimeter)
perimeter = die - die.sized(-2.0.um)
main_ground = metal.interacting(perimeter)
(metal - main_ground).output("B9_isolated_ground_island", "Metal island disconnected from die-edge ground")
"""
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(deck, encoding='utf-8')
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description='Unified automated superconducting chip DRC engine.')
    ap.add_argument('gds', nargs='?', type=Path, help='Single-die GDS file to check')
    ap.add_argument('--die-size-um', type=float, default=10000.0)
    ap.add_argument('--layer', type=int, default=1)
    ap.add_argument('--edge-margin-um', type=float, default=500.0)
    ap.add_argument('--json', type=Path, dest='json_out', help='Write JSON report')
    ap.add_argument('--html', type=Path, dest='html_out', help='Write HTML summary report')
    ap.add_argument('--write-lydrc', type=Path, help='Generate KLayout .lydrc rule deck and exit')
    args = ap.parse_args(argv)

    if args.write_lydrc:
        out = write_klayout_drc(args.write_lydrc, edge_margin_um=args.edge_margin_um,
                                layer=args.layer, die_size_um=args.die_size_um)
        print(f'wrote {out}')
        if not args.gds:
            return 0
    if not args.gds:
        ap.error('Provide a GDS file or --write-lydrc.')

    rep = check_gds(args.gds, die_size_um=args.die_size_um, layer=args.layer, edge_margin_um=args.edge_margin_um)
    data = rep.to_dict()
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(data, indent=2), encoding='utf-8')
    if args.html_out:
        write_html_report(rep, args.html_out)
    print(json.dumps(data, indent=2))
    return 0 if rep.passed else 1


if __name__ == '__main__':
    raise SystemExit(main())
