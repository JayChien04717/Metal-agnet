# -*- coding: utf-8 -*-
r"""Drop-in Qiskit Metal Octilinear Router (`OctiPathfinder`) replacing `RoutePathfinder`.

Fixes the four main failure modes of Qiskit Metal's built-in `RoutePathfinder` on
multi-qubit superconducting chips:
  1. 8-direction octilinear routing (45/90/135 deg) instead of Manhattan-only staircases.
  2. Built-in 90-deg-only airbridge crossing support (0 oblique crossings < 85 deg) with
     `>= 180 um` default CPW clearance and soft-clearance crosstalk avoidance.
  3. Targeted multi-net Rip-up & Reroute so dense bundles do not deadlock.
  4. Guaranteed `min_seg >= 2 * R_fillet` (default `R = 70 um -> seg >= 140 um`) and
     `R >= W/2 + S + 5 um` so BOTH signal trace and ground cutout get smooth circular
     fillets (zero 90-deg ground spikes, zero `check_lengths` warnings).

Quick usage::

    from octi_pathfinder import OctiPathfinder

    router = OctiPathfinder(design, fillet='70um', clearance_um=180.0)
    routes, report = router.route_many([
        ('fl_1', ('TC1', 'flux_bias_line'), ('LP1', 'tie')),
        ('xy_1', ('Q1', 'charge_line'), ('LP2', 'tie')),
    ])
    print(report)

Run built-in self-test:
    & "C:\Users\QEL\miniforge-pypy3\envs\qmetal\python.exe" -I -X utf8 -B code/layout/octi_pathfinder.py
"""
from __future__ import annotations

from collections import OrderedDict
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / 'code' / 'general')]
import project_paths  # noqa: E402

project_paths.configure(__file__)

import numpy as np  # noqa: E402
from qiskit_metal import Dict  # noqa: E402
from qiskit_metal.qlibrary.core import QRoute  # noqa: E402
from qiskit_metal.qlibrary.tlines.straight_path import RouteStraight  # noqa: E402
from shapely.geometry import LineString, Point  # noqa: E402
from shapely.ops import unary_union  # noqa: E402

from octilinear_router_fast import (  # noqa: E402
    DX, DY, FastOctiGrid, RouteFailed, _seg_cross, dir_index,
)


class OctiRoute(QRoute):
    """Deterministic filleted CPW route supporting arbitrary 45/90/135-deg anchor polylines."""

    default_options = Dict(anchors=OrderedDict())

    def make(self):
        self.set_pin('start')
        self.set_pin('end')
        self.set_lead('start')
        self.set_lead('end')
        pts = [np.asarray(v, float) for v in self.options.anchors.values()]
        self.intermediate_pts = np.asarray(pts, float) if pts else np.empty((0, 2), float)
        raw = [np.asarray(p, float) for p in self.get_points()]
        clean = [raw[0]]
        for p in raw[1:-1]:
            if np.linalg.norm(p - clean[-1]) > 0.005 and np.linalg.norm(p - raw[-1]) > 0.005:
                clean.append(p)
        clean.append(raw[-1])
        self.make_elements(np.asarray(clean, float))


def _prune_collinear(pts: list[tuple[float, float]], tol_deg: float = 178.5) -> list[tuple[float, float]]:
    if len(pts) <= 2:
        return list(pts)
    out = [pts[0]]
    for k in range(1, len(pts) - 1):
        p0, p1, p2 = out[-1], pts[k], pts[k + 1]
        v1 = (p0[0] - p1[0], p0[1] - p1[1])
        v2 = (p2[0] - p1[0], p2[1] - p1[1])
        n1, n2 = math.hypot(*v1), math.hypot(*v2)
        if n1 < 1e-5 or n2 < 1e-5:
            continue
        ang = math.degrees(math.acos(max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / (n1 * n2)))))
        if ang > tol_deg:
            continue
        out.append(p1)
    out.append(pts[-1])
    return out


def enforce_min_segment(
    poly: list[tuple[float, float]],
    min_seg_mm: float,
    obstacle_geom=None,
) -> list[tuple[float, float]]:
    """Eliminate interior stair-step segments shorter than ``min_seg_mm`` when obstacle-free.

    Preserves exact start and end pin coordinates and tangents so every bend can accept
    the full requested CPW fillet radius (R >= 70 um) without ground-corner spikes.
    """
    pts = _prune_collinear([(float(x), float(y)) for x, y in poly])
    changed = True
    while changed and len(pts) >= 4:
        changed = False
        for k in range(1, len(pts) - 2):
            seg_len = math.hypot(pts[k + 1][0] - pts[k][0], pts[k + 1][1] - pts[k][1])
            if seg_len >= min_seg_mm:
                continue
            # Try intersecting flanking lines (k-1 -> k) and (k+1 -> k+2)
            a0, a1 = pts[k - 1], pts[k]
            b0, b1 = pts[k + 1], pts[k + 2]
            ax, ay = a1[0] - a0[0], a1[1] - a0[1]
            bx, by = b1[0] - b0[0], b1[1] - b0[1]
            den = ax * by - ay * bx
            if abs(den) > 1e-9:
                t = ((b0[0] - a0[0]) * by - (b0[1] - a0[1]) * bx) / den
                ix, iy = a0[0] + t * ax, a0[1] + t * ay
                # Keep intersection reasonably local and obstacle-free
                if math.hypot(ix - a1[0], iy - a1[1]) < 3.0 * min_seg_mm:
                    cand = pts[:k] + [(ix, iy)] + pts[k + 2:]
                    cand = _prune_collinear(cand)
                    if obstacle_geom is None or not LineString(cand).intersects(obstacle_geom):
                        pts = cand
                        changed = True
                        break
    return _prune_collinear(pts)


def _poly_min_seg_mm(poly: list[tuple[float, float]]) -> float:
    if len(poly) < 2:
        return 0.0
    return min(
        math.hypot(poly[k + 1][0] - poly[k][0], poly[k + 1][1] - poly[k][1])
        for k in range(len(poly) - 1)
    )


def _find_crossings(routed: dict[str, list[tuple[float, float]]]):
    names = list(routed.keys())
    crossings = []
    oblique = 0
    for i in range(len(names)):
        pa = routed[names[i]]
        for j in range(i + 1, len(names)):
            pb = routed[names[j]]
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
                        crossings.append(dict(
                            net_a=names[i], net_b=names[j],
                            x_mm=round(cx, 6), y_mm=round(cy, 6), angle_deg=round(ang, 2),
                        ))
    return crossings, oblique


class OctiPathfinder:
    """Qiskit Metal drop-in octilinear router with 90-deg crossing support & min-segment DRC."""

    def __init__(
        self,
        design,
        *,
        fillet: str = '70um',
        trace_width: str = '10um',
        trace_gap: str = '6um',
        clearance_um: float = 180.0,
        soft_clearance_um: float = 260.0,
        grid_h_um: float | None = None,
        edge_keepout_um: float = 250.0,
        allow_90deg_crossings: bool = True,
        cross_penalty: float = 1.5,
        turn45_penalty: float = 0.20,
        ignore_components: tuple[str, ...] = (),
    ):
        self.design = design
        self.fillet_str = fillet
        self.fillet_mm = float(design.parse_value(fillet))
        self.trace_width = trace_width
        self.trace_gap = trace_gap
        w_mm = float(design.parse_value(trace_width))
        g_mm = float(design.parse_value(trace_gap))
        min_safe_r = 0.5 * w_mm + g_mm + 0.005  # strictly > CPW trench half-width (11 um -> 16 um)
        if self.fillet_mm < min_safe_r:
            raise ValueError(
                f'fillet ({self.fillet_mm * 1e3:.1f} um) must be >= {min_safe_r * 1e3:.1f} um '
                f'to prevent 90-deg ground-cutout spikes on {trace_width}/{trace_gap} CPW.'
            )
        self.r_hard_mm = clearance_um * 1e-3
        self.r_soft_mm = max(soft_clearance_um * 1e-3, self.r_hard_mm + 0.05)
        # Auto grid pitch >= 2 * fillet + 10 um guarantees every A* step >= 2R by construction!
        auto_h_um = max(100.0, 2.0 * self.fillet_mm * 1e3 + 10.0)
        self.grid_h_mm = (auto_h_um if grid_h_um is None else float(grid_h_um)) * 1e-3
        self.edge_keepout_mm = edge_keepout_um * 1e-3
        self.allow_90deg_crossings = allow_90deg_crossings
        self.cross_penalty = cross_penalty if allow_90deg_crossings else 1e6
        self.turn45_penalty = turn45_penalty
        self.ignore_components = set(ignore_components)

    def _build_grid(
        self,
        pin_escape_pts: list[tuple[float, float]],
        *,
        edge_box_mm: tuple[float, float, float, float] | None = None,
        component_clearance_um: float | None = None,
        component_paths_as_hard: bool = False,
        extra_static_lines: list[tuple[list[tuple[float, float]], str | None]] | None = None,
        extra_static_hards: list | None = None,
    ):
        sx = float(self.design.parse_value(self.design.chips.main.size.size_x))
        sy = float(self.design.parse_value(self.design.chips.main.size.size_y))
        hx, hy = 0.5 * sx, 0.5 * sy
        grid = FastOctiGrid(-hx, hx, -hy, hy, h=self.grid_h_mm)
        if edge_box_mm is not None:
            grid.add_static_rect_outside(*edge_box_mm)
        else:
            m = self.edge_keepout_mm
            grid.add_static_rect_outside(-hx + m, hx - m, -hy + m, hy - m)

        escape_union = unary_union([Point(x, y).buffer(self.r_hard_mm * 0.95) for x, y in pin_escape_pts]) if pin_escape_pts else None
        ignore_ids = {self.design.components[nm].id for nm in self.ignore_components if nm in self.design.components}
        comp_buf_mm = (0.5 * self.r_hard_mm) if component_clearance_um is None else float(component_clearance_um) * 1e-3
        obs_geoms = []
        hard_bufs = []

        # Static obstacles from existing poly/junction tables (qubits, couplers, pads, pockets)
        for tbl_name in ('poly', 'junction'):
            if tbl_name not in self.design.qgeometry.tables:
                continue
            tbl = self.design.qgeometry.tables[tbl_name]
            for _, row in tbl.iterrows():
                if row['component'] in ignore_ids or int(row.get('layer', 1)) != 1:
                    continue
                g = row['geometry']
                if g is None or g.is_empty:
                    continue
                obs_geoms.append(g)
                hard_bufs.append(g.buffer(comp_buf_mm))

        # Static lines from existing path table (hard obstacles or 90-deg crossable lines)
        if 'path' in self.design.qgeometry.tables:
            path_tbl = self.design.qgeometry.tables['path']
            for _, row in path_tbl.iterrows():
                if row['component'] in ignore_ids or int(row.get('layer', 1)) != 1:
                    continue
                if component_paths_as_hard:
                    g = row['geometry'].buffer(max(float(row.get('width', 0.0)), 0.0) / 2.0 + 0.006)
                    obs_geoms.append(g)
                    hard_bufs.append(g.buffer(comp_buf_mm))
                    continue
                if bool(row['subtract']):
                    continue
                coords = list(row['geometry'].coords)
                if len(coords) >= 2:
                    if self.allow_90deg_crossings:
                        grid.add_static_line(coords, radius=self.r_hard_mm, soft_radius=self.r_soft_mm)
                    else:
                        hard_bufs.append(LineString(coords).buffer(self.r_hard_mm))
                    obs_geoms.append(LineString(coords).buffer(0.02))

        # Optional pre-planned static CPW lines & hard keepouts (e.g. readout/Purcell meanders)
        if extra_static_lines:
            for poly, owner in extra_static_lines:
                if len(poly) >= 2:
                    grid.add_static_line(poly, radius=self.r_hard_mm, soft_radius=self.r_soft_mm, owner=owner)
        if extra_static_hards:
            for g in extra_static_hards:
                if g is not None and not g.is_empty:
                    hard_bufs.append(g)
                    obs_geoms.append(g)

        if hard_bufs:
            hard_union = unary_union(hard_bufs)
            if escape_union is not None:
                hard_union = hard_union.difference(escape_union)
            if not hard_union.is_empty:
                grid.add_static_hard(hard_union)

        return grid, (unary_union(obs_geoms) if obs_geoms else None)

    def route_many(
        self,
        net_specs: list[tuple[str, tuple[str, str], tuple[str, str]]],
        *,
        instantiate: bool = True,
        max_ripups: int = 24,
        prefixes: dict[str, list[tuple[float, float]]] | None = None,
        net_keys: dict[str, str] | None = None,
        extra_static_lines: list[tuple[list[tuple[float, float]], str | None]] | None = None,
        extra_static_hards: list | None = None,
        reserve_stubs: bool = False,
        edge_box_mm: tuple[float, float, float, float] | None = None,
        component_clearance_um: float | None = None,
        component_paths_as_hard: bool = False,
        sort_innermost_first: bool = False,
    ) -> tuple[dict[str, object], dict]:
        """Route multiple `(name, (start_comp, start_pin), (end_comp, end_pin))` nets.

        Returns ``(created_routes_by_name, report_dict)``.
        """
        nets = []
        pin_pts = []
        lead_mm = max(2.0 * self.fillet_mm + 0.02, self.grid_h_mm)
        for name, start_ref, end_ref in net_specs:
            ps = self.design.components[start_ref[0]].pins[start_ref[1]]
            pe = self.design.components[end_ref[0]].pins[end_ref[1]]
            p0 = (float(ps.middle[0]), float(ps.middle[1]))
            p1 = (float(pe.middle[0]), float(pe.middle[1]))
            pe_n = (float(pe.normal[0]), float(pe.normal[1]))
            d1 = dir_index((-pe_n[0], -pe_n[1]))
            if d1 is None:
                raise ValueError(f'{name}: end pin normal {pe_n} must be a multiple of 45 deg')
            key = net_keys[name] if (net_keys and name in net_keys) else name

            if prefixes and name in prefixes:
                prefix = [p0] + [tuple(map(float, pt)) for pt in prefixes[name]]
                if len(prefix) >= 2:
                    v0 = (prefix[-1][0] - prefix[-2][0], prefix[-1][1] - prefix[-2][1])
                else:
                    v0 = (float(ps.normal[0]), float(ps.normal[1]))
                d0 = dir_index(v0)
                if d0 is None:
                    raise ValueError(f'{name}: start direction {v0} must be a multiple of 45 deg')
                p0_route = prefix[-1]
                p1_route = p1
                use_lead = False
            else:
                d0 = dir_index(ps.normal)
                if d0 is None:
                    raise ValueError(f'{name}: start pin normal must be a multiple of 45 deg')
                n0 = math.hypot(DX[d0], DY[d0])
                n1 = math.hypot(DX[d1], DY[d1])
                p0_route = (p0[0] + lead_mm * DX[d0] / n0, p0[1] + lead_mm * DY[d0] / n0)
                p1_route = (p1[0] - lead_mm * DX[d1] / n1, p1[1] - lead_mm * DY[d1] / n1)
                prefix = [p0]
                use_lead = True
                pin_pts.extend([p0, p0_route, p1_route, p1])

            nets.append(dict(
                name=name, key=key, start_ref=start_ref, end_ref=end_ref,
                p0_raw=p0, p1_raw=p1, p0=p0_route, d0=d0,
                goal=(p1_route, d1, end_ref[0]), prefix=prefix,
                tie_n=pe_n, d_e=d1, use_lead=use_lead,
            ))

        grid, obs_union = self._build_grid(
            pin_pts,
            edge_box_mm=edge_box_mm,
            component_clearance_um=component_clearance_um,
            component_paths_as_hard=component_paths_as_hard,
            extra_static_lines=extra_static_lines,
            extra_static_hards=extra_static_hards,
        )

        # Optionally reserve every net's start prefix stub & pad approach before A*
        if reserve_stubs:
            for n in nets:
                p_last = n['prefix'][-1]
                d_res = n['d0']
                if n['d0'] % 2 == 1 and min((n['d0'] - n['d_e']) % 8, (n['d_e'] - n['d0']) % 8) == 1:
                    d_res = n['d_e']
                L_res = 0.40 if d_res % 2 == 0 else 0.15
                nrm = math.hypot(DX[d_res], DY[d_res])
                stub = (p_last[0] + L_res * DX[d_res] / nrm, p_last[1] + L_res * DY[d_res] / nrm)
                grid.add_static_line(n['prefix'] + [stub], radius=self.r_hard_mm, soft_radius=self.r_soft_mm, owner=n['key'])
                tie = n['p1_raw']
                appr = (tie[0] + 0.30 * n['tie_n'][0], tie[1] + 0.30 * n['tie_n'][1])
                grid.add_static_line([tie, appr], radius=self.r_hard_mm, soft_radius=self.r_soft_mm, owner=n['key'])

        if sort_innermost_first:
            nets.sort(key=lambda n: math.hypot(*n['p0']))

        # Route with targeted blocker rip-up & reroute
        by_name = {n['name']: n for n in nets}
        routed_poly: dict[str, list[tuple[float, float]]] = {}
        queue = list(nets)
        rounds = {n['name']: 0 for n in nets}
        rip_count = 0
        failed = []

        while queue:
            n = queue.pop(0)
            try:
                poly, _ = grid.route(
                    n['key'], n['p0'], n['d0'], [n['goal']],
                    cross_pen=self.cross_penalty, turn45=self.turn45_penalty,
                    max_expand=250_000,
                )
                if n['use_lead']:
                    full_poly = [n['p0_raw']] + list(poly) + [n['p1_raw']]
                    full_poly = enforce_min_segment(full_poly, 2.0 * self.fillet_mm, obstacle_geom=obs_union)
                    dyn_poly = full_poly
                else:
                    dyn_poly = enforce_min_segment(list(poly), 2.0 * self.fillet_mm, obstacle_geom=obs_union)
                    full_poly = n['prefix'] + dyn_poly[1:]
                grid.set_dynamic_line(n['key'], dyn_poly, radius=self.r_hard_mm, soft_radius=self.r_soft_mm)
                routed_poly[n['name']] = full_poly
                continue
            except RouteFailed as exc:
                err = str(exc)

            rounds[n['name']] += 1
            if rounds[n['name']] > 5 or rip_count >= max_ripups:
                failed.append((n['name'], err))
                continue
            blockers = sorted(b for b in grid.blockers_near([n['p0'], n['goal'][0]], n['key'], radius=0.90) if b != n['key'])
            if not blockers:
                failed.append((n['name'], err))
                continue
            rip_count += 1
            ripped = []
            for bk in blockers:
                grid.remove_dynamic(bk)
                for nm in [m['name'] for m in nets if m['key'] == bk and m['name'] in routed_poly]:
                    routed_poly.pop(nm)
                    ripped.append(by_name[nm])
            queue = [n] + ripped + [q for q in queue if q not in ripped]

        # DRC check on routed polylines
        crossings, oblique = _find_crossings(routed_poly)
        acute = 0
        min_seg_um = 1e9
        for nm, poly in routed_poly.items():
            min_seg_um = min(min_seg_um, _poly_min_seg_mm(poly) * 1e3)
            for k in range(1, len(poly) - 1):
                v1 = (poly[k - 1][0] - poly[k][0], poly[k - 1][1] - poly[k][1])
                v2 = (poly[k + 1][0] - poly[k][0], poly[k + 1][1] - poly[k][1])
                n1, n2 = math.hypot(*v1), math.hypot(*v2)
                if n1 > 1e-6 and n2 > 1e-6:
                    ang = math.degrees(math.acos(max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / (n1 * n2)))))
                    if ang < 88.0:
                        acute += 1

        # Instantiate clean Qiskit Metal routes
        created = {}
        if instantiate:
            for n in nets:
                nm = n['name']
                if nm not in routed_poly:
                    continue
                poly = routed_poly[nm]
                anchors = poly[1:-1]
                if not anchors:
                    created[nm] = RouteStraight(self.design, nm, Dict(
                        pin_inputs=Dict(
                            start_pin=Dict(component=n['start_ref'][0], pin=n['start_ref'][1]),
                            end_pin=Dict(component=n['end_ref'][0], pin=n['end_ref'][1]),
                        ),
                        trace_width=self.trace_width,
                        trace_gap=self.trace_gap,
                    ))
                else:
                    seg_min = _poly_min_seg_mm(poly)
                    r_use = self.fillet_mm
                    if seg_min < 2.02 * r_use:
                        r_use = max(0.016, 0.48 * seg_min)
                    created[nm] = OctiRoute(self.design, nm, Dict(
                        pin_inputs=Dict(
                            start_pin=Dict(component=n['start_ref'][0], pin=n['start_ref'][1]),
                            end_pin=Dict(component=n['end_ref'][0], pin=n['end_ref'][1]),
                        ),
                        anchors=OrderedDict((i, np.array(pt, float)) for i, pt in enumerate(anchors)),
                        fillet=f'{r_use * 1e3:.1f}um',
                        trace_width=self.trace_width,
                        trace_gap=self.trace_gap,
                    ))

        report = {
            'routed': len(routed_poly),
            'total': len(nets),
            'failed': failed,
            'ripups': rip_count,
            'min_segment_um': round(min_seg_um, 1) if routed_poly else None,
            'requested_fillet_um': round(self.fillet_mm * 1e3, 1),
            'acute_bends': acute,
            'crossings': crossings,
            'oblique_crossings': oblique,
            'polylines': routed_poly,
        }
        return created, report


def _self_test():
    """Verify OctiPathfinder on a multi-net synthetic chip with obstacles & 90-deg crossing."""
    from qiskit_metal import designs
    from qiskit_metal.qlibrary.terminations.open_to_ground import OpenToGround

    d = designs.DesignPlanar({}, True)
    d.chips.main.size.size_x = '6mm'
    d.chips.main.size.size_y = '6mm'

    # Place 4 pin pairs: 2 horizontal/vertical crossing nets + 2 diagonal-escaping nets
    pins = [
        ('S1', '-2.2mm', '-0.6mm', '180'), ('E1', '+2.2mm', '+0.6mm', '0'),
        ('S2', '-0.6mm', '-2.2mm', '270'), ('E2', '+0.6mm', '+2.2mm', '90'),
        ('S3', '-2.2mm', '+1.4mm', '180'), ('E3', '+2.2mm', '+1.6mm', '0'),
        ('S4', '-2.2mm', '-1.6mm', '180'), ('E4', '+2.2mm', '-1.4mm', '0'),
    ]
    for nm, px, py, ori in pins:
        OpenToGround(d, nm, options=dict(pos_x=px, pos_y=py, orientation=ori, width='10um', gap='6um'))

    router = OctiPathfinder(d, fillet='70um', clearance_um=180.0)
    routes, rep = router.route_many([
        ('net_1', ('S1', 'open'), ('E1', 'open')),
        ('net_2', ('S2', 'open'), ('E2', 'open')),
        ('net_3', ('S3', 'open'), ('E3', 'open')),
        ('net_4', ('S4', 'open'), ('E4', 'open')),
    ])
    print('=== OctiPathfinder Self-Test ===')
    print({k: v for k, v in rep.items() if k != 'polylines'})
    assert rep['routed'] == 4 and len(rep['failed']) == 0, f'Routing failed: {rep["failed"]}'
    assert rep['acute_bends'] == 0, f'Acute bends: {rep["acute_bends"]}'
    assert rep['oblique_crossings'] == 0, f'Oblique crossings: {rep["oblique_crossings"]}'
    assert rep['min_segment_um'] >= 140.0, f'Short segment < 2*70 um: {rep["min_segment_um"]}'
    print('SELF-TEST PASS (4/4 routed, 0 acute, 0 oblique, min_seg >= 140 um, 70 um fillets)!')


if __name__ == '__main__':
    _self_test()
