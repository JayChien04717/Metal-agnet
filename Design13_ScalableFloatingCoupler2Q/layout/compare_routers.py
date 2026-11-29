# -*- coding: utf-8 -*-
r"""Side-by-side A/B comparison of Router v1 (`octilinear_router.py`) vs general Router v2
(`code/general/octilinear_router_v2.py`) on Design13 Surface-17.

Leaves `build.py` and `octilinear_router.py` untouched; exports two separate GDS + PNG pairs:
  - gds/Design13_r9_router_v1_old_sim.gds  &  fig/chip_router_v1_old.png
  - gds/Design13_r9_router_v2_new_sim.gds  &  fig/chip_router_v2_new.png

Usage:
  & "C:\Users\QEL\miniforge-pypy3\envs\qmetal\python.exe" -I -X utf8 -B Design13_ScalableFloatingCoupler2Q/layout/compare_routers.py [--only both|v1|v2]
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
import time

from shapely.geometry import MultiPoint

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)
DESIGN = project_paths.design_dir(__file__)

import build as d13_build
from gds_tools import export_gds
from octilinear_router_v2 import dir_index, route_qiskit_metal_nets
from octilinear_router_v3 import route_qiskit_metal_nets_v3
from octilinear_router_v4 import route_qiskit_metal_nets_v4
from octilinear_router_fast import route_qiskit_metal_nets_fast


def _make_router_adapter(version: str, auto_assign_pads: bool = False):
    def _route_fn(design, planned_routes, side_exits, pad_pools, h=0.05, d_min=0.18, d_pref=0.25):
        r_hard = d_min + 0.01
        fixed_polylines, fixed_hulls = [], []
        for r in planned_routes:
            pa, _ = d13_build._pin_xy_dir(design, *r['start'])
            pb, _ = d13_build._pin_xy_dir(design, *r['end'])
            poly = [pa] + [tuple(map(float, p)) for p in r['anchors']] + [pb]
            is_fixed_ro = r['name'].startswith(('PF_', 'ro_', 'pf_feed_'))
            fixed_polylines.append((poly, None if is_fixed_ro else d13_build._net_key(r['name'])))
            if r['name'].startswith('ro_') and not r['name'].endswith('_tap') and len(poly) >= 6:
                k_hull = 10 if len(poly) >= 11 else 6
                fixed_hulls.append(MultiPoint(poly[-k_hull:]).convex_hull.buffer(r_hard))

        pad_goals_by_side = {}
        for side, pool in pad_pools.items():
            pad_goals_by_side[side] = [
                (tie_xy, (dir_index(tie_n) + 4) % 8, 'LP_' + pid)
                for pid in pool
                for tie_xy, tie_n in [d13_build._pin_xy_dir(design, 'LP_' + pid, 'tie')]
            ]

        net_specs = []
        for side, items in side_exits.items():
            items.sort(key=lambda it: it['sort_key'])
            pool = pad_pools[side]
            n_it = len(items)
            idxs = ([int(round(k * (len(pool) - 1) / max(1, n_it - 1))) for k in range(n_it)]
                    if n_it > 1 else [len(pool) // 2])
            for it, pi in zip(items, idxs):
                pin_xy, pin_n = d13_build._pin_xy_dir(design, *it['start'])
                prefix = [pin_xy] + [tuple(map(float, p)) for p in it['pre']]
                v = (prefix[-1][0] - prefix[-2][0], prefix[-1][1] - prefix[-2][1]) if len(prefix) >= 2 else pin_n
                d_s = dir_index(v)
                if d_s is None:
                    raise AssertionError(f"{it['name']}: start direction {v} is not octilinear")
                net_specs.append(dict(
                    name=it['name'], key=d13_build._net_key(it['name']),
                    side=side, start=it['start'], prefix=prefix, d_s=d_s,
                    fixed_goal=pad_goals_by_side[side][pi],
                ))

        tie_abs = min(max(abs(v) for v in g[0]) for pool in pad_goals_by_side.values() for g in pool)
        router_call = {'v2': route_qiskit_metal_nets,
                       'v3': route_qiskit_metal_nets_v3,
                       'v4': route_qiskit_metal_nets_v4,
                       'fast': route_qiskit_metal_nets_fast}[version]
        call_h = 0.05 if version == 'fast' else h
        anchors, chosen_pads = router_call(
            design, net_specs,
            fixed_polylines=fixed_polylines,
            fixed_hard_geoms=fixed_hulls,
            pad_pools_by_side=pad_goals_by_side,
            h=call_h, d_min=d_min, d_pref=d_pref,
            die_margin_box=(-tie_abs + 0.02, tie_abs - 0.02, -tie_abs + 0.02, tie_abs - 0.02),
            auto_assign_pads=auto_assign_pads,
        )
        for n in net_specs:
            planned_routes.append(dict(
                name=n['name'], priority=1, start=n['start'], end=(chosen_pads[n['name']], 'tie'),
                anchors=anchors[n['name']], cpw=d13_build.CPW_CTL, fillet=d13_build.FILLET_S17,
            ))
    return _route_fn


def run_variant(label: str, version: str, gds_name: str, png_name: str):
    orig_fn = d13_build._route_control_lines
    try:
        if version in ('v2', 'v3', 'v4', 'fast'):
            d13_build._route_control_lines = _make_router_adapter(version)
        t0 = time.perf_counter()
        design = d13_build.build_design(variant='sim', mode='surface17')
        dt = time.perf_counter() - t0
    finally:
        d13_build._route_control_lines = orig_fn

    gds_path = DESIGN / 'gds' / gds_name
    png_path = DESIGN / 'fig' / png_name
    gds_path.parent.mkdir(parents=True, exist_ok=True)
    png_path.parent.mkdir(parents=True, exist_ok=True)
    export_gds(design, str(gds_path), fab=False, cheese=False)
    s = design._design13_summary
    d13_build.render_multilayer_gds(
        gds_path, png_path,
        title=(f'Design13 r9 — {label} | crossovers={s["n_cpw_airbridges"]}, '
               f'gnd_ab={s["n_ground_airbridges"]}, min_clr={s["min_cpw_clearance_um"]} um ({dt:.1f}s)'),
        figsize=(9.5, 9.5), dpi=180,
    )
    return dict(label=label, time_s=round(dt, 2), gds=str(gds_path), png=str(png_path), **s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--only', choices=('all', 'v1', 'v2', 'v3', 'v4', 'fast'), default='all')
    args = ap.parse_args()

    results = {}
    specs = [
        ('v1', 'Router v1 (Original)', 'Design13_r9_router_v1_old_sim.gds', 'chip_router_v1_old.png'),
        ('v2', 'Router v2 (PathFinder)', 'Design13_r9_router_v2_new_sim.gds', 'chip_router_v2_new.png'),
        ('v3', 'Router v3 (PathFinder + Min-Cross)', 'Design13_r9_router_v3_mincross_sim.gds', 'chip_router_v3_mincross.png'),
        ('v4', 'Router v4 (Free-Pad + Cross-Side Swap)', 'Design13_r9_router_v4_best_sim.gds', 'chip_router_v4_best.png'),
        ('fast', 'Fast Router (16x (c,d) + Ray-Match + Jogs)', 'Design13_r10_router_fast_sim.gds', 'chip_router_fast.png'),
    ]
    for ver, label, gds_n, png_n in specs:
        if args.only in ('all', ver):
            print(f'=== Running {label} ===', flush=True)
            r = run_variant(label, ver, gds_n, png_n)
            results[ver] = r
            print(f'  {ver} done in {r["time_s"]}s | crossovers={r["n_cpw_airbridges"]} '
                  f'| gnd_ab={r["n_ground_airbridges"]} | min_clr={r["min_cpw_clearance_um"]}', flush=True)

    if len(results) >= 2:
        print('\n================ ROUTER COMPARISON ================')
        vers = list(results.keys())
        hdr = f'{"Metric":<30s} | ' + ' | '.join(f'{v:>12s}' for v in vers)
        print(hdr)
        print('-' * len(hdr))
        for title, key in (
            ('Runtime (s)', 'time_s'),
            ('Crossover Airbridges (L20)', 'n_cpw_airbridges'),
            ('Ground Airbridges (L22)', 'n_ground_airbridges'),
            ('Min CPW Clearance (um)', 'min_cpw_clearance_um'),
            ('Max Unstitched Gap (um)', 'ground_bridge_max_gap_um'),
            ('Pad Collisions', 'pad_collisions'),
            ('Oblique Bridges (<85 deg)', 'oblique_bridges'),
        ):
            print(f'{title:<30s} | ' + ' | '.join(f'{str(results[v][key]):>12s}' for v in vers))


if __name__ == '__main__':
    main()
