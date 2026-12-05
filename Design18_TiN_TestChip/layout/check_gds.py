# -*- coding: utf-8 -*-
r"""Whole-chip geometry check of Design18_TiN_TestChip GDS (layer 1 = TiN).

    python -X utf8 -B Design18_TiN_TestChip/layout/check_gds.py Design18_TiN_TestChip/gds/<file>_sim.gds

Expected metal nets (5 total):
- ground (includes the 3 shorted quarter-wave hanger resonators)
- test_line_2um signal (connects LP_LINE_IN and LP_LINE_OUT)
- resonator feedline signal (connects LP_RES_IN and LP_RES_OUT)
- dc_bar_2um (4-wire Kelvin bar, isolated from ground)
- dc_bar_10um (4-wire Kelvin bar, isolated from ground)
"""
import argparse
import json

import gdstk
import numpy as np
import shapely
from shapely.geometry import Point, Polygon, box

HALF = 5000.0
LINE_PADS = [(-2000.0, 4700.0), (-2000.0, -4700.0)]
RES_PADS = [(2000.0, 4700.0), (2000.0, -4700.0)]


def narrow(tree, shapes, limit, complement, tile=1000.0, margin=10.0):
    r, found = limit / 2, []
    for x0 in np.arange(-HALF, HALF, tile):
        for y0 in np.arange(-HALF, HALF, tile):
            core = box(x0, y0, x0 + tile, y0 + tile)
            window = core.buffer(margin, join_style=2)
            hits = [shapely.intersection(shapes[i], window) for i in tree.query(window)]
            region = shapely.union_all(hits)
            if complement:
                region = window.intersection(box(-HALF, -HALF, HALF, HALF)).difference(region)
            opened = region.buffer(-r, join_style=2).buffer(r, join_style=2)
            for piece in shapely.get_parts(region.difference(opened.buffer(0.002, join_style=2))):
                c = piece.representative_point()
                if piece.area > 0.02 and core.contains(c):
                    found.append((round(c.x, 2), round(c.y, 2), round(piece.area, 3)))
    return found


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('gds')
    parser.add_argument('--min-width', type=float, default=2.0)
    parser.add_argument('--min-gap', type=float, default=2.0)
    parser.add_argument('--grid', type=float, default=0.01)
    args = parser.parse_args()

    top, = gdstk.read_gds(args.gds).top_level()
    raw = [Polygon(q.points).buffer(0) for q in top.get_polygons() if q.layer == 1]
    nets = [n for n in shapely.get_parts(shapely.union_all(raw, grid_size=0.001)) if n.area > 1e-4]

    line_idx = [[i for i, n in enumerate(nets) if n.intersects(Point(q))] for q in LINE_PADS]
    res_idx = [[i for i, n in enumerate(nets) if n.intersects(Point(q))] for q in RES_PADS]
    nets_ok = (len(nets) == 5
               and line_idx[0] == line_idx[1] and len(line_idx[0]) == 1
               and res_idx[0] == res_idx[1] and len(res_idx[0]) == 1
               and line_idx[0] != res_idx[0])

    pieces = [q for q in raw if not q.is_empty]
    tree = shapely.STRtree(pieces)
    width = narrow(tree, pieces, args.min_width - args.grid, False)
    gap = narrow(tree, pieces, args.min_gap - args.grid, True)

    etch = box(-HALF, -HALF, HALF, HALF).difference(shapely.union_all(nets))
    pad_zone = shapely.union_all([box(x - 450, 3950, x + 450, HALF) if y > 0 else box(x - 450, -HALF, x + 450, -3950)
                                  for x, y in LINE_PADS + RES_PADS])
    bounds = etch.difference(pad_zone).bounds
    edge = HALF - max(abs(v) for v in bounds)

    result = {
        'metal_nets': len(nets), 'net_areas_mm2': sorted(round(n.area / 1e6, 4) for n in nets),
        'signal_nets_ok': nets_ok,
        f'metal_below_{args.min_width}um': len(width), 'width_examples': width[:5],
        f'gap_below_{args.min_gap}um': len(gap), 'gap_examples': gap[:5],
        'etch_to_die_edge_outside_pads_um': round(edge, 1),
    }
    result['passed'] = bool(nets_ok and not width and not gap and edge >= 500)
    print(json.dumps(result, indent=1))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
