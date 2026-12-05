# -*- coding: utf-8 -*-
r"""Geometry check of the Design17 GDS itself (layer 1 = TiN), over the whole chip.

    python -X utf8 -B Design17_TiN_KITWPA/layout/check_gds.py Design17_TiN_KITWPA/gds/<file>_sim.gds

- Nets: exactly two metal pieces, the signal (contains both bond pads) and the ground. One piece would be a
  short; more would be a broken line or a ground island.
- Minimum metal width and minimum gap, by a mitred opening in tiles (right-angle corners are not flagged).
- Etch outside the launch pads stays 500 um from the die edge (B11).
The repository 4 um check does not apply here (user limit: 1.5 um, preferred 2.0 um min; drawn at 2.0/2.0 um).
"""
import argparse
import json

import gdstk
import numpy as np
import shapely
from shapely.geometry import Point, Polygon, box

HALF = 5000.0
PADS = [(-2000.0, 4700.0), (-2000.0, -4700.0)]


def narrow(tree, shapes, limit, complement, tile=500.0, margin=10.0):
    """Places where metal (or its complement, the etch) is narrower than ``limit`` um."""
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
    parser.add_argument('--grid', type=float, default=0.01, help='allowance for GDS rounding (um)')
    args = parser.parse_args()

    top, = gdstk.read_gds(args.gds).top_level()
    raw = [Polygon(q.points).buffer(0) for q in top.get_polygons() if q.layer == 1]
    nets = [n for n in shapely.get_parts(shapely.union_all(raw, grid_size=0.001)) if n.area > 1e-4]
    on_pad = [[i for i, n in enumerate(nets) if n.intersects(Point(q))] for q in PADS]
    nets_ok = len(nets) == 2 and on_pad[0] == on_pad[1] and len(on_pad[0]) == 1

    pieces = [q for q in raw if not q.is_empty]
    tree = shapely.STRtree(pieces)
    width = narrow(tree, pieces, args.min_width - args.grid, False)
    gap = narrow(tree, pieces, args.min_gap - args.grid, True)

    etch = box(-HALF, -HALF, HALF, HALF).difference(shapely.union_all(nets))
    pad_zone = shapely.union_all([box(x - 450, 3950, x + 450, HALF) if y > 0 else box(x - 450, -HALF, x + 450, -3950)
                                  for x, y in PADS])     # launch pads, tapers and feed lines
    bounds = etch.difference(pad_zone).bounds
    edge = HALF - max(abs(v) for v in bounds)

    result = {
        'metal_nets': len(nets), 'net_areas_mm2': sorted(round(n.area / 1e6, 4) for n in nets),
        'pads_on_one_signal_net': nets_ok,
        f'metal_below_{args.min_width}um': len(width), 'width_examples': width[:5],
        f'gap_below_{args.min_gap}um': len(gap), 'gap_examples': gap[:5],
        'rounding_allowance_um': args.grid,
        'etch_to_die_edge_outside_pads_um': round(edge, 1),
    }
    result['passed'] = bool(nets_ok and not width and not gap and edge >= 500)
    print(json.dumps(result, indent=1))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
