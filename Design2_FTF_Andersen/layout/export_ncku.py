# -*- coding: utf-8 -*-
r"""Export the Design2 NCKU single-die fab GDS (base metal only, no marker openings).

Same steps as ``export_tsri.py`` (feedline corners at |x| = 2750 um, 4 test junctions, 5 um corner rounding, die ID, 40 um cheese) without
the TSRI A12 openings. r14: 4 um ground strip between feedline and resonators, coupling legs 100 um longer.

Usage (qmetal env):
    python -X utf8 -B Design2_FTF_Andersen/layout/export_ncku.py [--output other.gds] [--old-coupling]
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parent))
import export_tsri as T
import gdstk
import shapely
from shapely.affinity import scale, translate
from shapely.geometry import Polygon, box

from round_mask import round_mask

OUT = T.DESIGN_DIR / 'gds' / 'Design2_2026-12-24_ncku_r14_fab.gds'
STRIP_UM, EXTENSION_UM = 4.0, 100.0



def write(metal, path):
    lib = gdstk.Library(unit=1e-6, precision=1e-9)
    lib.new_cell('TOP').add(*T._to_gdstk(metal))
    lib.write_gds(str(path), max_points=199)


def coupons():
    """Cuts (pocket and F / T label), pads and pockets [um] of the test junctions, at the r13 positions."""
    d = T.designs.DesignPlanar()
    d.overwrite_enabled = True
    pockets = {}
    for name, spec in T.COUPONS.items():
        spec = dict(spec, pos_y='-2.95mm') if name in ('TJ_LL', 'TJ_LR') else spec
        c = T.HookedTestJunction(d, name, options=T.Dict(**T.COUPON_COMMON, **spec))
        pockets[name] = scale(c.keepouts()['pocket'], 1000.0, 1000.0, origin=(0, 0))
    out = {True: [], False: []}
    for row in d.qgeometry.tables['poly'].itertuples():
        out[bool(row.subtract)].append(scale(row.geometry, 1000.0, 1000.0, origin=(0, 0)))
    return shapely.union_all(out[True]), shapely.union_all(out[False]), pockets


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--output', type=Path, default=OUT)
    ap.add_argument('--old-coupling', action='store_true', help='2 um strip of r13 (comparison only)')
    a = ap.parse_args()
    if a.output.exists():
        raise FileExistsError(a.output)
    strip = 2.0 if a.old_coupling else STRIP_UM
    ground, nets = T.L2.recover(
        str(T.DESIGN_DIR / 'gds' / 'previous' / 'layout3 ftf.gds'), fab=True, standard_launches=True,
        port_options=T.wafer_pcb_ports, tc_flux_offset_um=3.5, squid_ground_tail_um=7)
    ground = Polygon(ground.exterior, [r for r in ground.interiors if Polygon(r).area >= 30.0]).buffer(0)
    metal = shapely.union_all([ground, *nets.values()])
    if not a.old_coupling:              # after the old 20 um cheese holes are gone
        metal = T.L2.widen_coupling_strip(metal, STRIP_UM, EXTENSION_UM)
    metal = T._shift_feed_corners_inward(metal, 2500.0 + strip - 2.0)
    cut, pads, pockets = coupons()
    clear = T._measure_clearances(metal, T._a12_squares_um(), pockets)
    metal = metal.difference(cut).union(pads)
    with TemporaryDirectory(dir=a.output.parent) as tmp:        # 5 um corners first, then the die ID
        raw, rounded = Path(tmp) / 'raw.gds', Path(tmp) / 'round.gds'
        write(metal, raw)
        round_mask(raw, rounded, radius_um=5.0)
        top, = gdstk.read_gds(str(rounded)).top_level()
        metal = shapely.union_all([Polygon(p.points).buffer(0) for p in top.get_polygons() if p.layer == 1]
                                  + [box(x - 5, y - 5, x + 5, y + 5).intersection(box(-5000, -5000, 5000, 5000))
                                     for x in (-5000, 5000) for y in (-5000, 5000)])   # the die outline stays square
    glyph = T.label_geometry('FTFC00', T.LABEL_SIZE_UM, 10, 400, 30)
    x0, _, _, y1 = glyph.bounds
    write(metal.difference(translate(glyph, -4950.0 - x0, 4950.0 - y1)), a.output)
    cheese = T.replace_wafer_cheese(a.output, launches=T.wafer_pcb_ports, rounded=True)
    print(json.dumps(dict(gds=a.output.name, sha256=sha256(a.output.read_bytes()).hexdigest(),
                          min_clearance_um=min(v['distance_um'] for v in clear.values()),
                          cheese={k: cheese[k] for k in ('new_holes', 'pitch_um', 'hole_um', 'edge_um')})))


if __name__ == '__main__':
    main()
