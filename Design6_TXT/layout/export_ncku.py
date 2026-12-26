# -*- coding: utf-8 -*-
r"""Export the Design6 NCKU single-die fab GDS (base metal only, no marker openings) and its simulation companion.

Built from the current ``build_design`` (r4 readout: parameters/readout_purcell_resonator_pair.json): wafer launches,
Dolan hooks, 4 test junctions, 5 um corner rounding, die ID TXT02, 40 um cheese. Junctions are not drawn.

Usage (qmetal env):
    python -X utf8 -B Design6_TXT/layout/export_ncku.py [--no-cheese --output other.gds]
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

LAYOUT_DIR = Path(__file__).resolve().parent
sys.path[:0] = [str(LAYOUT_DIR), str(LAYOUT_DIR.parents[1] / 'Design3_FTF_NTHU' / 'layout' / 'components')]
import export_tsri as T
import design6_layout as L
from gds_tools import export_gds
import gdstk
import shapely
from shapely.affinity import scale, translate
from shapely.geometry import Polygon, box
from round_mask import round_mask
from verify_masks import check_masks
from xmark import LABEL_SIZE_UM, label_geometry

REV = '2026-12-26_ncku_r4'
DIE_ID = 'TXT02'


def read(path):
    top, = gdstk.read_gds(str(path)).top_level()
    return shapely.union_all([Polygon(p.points).buffer(0) for p in top.get_polygons() if p.layer == 1])


def write(metal, path):
    lib = gdstk.Library(unit=1e-6, precision=1e-9)
    lib.new_cell('TOP').add(*T._to_gdstk(metal))
    lib.write_gds(str(path), max_points=199)


def coupons():
    """Cuts (pocket and T label), pads and pockets [um] of the four transmon test junctions, at the r3 positions."""
    d = T.designs.DesignPlanar()
    d.overwrite_enabled = True
    pockets = {}
    for name, spec in T.COUPONS.items():
        c = T.HookedTestJunction(d, name, options=T.Dict(**T.COUPON_COMMON, **spec, label='T'))
        pockets[name] = scale(c.keepouts()['pocket'], 1000.0, 1000.0, origin=(0, 0))
    out = {True: [], False: []}
    for row in d.qgeometry.tables['poly'].itertuples():
        out[bool(row.subtract)].append(scale(row.geometry, 1000.0, 1000.0, origin=(0, 0)))
    return shapely.union_all(out[True]), shapely.union_all(out[False]), pockets


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--output', type=Path, default=T.DESIGN_DIR / 'gds' / f'Design6_{REV}_txt02_fab.gds')
    ap.add_argument('--no-cheese', action='store_true', help='comparison only')
    a = ap.parse_args()
    out, sim = a.output, a.output.with_name(a.output.name.replace('_txt02_fab.gds', '_sim.gds'))
    if out.exists() or sim.exists() or sim == out:
        raise FileExistsError(f'{out} / {sim}')
    fab = L.build_design(jj_metal=False, fab_contacts=True, wafer_ports=True, marks=False)
    cut, pads, pockets = coupons()
    with TemporaryDirectory(dir=out.parent) as tmp:
        raw, rounded, staged, model = (Path(tmp) / n for n in ('raw.gds', 'round.gds', out.name, sim.name))
        junctions = L.export_simulation_gds(L.build_design(wafer_ports=True, marks=False), model)
        export_gds(fab, str(raw), fab=True, cheese=False)
        metal = read(raw)
        gap = {n: round(p.distance(box(-4990, -4990, 4990, 4990).difference(metal)), 1) for n, p in pockets.items()}
        if min(gap.values()) < 100:
            raise ValueError(f'test junction closer than 100 um to an etch: {gap}')
        write(metal.difference(cut).union(pads), raw)
        round_mask(raw, rounded, 5.0)
        metal = read(rounded).union(shapely.union_all(                                   # the die outline stays square
            [box(x - 5, y - 5, x + 5, y + 5).intersection(box(-5000, -5000, 5000, 5000)) for x in (-5000, 5000) for y in (-5000, 5000)]))
        glyph = label_geometry(DIE_ID, LABEL_SIZE_UM, 10, 400, 30)
        x0, _, _, y1 = glyph.bounds
        write(metal.difference(translate(glyph, -4950.0 - x0, 4950.0 - y1)), staged)
        check_masks(model, staged, junctions, L.build_design(jj_metal=False, wafer_ports=True, marks=False), fab)
        cheese = None if a.no_cheese else T.replace_wafer_cheese(staged, launches=T.wafer_pcb_ports, rounded=True)
        staged.replace(out)
        model.replace(sim)
    print(json.dumps(dict(gds=out.name, sha256=sha256(out.read_bytes()).hexdigest(), sim=sim.name,
                          sim_sha256=sha256(sim.read_bytes()).hexdigest(), test_junction_clearance_um=gap,
                          lengths_mm=fab.metadata['lengths'],
                          cheese=cheese and {k: cheese[k] for k in ('new_holes', 'pitch_um', 'hole_um', 'edge_um', 'islands')})))


if __name__ == '__main__':
    main()
