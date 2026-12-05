"""Add Manhattan e-beam junctions to an existing NCKU wafer delivery (EbeamJJ version).

Rules: skill/fabrication_output.md section 3, skill/ebeam_junction.md section 6.

* JJ geometry comes from each source Design's ``build_design('fab')`` +
  ``add_ebeam_junctions(manhattan=...)`` (``TransmonJunctionManhattan``,
  ``junction_style='square'``), sized from EJ with ``code/qubit/manhattan_jj_model.py``.
* The base metal is the delivery's positive wafer GDS (``--positive``), copied cell by cell
  (vertex-identical reference layer ``1/0`` + ``99/0``). For Manhattan SQUIDs that positive must
  already hold the SQUID bars + 45-degree leads (``build_design('fab', squid_leads=True)``). JJ polygons are added once to each die-type cell, so
  every die referencing that cell carries the same junctions.
* Checks: die-type cell -> Design matched by layer-1 area against the source single-die GDS;
  every JJ pad overlaps a base-metal lead; the junction square and fingers touch no metal;
  JJ sites are identical across Designs sharing a cell; base layer unchanged.

Example (repo root, qmetal)::

    python -I -X utf8 -B code/fab/ncku_manhattan_ebeam.py \
        --positive "Fabrication output/20261127_EbeamJJ/Laser writer gds/20261127_ncku_d11_d12_ebeamjj_positive.gds" \
        --out "Fabrication output/20261127_EbeamJJ/NCKU ebeam gds/20261127_ncku_d11_d12_ebeamjj_ebeam_NCKU.gds" \
        --record "Fabrication output/20261127_EbeamJJ/tmp/ebeam_record.json" \
        --design D11=Design11_Transmon2Q_Manhattan:<D11 *_ebeamjj_fab.gds> \
        --design D12=Design12_Transmon2Q_TransmissionPurcell:<D12 *_ebeamjj_fab.gds> \
        --ej Q1=9.40,4.70 --ej Q2=7.95,3.98 --ej TC=11.65,11.65 --square tj_m1=0.6 --square tj_m2=1.8
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import warnings
from pathlib import Path

import gdstk
import numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / p) for p in ('code/ebeam', 'code/qubit', 'pattern design/ebeam_junction')]
import manhattan_jj_model as mjm  # noqa: E402
from ebeam_junction_placement import add_ebeam_junctions  # noqa: E402

LAYER_JJ, LAYER_UC = 11, 12
BASE = (1, 0)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_build(design_dir):
    layout = REPO / design_dir / 'layout'
    sys.path.insert(0, str(layout))
    spec = importlib.util.spec_from_file_location(f'{design_dir}_build', layout / 'build.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def junctions_for(design_dir, ej, squares, ra, growth_nm):
    """Build the fab Design, place Manhattan JJs, return (polygons by layer in um, record)."""
    B = load_build(design_dir)
    try:
        design = B.build_design('fab', squid_leads=True)
    except TypeError:                     # Designs without the option (no Manhattan SQUID leads to restore)
        design = B.build_design('fab')
    spec, sizes = {}, {}
    for name, (ej1, ej2) in ej.items():
        opts = mjm.component_options(ej1, ej2, ra=ra, growth_nm=growth_nm)
        spec[name] = opts
        sizes[name] = dict(ej_ghz=[ej1, ej2], square_nm=[float(opts['jj1_square_size'][:-2]),
                                                          float(opts['jj2_square_size'][:-2])])
    for name, side_um in squares.items():
        spec[name] = dict(junction_style='square', jj1_square_size=f'{side_um * 1e3:.0f}nm')
        r = mjm.ej_from_square(side_um, ra, growth_nm)
        sizes[name] = dict(ej_ghz=[r['ej_ghz']], square_nm=[side_um * 1e3])
    for name in spec:
        if name not in design.components or not hasattr(design.components[name], 'manhattan_sites'):
            raise ValueError(f'{design_dir}: {name} has no Manhattan site')
    rec = add_ebeam_junctions(design, manhattan=spec,
                              manhattan_layers=dict(layer_jj=str(LAYER_JJ), layer_jj_undercut=str(LAYER_UC)))
    mm = design.parse_value('1um')
    polys = {LAYER_JJ: [], LAYER_UC: []}
    rows = design.qgeometry.tables['poly']
    for _, r in rows.iterrows():
        layer = int(r['layer'])
        if layer in polys:
            polys[layer].append((r['component'], r['name'], np.asarray(r.geometry.exterior.coords)[:-1] / mm))
    names = {cid: c.name for c, cid in ((c, c.id) for c in design.components.values())}
    polys = {L: [(names[c], n, pts) for c, n, pts in v] for L, v in polys.items()}
    sites = {}
    for name in spec:
        info = design.components[name].manhattan_sites()
        sites[name] = [[s['center'][0] / mm, s['center'][1] / mm] for s in info['sites']]
    return polys, dict(revision=B.REVISION, placements=rec['placements'], sizes=sizes, sites_um=sites)


def cell_metal(cell):
    return unary_union([Polygon(p.points) for p in cell.polygons if (p.layer, p.datatype) == BASE]).buffer(0)


def check_site(metal, jj_main, pad_zone):
    """Pad-to-lead overlaps (um^2, largest first) and metal touched by the fingers + square of one JJ.

    ``pad_zone`` is the union of the undercut pad boxes; the JJ outside it is its fingers and square.
    """
    jj = Polygon(jj_main)
    over = jj.intersection(metal)
    parts = sorted((g.area for g in getattr(over, 'geoms', [over]) if g.area > 0), reverse=True)
    core = jj.difference(pad_zone)
    return parts, core.intersection(metal).area


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n', 1)[0])
    ap.add_argument('--positive', required=True, help='positive wafer GDS of this delivery (base metal)')
    ap.add_argument('--out', required=True, help='e-beam GDS to write')
    ap.add_argument('--record', required=True, help='JSON record (placements, sizes, checks) to write')
    ap.add_argument('--design', action='append', required=True,
                    help='KEY=DesignDir:single_die_fab.gds (die GDS used to match wafer die cells)')
    ap.add_argument('--ej', action='append', default=[], help='COMP=EJ1,EJ2 (GHz) for a SQUID')
    ap.add_argument('--square', action='append', default=[], help='COMP=side_um for a single test JJ')
    ap.add_argument('--ra', type=float, help='RA override (Ohm um^2); default manhattan_jj_model fit')
    ap.add_argument('--growth-nm', type=float, default=0.0)
    a = ap.parse_args()
    warnings.filterwarnings('ignore')

    positive, path, record_path = REPO / a.positive, REPO / a.out, REPO / a.record
    ej = {k: tuple(float(x) for x in v.split(',')) for k, v in (s.split('=') for s in a.ej)}
    squares = {k: float(v) for k, v in (s.split('=') for s in a.square)}
    ra = a.ra if a.ra else mjm.fit_ra(types=mjm.DEFAULT_TYPES)['ra']
    band = None if a.ra else mjm.ra_band()

    spec = {k: v.split(':', 1) for k, v in (s.split('=', 1) for s in a.design)}
    designs = {k: v[0] for k, v in spec.items()}
    built = {k: junctions_for(d, ej, squares, ra, a.growth_nm) for k, d in designs.items()}

    lib = gdstk.read_gds(str(positive))
    cells = {c.name: c for c in lib.cells}
    top = lib.top_level()[0]
    die_cells = sorted({rr.cell.name for r in top.references for rr in r.cell.references})
    # Match die-type cells to Designs by layer-1 area of the source single-die GDS
    src_area = {}
    for k in designs:
        src = gdstk.read_gds(str(REPO / spec[k][1]))
        src_area[k] = cell_metal(src.top_level()[0].copy('flat').flatten()).area
    mapping, checks = {}, {}
    for name in die_cells:
        area = cell_metal(cells[name]).area
        k = min(src_area, key=lambda kk: abs(src_area[kk] - area))
        if abs(src_area[k] - area) > 5e-4 * area:   # wafer die cells lack the die-ID cut (~0.03 % area)
            raise ValueError(f'{name}: layer-1 area {area:.3f} matches no source Design')
        mapping[name] = k

    base_before = {n: [p.points.tobytes() for p in cells[n].polygons] for n in cells}
    for name, k in mapping.items():
        polys, rec = built[k]
        metal = cell_metal(cells[name])
        pad_zone = unary_union([Polygon(p) for c, n, p in polys[LAYER_UC] if 'undercut_pad' in n])
        site_checks = {}
        for comp, pname, pts in polys[LAYER_JJ]:
            parts, core = check_site(metal, pts, pad_zone)
            ok = len(parts) >= 2 and parts[1] > 8.0 and core < 1e-6
            site_checks[f'{comp}/{pname}'] = dict(pad_overlap_um2=[round(x, 3) for x in parts[:2]],
                                                  core_metal_um2=round(core, 6), ok=ok)
            if not ok:
                raise ValueError(f'{name} {comp}/{pname}: pad overlaps {parts[:2]}, core on metal {core}')
        for layer, items in polys.items():
            for _, _, pts in items:
                cells[name].add(gdstk.Polygon(pts, layer=layer, datatype=0))
        checks[name] = dict(design=k, sites=site_checks)

    # Designs sharing site positions must give identical JJs
    keys = list(built)
    same = all(np.allclose(np.concatenate([p for _, _, p in built[keys[0]][0][LAYER_JJ]]),
                           np.concatenate([p for _, _, p in built[k][0][LAYER_JJ]]), atol=1e-6) for k in keys[1:])
    base_same = all(
        [p.points.tobytes() for p in cells[n].polygons[:len(base_before[n])]] == base_before[n]
        and all(p.layer in (LAYER_JJ, LAYER_UC) for p in cells[n].polygons[len(base_before[n]):])
        for n in cells)

    path.parent.mkdir(parents=True, exist_ok=True)
    lib.write_gds(str(path))
    n_jj = {k: len(v[0][LAYER_JJ]) for k, v in built.items()}
    record = dict(
        file=str(path.relative_to(REPO)).replace('\\', '/'), sha256=sha256(path),
        made_from=dict(path=str(positive.relative_to(REPO)).replace('\\', '/'), sha256=sha256(positive)),
        layers={'1/0': 'base metal (reference, vertex-identical to positive)', '99/0': 'wafer guide',
                f'{LAYER_JJ}/0': 'Manhattan JJ main dose', f'{LAYER_UC}/0': 'Manhattan pad undercut / bandage'},
        model=dict(script='code/qubit/manhattan_jj_model.py', ra_ohm_um2=round(ra, 1),
                   ra_iqr=[round(x, 1) for x in band] if band else None, growth_nm=a.growth_nm,
                   source=mjm.SOURCE if not a.ra else 'user --ra', status='estimate'),
        designs={k: dict(design=designs[k], die_gds=spec[k][1], revision=v[1]['revision'], jj_per_die=n_jj[k],
                         sizes=v[1]['sizes'], sites_um=v[1]['sites_um']) for k, v in built.items()},
        die_cell_to_design=mapping,
        checks=dict(base_layer_unchanged=base_same, jj_identical_across_designs=same,
                    dies=len(top.references) - sum(1 for r in top.references if r.cell.name == 'ALIGNMENT_CROSS'),
                    per_die_cell=checks),
    )
    record_path.parent.mkdir(parents=True, exist_ok=True)
    record_path.write_text(json.dumps(record, indent=1), encoding='utf-8')
    print(json.dumps({k: record[k] for k in ('file', 'sha256', 'die_cell_to_design')}, indent=1))
    print('checks:', record['checks']['base_layer_unchanged'], record['checks']['jj_identical_across_designs'],
          record['checks']['dies'], 'dies;', {k: v['jj_per_die'] for k, v in record['designs'].items()}, 'JJ polys/die')


if __name__ == '__main__':
    main()
