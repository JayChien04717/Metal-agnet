# -*- coding: utf-8 -*-
r"""Stage 1 draft: build the current layout, run the basic layout DRC, write only the reference ``*_sim.gds``.

Base: ``placement_tsri.json`` + ``routes_tsri.json`` (the geometry of the delivered r12 / r13 masks).
No site is chosen yet, so the TSRI A12 openings are not drawn; the keep-outs of both sites are still checked.
Layer 1 = metal, layer 50/0 = junction annotations. No fab GDS, e-beam layer or cheese is made here.

Usage (qmetal env):
    python -X utf8 -B Design3_FTF_NTHU/layout/export_draft.py
"""
from hashlib import sha256
import itertools
import json
from pathlib import Path
import sys

_ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'code' / 'general' / 'project_paths.py').is_file())
sys.path.insert(0, str(_ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)

LAYOUT_DIR = Path(__file__).resolve().parent
DESIGN_DIR = project_paths.design_dir(__file__)
sys.path.insert(0, str(LAYOUT_DIR))

import gdstk
import numpy as np

import build as d3_build
from fluxline import T_FLUX_OPTIONS
from gds_tools import export_gds
from route_length_solver import check_min_segments

NO_SITE_MARKS = {'components': {'TSRI_A12': {'ground_opening': 'False', 'include_marks': 'False'}}}


def route_checks(design):
    """Raise on B2 (inner segments >= 2 x fillet) or B6 (crossing centre lines); return the shortest
    segment of each route, end segments included (um)."""
    table = design.qgeometry.tables['path']
    traces = table[~table['subtract'].astype(bool)]
    names = {c.id: n for n, c in design.components.items()}
    routes = [n for n in design.components if n.startswith(('fl_', 'cl_', 'feed_', 'res_'))]
    segments = {}
    for name in routes:
        if name != 'feed_FX1_FX2':          # single straight, no bend
            segments[name] = round(check_min_segments(design, name, raise_on_violation=True)[0] * 1e3, 1)
    lines = [(names[r.component], r.geometry) for r in traces.itertuples()]
    crossing = [(a, b) for (a, ga), (b, gb) in itertools.combinations(lines, 2) if a != b and ga.crosses(gb)]
    if crossing:
        raise ValueError(f'Crossing routes (B6): {crossing}')
    return segments


def main():
    design = d3_build.build_design(
        'sim', overrides=NO_SITE_MARKS,
        placement_path=LAYOUT_DIR / 'placement_tsri.json', routes_path=LAYOUT_DIR / 'routes_tsri.json')
    flux = design.components['TC'].options.flux_bias_line_options
    for key, value in T_FLUX_OPTIONS.items():
        assert flux[key] == value, (key, flux[key], value)
    segments = route_checks(design)
    pins = {p: dict(middle_mm=np.round(v.middle, 4).tolist(), normal=(np.round(v.normal, 3) + 0.0).tolist())
            for p, v in design.components['TC'].pins.items()}
    junctions = [np.asarray(r.geometry.coords) * 1e3 for r in design.qgeometry.tables['junction'].itertuples()]
    widths = [r.width * 1e3 for r in design.qgeometry.tables['junction'].itertuples()]

    out = DESIGN_DIR / 'gds' / f"Design3_{design.metadata['layout_revision']}_sim.gds"
    export_gds(design, str(out))            # also empties the junction table of `design`
    lib = gdstk.read_gds(str(out))
    top, = lib.top_level()
    for coords, width in zip(junctions, widths):
        top.add(*gdstk.FlexPath(coords, width, layer=50).to_polygons())
    lib.write_gds(str(out))

    print(json.dumps(dict(
        gds=out.name, sha256=sha256(out.read_bytes()).hexdigest(), tc_pins=pins,
        shortest_segment_um=segments, route_lengths=design.metadata['route_lengths'],
        keepout={k: design.metadata['keepout_check'][k] for k in ('passed', 'worst_um')},
        junction_annotations=len(junctions)), indent=1))


if __name__ == '__main__':
    main()
