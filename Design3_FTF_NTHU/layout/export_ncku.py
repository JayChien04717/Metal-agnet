# -*- coding: utf-8 -*-
r"""Export the Design3 NCKU single-die fab GDS (base metal only, no e-beam alignment marker openings).

Same layout and steps as ``export_tsri.py`` (``placement_tsri.json`` + ``routes_tsri.json``, 4 hooked test
junctions, 5 um corner rounding, die ID, 40 um wafer cheese), but the TSRI A12 ground openings are off. Junctions are not drawn.
The keep-outs of both marker sites are still checked.

Usage (qmetal env):
    python -X utf8 -B Design3_FTF_NTHU/layout/export_ncku.py
"""
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import gdstk

sys.path.insert(0, str(Path(__file__).resolve().parent))
from export_tsri import DESIGN_DIR, LAYOUT_DIR, _etch_upper_left_die_id, d3_build, export_gds, replace_wafer_cheese, \
    wafer_pcb_ports, write_wafer_gds
from export_draft import NO_SITE_MARKS, route_checks
from round_mask import round_mask

DIE_ID = 'FTF01'


def square_die_corners(source, output, half=5000.0, size=5.0):
    """Fill the die outline corners that round_mask rounded."""
    lib = gdstk.read_gds(str(source))
    top, = lib.top_level()
    top.add(*(gdstk.rectangle((sx * half, sy * half), (sx * (half - size), sy * (half - size)), layer=1)
              for sx in (-1, 1) for sy in (-1, 1)))
    lib.write_gds(str(output), max_points=199)


def main():
    design = d3_build.build_design(
        'fab', overrides=NO_SITE_MARKS,
        placement_path=LAYOUT_DIR / 'placement_tsri.json', routes_path=LAYOUT_DIR / 'routes_tsri.json')
    segments = route_checks(design)
    day, rev = design.metadata['layout_revision'].rsplit('_', 1)
    out = DESIGN_DIR / 'gds' / f'Design3_{day}_ncku_{rev}_fab.gds'
    if out.exists():
        raise FileExistsError(out)
    with TemporaryDirectory(dir=out.parent) as tmp:
        raw, staged = Path(tmp) / 'raw.gds', Path(tmp) / out.name
        export_gds(design, str(raw), fab=False)
        write_wafer_gds(raw, staged)
        round_mask(staged, raw, radius_um=5.0)          # corners the QComponents left square (r13 had this step)
        square_die_corners(raw, staged)
        die_id_bounds = _etch_upper_left_die_id(staged, text=DIE_ID)
        cheese = replace_wafer_cheese(staged, launches=wafer_pcb_ports, rounded=True)
        staged.replace(out)
    keepout = design.metadata['keepout_check']
    print(json.dumps(dict(
        gds=out.name, sha256=sha256(out.read_bytes()).hexdigest(), die_id_bounds_um=die_id_bounds,
        shortest_segment_um=segments, route_lengths=design.metadata['route_lengths'],
        keepout={k: keepout[k] for k in ('passed', 'worst_um')},
        cheese={k: cheese[k] for k in ('new_holes', 'pitch_um', 'hole_um', 'edge_um')}), indent=1))


if __name__ == '__main__':
    main()
