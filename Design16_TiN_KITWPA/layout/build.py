# -*- coding: utf-8 -*-
r"""Design16 layout entry point: single-layer TiN kinetic-inductance TWPA (no junctions, no airbridges).

Reads ``placement.json`` and ``routes.json``. From the repository root, in qmetal:

    python -X utf8 -B Design16_TiN_KITWPA/layout/build.py                    # build and print the checks
    python -X utf8 -B Design16_TiN_KITWPA/layout/build.py --export-sim-gds   # also write gds/*_sim.gds
"""
import argparse
import copy
import json
from pathlib import Path
import sys

_ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'code' / 'general' / 'project_paths.py').is_file())
sys.path.insert(0, str(_ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)

DESIGN = project_paths.design_dir(__file__)
LAYOUT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(LAYOUT_DIR / 'components'))

from qiskit_metal import Dict, designs
from qiskit_metal.qlibrary.tlines.straight_path import RouteStraight

from bondpad import add_bond_pad
from check_keepouts import check_keepouts
from fishbone_line import FishboneLine

COMPONENT_REGISTRY = {'FishboneLine': FishboneLine}


def build_design(variant='sim', overrides=None):
    """Build the chip. ``overrides``: {component name: {option: value}}. Only 'sim' exists in Stage 1."""
    if variant != 'sim':
        raise ValueError("Design16 is in Stage 1: only variant='sim' exists")
    placement = json.loads((LAYOUT_DIR / 'placement.json').read_text(encoding='utf-8'))
    routes = json.loads((LAYOUT_DIR / 'routes.json').read_text(encoding='utf-8'))
    overrides = overrides or {}

    chip = placement['chip']
    design = designs.DesignPlanar()
    design.overwrite_enabled = True
    design.chips.main.material = chip['material']
    design.variables['cpw_width'] = chip['cpw_width']
    design.variables['cpw_gap'] = chip['cpw_gap']
    for axis in ('size_x', 'size_y', 'size_z'):
        design.chips.main.size[axis] = chip[axis]

    for name, spec in placement['components'].items():
        if 'pcb_anchor' in spec:
            add_bond_pad(design, name, {**spec['pcb_anchor'], **overrides.get(name, {})})
        else:
            options = {**copy.deepcopy(spec['options']), **overrides.get(name, {})}
            COMPONENT_REGISTRY[spec['class']](design, name, options=Dict(options))

    for name, spec in routes['routes'].items():
        RouteStraight(design, name, Dict(chip='main', trace_width=chip['cpw_width'], trace_gap=chip['cpw_gap'],
                                         pin_inputs=Dict(
                                             start_pin=Dict(component=spec['start'][0], pin=spec['start'][1]),
                                             end_pin=Dict(component=spec['end'][0], pin=spec['end'][1]))))

    design.metadata['layout_revision'] = placement['revision']
    design.metadata['variant'] = variant
    design.metadata['keepout_check'] = check_keepouts(design, min_um=100.0)
    return design


def report(design):
    line = design.components['line']
    keepout = design.metadata['keepout_check']
    for name, comp in design.components.items():
        for pin, data in comp.pins.items():
            print(f'  pin {name}.{pin}: middle {data.middle.round(5)} normal {data.normal.round(3)}')
    info = {
        'revision': design.metadata['layout_revision'],
        'cells': line.n_cells,
        'supercells': line.n_supercells,
        'unloaded_end_cells': list(line.end_cells),
        'line_length_mm': round(line.n_cells * line.pitch, 3),
        'cell_pitch_um': round(line.pitch * 1e3, 4),
        'supercell_um': round(3 * int(line.p.load_period) * line.pitch * 1e3, 3),
        'turn_radius_um': round(line.radius * 1e3, 3),
        'row_pitch_um': round(2 * line.radius * 1e3, 3),
        'ground_strip_um': round(line.bond_strip * 1e3, 3),
        'marker_keepout_min_um': keepout['worst_um'],
        'marker_keepout_passed': keepout['passed'],
    }
    print(json.dumps(info, indent=1))
    return info


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--export-sim-gds', action='store_true')
    args = parser.parse_args()
    chip_design = build_design()
    report(chip_design)
    if args.export_sim_gds:
        from gds_tools import export_gds
        out = DESIGN / 'gds' / f"Design16_{chip_design.metadata['layout_revision']}_sim.gds"
        export_gds(chip_design, str(out))
        print(out)
