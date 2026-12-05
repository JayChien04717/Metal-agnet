# -*- coding: utf-8 -*-
r"""Design18 layout entry point: single-layer ~50 nm TiN characterization test chip (I*, Ic, Ls, Qi, Rs, Tc).

    python -X utf8 -B Design18_TiN_TestChip/layout/build.py                    # build and print Stage 1 checks
    python -X utf8 -B Design18_TiN_TestChip/layout/build.py --export-sim-gds   # also write gds/*_sim.gds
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
from test_structures import FourWireDCBar, HangerQuarterWave, MeanderTestLine

COMPONENT_REGISTRY = {
    'MeanderTestLine': MeanderTestLine,
    'HangerQuarterWave': HangerQuarterWave,
    'FourWireDCBar': FourWireDCBar,
}


def build_design(variant='sim', overrides=None):
    if variant != 'sim':
        raise ValueError("Design18 is in Stage 1: only variant='sim' exists")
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
        RouteStraight(design, name, Dict(
            chip='main', trace_width=chip['cpw_width'], trace_gap=chip['cpw_gap'],
            pin_inputs=Dict(
                start_pin=Dict(component=spec['start'][0], pin=spec['start'][1]),
                end_pin=Dict(component=spec['end'][0], pin=spec['end'][1]),
            ),
        ))

    design.metadata['layout_revision'] = placement['revision']
    design.metadata['variant'] = variant
    design.metadata['keepout_check'] = check_keepouts(design, min_um=100.0)
    return design


def report(design):
    keepout = design.metadata['keepout_check']
    for name, comp in design.components.items():
        for pin, data in comp.pins.items():
            print(f'  pin {name}.{pin}: middle {data.middle.round(5)} normal {data.normal.round(3)}')
    info = {
        'revision': design.metadata['layout_revision'],
        'test_line_2um_length_mm': round(design.components['test_line_2um'].line_length_mm, 3),
        'res_2um_length_mm': round(design.components['res_2um'].actual_length_mm, 3),
        'res_4um_length_mm': round(design.components['res_4um'].actual_length_mm, 3),
        'res_10um_length_mm': round(design.components['res_10um'].actual_length_mm, 3),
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
        out = DESIGN / 'gds' / f"Design18_{chip_design.metadata['layout_revision']}_sim.gds"
        out.parent.mkdir(parents=True, exist_ok=True)
        export_gds(chip_design, str(out))
        print(out)
