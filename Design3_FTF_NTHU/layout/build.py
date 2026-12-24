# -*- coding: utf-8 -*-
r"""Single layout entry point for this Design (see ``skill/layout_structure.md``).

Reads ``placement.json`` and ``routes.json`` directly—no simulation imports,
no class monkey-patching, and no post-hoc component deletion.
"""
from collections import OrderedDict
import copy
import json
from pathlib import Path
import sys

_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)

DESIGN_DIR = project_paths.design_dir(__file__)
LAYOUT_DIR = Path(__file__).resolve().parent
COMPONENTS_DIR = LAYOUT_DIR / 'components'
if str(COMPONENTS_DIR) not in sys.path:
    sys.path.insert(0, str(COMPONENTS_DIR))

import numpy as np
from qiskit_metal import Dict, designs
from qiskit_metal.qlibrary.core.qroute import QRoute
from qiskit_metal.qlibrary.couplers.coupled_line_tee import CoupledLineTee
from qiskit_metal.qlibrary.tlines.anchored_path import RouteAnchors
from qiskit_metal.qlibrary.tlines.mixed_path import RouteMixed
from qiskit_metal.qlibrary.tlines.straight_path import RouteStraight


class RoutePolyline(QRoute):
    """Exact waypoint polyline route (supports 45-degree diagonals with native fillet)."""
    default_options = Dict(anchors=OrderedDict())

    def make(self):
        self.set_pin('start')
        self.set_pin('end')
        p = self.p
        sp = self.design.components[p.pin_inputs.start_pin.component].pins[p.pin_inputs.start_pin.pin]
        ep = self.design.components[p.pin_inputs.end_pin.component].pins[p.pin_inputs.end_pin.pin]
        pts = [np.asarray(sp.middle, dtype=float)] + [np.asarray(v, dtype=float) for v in self.options.anchors.values()] + [np.asarray(ep.middle, dtype=float)]
        self.make_elements(np.array(pts, dtype=float))

from bondpad import BondPad, add_bond_pad
from bracket_tmon_dolan import BracketTmonCouplerDolan, BracketTmonCouplerDolanFab
from check_keepouts import check_keepouts, collect_keepouts
from corner_rounding import round_together
from fluxonium_nthu_dolan import FluxoniumArrayJJDolan, MyFluxoniumDolan
from fluxonium_nthu_dolan_fab import MyFluxoniumDolanFab
from junction_test_coupon import HookedTestJunction
from nthu_tiau_marker import TiAuChipMarker
from route_length_solver import check_meander_spacing, check_min_segments, path_length, solve_route_length
from tsri_a12_mark import TSRIA12Mark
from xmark import XMark

COMPONENT_REGISTRY = {
    'BondPad': BondPad,
    'MyFluxoniumDolan': MyFluxoniumDolan,
    'MyFluxoniumDolanFab': MyFluxoniumDolanFab,
    'FluxoniumArrayJJDolan': FluxoniumArrayJJDolan,
    'BracketTmonCouplerDolan': BracketTmonCouplerDolan,
    'BracketTmonCouplerDolanFab': BracketTmonCouplerDolanFab,
    'CoupledLineTee': CoupledLineTee,
    'XMark': XMark,
    'TSRIA12Mark': TSRIA12Mark,
    'TiAuChipMarker': TiAuChipMarker,
    'HookedTestJunction': HookedTestJunction,
}


def _deep_merge(base, patch):
    """Recursively merge ``patch`` into a copy of ``base``."""
    out = copy.deepcopy(base)
    for k, v in (patch or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def _to_metal_dict(obj):
    if isinstance(obj, dict):
        return Dict({k: _to_metal_dict(v) for k, v in obj.items()})
    return obj


def _resolve_coord(design, val):
    """Resolve a numeric coordinate [mm] or pin-relative dict ``{'pin': [c, p], 'axis': 'x'|'y', 'offset': 0}``."""
    if isinstance(val, (int, float)):
        return float(val)
    if isinstance(val, dict) and 'pin' in val:
        comp_name, pin_name = val['pin']
        axis = 0 if val['axis'] == 'x' else 1
        return float(design.components[comp_name].pins[pin_name].middle[axis]) + float(val.get('offset', 0.0))
    raise ValueError(f'Unsupported anchor coordinate specification: {val!r}')


def _build_component(design, name, spec, variant, comp_override=None):
    allowed = spec.get('variants')
    if allowed is not None and variant not in allowed:
        return

    if 'pcb_anchor' in spec:
        anchor = _deep_merge(spec['pcb_anchor'], comp_override or {})
        add_bond_pad(design, name, anchor)
        return

    cls_name = spec.get('variant_classes', {}).get(variant, spec['class'])
    cls = COMPONENT_REGISTRY[cls_name]
    opts = copy.deepcopy(spec.get('options', {}))
    opts = _deep_merge(opts, spec.get(f'{variant}_options'))
    opts = _deep_merge(opts, comp_override)
    cls(design, name, options=_to_metal_dict(opts))


def _build_route(design, name, spec, default_fillet, route_override=None):
    cfg = _deep_merge(spec, route_override)
    rclass = cfg['class']
    pin_inputs = Dict(
        start_pin=Dict(component=cfg['start'][0], pin=cfg['start'][1]),
        end_pin=Dict(component=cfg['end'][0], pin=cfg['end'][1]),
    )
    if rclass == 'RouteStraight':
        RouteStraight(design, name, Dict(chip='main', pin_inputs=pin_inputs))
        return None

    fillet = cfg.get('fillet', default_fillet)
    anchors = OrderedDict(
        (i, np.array([_resolve_coord(design, a[0]), _resolve_coord(design, a[1])], dtype=float))
        for i, a in enumerate(cfg.get('anchors', []))
    )

    if rclass == 'RouteAnchors':
        lead = cfg.get('lead', {'start_straight': '0um', 'end_straight': '0um'})
        RouteAnchors(design, name, Dict(
            chip='main', fillet=fillet, lead=_to_metal_dict(lead),
            anchors=anchors, pin_inputs=pin_inputs,
        ))
        return None

    if rclass == 'RoutePolyline':
        RoutePolyline(design, name, Dict(
            chip='main', fillet=fillet, hfss_wire_bonds=False,
            anchors=anchors, pin_inputs=pin_inputs,
        ))
        return None

    if rclass == 'RouteMixed':
        between = OrderedDict((int(k), v) for k, v in cfg['between_anchors'].items())
        init_len = cfg.get('initial_total_length_mm', cfg.get('target_length_mm'))
        RouteMixed(design, name, Dict(
            chip='main',
            total_length=f'{float(init_len):.4f}mm',
            fillet=fillet,
            hfss_wire_bonds=False,
            meander=_to_metal_dict(cfg.get('meander', {})),
            lead=_to_metal_dict(cfg.get('lead', {})),
            anchors=anchors,
            between_anchors=between,
            pin_inputs=pin_inputs,
        ))
        if 'target_length_mm' in cfg:
            extra_fn = None
            if 'extra_length_path' in cfg:
                ec, en = cfg['extra_length_path']
                extra_fn = lambda d, c=ec, n=en: path_length(d, c, n)
            return solve_route_length(
                design, name, float(cfg['target_length_mm']),
                extra_length_fn=extra_fn,
                tol_mm=float(cfg.get('tol_mm', 0.001)),
                check_segments=bool(cfg.get('check_segments', True)),
            )
        return None

    if rclass == 'UniformMeander':
        return _uniform_meander(design, name, cfg, fillet, pin_inputs)

    raise ValueError(f'Unsupported route class {rclass!r} for route {name!r}')


def _uniform_meander(design, name, cfg, fillet, pin_inputs):
    """Resonator with ``rows`` equal rows at one pitch, from the coupling leg down to the row above the qubit.

    The inner edge is the x of the start pin (end of the coupling leg). ``rows`` must be even, so the last row
    runs inward to the x of the end pin; it lies ``end_offset`` mm above that pin. The row width sets the length.
    """
    rows = int(cfg['rows'])
    if rows % 2:
        raise ValueError(f'{name}: rows must be even')
    leg = cfg['extra_length_path']
    x_in, _ = design.components[cfg['start'][0]].pins[cfg['start'][1]].middle
    x_end, y_end = design.components[cfg['end'][0]].pins[cfg['end'][1]].middle
    table = design.qgeometry.tables['path']
    y_leg = table[(table['component'] == design.components[leg[0]].id) & (table['name'] == leg[1])
                  & ~table['subtract'].astype(bool)].iloc[0].geometry.coords[0][1]
    ys = np.linspace(y_leg, y_end + float(cfg['end_offset']), rows + 1)[1:]
    side = np.sign(x_in - x_end)

    def draw_route(width):
        x_out, pts = x_in + side * width, []
        for i, y in enumerate(ys):
            pts += [(x_in, y), (x_out, y)] if i % 2 == 0 else [(x_out, y), (x_in, y)]
        pts[-1] = (x_end, ys[-1])
        if name in design.components:
            design.delete_component(name)
        RoutePolyline(design, name, Dict(
            chip='main', fillet=fillet, hfss_wire_bonds=False,
            anchors=OrderedDict((i, np.array(q)) for i, q in enumerate(pts)), pin_inputs=pin_inputs))
        return path_length(design, name) + path_length(design, *leg)

    target, width = float(cfg['target_length_mm']), 0.7
    for _ in range(4):                          # the length is linear in the width
        actual = draw_route(width)
        if abs(target - actual) <= 1e-5:
            break
        width = round(width + (target - actual) / rows, 6)
    if abs(target - actual) > 1e-3:
        raise RuntimeError(f'{name}: length {actual:.4f} mm, target {target:.4f} mm')
    return {
        'component': name, 'target_mm': target, 'actual_mm': round(actual, 6), 'error_mm': round(actual - target, 6),
        'row_width_mm': width, 'row_pitch_um': round((y_leg - ys[0]) * 1e3, 2),
        'min_segment_mm': round(check_min_segments(design, name)[0], 6),
        'meander_trench_gap_um': check_meander_spacing(design, name),
    }


def build_design(variant='sim', overrides=None, placement_path=None, routes_path=None,
                 ebeam_junctions=None, ebeam_layers=None, check_keepout_um=100.0):
    """Build the chip design from ``placement.json`` and ``routes.json``.

    Parameters
    ----------
    variant : {'sim', 'process', 'fab'}
        ``'sim'`` builds standard simulation geometry (``jj_metal=True``);
        ``'process'`` uses ``FluxoniumArrayJJDolan`` and ``flux_as_ground='True'`` for Q3D/HFSS;
        ``'fab'`` uses fab components (``jj_metal=False`` + Dolan hooks).
    overrides : dict | None
        Optional nested overrides: ``{'components': {name: {...}}, 'routes': {name: {...}}}``.
    placement_path, routes_path : str | Path | None
        Optional alternate JSON files (e.g. for a site-specific layout revision).
    ebeam_junctions : bool | dict | None
        Fab only. ``True`` uses ``placement.json['ebeam_junctions']``.
    check_keepout_um : float | None
        Minimum keep-out clearance [um] verified when keep-out components are present.
        Pass ``None`` to skip.
    """
    if variant not in ('sim', 'process', 'fab'):
        raise ValueError(f"variant must be 'sim', 'process', or 'fab'; got {variant!r}")
    if ebeam_junctions and variant != 'fab':
        raise ValueError('ebeam_junctions requires variant="fab"')

    placement = json.loads(Path(placement_path or (LAYOUT_DIR / 'placement.json')).read_text(encoding='utf-8'))
    routes_doc = json.loads(Path(routes_path or (LAYOUT_DIR / 'routes.json')).read_text(encoding='utf-8'))
    overrides = overrides or {}
    comp_overrides = overrides.get('components', {})
    route_overrides = overrides.get('routes', {})

    chip = placement['chip']
    design = designs.DesignPlanar()
    design.overwrite_enabled = True
    design.chips.main.material = chip['material']
    design.variables['cpw_width'] = chip['cpw_width']
    design.variables['cpw_gap'] = chip['cpw_gap']
    design.chips.main.size.size_x = chip['size_x']
    design.chips.main.size.size_y = chip['size_y']
    design.chips.main.size.size_z = chip['size_z']

    for comp_name, spec in placement['components'].items():
        _build_component(design, comp_name, spec, variant, comp_overrides.get(comp_name))

    length_report = {}
    default_fillet = routes_doc.get('fillet', '99um')
    for route_name, spec in routes_doc['routes'].items():
        res = _build_route(design, route_name, spec, default_fillet, route_overrides.get(route_name))
        if res is not None:
            length_report[route_name] = res

    # The pockets cross, so their corners are rounded as one shape (after the last rebuild of the length solver).
    round_together([design.components[n] for n in ('FX1', 'FX2', 'TC')])

    if ebeam_junctions:
        from ebeam_junction_placement import add_ebeam_junctions
        spec = placement['ebeam_junctions'] if ebeam_junctions is True else ebeam_junctions
        design.metadata['ebeam_junctions'] = add_ebeam_junctions(design, layers=ebeam_layers, **spec)

    design.metadata['layout_revision'] = placement.get('revision', 'unknown')
    design.metadata['variant'] = variant
    design.metadata['route_lengths'] = length_report

    if check_keepout_um is not None and collect_keepouts(design):
        design.metadata['keepout_check'] = check_keepouts(design, min_um=float(check_keepout_um))

    return design
