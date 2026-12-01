# -*- coding: utf-8 -*-
# The grounded return at the launch pad is adapted from launchpad_fluxline.py (LaunchpadFluxLine), supplied by the
# user. That file is modified Qiskit code: (C) Copyright IBM 2017, 2021, Apache License, Version 2.0
# (http://www.apache.org/licenses/LICENSE-2.0). Any modifications or derivative works of this code must retain this
# copyright notice, and modified files need to carry a notice indicating that they have been altered.
# Changes here: standard project BondPad, selectable return side, larger setback and bend radius, other corners
# rounded by corner_rounding.py.
r"""Feed + return pair for flux-line design A (Design3_FL draft, electrically unvalidated).

Both conductors share one slot (cpw_gap | feed | pair_gap | return | cpw_gap) with no ground between them::

    BondPadFluxReturn (local frame, return_side 'right' = -y)         PairedFluxRoute
     ________
    | pad    \____________________ tie    ============ feed   ======+
    |________/       _____________ return ============ return ======+  fluxonium 'flux_line' / 'flux_return'
                    /
                   |  90 degree bend, shorted into the ground beside the pad taper

``PairedFluxRoute`` runs horizontally from the fluxonium, vertically at ``jog_x`` and horizontally into the pad.
Its bends are concentric around the pair centre line (radius ``fillet``), so pair_gap stays constant.
"""
from math import pi

import numpy as np
from qiskit_metal import Dict, draw
from qiskit_metal.qlibrary.core import QComponent

from bondpad import LP_INSET, BondPad
from corner_rounding import round_corners
from metal_width import min_metal_width, require_strip


class BondPadFluxReturn(BondPad):
    """Standard BondPad plus a return conductor grounded beside the taper. Pins: 'tie', 'bond', 'return'."""

    default_options = Dict(return_side='right', pair_gap='6um', ground_bend_radius='30um',
                           ground_setback='40um', ground_fillet_radius='3um')

    def make(self):
        super().make()
        p = self.p
        um = self.design.parse_value('1um')
        w, g, r, x0, port = p.trace_width, p.trace_gap, p.ground_bend_radius, p.ground_setback, p.lead_length
        pitch = w + p.pair_gap
        if not 0 < p.pair_gap < 2 * g:
            raise ValueError('pair_gap must be positive and below 2 x trace_gap (no ground between the pair)')
        if r <= w / 2 + g:
            raise ValueError('ground_bend_radius must exceed trace_width / 2 + trace_gap (DRC B1)')
        if port + 1e-9 < x0 + r:
            raise ValueError('lead_length must be at least ground_setback + ground_bend_radius')
        require_strip(self.name, 'ground beside the taper (ground_setback - trace_width / 2 - trace_gap)',
                      x0 - w / 2 - g, min_metal_width(um))
        side = str(self.options.return_side)
        if side not in ('right', 'left'):
            raise ValueError("return_side must be 'right' (local -y) or 'left' (local +y)")

        y_bend = -pitch - r
        y_short = y_bend - g                                 # the conductor meets the ground here
        arc = [(x0 + r + r * np.cos(a), y_bend + r * np.sin(a)) for a in np.linspace(pi / 2, pi, 13)]
        line = draw.LineString([(port + w, -pitch)] + arc + [(x0, y_short - w)])
        trace = line.buffer(w / 2, cap_style=2).intersection(draw.box(x0 - w, y_short - um, port, 0))
        cut = line.buffer(w / 2 + g, cap_style=2).intersection(draw.box(x0 - w - g, y_short, port, w))
        # Round the ground tip between the bend and the feed slot: without this it narrows to a point.
        f = p.ground_fillet_radius
        slot = draw.union(cut, draw.box(0, -w / 2 - g, port, w / 2 + g))
        closed = slot.buffer(f).buffer(-f)
        cut = draw.union(cut, closed.intersection(draw.box(x0 - w / 2 - g - 2 * f, y_bend, x0 + r, 0)))
        pin = draw.LineString([(port, -pitch + w / 2), (port, -pitch - w / 2)])
        items = [trace, cut, pin]
        if side == 'left':
            items = draw.scale(items, 1, -1, origin=(0, 0))
            items[2] = draw.LineString(list(items[2].coords)[::-1])
        trace, cut, pin = draw.translate(draw.rotate(items, p.orientation, origin=(0, 0)), p.pos_x, p.pos_y)
        self.add_qgeometry('poly', dict(return_trace=trace), layer=p.layer)
        self.add_qgeometry('poly', dict(return_cut=cut), subtract=True, layer=p.layer)
        self.add_pin('return', pin.coords, w, gap=g)
        round_corners(self, pins=('tie', 'return'), min_turn_deg=20)


def add_flux_return_pad(design, name, placement, **options):
    """Place the pad at the position bondpad.add_bond_pad uses for the same PCB anchor."""
    theta = np.radians(float(placement['orientation']))
    x = design.parse_value(placement['pos_x']) + LP_INSET * np.cos(theta)
    y = design.parse_value(placement['pos_y']) + LP_INSET * np.sin(theta)
    return BondPadFluxReturn(design, name, options=dict(
        placement, pos_x=f'{x:.9f}mm', pos_y=f'{y:.9f}mm', **options))


class PairedFluxRoute(QComponent):
    """Feed, return and their shared slot between a fluxonium (``start``) and a BondPadFluxReturn (``end``)."""

    component_metadata = Dict(short_name='pair', _qgeometry_table_path='True')
    default_options = Dict(start='', end='', jog_x='0mm', fillet='99um', trace_width='cpw_width',
                           trace_gap='cpw_gap', hfss_wire_bonds=False)

    def make(self):
        p = self.p
        fx, pad = (self.design.components[str(self.options[k])] for k in ('start', 'end'))
        feed = np.array([fx.pins['flux_line'].middle, pad.pins['tie'].middle], float)
        ret = np.array([fx.pins['flux_return'].middle, pad.pins['return'].middle], float)
        if np.abs(feed[:, 0] - ret[:, 0]).max() > 1e-6:
            raise ValueError('the feed and return pins must be at the same x')
        offset = (feed[:, 1] - ret[:, 1]) / 2
        if abs(offset[0] - offset[1]) > 1e-6:
            raise ValueError('the return is on different sides, or at different pitches, at the two ends')
        half = offset[0]
        (xs, ys), (xe, ye) = (feed + ret) / 2
        travel, rise = np.sign(p.jog_x - xs), np.sign(ye - ys)
        if np.sign(xe - p.jog_x) != travel or rise == 0:
            raise ValueError('jog_x must lie between the fluxonium and the pad, and their y must differ')
        w, g, r = p.trace_width, p.trace_gap, p.fillet
        overlap = self.design.parse_value('1um')
        mid = (ys + ye) / 2

        # A conductor offset by +o in y has radius r -/+ rise * o in the first / second bend. A path row has only one
        # radius, so each line is drawn as two rows that overlap by 2 um halfway along the vertical section.
        for name, o, width, cut in (('trace', half, w, False), ('return_trace', -half, w, False),
                                    ('cut', 0.0, w + 2 * abs(half) + 2 * g, True)):
            jog = p.jog_x - travel * rise * o
            for part, sign, pts in (
                    ('a', -1, [(xs, ys + o), (jog, ys + o), (jog, mid + rise * overlap)]),
                    ('b', 1, [(jog, mid - rise * overlap), (jog, ye + o), (xe, ye + o)])):
                extra = dict(hfss_wire_bonds=bool(self.options.hfss_wire_bonds)) if cut else {}
                self.add_qgeometry('path', {f'{name}_{part}': draw.LineString(pts)}, width=width,
                                   fillet=r + sign * rise * o, subtract=cut, **extra)
