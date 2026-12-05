# -*- coding: utf-8 -*-
r"""Custom QComponents for Design18_TiN_TestChip (single-layer TiN characterization chip, no airbridges).

1. ``MeanderTestLine``: 2-port plain CPW meander (2/2 um default) with linear tapers to the 50 ohm feed CPW,
   used with dual external Bias-Ts to measure I* (via S21 phase shift vs Idc), Ic, and Ls.
2. ``HangerQuarterWave``: single-layer quarter-wave CPW hanger resonator (open coupling end parallel to the
   feedline, shorted far end) to extract Ls and Qi across multiple trace widths (2, 4, 10 um).
3. ``FourWireDCBar``: 4-probe Kelvin bridge (I+, V+, V-, I- pads) to measure Rs(T), Tc, and DC Ic.
"""
from math import pi

import numpy as np
from qiskit_metal import Dict, draw
from qiskit_metal.qlibrary.core import QComponent
from shapely.geometry import LineString, Polygon, box
from shapely.ops import unary_union

from metal_width import require_strip


def _arc_points(cx, cy, r, a0, a1, n=24):
    ang = np.linspace(a0, a1, n)
    return list(zip(cx + r * np.cos(ang), cy + r * np.sin(ang)))


class MeanderTestLine(QComponent):
    """2-port plain CPW meander with vertical in/out leads and linear tapers to the feed CPW."""

    default_options = Dict(
        pos_x='-2.0mm', pos_y='0mm', orientation='0', layer='1',
        width='2um', gap='2um', min_feature='2um',
        n_rows='10', row_length='2.4mm', first_row_length='1.2mm',
        turn_radius='200um', lead_length='1.7mm',
        feed_width='24um', feed_gap='6.15um', taper_length='60um',
    )
    component_metadata = Dict(short_name='meander_test', _qgeometry_table_poly='True')

    def make(self):
        p = self.p
        if p.orientation:
            raise ValueError('MeanderTestLine only supports orientation 0')
        w, g, r = p.width, p.gap, p.turn_radius
        n_rows = int(p.n_rows)
        if n_rows % 2:
            raise ValueError('n_rows must be even')
        require_strip(self.name, 'trace width', w, p.min_feature)
        require_strip(self.name, 'gap', g, p.min_feature)
        require_strip(self.name, 'ground strip between rows', 2 * r - w - 2 * g, 0.1)

        L_row, L_first, L_lead = p.row_length, p.first_row_length, p.lead_length
        height = (n_rows - 1) * 2 * r
        y_top = p.pos_y + height / 2
        y_start = y_top + r + L_lead
        x0 = p.pos_x

        pts = [(x0, y_start), (x0, y_top + r)]
        # Quarter turn from -y to +x
        pts += _arc_points(x0 + r, y_top + r, r, pi, 1.5 * pi, 16)[1:]
        x_right = x0 + r + L_first
        x_left = x_right - L_row

        for i in range(n_rows):
            y_row = y_top - i * 2 * r
            if i % 2 == 0:
                pts.append((x_right, y_row))
                if i < n_rows - 1:
                    pts += _arc_points(x_right, y_row - r, r, 0.5 * pi, -0.5 * pi, 24)[1:]
            else:
                pts.append((x_left, y_row))
                if i < n_rows - 1:
                    if i == n_rows - 1:
                        break
                    pts += _arc_points(x_left, y_row - r, r, 0.5 * pi, 1.5 * pi, 24)[1:]

        # Last row ends at x0 + r (going left), then quarter turn down to -y
        y_bot = y_top - (n_rows - 1) * 2 * r
        # Adjust last point of last row so it meets the exit quarter turn at (x0 + r, y_bot)
        pts[-1] = (x0 + r, y_bot)
        pts += _arc_points(x0 + r, y_bot - r, r, 0.5 * pi, pi, 16)[1:]
        y_end = y_bot - r - L_lead
        pts.append((x0, y_end))

        cl = LineString(pts)
        self.line_length_mm = float(cl.length)
        metal = cl.buffer(w / 2, cap_style=2, join_style=2)
        etch = cl.buffer(w / 2 + g, cap_style=2, join_style=2)
        self.add_qgeometry('poly', {'line_metal': metal}, layer=p.layer)
        self.add_qgeometry('poly', {'line_etch': etch}, subtract=True, layer=p.layer)

        # Linear tapers and pins
        fw, fg, tl = p.feed_width, p.feed_gap, p.taper_length
        ov = 0.002
        for pin, y, s in (('in', y_start, 1), ('out', y_end, -1)):
            y0, y1 = y - s * ov, y + s * tl

            def trap(h0, h1):
                return draw.Polygon([(x0 - h0, y0), (x0 - h0, y), (x0 - h1, y1),
                                     (x0 + h1, y1), (x0 + h0, y), (x0 + h0, y0)])

            self.add_qgeometry('poly', {f'taper_{pin}': trap(w / 2, fw / 2)}, layer=p.layer)
            self.add_qgeometry('poly', {f'taper_etch_{pin}': trap(w / 2 + g, fw / 2 + fg)},
                               subtract=True, layer=p.layer)
            pin_line = np.array([(x0, y1 - s * fw / 2), (x0, y1)])
            self.add_pin(pin, pin_line, fw, gap=fg, input_as_norm=True)


class HangerQuarterWave(QComponent):
    """Single-layer hanger quarter-wave CPW resonator positioned to the right (+x) of a vertical feedline.

    ``pos_x``, ``pos_y`` is the centre of the vertical coupling leg (running along y, parallel to the feedline).
    The coupling end (top of the vertical leg) is open-circuited; the far end (after the meander) is shorted to ground.
    """

    default_options = Dict(
        pos_x='1.55mm', pos_y='0mm', orientation='0', layer='1',
        width='2um', gap='2um', min_feature='2um',
        total_length='2.445mm', coupling_length='300um',
        meander_span='650um', turn_radius='60um',
    )
    component_metadata = Dict(short_name='hanger_qw', _qgeometry_table_poly='True')

    def make(self):
        p = self.p
        w, g, r = p.width, p.gap, p.turn_radius
        require_strip(self.name, 'trace width', w, p.min_feature)
        require_strip(self.name, 'gap', g, p.min_feature)

        Lc = p.coupling_length
        span = p.meander_span
        L_target = p.total_length

        # Build path in local coordinates: coupling leg along y from +Lc/2 (open) down to -Lc/2,
        # quarter turn right (+x), then horizontal meander rows until exact total_length is reached.
        pts = [(0.0, Lc / 2), (0.0, -Lc / 2)]
        # Quarter turn from -y to +x (centre at (r, -Lc/2))
        pts += _arc_points(r, -Lc / 2, r, pi, 1.5 * pi, 16)[1:]
        y_cur = -Lc / 2 - r
        x_cur = r
        rem = L_target - LineString(pts).length
        direction = 1  # +1 right, -1 left
        row_idx = 0
        while rem > 0:
            x_edge = r + span if direction == 1 else r + 2 * r
            seg_avail = abs(x_edge - x_cur)
            if rem <= seg_avail:
                pts.append((x_cur + direction * rem, y_cur))
                rem = 0.0
                break
            pts.append((x_edge, y_cur))
            rem -= seg_avail
            x_cur = x_edge
            # Half turn upward (+y) so the meander sits compactly next to the coupling leg
            turn_len = pi * r
            if rem <= turn_len:
                frac = rem / turn_len
                if direction == 1:
                    pts += _arc_points(x_cur, y_cur + r, r, -0.5 * pi, -0.5 * pi + frac * pi, 16)[1:]
                else:
                    pts += _arc_points(x_cur, y_cur + r, r, -0.5 * pi, -0.5 * pi - frac * pi, 16)[1:]
                rem = 0.0
                break
            if direction == 1:
                pts += _arc_points(x_cur, y_cur + r, r, -0.5 * pi, 0.5 * pi, 24)[1:]
            else:
                pts += _arc_points(x_cur, y_cur + r, r, 1.5 * pi, 0.5 * pi, 24)[1:]
            rem -= turn_len
            y_cur += 2 * r
            direction *= -1
            row_idx += 1
            if row_idx > 40:
                raise RuntimeError(f'{self.name}: exceeded max meander rows')

        cl = LineString(pts)
        self.actual_length_mm = float(cl.length)
        metal = cl.buffer(w / 2, cap_style=2, join_style=2)
        # Open-circuit gap at the coupling end (first point), shorted to ground at the far end (last point)
        etch_body = cl.buffer(w / 2 + g, cap_style=2, join_style=2)
        open_cap = box(-w / 2 - g, Lc / 2, w / 2 + g, Lc / 2 + g)
        etch = unary_union([etch_body, open_cap])

        metal = draw.translate(draw.rotate(metal, p.orientation, origin=(0, 0)), p.pos_x, p.pos_y)
        etch = draw.translate(draw.rotate(etch, p.orientation, origin=(0, 0)), p.pos_x, p.pos_y)
        self.add_qgeometry('poly', {'res_metal': metal}, layer=p.layer)
        self.add_qgeometry('poly', {'res_etch': etch}, subtract=True, layer=p.layer)


class FourWireDCBar(QComponent):
    """4-wire Kelvin DC test bar (I+, V+, V-, I- pads) for measuring Rs(T), Tc, and DC Ic."""

    default_options = Dict(
        pos_x='0mm', pos_y='3.55mm', orientation='0', layer='1',
        bridge_width='2um', bridge_length='100um', min_feature='2um',
        pad_size='200um', pad_gap='20um', tap_width='4um',
    )
    component_metadata = Dict(short_name='dc_bar', _qgeometry_table_poly='True')

    def make(self):
        p = self.p
        bw, bl = p.bridge_width, p.bridge_length
        ps, pg, tw = p.pad_size, p.pad_gap, p.tap_width
        require_strip(self.name, 'bridge width', bw, p.min_feature)
        require_strip(self.name, 'voltage tap width', tw, p.min_feature)

        # Central TiN bridge along x from -bl/2 to +bl/2
        # Place I+ (far left), I- (far right), V+ (top-left), V- (top-right) with generous separation
        x_in = bl / 2 + 0.12
        pad_ip = box(-x_in - ps, -ps / 2, -x_in, ps / 2)
        pad_im = box(x_in, -ps / 2, x_in + ps, ps / 2)

        y_vpad = 0.14
        x_vsep = 0.04  # 80 um gap between V+ and V- pads
        pad_vp = box(-x_vsep - ps, y_vpad, -x_vsep, y_vpad + ps)
        pad_vm = box(x_vsep, y_vpad, x_vsep + ps, y_vpad + ps)

        bridge = box(-bl / 2, -bw / 2, bl / 2, bw / 2)
        lead_l = Polygon([(-x_in, -0.02), (-bl / 2, -bw / 2), (-bl / 2, bw / 2), (-x_in, 0.02)])
        lead_r = Polygon([(x_in, -0.02), (bl / 2, -bw / 2), (bl / 2, bw / 2), (x_in, 0.02)])

        # L-shaped voltage taps from (-bl/2, 0) to V+ pad and (+bl/2, 0) to V- pad
        tap_l = LineString([(-bl / 2, 0.0), (-bl / 2, y_vpad * 0.55), (-x_vsep - ps * 0.35, y_vpad + 0.01)]).buffer(tw / 2, cap_style=2, join_style=2)
        tap_r = LineString([(bl / 2, 0.0), (bl / 2, y_vpad * 0.55), (x_vsep + ps * 0.35, y_vpad + 0.01)]).buffer(tw / 2, cap_style=2, join_style=2)

        metal = unary_union([pad_ip, pad_im, pad_vp, pad_vm, bridge, lead_l, lead_r, tap_l, tap_r])
        # Single clean surrounding cutout pocket (no trapped floating ground islands)
        minx, miny, maxx, maxy = metal.bounds
        etch = box(minx - pg, miny - pg, maxx + pg, maxy + pg)

        metal = draw.translate(draw.rotate(metal, p.orientation, origin=(0, 0)), p.pos_x, p.pos_y)
        etch = draw.translate(draw.rotate(etch, p.orientation, origin=(0, 0)), p.pos_x, p.pos_y)
        self.add_qgeometry('poly', {'bar_metal': metal}, layer=p.layer)
        self.add_qgeometry('poly', {'bar_etch': etch}, subtract=True, layer=p.layer)
