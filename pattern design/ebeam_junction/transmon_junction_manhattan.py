"""Transmon / coupler e-beam mask: Manhattan-style JJs (single JJ or SQUID).

Two-layer fabrication drawing (main JJ dose + undercut / bandage layer), not a
lumped HFSS junction model. Two drawing styles, selected by ``junction_style``:

``'square'`` (default; current PCM standard, ``Allspice_PCM_PAD120_LineGap_v3``)
    4 x 8 um landing pads at +45 deg with ``pad_corner_radius`` (0.5 um) rounded
    corners; fixed-width fingers (``jjN_finger_x_width`` 120 nm,
    ``jjN_finger_y_width`` 100 nm) that end on a **junction square** of side
    ``jjN_square_size``. The square's top-left corner is pinned to the finger
    crossing ``(cross_x - wy/2, cross_y + wx/2)`` and it grows to +x / -y. The
    square receives both evaporation angles, so **its size sets the junction
    area and EJ** (``code/qubit/manhattan_jj_model.py``). Undercut layer: the
    two pads buffered by ``pad_undercut_margin`` with round corners (5 x 9 um,
    r = 0.5 um); no finger-tip boxes.

``'stub'`` (legacy, earlier PCM)
    Sharp 4 x 8 um pads, orthogonal fingers crossing at ``(cross_x, cross_y)``
    with ``finger_stub_length`` stubs past the crossing (junction area = finger
    crossing ``wx * wy``), sharp 5 x 9 um pad undercut boxes, and 1 um tip
    undercut boxes. ``jjN_square_size`` and ``pad_corner_radius`` are ignored.

Sketch, ``'square'`` style, local frame of JJ1 (orientation 0, um)::

                        /\\   upper-right pad (4 x 8 um, +45 deg, r = 0.5)
                       /  \\  + 5 x 9 um undercut/bandage (layer_jj_undercut)
                       \\  /
                        ||   vertical finger (jjN_finger_y_width, centred x = cross_x)
          /\\            ||
         /  \\===========+-------+   horizontal finger (jjN_finger_x_width,
        /    \\          |       |   centred y = cross_y) meets the square
        \\    /          | S x S |   jjN_square_size: grows right / down
         \\  /           +-------+
          \\/
       lower-left pad

* **Orientation rule.** Fingers stay strictly along x and y so one two-angle
  shadow evaporation covers the chip. Mix 0/90/180/270 deg only, never 45 deg.
  In a SQUID (``squid='True'``) JJ2 is JJ1 translated by ``squid_spacing`` along
  +x, never mirrored.
* Layers: ``layer_jj`` (default ``'1'``; one merged polygon per JJ) and
  ``layer_jj_undercut`` (default ``'2'``). On a chip with base metal on layer 1
  use e.g. ``layer_jj='13'``, ``layer_jj_undercut='18'`` (PCM v3 layer map) or
  ``'11'`` / ``'12'``.

Origin: JJ centre (or midpoint between JJ1 and JJ2 when ``squid='True'``).
All dimensions are parsed in the design's units (normally mm).
"""
from math import isfinite, sqrt

import numpy as np
from qiskit_metal import Dict, draw
from qiskit_metal.qlibrary.core import QComponent

ARC_SEGMENTS = 16   # points per 90-degree arc (matches the PCM v3 GDS)


class TransmonJunctionManhattan(QComponent):
    """Manhattan-style e-beam JJ (single JJ or 2-JJ SQUID) for transmons and couplers.

    Pins, per drawn junction N = 1, 2: ``top_jjN`` at the upper-right pad centre
    (facing +45 deg outward along +u) and ``bottom_jjN`` at the lower-left pad
    centre (facing -135 deg outward along -u).
    """

    SQRT2_INV = 1.0 / sqrt(2.0)

    default_options = Dict(
        junction_style='square',
        jj1_finger_x_width='120nm',
        jj1_finger_y_width='100nm',
        jj2_finger_x_width='120nm',
        jj2_finger_y_width='100nm',
        jj1_square_size='1.8um',
        jj2_square_size='1.8um',
        pad_corner_radius='0.5um',
        finger_stub_length='1.0um',
        cross_x='2.0um',
        cross_y='-2.0um',
        pad_length='8.0um',
        pad_width='4.0um',
        pad_inner_gap='4.456um',
        pad_undercut_margin='0.5um',
        tip_undercut_length='1.0um',
        tip_undercut_overlap='0.1um',
        tip_undercut_margin='0.125um',
        squid='True',
        squid_spacing='30um',
        layer_jj='1',
        layer_jj_undercut='2',
        jj_metal='True',
    )
    component_metadata = Dict(
        short_name='transmon_junction_manhattan',
        _qgeometry_table_poly='True',
    )

    def make(self):
        p = self.p
        u = self.parse_value('1um')
        style = str(p.junction_style).strip().lower()
        if style not in ('square', 'stub'):
            raise ValueError("junction_style must be 'square' or 'stub'")
        positive = (
            'jj1_finger_x_width', 'jj1_finger_y_width',
            'jj2_finger_x_width', 'jj2_finger_y_width',
            'jj1_square_size', 'jj2_square_size',
            'finger_stub_length', 'pad_length', 'pad_width',
            'pad_inner_gap', 'squid_spacing',
            'tip_undercut_length',
        )
        non_negative = ('pad_undercut_margin', 'tip_undercut_overlap', 'tip_undercut_margin',
                        'pad_corner_radius')
        signed = ('cross_x', 'cross_y')
        v = {k: float(p[k]) / u for k in positive + non_negative + signed}
        if not all(isfinite(x) for x in v.values()):
            raise ValueError('all dimensions must be finite')
        bad = [k for k in positive if not v[k] > 0]
        if bad:
            raise ValueError(f'{", ".join(bad)} must be positive')
        bad_nn = [k for k in non_negative if v[k] < 0]
        if bad_nn:
            raise ValueError(f'{", ".join(bad_nn)} must be non-negative')
        if style == 'stub' and v['tip_undercut_overlap'] >= v['tip_undercut_length']:
            raise ValueError('tip_undercut_overlap must be smaller than tip_undercut_length')
        if style == 'square' and 2 * v['pad_corner_radius'] >= min(v['pad_width'], v['pad_length']):
            raise ValueError('pad_corner_radius must be smaller than half the pad width')

        squid = _flag(p.squid, 'squid')
        if not _flag(p.jj_metal, 'jj_metal'):
            return

        x1 = -v['squid_spacing'] / 2.0 if squid else 0.0
        drawn = [('jj1', x1, v['jj1_finger_x_width'], v['jj1_finger_y_width'], v['jj1_square_size'])]
        if squid:
            drawn.append(('jj2', x1 + v['squid_spacing'], v['jj2_finger_x_width'],
                          v['jj2_finger_y_width'], v['jj2_square_size']))

        metal, undercut, pins = {}, {}, []
        for tag, xc, wx, wy, side in drawn:
            m, uc, pn = self._junction(v, style, wx, wy, side)
            for name, shape in m.items():
                metal[f'{name}_{tag}'] = draw.translate(shape, xc, 0.0)
            for name, shape in uc.items():
                undercut[f'{name}_{tag}'] = draw.translate(shape, xc, 0.0)
            pins += [(f'{n}_{tag}', x + xc, y, dx, dy, w) for n, x, y, dx, dy, w in pn]

        if squid:
            for shapes, what in ((metal, 'junctions'), (undercut, 'undercut regions')):
                for k, a in shapes.items():
                    if not k.endswith('jj1'):
                        continue
                    for j, b in shapes.items():
                        if j.endswith('jj2') and a.intersection(b).area > 1e-9:
                            raise ValueError(f'squid_spacing too small: the two Manhattan {what} overlap')

        for shapes, layer in ((metal, p.layer_jj), (undercut, p.layer_jj_undercut)):
            placed = {}
            for name, shape in shapes.items():
                if not shape.is_valid or shape.is_empty or shape.area <= 0:
                    raise ValueError(f'Invalid mask geometry: {name}')
                shape = draw.scale(shape, u, u, origin=(0, 0))
                shape = draw.rotate(shape, p.orientation, origin=(0, 0))
                placed[name] = draw.translate(shape, p.pos_x, p.pos_y)
            self.add_qgeometry('poly', placed, layer=layer, chip=p.chip, subtract=False)

        for name, x, y, dx, dy, w in pins:
            line = draw.LineString([(x - dx, y - dy), (x, y)])
            line = draw.scale(line, u, u, origin=(0, 0))
            line = draw.rotate(line, p.orientation, origin=(0, 0))
            line = draw.translate(line, p.pos_x, p.pos_y)
            self.add_pin(name, np.asarray(line.coords), width=w * u, input_as_norm=True, chip=p.chip)

    def _junction(self, v, style, wx, wy, side):
        """One Manhattan JJ in its local frame (um), centred at (0, 0)."""
        pl, pw, gap = v['pad_length'], v['pad_width'], v['pad_inner_gap']
        cx, cy = v['cross_x'], v['cross_y']
        u_in = gap / 2.0
        u_out = u_in + pl
        u_mid = (u_in + u_out) / 2.0
        r = v['pad_corner_radius'] if style == 'square' else 0.0

        # Upper-right (+u) and lower-left (-u) 45-degree landing pads (sharp, then optional rounding)
        sharp_top = draw.box(u_in, -pw / 2.0, u_out, pw / 2.0)
        sharp_bot = draw.box(-u_out, -pw / 2.0, -u_in, pw / 2.0)
        pad_top = draw.rotate(_rounded(sharp_top, r), 45.0, origin=(0, 0))
        pad_bot = draw.rotate(_rounded(sharp_bot, r), 45.0, origin=(0, 0))

        # Upper pad inner edge is x + y = u_in*sqrt(2): vertical finger at x = cx meets it at y = u_in*sqrt(2) - cx
        y_top_entry = u_in * sqrt(2.0) - cx
        x_bot_entry = -u_in * sqrt(2.0) - cy
        y_top_anchor = y_top_entry + min(1.0, pl / 4.0)
        x_bot_anchor = x_bot_entry - min(1.0, pl / 4.0)

        if y_top_entry <= cy + wx / 2.0:
            raise ValueError('vertical finger crossing is too high to clear the upper pad')
        if x_bot_entry >= cx - wy / 2.0:
            raise ValueError('horizontal finger crossing is too far left to clear the lower pad')
        if not pad_top.contains(draw.Point(cx, y_top_anchor)):
            raise ValueError('vertical finger does not intersect the upper-right pad; check cross_x / pad_width')
        if not pad_bot.contains(draw.Point(x_bot_anchor, cy)):
            raise ValueError('horizontal finger does not intersect the lower-left pad; check cross_y / pad_width')

        undercut = {}
        if style == 'square':
            if side < max(wx, wy):
                raise ValueError('jjN_square_size must be at least both finger widths')
            x0, y0 = cx - wy / 2.0, cy + wx / 2.0          # pinned top-left corner of the square
            finger_v = draw.box(x0, y0, cx + wy / 2.0, y_top_anchor)
            finger_h = draw.box(x_bot_anchor, cy - wx / 2.0, x0, y0)
            square = draw.box(x0, y0 - side, x0 + side, y0)
            if square.intersects(pad_top) or square.intersects(pad_bot):
                raise ValueError('junction square overlaps a landing pad; reduce jjN_square_size')
            parts = (pad_top, pad_bot, finger_v, finger_h, square)
        else:
            stub = v['finger_stub_length']
            y_v_tip = cy - wx / 2.0 - stub
            x_h_tip = cx + wy / 2.0 + stub
            finger_v = draw.box(cx - wy / 2.0, y_v_tip, cx + wy / 2.0, y_top_anchor)
            finger_h = draw.box(x_bot_anchor, cy - wx / 2.0, x_h_tip, cy + wx / 2.0)
            parts = (pad_top, pad_bot, finger_v, finger_h)
            tl, tov, tm = v['tip_undercut_length'], v['tip_undercut_overlap'], v['tip_undercut_margin']
            undercut['undercut_tip_h'] = draw.box(x_h_tip - tov, cy - wx / 2.0 - tm,
                                                  x_h_tip - tov + tl, cy + wx / 2.0 + tm)
            undercut['undercut_tip_v'] = draw.box(cx - wy / 2.0 - tm, y_v_tip + tov - tl,
                                                  cx + wy / 2.0 + tm, y_v_tip + tov)

        jj_poly = parts[0]
        for part in parts[1:]:
            jj_poly = jj_poly.union(part)
        jj_poly = jj_poly.simplify(0)
        if jj_poly.geom_type != 'Polygon':
            raise ValueError('Manhattan JJ main dose failed to merge into a single polygon')
        metal = {'jj_main': draw.Polygon(jj_poly.exterior.coords)}

        # Undercut / bandage around each pad: sharp pad grown by the margin (round corners in 'square' style)
        m = v['pad_undercut_margin']
        if style == 'square' and m > 0:
            uc_top, uc_bot = sharp_top.buffer(m, ARC_SEGMENTS), sharp_bot.buffer(m, ARC_SEGMENTS)
        else:
            uc_top = draw.box(u_in - m, -(pw / 2.0 + m), u_out + m, pw / 2.0 + m)
            uc_bot = draw.box(-(u_out + m), -(pw / 2.0 + m), -(u_in - m), pw / 2.0 + m)
        undercut = {
            'undercut_pad_top': draw.rotate(uc_top, 45.0, origin=(0, 0)),
            'undercut_pad_bot': draw.rotate(uc_bot, 45.0, origin=(0, 0)),
            **undercut,
        }

        c_xy = u_mid * self.SQRT2_INV
        s = self.SQRT2_INV
        pins = [
            ('top', c_xy, c_xy, s, s, pw),
            ('bottom', -c_xy, -c_xy, -s, -s, pw),
        ]
        return metal, undercut, pins


def _rounded(rect, radius):
    """Axis-aligned rectangle with all four corners rounded by ``radius`` (0 keeps it sharp)."""
    if radius <= 0:
        return rect
    x0, y0, x1, y1 = rect.bounds
    return draw.box(x0 + radius, y0 + radius, x1 - radius, y1 - radius).buffer(radius, ARC_SEGMENTS)


def _flag(value, name):
    text = str(value).lower()
    if text not in ('true', 'false', '1', '0'):
        raise ValueError(f'{name} must be True or False')
    return text in ('true', '1')


transmon_junction_manhattan = TransmonJunctionManhattan
