r"""Meandered stub-loaded ("fishbone") kinetic-inductance line with periodic loading. Single layer, no crossings.

Straight section (one cell = one stub on each side; pitch p = 2 (w + g))::

      ground   |  |   |  |   |  |      stub (width w, length `stub`, or `load_stub` in a load)
      finger ->|  | | |  | | |  |      ground finger between stubs: p - w - 2 g  (= w)
               |  |_|_|  |_|_|  |
     in  ===========================>  centre trace (width w), gap g everywhere
                  | |    | |
      ground      | |    | |

Whole line (orientation 0)::

        in  (normal +y)
         |
         |  `lead_cells`
         (___ first row ____________     quarter turn of n_turn/2 cells, then `first_row_cells`
         ___________________________)    `n_rows` rows (even), `row_cells` each, joined by half turns
        (___________________________
         ___ last row ______________)
        (
         |
        out (normal -y)                  mirror image of the input

- Turn radius R = n_turn p / pi, so all cells have the same pitch along the trace; row pitch = 2 R.
- Turns: stubs cannot fit at pitch p on the inside, so about every second cell has an inner stub. The pattern
  is symmetric and the first and last cell of a turn have none (an inner stub there would pinch the ground
  finger next to the straight section). Outer stubs are longer by the factor 2 - n_inner / n, which keeps the
  mean stub length per cell of the turn, hence C_cell to first order.
- Loading: period of M x `load_period` cells where M = len(`load_cells`), with loads centred in each of the M
  sub-periods (e.g. M = 2 for 3WM second-harmonic suppression, M = 3 for 4WM third-harmonic suppression).
  Leftover cells are split between both ends as unloaded line.
- Both ends have a linear taper to the feed CPW (`feed_width` / `feed_gap`).

`pos_x`, `pos_y` are the x of the input/output leads and the mid-height of the meander. `orientation` must be 0.
Pins: `in`, `out`. Widths are below the 4 um project rule: see the Design README.
"""
from math import pi

import numpy as np
from qiskit_metal import Dict, draw
from qiskit_metal.qlibrary.core import QComponent
from shapely.geometry import LineString, Polygon
from shapely.ops import unary_union

from metal_width import require_strip


class FishboneLine(QComponent):
    default_options = Dict(
        pos_x='0mm', pos_y='0mm', orientation='0', layer='1',
        width='2um', gap='2um', min_feature='2um', min_bond_strip='100um',
        stub='48.1um', load_stub='17.8um', load_period='38', load_cells=[8, 6],
        n_rows='28', row_cells='1050', first_row_cells='762', lead_cells='131', n_turn='40',
        feed_width='24um', feed_gap='6.15um', taper_length='60um',
        chunk_cells='40',
    )
    component_metadata = Dict(short_name='fishbone', _qgeometry_table_poly='True')

    # ---- geometry description -------------------------------------------------------------------------
    def _segments(self):
        """[(kind, n_cells, sign)] along the line; sign +1 turns left (counter-clockwise)."""
        p = self.p
        rows, half = int(p.n_rows), int(p.n_turn) // 2
        if rows % 2 or int(p.n_turn) % 4 != 2:
            raise ValueError('n_rows must be even and n_turn must be 2 mod 4 (prevents adjacent inner stubs at turn center)')
        seg = [('S', int(p.lead_cells), 0), ('A', half, 1)]
        for i in range(rows):
            seg.append(('S', int(p.first_row_cells if i in (0, rows - 1) else p.row_cells), 0))
            if i < rows - 1:
                seg.append(('A', 2 * half, -1 if i % 2 == 0 else 1))
        return seg + [('A', half, 1), ('S', int(p.lead_cells), 0)]

    def load_pattern(self, n_cells):
        """Boolean array: True for cells inside a load; also stores the supercell count."""
        d = int(self.p.load_period)
        loads = [int(v) for v in self.p.load_cells]
        m = len(loads)
        supercell = m * d
        unit = np.zeros(supercell, bool)
        for i, n in enumerate(loads):
            start = i * d + (d - n) // 2
            unit[start:start + n] = True
        self.supercell_cells = supercell
        self.n_supercells = n_cells // supercell
        left = (n_cells - self.n_supercells * supercell) // 2
        pattern = np.zeros(n_cells, bool)
        pattern[left:left + self.n_supercells * supercell] = np.tile(unit, self.n_supercells)
        self.end_cells = (left, n_cells - left - self.n_supercells * supercell)
        return pattern

    def cells(self):
        """Return (centres, tangents, left/right stub lengths, centre-line points per cell)."""
        p = self.p
        w, g = p.width, p.gap
        pitch = 2 * (w + g)
        radius = int(p.n_turn) * pitch / pi
        segments = self._segments()
        n_cells = sum(n for _, n, _ in segments)
        load = self.load_pattern(n_cells)
        height = (int(p.n_rows) - 1) * 2 * radius
        pos = np.array([p.pos_x, p.pos_y + height / 2 + radius + int(p.lead_cells) * pitch])
        ang, k = -pi / 2, 0
        self.start = pos.copy()
        centres, tangents, left, right, lines = [], [], [], [], []
        for kind, n, sign in segments:
            start, ang0 = pos, ang
            t0 = np.array([np.cos(ang0), np.sin(ang0)])
            n0 = np.array([-t0[1], t0[0]])
            if kind == 'A':
                centre = start + sign * radius * n0
                # symmetric pattern: no inner stub in the first and last cell, next to the straight stubs
                inner_cells = {j for j in range(n) if min(j, n - 1 - j) % 2}
                outer_factor = 2 - len(inner_cells) / n

            def at(s):
                if kind == 'S':
                    return start + t0 * s, ang0
                a = ang0 + sign * s / radius
                return centre + sign * radius * np.array([np.sin(a), -np.cos(a)]), a

            for j in range(n):
                xy, a = at((j + .5) * pitch)
                length = p.load_stub if load[k] else p.stub
                inner, outer = length, length
                if kind == 'A':
                    inner, outer = (length if j in inner_cells else 0.), outer_factor * length
                centres.append(xy)
                tangents.append(a)
                left.append(inner if sign >= 0 else outer)
                right.append(outer if sign >= 0 else inner)
                steps = 1 if kind == 'S' else 4
                lines.append([at((j + i / steps) * pitch)[0] for i in range(steps + 1)])
                k += 1
            pos, ang = at(n * pitch)
        self.end = pos
        self.n_cells, self.radius, self.pitch = n_cells, radius, pitch
        self.is_load = load
        return np.array(centres), np.array(tangents), np.array(left), np.array(right), lines

    # ---- drawing --------------------------------------------------------------------------------------
    def make(self):
        p = self.p
        if p.orientation:
            raise ValueError('FishboneLine only supports orientation 0')
        w, g = p.width, p.gap
        centres, angles, left, right, lines = self.cells()
        name, fmin = self.name, p.min_feature
        for label, value in (('trace width', w), ('gap', g), ('ground finger', self.pitch - w - 2 * g)):
            require_strip(name, label, value, fmin)
        r_tip = self.radius - w / 2 - max(p.stub, p.load_stub)
        require_strip(name, 'inner ground finger in turns', 2 * self.pitch * r_tip / self.radius - w - 2 * g, fmin)
        self.bond_strip = 2 * self.radius - 2 * (w / 2 + p.stub + g)
        require_strip(name, 'ground strip between rows (wire bonds)', self.bond_strip, p.min_bond_strip)

        overlap = 0.25 * w                       # chunks overlap so that no hairline opens between them
        size = int(p.chunk_cells)
        for c0 in range(0, self.n_cells, size):
            idx = range(c0, min(c0 + size, self.n_cells))
            pts = [lines[idx[0]][0]] + [q for i in idx for q in lines[i][1:]]
            first, last = np.array(pts[0]), np.array(pts[-1])
            d0, d1 = first - np.array(pts[1]), last - np.array(pts[-2])
            pts[0], pts[-1] = first + overlap * d0 / np.hypot(*d0), last + overlap * d1 / np.hypot(*d1)
            shapes = [LineString(pts).buffer(w / 2, cap_style=2, join_style=2)]
            for i in idx:
                t = np.array([np.cos(angles[i]), np.sin(angles[i])])
                n = np.array([-t[1], t[0]])
                a = centres[i] + n * (w / 2 + left[i] if left[i] else 0)
                b = centres[i] - n * (w / 2 + right[i] if right[i] else 0)
                h = t * w / 2
                shapes.append(Polygon([a + h, b + h, b - h, a - h]))
            metal = unary_union(shapes)
            self.add_qgeometry('poly', {f'm{c0}': metal}, layer=p.layer)
            self.add_qgeometry('poly', {f'e{c0}': metal.buffer(g, join_style=2)}, subtract=True, layer=p.layer)

        fw, fg, tl = p.feed_width, p.feed_gap, p.taper_length
        for pin, (x, y), s in (('in', self.start, 1), ('out', self.end, -1)):
            y0, y1 = y - s * overlap, y + s * tl

            def trapezoid(h0, h1):
                return draw.Polygon([(x - h0, y0), (x - h0, y), (x - h1, y1), (x + h1, y1), (x + h0, y), (x + h0, y0)])

            self.add_qgeometry('poly', {f'taper_{pin}': trapezoid(w / 2, fw / 2)}, layer=p.layer)
            self.add_qgeometry('poly', {f'taper_etch_{pin}': trapezoid(w / 2 + g, fw / 2 + fg)},
                               subtract=True, layer=p.layer)
            # outward normal: +y at the input, -y at the output
            line = np.array([(x, y1 - s * fw / 2), (x, y1)])
            self.add_pin(pin, line, fw, gap=fg, input_as_norm=True)
