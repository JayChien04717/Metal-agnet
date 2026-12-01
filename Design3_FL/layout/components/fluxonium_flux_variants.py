# -*- coding: utf-8 -*-
r"""NTHU Dolan fluxonium with four selectable flux lines (Design3_FL draft, electrically unvalidated).

Pads, junction, array and pocket are those of MyFluxoniumDolan; only the flux line differs (``fl_design``).
The topologies of A, B and C were read from published device photographs. The papers give no flux-line
dimensions, so the sizes are project choices (A, B) or rough readings of a low-resolution figure (C).

Local frame, orientation 0; the pocket wall is on the left, '###' = array hairpin::

  REF  Design3 U line             A  hairpin with a parallel return  (PRL 129, 010502, Fig. 1a, S1b)
   pin ======+                          +====+
             |  ###                     |    |  ###
   gnd ======+                 pin =====+    |
                            return ==========+
                               (both cross the wall; the photo does not show where the return is
                                grounded. Here it is grounded at the launch pad.)

  B  single loop                  C  split line beside the array  (arXiv:2604.13363, Fig. 1b)
     (PRL 132, 060602, Fig. 1d)            ############
            +====+              gnd ===================+   5 um arms, flared at the wall
   gnd =====+    |  ###         pin ===================+   feed, tapered 10 -> 5 um
   pin =====+    |              gnd ===================+
            +====+                (the paper also has airbridges over this line; none are used here)

Options (flat, because nested defaults of a subclass replace those of its parent)
  fl_design       'REF' | 'A' | 'B' | 'C'
  fl_loop_width   A, B: centre-to-centre loop width along x. The loop height is flux_line_options.fl_height, and
                  the tip keeps flux_line_options.fl_sep to the array end, as in REF.
  fl_pair_gap     A: metal-to-metal gap of the pair. B uses cpw_gap between the feed and the grounded stub.
  fl_c_sep, fl_c_half_pitch, fl_c_tip_x, fl_c_width, fl_c_taper
                  C: arm-to-array gap, feed-to-arm pitch, tip centre x, conductor width, taper length.
  fl_c_lower_pitch
                  C: feed-to-arm pitch of the arm away from the array (0 = fl_c_half_pitch). It changes how the
                  current divides between the two arms. The feed and the arm beside the array stay in place.
  fl_c_upper_width, fl_c_lower_width
                  C: width of the arm beside / away from the array (0 = fl_c_width). A wider arm carries more
                  current. fl_c_sep is kept, so a wider upper arm moves the whole line away from the array.

Pins: 'flux_line', 'readout_line', 'charge_line'; A also has 'flux_return'.
"""
import numpy as np
from qiskit_metal import Dict, draw

from fluxonium_nthu_dolan import FluxoniumArrayJJDolan, MyFluxoniumDolan

VARIANT_OPTIONS = dict(fl_design='REF', fl_loop_width='40um', fl_pair_gap='6um',
                       fl_c_sep='6um', fl_c_half_pitch='15um', fl_c_tip_x='-25um',
                       fl_c_width='5um', fl_c_taper='20um', fl_c_lower_pitch='0um',
                       fl_c_upper_width='0um', fl_c_lower_width='0um')


class FluxLineVariants:
    """Mixin that replaces the flux line of a MyFluxoniumDolan class."""

    def _fl_design(self):
        kind = str(self.options.fl_design).upper()
        if kind not in ('REF', 'A', 'B', 'C'):
            raise ValueError(f"fl_design must be 'REF', 'A', 'B' or 'C', got {kind!r}")
        return kind

    def _c_arm_widths(self):
        p = self.p
        return {1: p.fl_c_upper_width if p.fl_c_upper_width > 0 else p.fl_c_width,
                -1: p.fl_c_lower_width if p.fl_c_lower_width > 0 else p.fl_c_width}

    def _flux_pin_rows(self):
        """{pin name: centre y at the wall} in local coordinates."""
        p, pf = self.p, self.p.flux_line_options
        h2, w = pf.fl_height / 2, pf.cpw_width
        kind = self._fl_design()
        if kind == 'REF':
            return dict(flux_line=h2)
        if kind == 'A':
            return dict(flux_line=-h2 + w + p.fl_pair_gap, flux_return=-h2)
        if kind == 'B':
            return dict(flux_line=-(w + pf.cpw_gap) / 2)
        return dict(flux_line=-(p.array_sep + p.array_width) / 2 - p.fl_c_sep - self._c_arm_widths()[1] / 2
                    - p.fl_c_half_pitch)

    def _flux_line_geom(self):
        kind = self._fl_design()
        if kind == 'REF':
            return super()._flux_line_geom()
        p, pf = self.p, self.p.flux_line_options
        w, h2 = pf.cpw_width, pf.fl_height / 2
        wall = -p.pocket_width / 2
        ground = wall - self.design.parse_value('1um')      # grounded ends reach 1 um into the ground
        rows = self._flux_pin_rows()
        y = rows['flux_line']
        if kind == 'C':
            return self._split_line(wall, ground, y)
        right = self._flux_tip_x() - w / 2
        left = right - p.fl_loop_width
        if kind == 'A':
            path = [(wall, y), (left, y), (left, h2), (right, h2), (right, -h2), (wall, -h2)]
        else:
            path = [(wall, y), (left, y), (left, -h2), (right, -h2), (right, h2), (left, h2), (left, -y), (ground, -y)]
        return draw.LineString(path).buffer(w / 2, cap_style=2, join_style=2)

    def _split_line(self, wall, ground, y):
        p, pf = self.p, self.p.flux_line_options
        w, g, t = pf.cpw_width, pf.cpw_gap, p.fl_c_width
        pitch, tip, x1 = p.fl_c_half_pitch, p.fl_c_tip_x, wall + p.fl_c_taper
        pitches = {1: pitch, -1: p.fl_c_lower_pitch if p.fl_c_lower_pitch > 0 else pitch}
        arm = self._c_arm_widths()
        if min(pitches[s] - arm[s] / 2 for s in (1, -1)) < w / 2 + g - 1e-9:
            raise ValueError('design C: fl_c_half_pitch puts the arms on the CPW slot')
        parts = [draw.Polygon([(wall, w / 2), (x1, t / 2), (tip, t / 2),
                               (tip, -t / 2), (x1, -t / 2), (wall, -w / 2)]),
                 draw.box(tip - t / 2, -pitches[-1] - arm[-1] / 2, tip + t / 2, pitch + arm[1] / 2)]
        for s in (1, -1):                       # the inner edge starts at the edge of the CPW slot
            inner, outer = s * (pitches[s] - arm[s] / 2), s * (pitches[s] + arm[s] / 2)
            slot = s * (w / 2 + g)
            parts.append(draw.Polygon([(ground, slot), (wall, slot), (x1, inner), (tip, inner),
                                       (tip, outer), (ground, outer)]))
        return draw.translate(draw.union(parts), 0, y)

    def _flux_pin(self):
        pf = self.p.flux_line_options
        wall, w = -self.p.pocket_width / 2, pf.cpw_width
        mirrored = str(self.p.mirror).lower() in ('true', '1')
        for name, y in self._flux_pin_rows().items():
            a, b = (wall, y - w / 2), (wall, y + w / 2)
            line, = self._place([draw.LineString([b, a] if mirrored else [a, b])])
            self.add_pin(name, np.array(line.coords), w, gap=pf.cpw_gap)

    def make_flux_line(self):
        if str(self.options.get('flux_as_ground', 'False')).lower() not in ('true', '1'):
            line, = self._place([self._flux_line_geom()])
            self.add_qgeometry('poly', dict(flux_line=line))
        self._flux_pin()


class FluxoniumFluxVariant(FluxLineVariants, MyFluxoniumDolan):
    """Draft drawing."""

    component_metadata = Dict(short_name='FluxoniumFluxVariant', _qgeometry_table_path='True',
                              _qgeometry_table_poly='True', _qgeometry_table_junction='True')
    default_options = Dict(VARIANT_OPTIONS)


class FluxoniumArrayFluxVariant(FluxLineVariants, FluxoniumArrayJJDolan):
    """EM model (lumped array, flux_as_ground option)."""

    component_metadata = Dict(short_name='FluxoniumArrayFluxVariant', _qgeometry_table_path='True',
                              _qgeometry_table_poly='True', _qgeometry_table_junction='True')
    default_options = Dict(VARIANT_OPTIONS)
