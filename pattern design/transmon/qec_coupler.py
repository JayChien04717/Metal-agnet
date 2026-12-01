# -*- coding: utf-8 -*-
r"""Floating differential QEC tunable coupler: C-arc pads + exact C2 dual-rail hub + straight T flux line.

- **C-shaped coupling arcs** at both ends, concentric with neighbouring circular `QecQubit` islands (uniform
  coupling gap, zero corners facing the qubit).
- **10/6 um CPW necks** from the arcs to the hub, smoothly filleted at both island and pocket junctions, so
  control lines can cross a coupler edge with a standard 90-deg airbridge over the neck.
- **Exact C2-symmetric dual-rail hub:** island B (right) sends a filleted rail under island A's flat bottom edge,
  and island A is constructed as an exact 180-deg rotated copy of island B (guaranteeing Area_A == Area_B,
  C_Ag == C_Bg, pure differential mode, and symmetric g_qc). All convex and concave 90-deg corners are filleted.
- **Single-side rail SQUID:** two Manhattan JJs bridge island A and island B's -y rail (horizontal loop parallel
  to the straight T flux line); the opposite +y dummy rail has NO JJs (open 20 um capacitive gap, zero central
  parasitic superconducting loop). Orientation must be a multiple of 90 deg (Manhattan process).
- **Straight T flux line** below the hub's flat -y edge, with symmetric relief recesses balancing L_left ~ L_right
  for quadrupole-like far field and low coupler-to-coupler crosstalk.

ASCII sketch (local frame, orientation 0)::

                                              [     |======]   <- +y dummy rail of A (no JJs)
     qubit L                                  [  A  |  B   ]                                  qubit R
      (  )  )=========== neck ===========[    |  A  |  B   |    ]=========== neck ===========(  (  )
       C-arc                                  [  A  |  B   ]                                   C-arc
                                              [JJ--JJ|     ]   <- -y active rail of B (2 Manhattan JJs)
                                              ====T bar=====
                                                    ||  flux_bias_line (-y)
"""
from __future__ import annotations

import math

from qiskit_metal import Dict, draw
from qiskit_metal.qlibrary.core import QComponent
from shapely.geometry import LineString, box
from shapely.ops import unary_union

import fluxline
from fluxline import T_FLUX_OPTIONS
from manhattan_leads import DEFAULT_MANHATTAN_LEAD_OPTIONS, manhattan_lead_pair
from metal_width import min_metal_width, require_strip


def _rrect(x0, y0, x1, y1, r):
    return box(x0, y0, x1, y1).buffer(-r, join_style=1).buffer(r, join_style=1, resolution=16)


class QecCoupler(QComponent):
    """C-arc floating tunable coupler with a fully filleted C2 dual-rail hub and straight T flux line."""

    default_options = Dict(
        pos_x='0mm',
        pos_y='0mm',
        orientation='0',          # 0/180: necks along global x; 90/270: necks along global y
        qubit_distance='1000um',
        qubit_pad_radius='140um',
        # C-shaped coupling arcs
        c_sep='26um',             # island -> arc gap
        c_width='24um',
        c_span_deg='28',
        c_gap='18um',             # etch around the arc (merges into the qubit pocket)
        neck_width='10um',
        neck_gap='6um',
        # Exact C2-symmetric dual-rail hub (180-deg rotated copies -> C_Ag == C_Bg, zero sharp 90-deg corners)
        rect_width='240um',
        rect_height='188um',
        rect_corner='26um',       # pocket corner radius
        rect_pocket_gap='14um',   # island edge -> pocket edge (horizontal +/-x, and vertical +/-y if gap_y is None)
        rect_pocket_gap_y='8um',  # independent vertical (+/-y) pocket gap to bring T-flux line closer
        rect_ab_gap='10um',       # widened A-B differential gap (lower TLS SPR)
        rect_island_corner='14um',
        rect_rail_width='8um',    # rail width (both active -y rail and dummy +y rail)
        rect_c2_dual_rail='True', # True: exact C2 dual-rail; False: legacy single-rail
        rect_c2_notch_h='42um',   # C2-symmetric corner cutout height (top-left of A / bottom-right of B)
        squid_gap='20um',         # island bottom edge -> rail (loop height & dummy rail gap)
        squid_spacing='60um',     # JJ spacing (loop width)
        jj_metal='True',
        Lj='6.5nH',
        flux_line_options=Dict(make_fbl='True', mirror='False', **T_FLUX_OPTIONS),
        fbl_t_length='150um',     # centered shorter T-bar total length (x in [-75, +75] um); None = auto
        fbl_t_x='0um',            # centered T-stem local x offset for symmetric return paths; None = auto
        flux_as_ground='False',
        **DEFAULT_MANHATTAN_LEAD_OPTIONS,
        layer='1',
        chip='main',
    )

    component_metadata = Dict(
        short_name='QecTC',
        _qgeometry_table_poly='True',
        _qgeometry_table_junction='True',
    )

    def make(self):
        p = self.p
        unit = self.design.parse_value('1um')
        ang = float(p.orientation)
        nw, ng = float(p.neck_width), float(p.neck_gap)
        W, H = float(p.rect_width), float(p.rect_height)
        gp = float(p.rect_pocket_gap)
        gp_y_raw = str(p.rect_pocket_gap_y).strip().lower()
        gp_y = gp if gp_y_raw in ('', 'none') else float(p.rect_pocket_gap_y)
        gab = float(p.rect_ab_gap)
        Ri = float(p.rect_island_corner)
        w_r = float(p.rect_rail_width)
        notch_h = float(p.rect_c2_notch_h)
        sq_gap, sq_sp = float(p.squid_gap), float(p.squid_spacing)
        lb = float(p.lead_base_width)
        require_strip(self.name, 'SQUID rail width', w_r, min_metal_width(unit))
        if abs(((ang + 45.0) % 90.0) - 45.0) > 1e-6:
            raise ValueError(f'{self.name}: orientation must be a multiple of 90 deg (Manhattan JJ fingers along x/y)')

        # ---------------- 1. rounded-rectangle hub with C2 dual-rail SQUID (local frame) ----------------
        x_in, y_in = 0.5 * W - gp, 0.5 * H - gp_y
        hub_pocket = _rrect(-0.5 * W, -0.5 * H, 0.5 * W, 0.5 * H, float(p.rect_corner))
        y_rail_top = -y_in + w_r
        y_a = y_rail_top + sq_gap
        x_s = -(0.5 * gab + 6.0 * unit + 0.5 * lb + 0.5 * sq_sp)
        x_left = x_s - 0.5 * sq_sp - 0.5 * lb - 8.0 * unit
        if x_left < -x_in + Ri:
            raise ValueError(f'{self.name}: rect_width too small for squid_spacing {sq_sp}')
        if str(p.rect_c2_dual_rail).lower() == 'true':
            y_body = abs(y_a)
            trunk_w = 24.0 * unit
            if notch_h > 0.0:
                y_notch = -y_body + notch_h
                if y_notch > -(0.5 * nw + 6.0 * unit):
                    raise ValueError(f'{self.name}: rect_c2_notch_h too large (clips the neck)')
                b_main = _rrect(0.5 * gab, y_notch, x_in, +y_body, Ri)
                b_trunk = box(0.5 * gab, -y_in, 0.5 * gab + trunk_w, +y_body - Ri)
            else:
                b_main = _rrect(0.5 * gab, -y_body, x_in, +y_body, Ri)
                b_trunk = box(0.5 * gab, -y_in, 0.5 * gab + trunk_w, -y_body + Ri)
            b_rail = box(x_left, -y_in, 0.5 * gab + trunk_w, y_rail_top)
            b_raw = unary_union([b_main, b_trunk, b_rail])
            f_b = 6.0 * unit
            island_b = b_raw.buffer(f_b, resolution=16).buffer(-f_b, resolution=16)
            island_b = island_b.difference(box(x_left - 2.0 * unit, y_rail_top, -0.5 * gab, -y_body))
            f_out = min(3.5 * unit, 0.44 * w_r)
            island_b = island_b.buffer(-f_out, resolution=16).buffer(f_out, resolution=16)
            island_a = draw.rotate(island_b, 180.0, origin=(0.0, 0.0))
        else:
            island_a = _rrect(-x_in, y_a, -0.5 * gab, y_in, Ri)
            island_b = unary_union([_rrect(0.5 * gab, -y_in, x_in, y_in, Ri),
                                    box(x_left, -y_in, 0.5 * gab + Ri, y_rail_top)])
        if island_a.distance(island_b) < min(gab, sq_gap) - 1e-6:
            raise ValueError(f'{self.name}: islands closer than the A-B gap')
        y_j = y_rail_top + 0.5 * sq_gap
        jj_leads, jj_lines = {}, []
        self._jj_sites_local = []
        for idx, xj in enumerate((x_s - 0.5 * sq_sp, x_s + 0.5 * sq_sp), start=1):
            up, lo, jl = manhattan_lead_pair(0.5 * sq_gap + 2.0 * unit, p, x_offset=xj)
            jj_leads[f'jj{idx}_up'] = draw.translate(up, 0.0, y_j)
            jj_leads[f'jj{idx}_lo'] = draw.translate(lo, 0.0, y_j)
            jj_lines.append((f'jj{idx}', draw.translate(jl, 0.0, y_j)))
            self._jj_sites_local.append((f'{self.name}_jj{idx}', (xj, y_j)))

        # ---------------- 2. C-arcs + smoothly filleted necks (local frame) ----------------
        qd = float(p.qubit_distance)
        c_w, c_gap = float(p.c_width), float(p.c_gap)
        c_half = math.radians(0.5 * float(p.c_span_deg))
        r_c_in = float(p.qubit_pad_radius) + float(p.c_sep)
        r_c_mid, r_c_out = r_c_in + 0.5 * c_w, r_c_in + c_w
        pads, pkt = {}, [hub_pocket]
        for side, key, island in ((-1.0, 'pad_l', island_a), (+1.0, 'pad_r', island_b)):
            cx = side * qd
            th0 = 0.0 if side < 0 else math.pi
            angs = [th0 - c_half + 2.0 * c_half * k / 24 for k in range(25)]
            arc = LineString([(cx + r_c_mid * math.cos(a), r_c_mid * math.sin(a)) for a in angs])
            x_out = cx - side * r_c_out
            neck = LineString([(x_out + side * 2.0 * unit, 0.0), (side * (x_in - 4.0 * unit), 0.0)])
            neck_met = neck.buffer(0.5 * nw, cap_style=2, join_style=2)
            f_nk = 4.0 * unit
            isl_neck = unary_union([island, neck_met]).buffer(f_nk, resolution=12).buffer(-f_nk, resolution=12)
            pads[key] = unary_union([arc.buffer(0.5 * c_w, cap_style=1, join_style=1, resolution=12), isl_neck])
            pkt += [arc.buffer(0.5 * c_w + c_gap, cap_style=1, join_style=1, resolution=12),
                    neck.buffer(0.5 * nw + ng, cap_style=2, join_style=2)]
        if pads['pad_l'].intersects(pads['pad_r']):
            raise ValueError(f'{self.name}: islands A and B touch')
        pocket = unary_union(pkt).buffer(4.0 * unit, resolution=12).buffer(-4.0 * unit, resolution=12)

        # ---------------- 3. straight T flux line toward local -y, placed on the loop ----------------
        fbl_opt = p.flux_line_options
        fbl_metal = fbl_gap = fbl_port = None
        if str(fbl_opt.make_fbl).lower() == 'true' and str(p.flux_as_ground).lower() != 'true':
            tx_raw = str(p.fbl_t_x).strip().lower()
            tl_raw = str(p.fbl_t_length).strip().lower()
            fbl_x = (x_s + 0.5 * sq_sp + 15.0 * unit) if tx_raw in ('', 'none') else float(p.fbl_t_x)
            if tl_raw in ('', 'none'):
                half = min(fbl_x - (x_s - 0.5 * sq_sp - 15.0 * unit), 0.5 * W - float(p.rect_corner) - fbl_x)
                fbl_len = 2.0 * half
            else:
                fbl_len = float(p.fbl_t_length)
            fo = Dict({k: fbl_opt[k] for k in fbl_opt})
            fo['fbl_type'], fo['mirror'] = 'T', 'False'
            fo['fbl_x'], fo['fbl_length'] = fbl_x, fbl_len
            d_pre = 0.5 * H
            line_g, gap_g, port_g, _ = fluxline.geometry(d_pre, fo, etch_edge=d_pre, unit=unit, owner=self.name)

            def _flip(g):
                return draw.scale(g, xfact=1.0, yfact=-1.0, origin=(0, 0))

            fbl_metal, fbl_gap, fbl_port = _flip(line_g), _flip(gap_g), _flip(port_g)

        # ---------------- 4. add geometry ----------------
        px, py = float(p.pos_x), float(p.pos_y)

        def xform(g):
            return draw.translate(draw.rotate(g, ang, origin=(0, 0)), px, py)

        sub_dict = {'pocket': xform(pocket)}
        if fbl_gap is not None:
            sub_dict['fbl_gap'] = xform(fbl_gap)
        self.add_qgeometry('poly', sub_dict, subtract=True, layer=p.layer, chip=p.chip)
        met_dict = {'pad_l': xform(pads['pad_l']), 'pad_r': xform(pads['pad_r'])}
        if str(p.jj_metal).lower() == 'true':
            for lk, lg in jj_leads.items():
                met_dict[lk] = xform(lg)
        if fbl_metal is not None:
            met_dict['fbl_metal'] = xform(fbl_metal)
        self.add_qgeometry('poly', met_dict, subtract=False, layer=p.layer, chip=p.chip)
        if str(p.jj_metal).lower() == 'true':
            for jname, jline in jj_lines:
                self.add_qgeometry('junction', {jname: xform(jline)}, width=float(p.lead_tip_width),
                                   hfss_inductance=p.Lj, layer='50', chip=p.chip)
        if fbl_port is not None:
            p_a, p_b = list(xform(fbl_port).coords)[:2]
            mid = (0.5 * (p_a[0] + p_b[0]), 0.5 * (p_a[1] + p_b[1]))
            n_pt, o_pt = xform(draw.Point(0.0, -1.0)), xform(draw.Point(0.0, 0.0))
            nx, ny = n_pt.x - o_pt.x, n_pt.y - o_pt.y
            step = 10.0 * unit
            self.add_pin('flux_bias_line', points=[(mid[0] - step * nx, mid[1] - step * ny), mid],
                         width=fbl_opt.cpw_width, gap=fbl_opt.cpw_gap, input_as_norm=True)

    def manhattan_sites(self):
        """JJ sites in chip coordinates; Manhattan pattern orientation = coupler orientation (multiple of 90 deg)."""
        ang = float(self.p.orientation)
        px, py = float(self.p.pos_x), float(self.p.pos_y)
        out = []
        for nm, xy in self._jj_sites_local:
            pt = draw.translate(draw.rotate(draw.Point(xy), ang, origin=(0, 0)), px, py)
            out.append(dict(name=nm, center=(float(pt.x), float(pt.y)), orientation=ang % 360.0))
        return out
