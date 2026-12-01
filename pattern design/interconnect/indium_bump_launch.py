# -*- coding: utf-8 -*-
r"""50-ohm Flip-Chip CPW-to-Indium-Bump vertical transition (GSG launch).

Reusable shared QComponent combining:
  - Circular UBM metal pad (zero sharp 90-deg corners) on ``layer`` (default L1)
  - Exact C1-tangent linear taper from the circular UBM pad to a 50-ohm CPW
    (taper half-angle < 15 deg per DRC B4 at default dimensions)
  - Tunable concentric circular ground cutout (anti-pad) with tangent taper to
    the CPW trenches to compensate UBM pad capacitance
  - Signal Indium micro-bump on ``sig_bump_layer`` (default L31) centered at (0, 0)
  - Flanking GSG ground-return Indium micro-bumps on ``gnd_bump_layer`` (default L30)
    at (0, +/- gsg_pitch), plus an optional 3rd rear ground bump at (-gsg_pitch, 0)
    for U-shaped coaxial shielding

Sketch (orientation = 0; origin (0, 0) at signal Indium bump / UBM pad center)::

                        (G) L30 bump at (0, +gsg_pitch)
                         O

                     .-------.
                   .'  anti-  '.
        (G)       /   .-----.   \
         O       |   /  UBM  \   '--.____________
     (-gsg, 0)   |  |  (S)O   |=====(taper)======|---> cpw pin (+x)
     [optional]  |   \  L31  /   .--'~~~~~~~~~~~~
                  \   '-----'   /
                   '.  pad   .'
                     '-------'

                         O
                        (G) L30 bump at (0, -gsg_pitch)

Pin:
    ``cpw`` -- outward along +x (orientation = 0), width = ``cpw_width``, gap = ``cpw_gap``.
"""
from __future__ import annotations

import math
from pathlib import Path
import sys

import numpy as np
from shapely.geometry import LineString, MultiPolygon, Point, Polygon
from shapely.ops import unary_union
from qiskit_metal import Dict, draw
from qiskit_metal.qlibrary.core import QComponent

# Ensure sibling pattern-design module `metal_width` is importable even standalone.
_PATTERN_ROOT = Path(__file__).resolve().parents[1]
if str(_PATTERN_ROOT) not in sys.path:
    sys.path.insert(0, str(_PATTERN_ROOT))
import metal_width  # noqa: E402


def _clean(geom, min_area: float = 1e-12):
    """Repair invalid topology and drop zero-area slivers (DRC B14)."""
    if geom is None or geom.is_empty:
        return Polygon()
    g = geom.buffer(0)
    if g.is_empty:
        return Polygon()
    if isinstance(g, Polygon):
        return g if g.area > min_area else Polygon()
    if isinstance(g, MultiPolygon):
        parts = [p for p in g.geoms if isinstance(p, Polygon) and p.area > min_area]
        return unary_union(parts) if parts else Polygon()
    parts = [p for p in getattr(g, 'geoms', []) if isinstance(p, Polygon) and p.area > min_area]
    return unary_union(parts) if parts else Polygon()


def _tangent_circle_taper(r_circle: float, x_taper_end: float, half_w: float,
                          x_pin: float, quad_segs: int = 32):
    """Build a circle of radius ``r_circle`` at (0, 0) smoothly tapered to a CPW lead.

    Returns ``(polygon, taper_angle_deg)`` where ``taper_angle_deg`` is the exact
    half-angle of the linear tangent line relative to the +x axis.
    """
    circle = Point(0.0, 0.0).buffer(r_circle, quad_segs=quad_segs)
    parts = [circle]

    dist = math.hypot(x_taper_end, half_w)
    if dist > r_circle * (1.0 + 1e-9) and r_circle > half_w:
        phi = math.atan2(half_w, x_taper_end)
        psi = math.acos(min(1.0, max(-1.0, r_circle / dist)))
        theta_t = phi + psi
        x_t = r_circle * math.cos(theta_t)
        y_t = r_circle * math.sin(theta_t)
        # Tangent to circle at theta_t has slope angle (theta_t - pi/2)
        taper_angle_deg = abs(math.degrees(math.pi / 2.0 - theta_t))
        taper_poly = Polygon([
            (x_t, y_t),
            (x_taper_end, half_w),
            (x_taper_end, -half_w),
            (x_t, -y_t),
        ])
        parts.append(taper_poly)
        x_lead_start = x_taper_end
    else:
        taper_angle_deg = 0.0
        x_lead_start = 0.0

    if x_pin > x_lead_start + 1e-12:
        lead_poly = Polygon([
            (x_lead_start, half_w),
            (x_pin, half_w),
            (x_pin, -half_w),
            (x_lead_start, -half_w),
        ])
        parts.append(lead_poly)

    return _clean(unary_union(parts)), taper_angle_deg


class IndiumBumpLaunch(QComponent):
    """50-ohm Flip-Chip CPW-to-Indium-Bump vertical GSG transition.

    Attributes set after ``make()`` for DRC inspection:
        ``taper_angle_deg``: exact signal linear-taper half-angle (deg).
        ``antipad_radius``: outer radius of the concentric ground cutout (design units).
        ``gnd_bump_clearance``: radial metal clearance between anti-pad outer edge
            and flanking ground-bump inner edge (design units; positive = fully on ground).
        ``bump_centers``: dict with ``'signal'`` and ``'ground'`` world (x, y) coordinates.
    """

    component_metadata = Dict(
        short_name='ibl',
        _qgeometry_table_poly='True',
        _qgeometry_table_path='False',
        _qgeometry_table_junction='False',
    )

    default_options = Dict(
        pos_x='0um',
        pos_y='0um',
        orientation='0',
        chip='main',
        layer='1',
        sig_bump_layer='31',
        gnd_bump_layer='30',
        cpw_width='10um',
        cpw_gap='6um',
        taper_length='40um',
        lead_length='10um',
        bump_diameter='25um',
        ubm_diameter='38um',
        antipad_gap='34um',
        gsg_pitch='78um',
        # Optional comma-separated local angles (deg) for L30 ground bumps, e.g. '107.5,-72.5'
        # for arbitrary-angle flip-chip turns. Empty string uses standard (+/-90 deg).
        gnd_bump_angles='',
        # Use 'True' for U-turn / single-sided launches where both tiers have solid
        # ground behind the pad; keep 'False' for 180-deg straight-through transitions
        # where the opposing tier's CPW passes over (-gsg_pitch, 0).
        rear_ground_bump='False',
        gnd_bump_diameter='',
        circle_resolution='32',
        draw_bumps='True',
    )

    def make(self):
        p = self.p
        unit_um = self.design.parse_value('1um')
        min_w = metal_width.min_metal_width(unit_um)

        w_cpw = float(p.cpw_width)
        g_cpw = float(p.cpw_gap)
        l_taper = float(p.taper_length)
        l_lead = float(p.lead_length)
        d_sig = float(p.bump_diameter)
        d_ubm = float(p.ubm_diameter)
        gap_anti = float(p.antipad_gap)
        pitch_gsg = float(p.gsg_pitch)
        quad_segs = max(8, int(round(float(p.circle_resolution))))

        if str(self.options.gnd_bump_diameter).strip():
            d_gnd = float(self.parse_value(self.options.gnd_bump_diameter))
        else:
            d_gnd = d_sig

        rear_gnd = str(self.options.rear_ground_bump).strip().lower() in ('true', '1', 'yes')
        draw_bumps = str(self.options.draw_bumps).strip().lower() in ('true', '1', 'yes')

        # Enforce minimum metal-width rules (DRC C12a)
        metal_width.require_strip(self.name, 'cpw_width', w_cpw, min_w)
        metal_width.require_strip(self.name, 'ubm_diameter', d_ubm, min_w)
        if d_ubm < d_sig - 1e-12:
            raise ValueError(
                f'{self.name}: ubm_diameter ({d_ubm / unit_um:.2f} um) must be >= '
                f'bump_diameter ({d_sig / unit_um:.2f} um)'
            )
        if gap_anti <= 0.0:
            raise ValueError(f'{self.name}: antipad_gap must be positive')

        r_ubm = 0.5 * d_ubm
        r_sig = 0.5 * d_sig
        r_gnd = 0.5 * d_gnd
        r_anti = r_ubm + gap_anti

        x_taper_end = r_ubm + l_taper
        x_pin = max(x_taper_end + l_lead, r_anti + l_lead)

        # 1. Local-coordinate signal pad + C1-tangent linear taper + CPW lead
        sig_metal, taper_deg = _tangent_circle_taper(
            r_ubm, x_taper_end, 0.5 * w_cpw, x_pin, quad_segs=quad_segs
        )

        # 2. Local-coordinate concentric anti-pad cutout + taper to CPW trench
        antipad_cut, _ = _tangent_circle_taper(
            r_anti, x_taper_end, 0.5 * w_cpw + g_cpw, x_pin, quad_segs=quad_segs
        )

        # 3. Indium bump polygons in local coordinates
        sig_bump = _clean(Point(0.0, 0.0).buffer(r_sig, quad_segs=quad_segs))
        angles_str = str(self.options.gnd_bump_angles).strip()
        if angles_str:
            gnd_angles_deg = [float(a.strip()) for a in angles_str.split(',') if a.strip()]
            gnd_local_centers = [
                (pitch_gsg * math.cos(math.radians(a)), pitch_gsg * math.sin(math.radians(a)))
                for a in gnd_angles_deg
            ]
        else:
            gnd_local_centers = [(0.0, +pitch_gsg), (0.0, -pitch_gsg)]
            if rear_gnd:
                gnd_local_centers.append((-pitch_gsg, 0.0))
        gnd_bumps = [
            _clean(Point(gx, gy).buffer(r_gnd, quad_segs=quad_segs))
            for gx, gy in gnd_local_centers
        ]

        # 4. Outward CPW pin along +x at x = x_pin
        pin_line = LineString([(x_pin - w_cpw, 0.0), (x_pin, 0.0)])

        # Rotate then translate all geometries together
        ori = float(p.orientation)
        px, py = float(p.pos_x), float(p.pos_y)

        def _xform(geom):
            return draw.translate(draw.rotate(geom, ori, origin=(0.0, 0.0)), px, py)

        sig_metal = _clean(_xform(sig_metal))
        antipad_cut = _clean(_xform(antipad_cut))
        pin_line = _xform(pin_line)

        # Register base metal and anti-pad ground cutout on `layer`
        self.add_qgeometry('poly', {'ubm_taper': sig_metal}, layer=p.layer, subtract=False)
        self.add_qgeometry('poly', {'antipad_cut': antipad_cut}, layer=p.layer, subtract=True)

        # Register signal and ground-return Indium bumps on their respective layers
        sig_center_w = _xform(Point(0.0, 0.0))
        gnd_centers_w = [_xform(Point(gx, gy)) for gx, gy in gnd_local_centers]

        if draw_bumps:
            self.add_qgeometry(
                'poly',
                {'sig_bump': _clean(_xform(sig_bump))},
                layer=p.sig_bump_layer,
                subtract=False,
            )
            gnd_dict = {
                f'gnd_bump_{i}': _clean(_xform(gb))
                for i, gb in enumerate(gnd_bumps)
            }
            self.add_qgeometry('poly', gnd_dict, layer=p.gnd_bump_layer, subtract=False)

        # Outward CPW pin
        self.add_pin(
            'cpw',
            points=np.array(pin_line.coords),
            width=w_cpw,
            gap=g_cpw,
            input_as_norm=True,
        )

        # Expose derived DRC & bump metadata
        self.taper_angle_deg = float(taper_deg)
        self.antipad_radius = float(r_anti)
        self.gnd_bump_clearance = float(pitch_gsg - r_gnd - r_anti)
        self.pin_x_local = float(x_pin)
        self.bump_centers = {
            'signal': (float(sig_center_w.x), float(sig_center_w.y)),
            'ground': [(float(pt.x), float(pt.y)) for pt in gnd_centers_w],
        }


def recommend_bump_launch_params(
    bump_diameter_um: float,
    *,
    h_gap_um: float = 10.0,
    cpw_width_um: float = 10.0,
    cpw_gap_um: float = 6.0,
    ubm_margin_um: float = 6.5,
    max_taper_deg: float = 14.0,
    gnd_clearance_um: float = 12.5,
) -> dict:
    """Compute DRC-safe geometry & HFSS sweep starting points for any Indium bump diameter.

    Closed-form exact C1-tangent taper length for half-angle <= ``max_taper_deg`` (< 15 deg):
        L_taper_min = (R_ubm - (W_cpw / 2) * cos(theta)) / sin(theta) - R_ubm

    Anti-pad center is scaled from the 3D HFSS-validated 25 um bump / 10 um gap optimum
    (R_ubm = 19 um -> antipad_gap = 34 um, gsg_pitch = 78 um, max|S11| = -22.10 dB @ 0-10 GHz).
    """
    d_bump = float(bump_diameter_um)
    d_ubm = d_bump + 2.0 * float(ubm_margin_um)
    r_ubm = 0.5 * d_ubm
    r_bump = 0.5 * d_bump
    half_w = 0.5 * float(cpw_width_um)
    theta = math.radians(float(max_taper_deg))

    if r_ubm > half_w:
        l_taper_exact = (r_ubm - half_w * math.cos(theta)) / math.sin(theta) - r_ubm
        taper_length_um = float(math.ceil(max(l_taper_exact, 10.0) / 2.0) * 2.0)
    else:
        taper_length_um = 10.0

    # Empirical capacitance-compensation scaling anchored at (R_ubm=19 um, h_gap=10 um -> 34 um)
    ap_center = max(12.0, round((34.0 * (r_ubm / 19.0) * (10.0 / float(h_gap_um)) ** 0.35) / 2.0) * 2.0)
    ap_sweep = sorted({
        max(10.0, float(round(ap_center * frac / 2.0) * 2.0))
        for frac in (0.65, 0.85, 1.00, 1.20)
    })
    ap_max = max(ap_sweep)
    gsg_pitch_nom = float(math.ceil((r_ubm + ap_center + r_bump + float(gnd_clearance_um)) / 2.0) * 2.0)
    gsg_pitch_sweep_safe = float(math.ceil((r_ubm + ap_max + r_bump + max(6.0, float(gnd_clearance_um) - 4.0)) / 2.0) * 2.0)

    return {
        'bump_diameter_um': d_bump,
        'h_gap_um': float(h_gap_um),
        'cpw_width_um': float(cpw_width_um),
        'cpw_gap_um': float(cpw_gap_um),
        'ubm_diameter_um': round(d_ubm, 2),
        'taper_length_um': taper_length_um,
        'taper_sweep_um': [taper_length_um, taper_length_um + 10.0],
        'antipad_gap_nom_um': ap_center,
        'antipad_sweep_um': ap_sweep,
        'gsg_pitch_nom_um': gsg_pitch_nom,
        'gsg_pitch_sweep_safe_um': gsg_pitch_sweep_safe,
    }
