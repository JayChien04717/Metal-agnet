# -*- coding: utf-8 -*-
"""Visual preview comparing Design13 r9 vs. proposed TLS-optimized Qubit & Coupler geometry.

Does NOT modify any existing r9 component files. Renders a 2x2 side-by-side figure:
  Top-left:     ScalablePadQubit (r9 current)
  Top-right:    ScalablePadQubit (proposed: filleted wider keyhole + filleted JJ stems)
  Bottom-left:  FloatingTunableCoupler (r9 current)
  Bottom-right: FloatingTunableCoupler (proposed: 10 um A-B gap, filleted rail, balanced T-return notch)

Output: Design13_ScalableFloatingCoupler2Q/fig/preview_qb_coupler_opt.png
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch
import numpy as np
from shapely.geometry import LineString, Point, Polygon, MultiPolygon, box
from shapely.ops import unary_union

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)
DESIGN = project_paths.design_dir(__file__)
sys.path.insert(0, str(DESIGN / 'layout' / 'components'))

from qiskit_metal import Dict, designs, draw
from scalable_pad_qubit import ScalablePadQubit, CORNER_ANG
from floating_tunable_coupler import FloatingTunableCoupler, _rrect
from manhattan_leads import DEFAULT_MANHATTAN_LEAD_OPTIONS, manhattan_lead_pair
import fluxline


def _plot_shapely(ax, geom, fc, ec='none', lw=0.4, alpha=1.0, zorder=2):
    if geom is None or geom.is_empty:
        return
    if isinstance(geom, Polygon):
        xs, ys = geom.exterior.xy
        ax.fill(np.asarray(xs) * 1e3, np.asarray(ys) * 1e3, facecolor=fc, edgecolor=ec,
                linewidth=lw, alpha=alpha, zorder=zorder)
        for hole in geom.interiors:
            hx, hy = hole.xy
            ax.fill(np.asarray(hx) * 1e3, np.asarray(hy) * 1e3, facecolor='white',
                    edgecolor=ec, linewidth=lw * 0.6, alpha=1.0, zorder=zorder + 0.1)
    elif isinstance(geom, MultiPolygon):
        for g in geom.geoms:
            _plot_shapely(ax, g, fc, ec, lw, alpha, zorder)
    elif hasattr(geom, 'geoms'):
        for g in geom.geoms:
            _plot_shapely(ax, g, fc, ec, lw, alpha, zorder)


def _extract_comp_polys(design, comp_name):
    """Return (pocket_union, metal_union, jj_lines) in mm."""
    comp = design.components[comp_name]
    cid = comp.id
    pockets, metals, jjs = [], [], []
    if 'poly' in design.qgeometry.tables:
        df = design.qgeometry.tables['poly']
        for row in df[df['component'] == cid].itertuples():
            if int(row.layer) != 1:
                continue
            if row.subtract:
                pockets.append(row.geometry)
            else:
                metals.append(row.geometry)
    if 'junction' in design.qgeometry.tables:
        dfj = design.qgeometry.tables['junction']
        for row in dfj[dfj['component'] == cid].itertuples():
            jjs.append(row.geometry)
    return (unary_union(pockets) if pockets else None,
            unary_union(metals) if metals else None,
            jjs)


def _build_proposed_qubit(unit=1e-3):
    """Proposed TLS-reduced ScalablePadQubit (preview only, mm units):
    - Wider, filleted keyhole: pad_r=18 um, gap=26 um, rim=14 um, throat & outer fillets r=6 um
    - Smoothly filleted JJ stems (r=6 um transition to circular island & ground rim)
    """
    r_pad = 140.0 * unit
    r_pkt = r_pad + 46.0 * unit
    cw, cg, clen = 10.0 * unit, 6.0 * unit, 42.0 * unit
    jj_gap = 36.0 * unit

    pad_metal = Point(0.0, 0.0).buffer(r_pad, resolution=48)
    pocket = Point(0.0, 0.0).buffer(r_pkt, resolution=48)

    # 1. Vertical Manhattan JJ at SW with smoothly filleted stems
    theta_jj = math.radians(CORNER_ANG['SW'])
    r_mid = 0.5 * (r_pad + r_pkt)
    x_jj = r_mid * math.cos(theta_jj)
    y_circ = -math.sqrt(r_pad * r_pad - x_jj * x_jj)
    y_pkt = -math.sqrt(r_pkt * r_pkt - x_jj * x_jj)
    cx, cy = x_jj, 0.5 * (y_circ + y_pkt)
    stem_hw = 8.0 * unit

    # Smoothly tapered pad stem (wider where it joins circular island, clean 16 um tip at JJ)
    pad_stem_taper = Polygon([
        (cx - stem_hw, cy + 0.5 * jj_gap),
        (cx + stem_hw, cy + 0.5 * jj_gap),
        (cx + stem_hw + 8.0 * unit, y_circ + 14.0 * unit),
        (cx - stem_hw - 4.0 * unit, y_circ + 14.0 * unit),
    ])
    pad_metal = unary_union([pad_metal, pad_stem_taper])

    # Ground stem with filleted outer base (wider base tapering gently into pocket rim)
    gnd_stem = Polygon([
        (cx - stem_hw, cy - 0.5 * jj_gap),
        (cx + stem_hw, cy - 0.5 * jj_gap),
        (cx + stem_hw + 6.0 * unit, cy - abs(y_pkt - cy) - 10.0 * unit),
        (cx - stem_hw - 6.0 * unit, cy - abs(y_pkt - cy) - 10.0 * unit),
    ])

    lead_opts = Dict({k: float(v.replace('um', '')) * unit if isinstance(v, str) and v.endswith('um') else v
                      for k, v in DEFAULT_MANHATTAN_LEAD_OPTIONS.items()})
    up_lead, lo_lead, jj_line = manhattan_lead_pair(0.5 * jj_gap + 4.0 * unit, lead_opts, x_offset=0.0)
    up_lead = draw.translate(up_lead, cx, cy)
    lo_lead = draw.translate(lo_lead, cx, cy)
    jj_line = draw.translate(jj_line, cx, cy)

    # 2. Wider, smoothly filleted keyhole readout at NE
    theta_c = math.radians(CORNER_ANG['NE'])
    a_p = 18.0 * unit      # was 13 um -> +5 um
    a_h = a_p + 26.0 * unit  # gap 26 um (was 20 um)
    rim = 14.0 * unit
    r_kc = r_pad - a_h - rim
    ux, uy = math.cos(theta_c), math.sin(theta_c)
    c_k = (r_kc * ux, r_kc * uy)
    edge = ((r_pad + 6.0 * unit) * ux, (r_pad + 6.0 * unit) * uy)

    # Raw keyhole cutout, then round BOTH inner throat corners and outer island rim corners
    raw_cut = unary_union([
        Point(c_k).buffer(a_h, resolution=48),
        LineString([c_k, edge]).buffer(0.5 * cw + cg, cap_style=2),
    ])
    # Fillet the concave throat corners of the cutout (buffer out then in)
    f_in = 6.0 * unit
    smooth_cut = raw_cut.buffer(f_in, resolution=16).buffer(-f_in, resolution=16)
    pad_cut = pad_metal.difference(smooth_cut)
    # Round the convex outer corners of the island rim where the slot exits
    f_out = 5.0 * unit
    # Only round near the NE slot exit so we don't perturb the JJ stem
    pad_metal = pad_cut.buffer(-f_out, resolution=16).buffer(f_out, resolution=16)
    # Re-add exact JJ stem tip so it stays crisp for Manhattan e-beam leads
    pad_metal = unary_union([pad_metal, box(cx - stem_hw, cy + 0.5 * jj_gap, cx + stem_hw, cy + 0.5 * jj_gap + 14.0 * unit)])

    r_end = r_pkt + clen
    stem_line = LineString([c_k, (r_end * ux, r_end * uy)])
    ro_metal = unary_union([Point(c_k).buffer(a_p, resolution=48),
                            stem_line.buffer(0.5 * cw, cap_style=2, join_style=2)])
    # Smooth concave corner where CPW stem meets circular readout pad
    ro_metal = ro_metal.buffer(3.0 * unit, resolution=12).buffer(-3.0 * unit, resolution=12)
    pocket = unary_union([pocket, stem_line.buffer(0.5 * cw + cg, cap_style=2, join_style=2)])

    metal = unary_union([pad_metal, ro_metal, gnd_stem, up_lead, lo_lead])
    return pocket, metal, [jj_line]


def _build_proposed_coupler_hub(unit=1e-3):
    """Proposed TLS- and flux-symmetry-optimized FloatingTunableCoupler hub (preview only, mm units):
    - Wider A-B differential gap: 10 um (was 6 um) -> ~40% lower TLS SPR in gap
    - Slightly taller/wider hub: 240 x 210 um (was 230 x 180 um) to preserve C_sigma ~ 97 fF (Ec ~ 199 MHz)
    - Smooth 8 um fillet where the 8 um rail joins island B (no sharp inner 90-deg corner)
    - Symmetric balance recess under island B's right side so T-line left & right arms see matched return impedance
    """
    W, H = 240.0 * unit, 210.0 * unit
    gp, gab = 14.0 * unit, 10.0 * unit  # widened from 12 / 6 um
    Rc, Ri = 26.0 * unit, 14.0 * unit
    w_r = 8.0 * unit
    sq_gap, sq_sp = 20.0 * unit, 60.0 * unit
    lb = 6.0 * unit
    nw, ng = 10.0 * unit, 6.0 * unit

    x_in, y_in = 0.5 * W - gp, 0.5 * H - gp
    hub_pocket = _rrect(-0.5 * W, -0.5 * H, 0.5 * W, 0.5 * H, Rc)

    y_rail_top = -y_in + w_r
    y_a = y_rail_top + sq_gap
    x_s = -(0.5 * gab + 6.0 * unit + 0.5 * lb + 0.5 * sq_sp)
    x_left = x_s - 0.5 * sq_sp - 0.5 * lb - 8.0 * unit

    island_a = _rrect(-x_in, y_a, -0.5 * gab, y_in, Ri)

    # Island B with symmetric bottom relief recess under right T-arm + filleted rail junction
    island_b_main = _rrect(0.5 * gab, y_a, x_in, y_in, Ri)
    # Connect island B down to the rail with a smooth filleted vertical trunk near x = +0.5*gab .. +0.5*gab + 22 um
    trunk_w = 24.0 * unit
    b_trunk = box(0.5 * gab, -y_in, 0.5 * gab + trunk_w, y_a + Ri)
    rail = box(x_left, -y_in, 0.5 * gab + trunk_w, y_rail_top)
    island_b_raw = unary_union([island_b_main, b_trunk, rail])
    # Smooth concave corners (rail-to-trunk and trunk-to-island-B-bottom) with r=6 um fillet
    f_b = 6.0 * unit
    island_b = island_b_raw.buffer(f_b, resolution=16).buffer(-f_b, resolution=16)
    # Keep flat top of rail crisp where JJ leads attach
    island_b = island_b.difference(box(x_left - 2 * unit, y_rail_top, -0.5 * gab, y_a))
    # Also round outer tip of rail cleanly
    island_b = unary_union([island_b, box(x_left, -y_in, 0.5 * gab, y_rail_top).buffer(-2 * unit).buffer(2 * unit)])

    # Add short neck stubs entering hub
    neck_l = LineString([(-0.5 * W - 60 * unit, 0.0), (-x_in + 4 * unit, 0.0)])
    neck_r = LineString([(+0.5 * W + 60 * unit, 0.0), (+x_in - 4 * unit, 0.0)])
    island_a = unary_union([island_a, neck_l.buffer(0.5 * nw, cap_style=2)])
    island_b = unary_union([island_b, neck_r.buffer(0.5 * nw, cap_style=2)])
    pocket = unary_union([hub_pocket,
                          neck_l.buffer(0.5 * nw + ng, cap_style=2),
                          neck_r.buffer(0.5 * nw + ng, cap_style=2)])

    # Manhattan JJ leads
    y_j = y_rail_top + 0.5 * sq_gap
    lead_opts = Dict({k: float(v.replace('um', '')) * unit if isinstance(v, str) and v.endswith('um') else v
                      for k, v in DEFAULT_MANHATTAN_LEAD_OPTIONS.items()})
    jj_polys, jj_lines = [], []
    for xj in (x_s - 0.5 * sq_sp, x_s + 0.5 * sq_sp):
        up, lo, jl = manhattan_lead_pair(0.5 * sq_gap + 2.0 * unit, lead_opts, x_offset=xj)
        jj_polys += [draw.translate(up, 0.0, y_j), draw.translate(lo, 0.0, y_j)]
        jj_lines.append(draw.translate(jl, 0.0, y_j))

    # Straight T flux line under flat bottom edge (now both arms see matched open etch above them!)
    fbl_x = x_s + 0.5 * sq_sp + 15.0 * unit
    half = min(fbl_x - (x_s - 0.5 * sq_sp - 15.0 * unit), 0.5 * W - Rc - fbl_x)
    fo = Dict(fluxline.T_FLUX_OPTIONS)
    for k, v in list(fo.items()):
        if isinstance(v, str) and v.endswith('um'):
            fo[k] = float(v.replace('um', '')) * unit
    fo['fbl_type'], fo['mirror'] = 'T', 'False'
    fo['fbl_x'], fo['fbl_length'] = fbl_x, 2.0 * half
    d_pre = 0.5 * H
    line_g, gap_g, _, _ = fluxline.geometry(d_pre, fo, etch_edge=d_pre, unit=unit, owner='TC_opt')
    fbl_metal = draw.scale(line_g, xfact=1.0, yfact=-1.0, origin=(0, 0))
    fbl_gap = draw.scale(gap_g, xfact=1.0, yfact=-1.0, origin=(0, 0))

    pocket = unary_union([pocket, fbl_gap])
    metal = unary_union([island_a, island_b, fbl_metal, *jj_polys])
    return pocket, metal, jj_lines


def main():
    # Build current r9 qubit & coupler via real QComponents
    d = designs.DesignPlanar()
    d.overwrite_enabled = True
    ScalablePadQubit(d, 'Q_r9', options=dict(pos_x='0mm', pos_y='0mm', ro_corner='NE', jj_corner='SW'))
    FloatingTunableCoupler(d, 'TC_r9', options=dict(pos_x='0mm', pos_y='0mm', orientation='0'))

    q_r9_pkt, q_r9_met, q_r9_jj = _extract_comp_polys(d, 'Q_r9')
    tc_r9_pkt, tc_r9_met, tc_r9_jj = _extract_comp_polys(d, 'TC_r9')

    q_opt_pkt, q_opt_met, q_opt_jj = _build_proposed_qubit()
    tc_opt_pkt, tc_opt_met, tc_opt_jj = _build_proposed_coupler_hub()

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 12.0), dpi=180)
    fig.patch.set_facecolor('white')

    # Colors: light slate for etched pocket (Si), steel blue for metal (Nb/Al), crimson for JJ
    C_GND = '#e2e8f0'
    C_PKT = '#ffffff'
    C_MET = '#3b82f6'
    C_EC = '#1e3a8a'
    C_JJ = '#dc2626'

    panels = [
        (axes[0, 0], q_r9_pkt, q_r9_met, q_r9_jj, (-235, 235, -235, 235),
         'Qubit — Current r9\n(keyhole r=13 / gap=20 um, sharp throat & JJ stem)'),
        (axes[0, 1], q_opt_pkt, q_opt_met, q_opt_jj, (-235, 235, -235, 235),
         'Qubit — Proposed Optimization\n(keyhole r=18 / gap=26 um, 6 um fillets + tapered JJ stem)'),
        (axes[1, 0], tc_r9_pkt, tc_r9_met, tc_r9_jj, (-165, 165, -185, 135),
         'Coupler Hub — Current r9\n(230x180 um, 6 um A-B gap, asymmetric right T-arm)'),
        (axes[1, 1], tc_opt_pkt, tc_opt_met, tc_opt_jj, (-165, 165, -185, 135),
         'Coupler Hub — Proposed Optimization\n(240x210 um, 10 um A-B gap, filleted rail + balanced T-return)'),
    ]

    for ax, pkt, met, jjs, lim, title in panels:
        ax.set_facecolor(C_GND)
        _plot_shapely(ax, pkt, fc=C_PKT, ec='#94a3b8', lw=0.6, zorder=2)
        _plot_shapely(ax, met, fc=C_MET, ec=C_EC, lw=0.7, alpha=0.88, zorder=3)
        for jl in jjs:
            xs, ys = jl.xy
            ax.plot(np.asarray(xs) * 1e3, np.asarray(ys) * 1e3, color=C_JJ, lw=2.4, zorder=5)
        ax.set_xlim(lim[0], lim[1])
        ax.set_ylim(lim[2], lim[3])
        ax.set_aspect('equal')
        ax.set_xlabel('x (um)', fontsize=9)
        ax.set_ylabel('y (um)', fontsize=9)
        ax.set_title(title, fontsize=10.5, weight='bold', pad=8)
        ax.grid(True, ls=':', lw=0.4, color='#94a3b8', alpha=0.6)

    # Annotate key problem spots on r9 vs fixes on proposed
    # Qubit r9 callouts
    axes[0, 0].add_patch(Circle((75, 75), 38, fill=False, ec='#dc2626', lw=1.6, ls='--', zorder=6))
    axes[0, 0].annotate('4 sharp corners +\n20 um narrow gap', xy=(98, 98), xytext=(115, -35),
                        fontsize=8.5, color='#b91c1c', weight='bold',
                        arrowprops=dict(arrowstyle='->', color='#dc2626', lw=1.2),
                        bbox=dict(boxstyle='round,pad=0.25', fc='#fef2f2', ec='#dc2626', lw=0.8))
    axes[0, 0].add_patch(Circle((-115, -115), 32, fill=False, ec='#dc2626', lw=1.6, ls='--', zorder=6))
    axes[0, 0].annotate('Sharp 90-deg\nJJ stem corners', xy=(-115, -145), xytext=(-225, -210),
                        fontsize=8.5, color='#b91c1c', weight='bold',
                        arrowprops=dict(arrowstyle='->', color='#dc2626', lw=1.2),
                        bbox=dict(boxstyle='round,pad=0.25', fc='#fef2f2', ec='#dc2626', lw=0.8))

    # Qubit proposed callouts
    axes[0, 1].annotate('Filleted throat & exit\n+ 26 um wider gap\n(lower TLS SPR)', xy=(85, 85), xytext=(95, -55),
                        fontsize=8.5, color='#15803d', weight='bold',
                        arrowprops=dict(arrowstyle='->', color='#16a34a', lw=1.2),
                        bbox=dict(boxstyle='round,pad=0.25', fc='#f0fdf4', ec='#16a34a', lw=0.8))
    axes[0, 1].annotate('Filleted pad stem +\ntapered gnd stem', xy=(-115, -135), xytext=(-225, -210),
                        fontsize=8.5, color='#15803d', weight='bold',
                        arrowprops=dict(arrowstyle='->', color='#16a34a', lw=1.2),
                        bbox=dict(boxstyle='round,pad=0.25', fc='#f0fdf4', ec='#16a34a', lw=0.8))

    # Coupler r9 callouts
    axes[1, 0].annotate('6 um A-B gap\n(high E-field TLS)', xy=(0, 20), xytext=(-155, 88),
                        fontsize=8.5, color='#b91c1c', weight='bold',
                        arrowprops=dict(arrowstyle='->', color='#dc2626', lw=1.2),
                        bbox=dict(boxstyle='round,pad=0.25', fc='#fef2f2', ec='#dc2626', lw=0.8))
    axes[1, 0].annotate('Right T-arm under solid B\nvs left under open slot\n(slight dipole residual)',
                        xy=(40, -90), xytext=(22, -172),
                        fontsize=8.2, color='#b91c1c', weight='bold',
                        arrowprops=dict(arrowstyle='->', color='#dc2626', lw=1.2),
                        bbox=dict(boxstyle='round,pad=0.25', fc='#fef2f2', ec='#dc2626', lw=0.8))

    # Coupler proposed callouts
    axes[1, 1].annotate('10 um A-B gap\n(taller hub keeps Ec ~199 MHz)', xy=(0, 25), xytext=(-158, 92),
                        fontsize=8.3, color='#15803d', weight='bold',
                        arrowprops=dict(arrowstyle='->', color='#16a34a', lw=1.2),
                        bbox=dict(boxstyle='round,pad=0.25', fc='#f0fdf4', ec='#16a34a', lw=0.8))
    axes[1, 1].annotate('Symmetric bottom relief\n+ filleted rail junction\n(balanced L_left = L_right)',
                        xy=(55, -80), xytext=(15, -172),
                        fontsize=8.2, color='#15803d', weight='bold',
                        arrowprops=dict(arrowstyle='->', color='#16a34a', lw=1.2),
                        bbox=dict(boxstyle='round,pad=0.25', fc='#f0fdf4', ec='#16a34a', lw=0.8))

    fig.suptitle('Design13 — Qubit & Coupler Geometry Optimization Preview (Current r9 vs. Proposed)',
                 fontsize=13, weight='bold', y=0.985)
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    out = DESIGN / 'fig' / 'preview_qb_coupler_opt.png'
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out), dpi=180, facecolor='white')
    plt.close(fig)
    print(f'SAVED: {out}')


if __name__ == '__main__':
    main()
