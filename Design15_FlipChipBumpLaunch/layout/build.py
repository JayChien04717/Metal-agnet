# -*- coding: utf-8 -*-
r"""Design15 Back-to-Back 2-Port Flip-Chip CPW-to-Indium-Bump Launch Layout.

Builds both tiers of a symmetric 2-port flip-chip test structure:
  C-tier CPW (Port 1) -> GSG Indium bump (-X) -> Q-tier CPW bridge
                      -> GSG Indium bump (+X) -> C-tier CPW (Port 2)

Uses the shared `IndiumBumpLaunch` QComponent (`pattern design/interconnect/indium_bump_launch.py`)
and resolves the enclosing Design folder dynamically via `project_paths.design_dir(__file__)`.

Usage (from repository root, qmetal env):
    & "C:\Users\QEL\miniforge-pypy3\envs\qmetal\python.exe" -I -X utf8 -B Design15_FlipChipBumpLaunch/layout/build.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / 'code' / 'general')]
import project_paths  # noqa: E402

project_paths.configure(__file__)
DESIGN_DIR = project_paths.design_dir(__file__)

import gdspy  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon as MplPolygon  # noqa: E402
import numpy as np  # noqa: E402
from qiskit_metal import Dict, designs  # noqa: E402
from qiskit_metal.qlibrary.terminations.open_to_ground import OpenToGround  # noqa: E402
from qiskit_metal.qlibrary.tlines.straight_path import RouteStraight  # noqa: E402
from shapely.geometry import LineString, MultiPolygon, Point, Polygon, box  # noqa: E402
from shapely.ops import unary_union  # noqa: E402

from indium_bump_launch import IndiumBumpLaunch  # noqa: E402
import metal_width  # noqa: E402

# Default tunable geometry parameters (all in um unless noted)
DEFAULTS = dict(
    chip_x_um=1400.0,       # x in [-700, +700] um
    chip_y_um=900.0,        # y in [-450, +450] um
    port_x_um=600.0,        # Port 1 at -600 um, Port 2 at +600 um
    bump_x_um=250.0,        # Left bump at -250 um, Right bump at +250 um
    cpw_width_um=10.0,
    cpw_gap_um=6.0,
    taper_length_um=40.0,
    lead_length_um=10.0,
    bump_diameter_um=25.0,
    ubm_diameter_um=38.0,
    antipad_gap_um=24.0,
    gsg_pitch_um=65.0,
    rear_ground_bump=False,
    h_gap_um=10.0,          # Flip-chip vacuum gap
    h_si_um=500.0,          # Silicon substrate thickness on both tiers
    stitch_pitch_x_um=220.0,
    stitch_pitch_y_um=180.0,
    stitch_clearance_um=45.0,
)


def _poly_list(geom) -> list[Polygon]:
    if geom is None or geom.is_empty:
        return []
    if isinstance(geom, Polygon):
        return [geom] if geom.area > 1e-12 else []
    if isinstance(geom, MultiPolygon):
        return [g for g in geom.geoms if isinstance(g, Polygon) and g.area > 1e-12]
    return [g for g in getattr(geom, 'geoms', []) if isinstance(g, Polygon) and g.area > 1e-12]


def _extract_tier_geometries(design, chip_x_mm: float, chip_y_mm: float):
    """Extract positive metal, etch cutouts, and bump polygons (mm) from a Qiskit Metal design."""
    die = box(-0.5 * chip_x_mm, -0.5 * chip_y_mm, 0.5 * chip_x_mm, 0.5 * chip_y_mm)
    pos_l1 = []
    sub_l1 = []
    sig_bumps = []
    gnd_bumps = []

    poly_tbl = design.qgeometry.tables['poly']
    for _, row in poly_tbl.iterrows():
        layer = int(row['layer'])
        g = row['geometry']
        if layer == 1:
            if bool(row['subtract']):
                sub_l1.append(g)
            else:
                pos_l1.append(g)
        elif layer == 31:
            sig_bumps.append(g)
        elif layer == 30:
            gnd_bumps.append(g)

    path_tbl = design.qgeometry.tables['path']
    for _, row in path_tbl.iterrows():
        line = row['geometry']
        w = float(row['width'])
        if bool(row['subtract']):
            sub_l1.append(line.buffer(0.5 * w, cap_style=2, join_style=2))
        else:
            pos_l1.append(line.buffer(0.5 * w, cap_style=2, join_style=2))

    etch_union = unary_union(sub_l1).buffer(0) if sub_l1 else Polygon()
    pos_union = unary_union(pos_l1).buffer(0) if pos_l1 else Polygon()
    ground_metal = die.difference(etch_union).buffer(0)
    all_metal = unary_union([ground_metal, pos_union]).buffer(0)

    return {
        'die': die,
        'ground_metal': ground_metal,
        'signal_metal': pos_union,
        'all_metal': all_metal,
        'etch': etch_union,
        'sig_bumps': unary_union(sig_bumps).buffer(0) if sig_bumps else Polygon(),
        'gnd_bumps': unary_union(gnd_bumps).buffer(0) if gnd_bumps else Polygon(),
    }


def _generate_stitch_bumps(cfg: dict, c_geo: dict, q_geo: dict, gsg_centers_mm: list[tuple[float, float]]):
    """Generate L30 ground-stitching Indium bumps cleared from both tiers' etches and GSG bumps."""
    chip_x_mm = cfg['chip_x_um'] * 1e-3
    chip_y_mm = cfg['chip_y_um'] * 1e-3
    r_bump = 0.5 * cfg['bump_diameter_um'] * 1e-3
    clr = cfg['stitch_clearance_um'] * 1e-3
    px = cfg['stitch_pitch_x_um'] * 1e-3
    py = cfg['stitch_pitch_y_um'] * 1e-3
    edge_margin = 0.060  # 60 um from chip edge

    keepout = unary_union([
        c_geo['etch'].buffer(r_bump + clr),
        q_geo['etch'].buffer(r_bump + clr),
        unary_union([Point(x, y).buffer(2.2 * r_bump + 0.015) for x, y in gsg_centers_mm]),
    ])

    xs = np.arange(-0.5 * chip_x_mm + edge_margin, 0.5 * chip_x_mm - edge_margin + 1e-9, px)
    # Center grid symmetrically around 0
    if len(xs) > 1:
        xs = xs - 0.5 * (xs[0] + xs[-1])
    ys = np.arange(-0.5 * chip_y_mm + edge_margin, 0.5 * chip_y_mm - edge_margin + 1e-9, py)
    if len(ys) > 1:
        ys = ys - 0.5 * (ys[0] + ys[-1])

    centers = []
    for x in xs:
        for y in ys:
            pt = Point(float(x), float(y))
            if not keepout.contains(pt):
                centers.append((float(x), float(y)))
    return centers


def build_design(variant: str = 'sim', overrides: dict | None = None) -> dict:
    """Build both C-tier and Q-tier Qiskit Metal designs for the Back-to-Back test structure.

    Returns a dict with:
        ``cfg``, ``c_design``, ``q_design``, ``c_geo``, ``q_geo``,
        ``sig_bump_centers_mm``, ``gsg_gnd_centers_mm``, ``stitch_gnd_centers_mm``, ``drc``.
    """
    cfg = dict(DEFAULTS)
    if overrides:
        cfg.update(overrides)

    chip_x_mm = cfg['chip_x_um'] * 1e-3
    chip_y_mm = cfg['chip_y_um'] * 1e-3
    port_x_mm = cfg['port_x_um'] * 1e-3
    bump_x_mm = cfg['bump_x_um'] * 1e-3

    launch_opts = dict(
        cpw_width=f"{cfg['cpw_width_um']}um",
        cpw_gap=f"{cfg['cpw_gap_um']}um",
        taper_length=f"{cfg['taper_length_um']}um",
        lead_length=f"{cfg['lead_length_um']}um",
        bump_diameter=f"{cfg['bump_diameter_um']}um",
        ubm_diameter=f"{cfg['ubm_diameter_um']}um",
        antipad_gap=f"{cfg['antipad_gap_um']}um",
        gsg_pitch=f"{cfg['gsg_pitch_um']}um",
        rear_ground_bump='True' if cfg['rear_ground_bump'] else 'False',
        layer='1',
        sig_bump_layer='31',
        gnd_bump_layer='30',
    )
    cpw_opts = dict(
        trace_width=f"{cfg['cpw_width_um']}um",
        trace_gap=f"{cfg['cpw_gap_um']}um",
        layer='1',
    )

    # --- 1. C-tier Design (bottom chip: Port 1 -> C_L, C_R -> Port 2) ---
    c_design = designs.DesignPlanar({}, True)
    c_design.chips.main.size.size_x = f'{chip_x_mm:.6f}mm'
    c_design.chips.main.size.size_y = f'{chip_y_mm:.6f}mm'

    p1 = OpenToGround(c_design, 'P1', options=dict(
        pos_x=f'{-port_x_mm:.6f}mm', pos_y='0mm', orientation='0',
        width=f"{cfg['cpw_width_um']}um", gap=f"{cfg['cpw_gap_um']}um",
        termination_gap=f"{cfg['cpw_gap_um']}um",
    ))
    p2 = OpenToGround(c_design, 'P2', options=dict(
        pos_x=f'{+port_x_mm:.6f}mm', pos_y='0mm', orientation='180',
        width=f"{cfg['cpw_width_um']}um", gap=f"{cfg['cpw_gap_um']}um",
        termination_gap=f"{cfg['cpw_gap_um']}um",
    ))
    c_l = IndiumBumpLaunch(c_design, 'C_L', options=dict(
        launch_opts, pos_x=f'{-bump_x_mm:.6f}mm', pos_y='0mm', orientation='180',
    ))
    c_r = IndiumBumpLaunch(c_design, 'C_R', options=dict(
        launch_opts, pos_x=f'{+bump_x_mm:.6f}mm', pos_y='0mm', orientation='0',
    ))
    RouteStraight(c_design, 'CPW_IN', options=Dict(
        pin_inputs=Dict(
            start_pin=Dict(component='P1', pin='open'),
            end_pin=Dict(component='C_L', pin='cpw'),
        ),
        **cpw_opts,
    ))
    RouteStraight(c_design, 'CPW_OUT', options=Dict(
        pin_inputs=Dict(
            start_pin=Dict(component='C_R', pin='cpw'),
            end_pin=Dict(component='P2', pin='open'),
        ),
        **cpw_opts,
    ))

    # --- 2. Q-tier Design (top chip: Q_L -> Q-tier CPW bridge -> Q_R) ---
    q_design = designs.DesignPlanar({}, True)
    q_design.chips.main.size.size_x = f'{chip_x_mm:.6f}mm'
    q_design.chips.main.size.size_y = f'{chip_y_mm:.6f}mm'

    q_l = IndiumBumpLaunch(q_design, 'Q_L', options=dict(
        launch_opts, pos_x=f'{-bump_x_mm:.6f}mm', pos_y='0mm', orientation='0',
        draw_bumps='False',
    ))
    q_r = IndiumBumpLaunch(q_design, 'Q_R', options=dict(
        launch_opts, pos_x=f'{+bump_x_mm:.6f}mm', pos_y='0mm', orientation='180',
        draw_bumps='False',
    ))
    RouteStraight(q_design, 'CPW_QBRIDGE', options=Dict(
        pin_inputs=Dict(
            start_pin=Dict(component='Q_L', pin='cpw'),
            end_pin=Dict(component='Q_R', pin='cpw'),
        ),
        **cpw_opts,
    ))

    # --- 3. Extract shapely geometries & stitch bumps ---
    c_geo = _extract_tier_geometries(c_design, chip_x_mm, chip_y_mm)
    q_geo = _extract_tier_geometries(q_design, chip_x_mm, chip_y_mm)

    sig_bump_centers_mm = [c_l.bump_centers['signal'], c_r.bump_centers['signal']]
    gsg_gnd_centers_mm = list(c_l.bump_centers['ground']) + list(c_r.bump_centers['ground'])
    stitch_gnd_centers_mm = _generate_stitch_bumps(cfg, c_geo, q_geo, gsg_gnd_centers_mm)

    # --- 4. Stage 1 DRC checks ---
    bump_ignore = ('sig_bump', 'gnd_bump_0', 'gnd_bump_1', 'gnd_bump_2')
    for comp in (c_l, c_r, q_l, q_r):
        metal_width.check_component(comp, ignore_names=bump_ignore)

    pins_check = {
        'C_L.cpw': (c_l.pins['cpw']['middle'].tolist(), c_l.pins['cpw']['normal'].tolist()),
        'C_R.cpw': (c_r.pins['cpw']['middle'].tolist(), c_r.pins['cpw']['normal'].tolist()),
        'Q_L.cpw': (q_l.pins['cpw']['middle'].tolist(), q_l.pins['cpw']['normal'].tolist()),
        'Q_R.cpw': (q_r.pins['cpw']['middle'].tolist(), q_r.pins['cpw']['normal'].tolist()),
    }
    assert pins_check['C_L.cpw'][1][0] < -0.99, f'C_L.cpw normal not outward (-x): {pins_check["C_L.cpw"]}'
    assert pins_check['C_R.cpw'][1][0] > +0.99, f'C_R.cpw normal not outward (+x): {pins_check["C_R.cpw"]}'
    assert pins_check['Q_L.cpw'][1][0] > +0.99, f'Q_L.cpw normal not outward (+x): {pins_check["Q_L.cpw"]}'
    assert pins_check['Q_R.cpw'][1][0] < -0.99, f'Q_R.cpw normal not outward (-x): {pins_check["Q_R.cpw"]}'

    drc = {
        'taper_angle_deg': round(c_l.taper_angle_deg, 3),
        'taper_angle_pass_lt_15deg': bool(c_l.taper_angle_deg < 15.0),
        'antipad_radius_um': round(c_l.antipad_radius * 1e3, 2),
        'gnd_bump_clearance_um': round(c_l.gnd_bump_clearance * 1e3, 2),
        'metal_width_4um_pass': True,
        'outward_pins_pass': True,
        'n_sig_bumps': len(sig_bump_centers_mm),
        'n_gsg_gnd_bumps': len(gsg_gnd_centers_mm),
        'n_stitch_gnd_bumps': len(stitch_gnd_centers_mm),
        'pins': pins_check,
    }

    return {
        'cfg': cfg,
        'c_design': c_design,
        'q_design': q_design,
        'c_geo': c_geo,
        'q_geo': q_geo,
        'sig_bump_centers_mm': sig_bump_centers_mm,
        'gsg_gnd_centers_mm': gsg_gnd_centers_mm,
        'stitch_gnd_centers_mm': stitch_gnd_centers_mm,
        'drc': drc,
    }


def _add_poly_to_gds(cell, geom, layer: int):
    for poly in _poly_list(geom):
        pts = np.asarray(poly.exterior.coords) * 1e3  # mm -> um
        if poly.interiors:
            p = gdspy.Polygon(pts, layer=layer)
            holes = [gdspy.Polygon(np.asarray(h.coords) * 1e3, layer=layer) for h in poly.interiors]
            res = gdspy.boolean(p, holes, 'not', layer=layer, precision=1e-3)
            if res is not None:
                cell.add(res)
        else:
            cell.add(gdspy.Polygon(pts, layer=layer))


def export_sim_gds(bundle: dict, date_tag: str = '2026-11-29', rev: str = 'r1') -> tuple[Path, Path]:
    """Export Stage 1 simulation GDS files (C-tier and Q-tier) in um units."""
    gds_dir = DESIGN_DIR / 'gds'
    gds_dir.mkdir(parents=True, exist_ok=True)
    cfg = bundle['cfg']
    r_bump = 0.5 * cfg['bump_diameter_um'] * 1e-3

    c_path = gds_dir / f'{DESIGN_DIR.name}_{date_tag}_{rev}_ctier_sim.gds'
    q_path = gds_dir / f'{DESIGN_DIR.name}_{date_tag}_{rev}_qtier_sim.gds'

    # C-tier GDS: L1 base metal, L2 etch, L31 signal bumps, L30 GSG + stitch ground bumps
    lib_c = gdspy.GdsLibrary(unit=1e-6, precision=1e-9)
    cell_c = lib_c.new_cell('CTIER_SIM')
    _add_poly_to_gds(cell_c, bundle['c_geo']['all_metal'], layer=1)
    _add_poly_to_gds(cell_c, bundle['c_geo']['etch'], layer=2)
    _add_poly_to_gds(cell_c, bundle['c_geo']['sig_bumps'], layer=31)
    all_gnd_bumps = unary_union(
        [Point(x, y).buffer(r_bump, quad_segs=24) for x, y in bundle['gsg_gnd_centers_mm'] + bundle['stitch_gnd_centers_mm']]
    )
    _add_poly_to_gds(cell_c, all_gnd_bumps, layer=30)
    lib_c.write_gds(str(c_path))

    # Q-tier GDS: L1 base metal, L2 etch
    lib_q = gdspy.GdsLibrary(unit=1e-6, precision=1e-9)
    cell_q = lib_q.new_cell('QTIER_SIM')
    _add_poly_to_gds(cell_q, bundle['q_geo']['all_metal'], layer=1)
    _add_poly_to_gds(cell_q, bundle['q_geo']['etch'], layer=2)
    lib_q.write_gds(str(q_path))

    return c_path, q_path


def _plot_polys(ax, geom, facecolor, edgecolor='none', alpha=1.0, lw=0.5, zorder=2):
    for poly in _poly_list(geom):
        pts = np.asarray(poly.exterior.coords) * 1e3  # um
        ax.add_patch(MplPolygon(pts, closed=True, facecolor=facecolor, edgecolor=edgecolor,
                                alpha=alpha, linewidth=lw, zorder=zorder))
        for hole in poly.interiors:
            hpts = np.asarray(hole.coords) * 1e3
            ax.add_patch(MplPolygon(hpts, closed=True, facecolor='white', edgecolor=edgecolor,
                                    alpha=1.0, linewidth=lw * 0.6, zorder=zorder + 0.1))


def render_stage1_figures(bundle: dict) -> list[Path]:
    """Render overview and close-up Stage 1 figures into Design15/fig/."""
    fig_dir = DESIGN_DIR / 'fig'
    fig_dir.mkdir(parents=True, exist_ok=True)
    cfg = bundle['cfg']
    r_bump_um = 0.5 * cfg['bump_diameter_um']
    drc = bundle['drc']

    # --- Figure 1: Full Back-to-Back Dual-Tier Overlay ---
    fig, ax = plt.subplots(figsize=(10, 6.2), dpi=200)
    ax.set_facecolor('#f6f6f6')
    # Draw C-tier etch & signal, Q-tier etch & signal
    _plot_polys(ax, bundle['c_geo']['etch'], facecolor='#ffe4b5', edgecolor='#cc8400', alpha=0.75, lw=0.8, zorder=2)
    _plot_polys(ax, bundle['c_geo']['signal_metal'], facecolor='#d4a017', edgecolor='#7a5c00', alpha=0.95, lw=0.8, zorder=3)
    _plot_polys(ax, bundle['q_geo']['etch'], facecolor='#d6ecff', edgecolor='#1f77b4', alpha=0.55, lw=0.8, zorder=4)
    _plot_polys(ax, bundle['q_geo']['signal_metal'], facecolor='#2b8cbe', edgecolor='#084081', alpha=0.85, lw=0.8, zorder=5)

    # Bumps
    for x, y in bundle['stitch_gnd_centers_mm']:
        c = plt.Circle((x * 1e3, y * 1e3), r_bump_um, facecolor='#74c476', edgecolor='#006d2c', lw=0.7, alpha=0.8, zorder=6)
        ax.add_patch(c)
    for x, y in bundle['gsg_gnd_centers_mm']:
        c = plt.Circle((x * 1e3, y * 1e3), r_bump_um, facecolor='#238b45', edgecolor='#00441b', lw=1.0, alpha=0.95, zorder=7)
        ax.add_patch(c)
    for x, y in bundle['sig_bump_centers_mm']:
        c = plt.Circle((x * 1e3, y * 1e3), r_bump_um, facecolor='#e31a1c', edgecolor='#67000d', lw=1.0, alpha=0.95, zorder=8)
        ax.add_patch(c)

    # Annotate pins and ports
    ax.annotate('Port 1\n(C-tier 50 Ω)', xy=(-cfg['port_x_um'], 0), xytext=(-cfg['port_x_um'] - 55, 110),
                arrowprops=dict(arrowstyle='->', color='#7a5c00', lw=1.2), fontsize=9, fontweight='bold', color='#7a5c00', ha='center')
    ax.annotate('Port 2\n(C-tier 50 Ω)', xy=(+cfg['port_x_um'], 0), xytext=(+cfg['port_x_um'] + 55, 110),
                arrowprops=dict(arrowstyle='->', color='#7a5c00', lw=1.2), fontsize=9, fontweight='bold', color='#7a5c00', ha='center')
    ax.text(0, 75, 'Q-tier 10/6 µm CPW Bridge (z = +10 µm)', ha='center', va='bottom', fontsize=9, fontweight='bold', color='#084081')

    hx, hy = 0.5 * cfg['chip_x_um'], 0.5 * cfg['chip_y_um']
    ax.set_xlim(-hx, hx)
    ax.set_ylim(-hy, hy)
    ax.set_aspect('equal')
    ax.set_xlabel('x (µm)')
    ax.set_ylabel('y (µm)')
    ax.set_title(
        f"Design15 Back-to-Back Flip-Chip Indium-Bump Launch (antipad={cfg['antipad_gap_um']:.0f} µm, "
        f"taper={cfg['taper_length_um']:.0f} µm [{drc['taper_angle_deg']:.1f}°], gsg={cfg['gsg_pitch_um']:.0f} µm)",
        fontsize=10.5,
    )
    # Legend proxies
    from matplotlib.patches import Patch
    handles = [
        Patch(facecolor='#d4a017', edgecolor='#7a5c00', label='C-tier Signal Metal (z=0)'),
        Patch(facecolor='#ffe4b5', edgecolor='#cc8400', label='C-tier Anti-pad / CPW Cutout'),
        Patch(facecolor='#2b8cbe', edgecolor='#084081', label='Q-tier Signal Metal (z=+10 µm)'),
        Patch(facecolor='#d6ecff', edgecolor='#1f77b4', label='Q-tier Anti-pad / CPW Cutout'),
        Patch(facecolor='#e31a1c', edgecolor='#67000d', label=f"L31 Signal In-Bump (Ø{cfg['bump_diameter_um']:.0f} µm)"),
        Patch(facecolor='#238b45', edgecolor='#00441b', label=f"L30 GSG Ground Bumps (±{cfg['gsg_pitch_um']:.0f} µm)"),
        Patch(facecolor='#74c476', edgecolor='#006d2c', label=f"L30 Ground-Stitch Bumps ({drc['n_stitch_gnd_bumps']}x)"),
    ]
    ax.legend(handles=handles, loc='lower center', ncol=3, fontsize=7.8, framealpha=0.92)
    ax.grid(True, ls=':', alpha=0.35)
    p_chip = fig_dir / 'chip.png'
    fig.tight_layout()
    fig.savefig(p_chip, dpi=200)
    plt.close(fig)

    # --- Figure 2: Close-up of IndiumBumpLaunch (C-tier + Q-tier + Pin Normal + Dimensions) ---
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.4), dpi=200)
    bx = -cfg['bump_x_um']
    win = 135.0
    for ax, title, tier_key, sig_col, etch_col, pin_key in [
        (axes[0], 'C-tier Launch (C_L, z = 0 µm)', 'c_geo', '#d4a017', '#ffe4b5', 'C_L.cpw'),
        (axes[1], 'Q-tier Launch (Q_L, z = +10 µm)', 'q_geo', '#2b8cbe', '#d6ecff', 'Q_L.cpw'),
    ]:
        ax.set_facecolor('#dcdcdc')
        _plot_polys(ax, bundle[tier_key]['etch'], facecolor='white', edgecolor='#555555', alpha=1.0, lw=0.9, zorder=2)
        _plot_polys(ax, bundle[tier_key]['signal_metal'], facecolor=sig_col, edgecolor='#222222', alpha=0.95, lw=0.9, zorder=3)
        # Overlay bumps
        ax.add_patch(plt.Circle((bx, 0), r_bump_um, facecolor='#e31a1c', edgecolor='#67000d', alpha=0.65, lw=1.0, zorder=4))
        for sgn in (-1, +1):
            ax.add_patch(plt.Circle((bx, sgn * cfg['gsg_pitch_um']), r_bump_um,
                                    facecolor='#238b45', edgecolor='#00441b', alpha=0.7, lw=1.0, zorder=4))
        # Pin normal arrow
        pm, pn = drc['pins'][pin_key]
        ax.annotate('', xy=(pm[0]*1e3 + pn[0]*28, pm[1]*1e3 + pn[1]*28),
                    xytext=(pm[0]*1e3, pm[1]*1e3),
                    arrowprops=dict(arrowstyle='->', color='#0000cc', lw=2.0), zorder=6)
        ax.text(pm[0]*1e3 + pn[0]*14, 16, f"pin '{pin_key.split('.')[1]}'\nnormal=({pn[0]:+.0f},{pn[1]:+.0f})",
                fontsize=8, color='#0000cc', ha='center', fontweight='bold', zorder=7)
        ax.text(bx, -win + 10,
                f"UBM Ø{cfg['ubm_diameter_um']:.0f} µm | Bump Ø{cfg['bump_diameter_um']:.0f} µm | "
                f"Antipad gap {cfg['antipad_gap_um']:.0f} µm\n"
                f"Taper {cfg['taper_length_um']:.0f} µm ({drc['taper_angle_deg']:.2f}° < 15°) | "
                f"GSG clearance {drc['gnd_bump_clearance_um']:.1f} µm",
                ha='center', va='bottom', fontsize=8,
                bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.9, edgecolor='#888888'))
        ax.set_xlim(bx - win, bx + win)
        ax.set_ylim(-win, win)
        ax.set_aspect('equal')
        ax.set_xlabel('x (µm)')
        ax.set_ylabel('y (µm)')
        ax.set_title(title, fontsize=10.5)
        ax.grid(True, ls=':', alpha=0.35)

    p_zoom = fig_dir / 'indium_bump_launch_closeup.png'
    fig.tight_layout()
    fig.savefig(p_zoom, dpi=200)
    plt.close(fig)

    return [p_chip, p_zoom]


if __name__ == '__main__':
    bundle = build_design(variant='sim')
    c_gds, q_gds = export_sim_gds(bundle)
    figs = render_stage1_figures(bundle)
    print('=== Design15 Stage 1 Layout & DRC Summary ===')
    print(json.dumps(bundle['drc'], indent=2))
    print('Exported GDS:', c_gds.name, '|', q_gds.name)
    print('Rendered figures:', [f.name for f in figs])
