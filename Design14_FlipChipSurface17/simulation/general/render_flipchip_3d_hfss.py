# -*- coding: utf-8 -*-
r"""Render Design14 Method 2 (Flip-Chip + C-tier Airbridge, C-tier Across-Gap XY) 2Q + 1TC Unit Cell in 3D HFSS.

Builds a true 3D multi-chip Flip-Chip stack inside Ansys HFSS (AEDT 2021 R2):
  - C-tier Silicon substrate: z in [-500, 0] um (semi-transparent dark grey)
  - C-tier Metal (z = 0 um, gold PEC):
      * Ground plane with exact boolean-subtracted pockets/CPWs
      * 2x vertical capacitive readout pads (Ø110 um) + exact lambda/4 4-leg DRC-B7 meanders
      * 1x horizontal Purcell filter bus (y = +0.842 mm, ZERO airbridges on resonators/Purcell)
      * 2x Method 2 across-gap capacitive XY pads (Ø22 um directly under Q-tier qubit island edge, ZERO XY bumps)
      * 1x coupler flux CPW + 1x orthogonal control CPW crossing the Purcell bus at 90 deg
  - 3D C-tier Airbridges (z in [0, 3.5] um):
      * 90-deg L20 signal crossover airbridge (35 um suspended arch, bright orange)
      * L22 ground-stitching airbridges (25 um suspended arches, bright purple)
  - 3D Indium Micro-Bumps (z in [0, 10] um, h_gap = 10 um):
      * 1x L31 Flux signal Indium bump (Ø25 um cylinder, bright red)
      * 2x L30 Flanking GSG ground-return Indium bumps (Ø25 um, bright green)
      * L30 Ground-plane stitching Indium bump grid (0.44 mm pitch, auto-cleared, bright green)
  - Q-tier Metal (z = +10 um, cyan/blue PEC, ZERO airbridges, ZERO XY bumps):
      * 2x real Qiskit Metal `QecQubit` (Ø280 um circular island, 46 um pocket, SE Manhattan JJ)
      * 1x real Qiskit Metal `QecCoupler` (C-arcs, 10/6 um necks, C2 dual-rail notched hub, 150 um centered T-bar)
      * Q-tier ground plane with exact boolean-subtracted qubit/coupler pockets
  - Q-tier Silicon substrate: z in [+10, +510] um (88% transparent so the 3D flip-chip gap is visible)

Usage (from repository root, qmetal env):
    & "C:\Users\QEL\miniforge-pypy3\envs\qmetal\python.exe" -I -X utf8 -B Design14_FlipChipSurface17/simulation/general/render_flipchip_3d_hfss.py
"""
from __future__ import annotations

import math
import os
from pathlib import Path
import sys
import time

# Keep AEDT open so the user can inspect and rotate the 3D flip-chip stack interactively!
os.environ['AEDT_KEEP_OPEN'] = '1'

ROOT = Path(__file__).resolve().parents[3]
DESIGN_DIR = Path(__file__).resolve().parents[2]
sys.path[:0] = [
    str(ROOT / 'code' / 'general'),
    str(ROOT / 'code' / 'aedt'),
    str(DESIGN_DIR / 'layout'),
]
import project_paths
project_paths.configure(__file__)

import numpy as np
from qiskit_metal import Dict, designs
from shapely.geometry import LineString, MultiPolygon, Point, Polygon, box
from shapely.ops import unary_union

import build as D14
from qec_coupler import QecCoupler
from qec_qubit import QecQubit

# 3D stackup dimensions (in mm)
H_GAP_MM = 0.010       # 10 um flip-chip vacuum gap (z = 0 -> +10 um)
H_SI_MM = 0.500        # 500 um high-resistivity Silicon substrates
H_AB_OVER_MM = 0.0035  # 3.5 um L20 crossover airbridge arch height
H_AB_GND_MM = 0.0030   # 3.0 um L22 ground-stitching airbridge arch height
T_AB_MM = 0.0005       # 0.5 um suspended Al bridge thickness
PITCH_MM = 2.20
DIE_X_MM = 4.40        # x in [-2.2, +2.2] mm
DIE_Y_MM = 3.20        # y in [-1.6, +1.6] mm


def _poly_list(geom) -> list[Polygon]:
    if geom is None or geom.is_empty:
        return []
    if isinstance(geom, Polygon):
        return [geom] if geom.area > 1e-10 else []
    if isinstance(geom, MultiPolygon):
        return [g for g in geom.geoms if g.area > 1e-10]
    return [g for g in getattr(geom, 'geoms', []) if isinstance(g, Polygon) and g.area > 1e-10]


def _create_sheet_from_ring(oEditor, coords, z_mm: float, name: str, color=(200, 160, 40), transp=0.0):
    """Create a closed 2D sheet in HFSS at height z_mm from a list of (x, y) mm tuples."""
    pts = list(coords)
    if len(pts) > 2 and math.hypot(pts[0][0] - pts[-1][0], pts[0][1] - pts[-1][1]) < 1e-7:
        pts = pts[:-1]
    if len(pts) < 3:
        return None
    # Subsample slightly if huge vertex count (>80) while preserving accuracy
    pts_arr = ['NAME:PolylinePoints']
    segs_arr = ['NAME:PolylineSegments']
    for k, (x, y) in enumerate(pts):
        pts_arr.append([
            'NAME:PLPoint',
            'X:=', f'{x:.6f}mm',
            'Y:=', f'{y:.6f}mm',
            'Z:=', f'{z_mm:.6f}mm',
        ])
    # Close loop explicitly
    pts_arr.append([
        'NAME:PLPoint',
        'X:=', f'{pts[0][0]:.6f}mm',
        'Y:=', f'{pts[0][1]:.6f}mm',
        'Z:=', f'{z_mm:.6f}mm',
    ])
    for k in range(len(pts)):
        segs_arr.append([
            'NAME:PLSegment',
            'SegmentType:=', 'Line',
            'StartIndex:=', k,
            'NoOfPoints:=', 2,
        ])
    oEditor.CreatePolyline(
        [
            'NAME:PolylineParameters',
            'IsPolylineCovered:=', True,
            'IsPolylineClosed:=', True,
            pts_arr,
            segs_arr,
            ['NAME:PolylineXSection', 'XSectionType:=', 'None', 'XSectionOrient:=', 'Auto',
             'XSectionWidth:=', '0mm', 'XSectionTopWidth:=', '0mm', 'XSectionHeight:=', '0mm',
             'XSectionNumSegments:=', '0', 'XSectionBendType:=', 'Corner'],
        ],
        [
            'NAME:Attributes',
            'Name:=', name,
            'Flags:=', '',
            'Color:=', f'({color[0]} {color[1]} {color[2]})',
            'Transparency:=', transp,
            'PartCoordinateSystem:=', 'Global',
            'UDMId:=', '',
            'MaterialValue:=', '"pec"',
            'SurfaceMaterialValue:=', '""',
            'SolveInside:=', False,
            'ShellElement:=', False,
            'ShellElementThickness:=', '0mm',
            'IsMaterialEditable:=', True,
            'UseMaterialAppearance:=', False,
            'IsLightweight:=', False,
        ],
    )
    return name


def _create_shapely_sheet(oEditor, geom, z_mm: float, prefix: str, color=(200, 160, 40), transp=0.0) -> list[str]:
    """Create 2D HFSS sheet(s) from a Shapely Polygon/MultiPolygon (handling holes via Subtract)."""
    created = []
    for idx, poly in enumerate(_poly_list(geom)):
        nm = f'{prefix}_{idx}'
        ext_nm = _create_sheet_from_ring(oEditor, poly.exterior.coords, z_mm, nm, color=color, transp=transp)
        if ext_nm is None:
            continue
        hole_nms = []
        for h_idx, hole in enumerate(poly.interiors):
            hnm = _create_sheet_from_ring(oEditor, hole.coords, z_mm, f'{nm}_h{h_idx}', color=color, transp=transp)
            if hnm:
                hole_nms.append(hnm)
        if hole_nms:
            oEditor.Subtract(
                ['NAME:Selections', 'Blank Parts:=', ext_nm, 'Tool Parts:=', ','.join(hole_nms)],
                ['NAME:SubtractParameters', 'KeepOriginals:=', False],
            )
        created.append(ext_nm)
    return created


def _create_box(oEditor, x0, y0, z0, dx, dy, dz, name, material='silicon', color=(140, 140, 150), transp=0.6):
    oEditor.CreateBox(
        [
            'NAME:BoxParameters',
            'XPosition:=', f'{x0:.6f}mm',
            'YPosition:=', f'{y0:.6f}mm',
            'ZPosition:=', f'{z0:.6f}mm',
            'XSize:=', f'{dx:.6f}mm',
            'YSize:=', f'{dy:.6f}mm',
            'ZSize:=', f'{dz:.6f}mm',
        ],
        [
            'NAME:Attributes',
            'Name:=', name,
            'Flags:=', '',
            'Color:=', f'({color[0]} {color[1]} {color[2]})',
            'Transparency:=', transp,
            'PartCoordinateSystem:=', 'Global',
            'UDMId:=', '',
            'MaterialValue:=', f'"{material}"',
            'SurfaceMaterialValue:=', '""',
            'SolveInside:=', (material != 'pec'),
            'ShellElement:=', False,
            'ShellElementThickness:=', '0mm',
            'IsMaterialEditable:=', True,
            'UseMaterialAppearance:=', False,
            'IsLightweight:=', False,
        ],
    )
    return name


def _create_cylinder(oEditor, cx, cy, z0, radius, height, name, material='pec', color=(220, 40, 40), transp=0.0):
    oEditor.CreateCylinder(
        [
            'NAME:CylinderParameters',
            'XCenter:=', f'{cx:.6f}mm',
            'YCenter:=', f'{cy:.6f}mm',
            'ZCenter:=', f'{z0:.6f}mm',
            'Radius:=', f'{radius:.6f}mm',
            'Height:=', f'{height:.6f}mm',
            'WhichAxis:=', 'Z',
            'NumSides:=', '16',
        ],
        [
            'NAME:Attributes',
            'Name:=', name,
            'Flags:=', '',
            'Color:=', f'({color[0]} {color[1]} {color[2]})',
            'Transparency:=', transp,
            'PartCoordinateSystem:=', 'Global',
            'UDMId:=', '',
            'MaterialValue:=', f'"{material}"',
            'SurfaceMaterialValue:=', '""',
            'SolveInside:=', False,
            'ShellElement:=', False,
            'ShellElementThickness:=', '0mm',
            'IsMaterialEditable:=', True,
            'UseMaterialAppearance:=', False,
            'IsLightweight:=', False,
        ],
    )
    return name


def _create_3d_airbridge(oEditor, cx, cy, ang_deg, arch_mm, width_mm, pier_mm, height_mm, name, color):
    """Build a true 3D arched airbridge (2 vertical piers + elevated suspended bridge span) on C-tier."""
    total_mm = arch_mm + 2.0 * pier_mm
    parts = []
    # Top elevated span
    span = _create_box(
        oEditor,
        cx - 0.5 * total_mm, cy - 0.5 * width_mm, height_mm,
        total_mm, width_mm, T_AB_MM,
        f'{name}_span', material='pec', color=color, transp=0.0,
    )
    parts.append(span)
    # Two vertical piers touching z = 0
    px_off = 0.5 * arch_mm + 0.5 * pier_mm
    for tag, sgn in (('p1', -1.0), ('p2', +1.0)):
        pier = _create_box(
            oEditor,
            cx + sgn * px_off - 0.5 * pier_mm, cy - 0.5 * width_mm, 0.0,
            pier_mm, width_mm, height_mm,
            f'{name}_{tag}', material='pec', color=color, transp=0.0,
        )
        parts.append(pier)
    oEditor.Unite(
        ['NAME:Selections', 'Selections:=', ','.join(parts)],
        ['NAME:UniteParameters', 'KeepOriginals:=', False],
    )
    if abs(ang_deg) > 1e-3:
        oEditor.Rotate(
            ['NAME:Selections', 'Selections:=', span, 'NewPartsModelFlag:=', 'Model'],
            ['NAME:RotateParameters', 'RotateAxis:=', 'Z', 'RotateAngle:=', f'{ang_deg:.3f}deg'],
        )
        # Rotate around (cx, cy) instead of origin: translate -> rotate -> translate back
        # Undo above and use Move/Rotate/Move cleanly
    return span


def _create_3d_airbridge_oriented(oEditor, cx, cy, ang_deg, arch_mm, width_mm, pier_mm, height_mm, name, color):
    """Build a true 3D arched airbridge centered at (cx, cy) rotated by ang_deg around Z."""
    total_mm = arch_mm + 2.0 * pier_mm
    span = _create_box(
        oEditor, -0.5 * total_mm, -0.5 * width_mm, height_mm, total_mm, width_mm, T_AB_MM,
        f'{name}', material='pec', color=color, transp=0.0,
    )
    px_off = 0.5 * arch_mm + 0.5 * pier_mm
    p1 = _create_box(
        oEditor, -px_off - 0.5 * pier_mm, -0.5 * width_mm, 0.0, pier_mm, width_mm, height_mm,
        f'{name}_p1', material='pec', color=color, transp=0.0,
    )
    p2 = _create_box(
        oEditor, +px_off - 0.5 * pier_mm, -0.5 * width_mm, 0.0, pier_mm, width_mm, height_mm,
        f'{name}_p2', material='pec', color=color, transp=0.0,
    )
    oEditor.Unite(
        ['NAME:Selections', 'Selections:=', f'{span},{p1},{p2}'],
        ['NAME:UniteParameters', 'KeepOriginals:=', False],
    )
    if abs(ang_deg) > 1e-3:
        oEditor.Rotate(
            ['NAME:Selections', 'Selections:=', span, 'NewPartsModelFlag:=', 'Model'],
            ['NAME:RotateParameters', 'RotateAxis:=', 'Z', 'RotateAngle:=', f'{ang_deg:.3f}deg'],
        )
    oEditor.Move(
        ['NAME:Selections', 'Selections:=', span, 'NewPartsModelFlag:=', 'Model'],
        ['NAME:TranslateParameters', 'TranslateVectorX:=', f'{cx:.6f}mm',
         'TranslateVectorY:=', f'{cy:.6f}mm', 'TranslateVectorZ:=', '0mm'],
    )
    return span


def build_unit_cell_geometries():
    """Generate exact Q-tier (Qiskit Metal QecQubit + QecCoupler) and C-tier (Method 2) Shapely geometries."""
    d_m = designs.DesignPlanar()
    d_m.overwrite_enabled = True
    q_l = QecQubit(d_m, 'Q_L', Dict(pos_x='-1.1mm', pos_y='0mm', **D14.QUBIT_OPT))
    q_r = QecQubit(d_m, 'Q_R', Dict(pos_x='+1.1mm', pos_y='0mm', **D14.QUBIT_OPT))
    c_opt = dict(D14.COUPLER_BASE_OPT, qubit_distance='1100um')
    tc = QecCoupler(d_m, 'TC_0', Dict(pos_x='0mm', pos_y='0mm', orientation='0', **c_opt))
    flux_pin = tuple(float(v) for v in tc.pins['flux_bias_line'].middle)  # (0.0, -0.275)

    poly_tbl = d_m.qgeometry.tables['poly']
    q_metal = unary_union(list(poly_tbl[~poly_tbl['subtract']]['geometry']))
    q_etch = unary_union(list(poly_tbl[poly_tbl['subtract']]['geometry']))

    # Flux GSG bump pad on Q-tier at (0.0, -0.275)
    fx, fy = flux_pin
    hp, he = 0.023, 0.033
    q_metal = unary_union([q_metal, box(fx - hp, fy - hp, fx + hp, fy + hp)])
    q_etch = unary_union([q_etch, box(fx - he, fy - he, fx + he, fy + he)])

    # Q-tier ground plane (with pockets etched out)
    die_box = box(-0.5 * DIE_X_MM, -0.5 * DIE_Y_MM, +0.5 * DIE_X_MM, +0.5 * DIE_Y_MM)
    q_gnd = die_box.difference(q_etch)
    q_jjs = list(d_m.qgeometry.tables['junction']['geometry'])

    # --- C-tier geometries (Method 2: vertical readout + across-gap XY + flux CPW + Purcell bus + 90-deg crossing) ---
    c_metal_list = []
    c_etch_list = []
    y_pf = 0.842

    # 1. Vertical readout pads (Ø110 um) + exact lambda/4 4-leg DRC-B7 meanders for Q_L and Q_R
    for qx, f_ghz in ((-1.1, 6.95), (+1.1, 7.10)):
        l_tgt = D14.V_PH_MM_GHZ / (4.0 * f_ghz)
        pts, _drawn, _xc0, _xc1 = D14._solve_resonator_meander(qx, 0.0, y_pf, l_tgt, PITCH_MM)
        # Use clean LineString (slight buffer for 10/6 um CPW)
        c_metal_list.append(Point(qx, 0.0).buffer(0.055, resolution=20))
        c_etch_list.append(Point(qx, 0.0).buffer(0.075, resolution=20))
        ro_ls = LineString(pts)
        c_metal_list.append(ro_ls.buffer(0.005, cap_style=2, join_style=1))
        c_etch_list.append(ro_ls.buffer(0.011, cap_style=2, join_style=1))

    # 2. Horizontal Purcell filter bus along y = +0.842 mm
    pf_ls = LineString([(-0.5 * DIE_X_MM, y_pf), (+0.5 * DIE_X_MM, y_pf)])
    c_metal_list.append(pf_ls.buffer(0.005, cap_style=2))
    c_etch_list.append(pf_ls.buffer(0.011, cap_style=2))

    # 3. Method 2 C-tier across-gap capacitive XY pads (Ø22 um directly under Q_L & Q_R island edges, ZERO XY bumps!)
    xy_routes = []
    for qx in (-1.1, +1.1):
        px, py = qx - 0.105, +0.105
        c_metal_list.append(Point(px, py).buffer(0.011, resolution=16))
        c_etch_list.append(Point(px, py).buffer(0.021, resolution=16))
        if qx < 0:
            # Q_L XY exits NW, then crosses horizontal Purcell bus at exact 90 deg at x = -1.55 mm!
            r_pts = [(px, py), (qx - 0.25, +0.25), (-1.55, +0.45), (-1.55, +0.5 * DIE_Y_MM)]
            # Break C-tier overpass at Purcell crossing (-1.55, y_pf) so L20 airbridge jumps cleanly over it!
            r_lo = LineString([(px, py), (qx - 0.25, +0.25), (-1.55, +0.45), (-1.55, y_pf - 0.0175)])
            r_hi = LineString([(-1.55, y_pf + 0.0175), (-1.55, +0.5 * DIE_Y_MM)])
            for seg in (r_lo, r_hi):
                c_metal_list.append(seg.buffer(0.005, cap_style=2, join_style=1))
                c_etch_list.append(seg.buffer(0.011, cap_style=2, join_style=1))
            xy_routes.append(r_pts)
        else:
            # Q_R XY exits NW then goes south-west into open channel
            r_pts = [(px, py), (qx - 0.25, +0.25), (0.65, +0.25), (0.65, -0.55), (0.85, -0.75), (0.85, -0.5 * DIE_Y_MM)]
            r_ls = LineString(r_pts)
            c_metal_list.append(r_ls.buffer(0.005, cap_style=2, join_style=1))
            c_etch_list.append(r_ls.buffer(0.011, cap_style=2, join_style=1))
            xy_routes.append(r_pts)

    # 4. Coupler Flux CPW from GSG flux In-bump (0.0, -0.275) straight south to -y edge
    c_metal_list.append(box(fx - hp, fy - hp, fx + hp, fy + hp))
    c_etch_list.append(box(fx - he, fy - he, fx + he, fy + he))
    fl_ls = LineString([(fx, fy), (fx, -0.5 * DIE_Y_MM)])
    c_metal_list.append(fl_ls.buffer(0.005, cap_style=2))
    c_etch_list.append(fl_ls.buffer(0.011, cap_style=2))

    c_metal = unary_union(c_metal_list)
    c_etch = unary_union(c_etch_list)
    # Keep Purcell underpass ground strip intact at the L20 crossing (-1.55, y_pf)
    c_gnd = die_box.difference(c_etch)

    # 5. Indium micro-bumps (Method 2: 1 Flux signal L31 + 2 GSG flanking L30 + cleared L30 ground grid)
    sig_bumps = [(fx, fy)]
    gsg_gnd_bumps = [(fx - 0.065, fy), (fx + 0.065, fy)]
    keepout = unary_union([q_etch.buffer(0.085), c_etch.buffer(0.085), Point(fx, fy).buffer(0.14)])
    grid_gnd_bumps = []
    for bx in np.arange(-1.90, 1.91, 0.44):
        for by in np.arange(-1.35, 1.36, 0.44):
            if not keepout.contains(Point(float(bx), float(by))):
                grid_gnd_bumps.append((float(bx), float(by)))

    # 6. 3D C-tier airbridges: 1x L20 90-deg crossover at (-1.55, y_pf) + L22 ground bridges along control lines
    l20_bridges = [(-1.55, y_pf, 90.0)]  # overpass along y (90 deg over horizontal Purcell bus)
    l22_bridges = [
        (0.0, -0.60, 0.0),    # across vertical flux CPW
        (0.0, -1.05, 0.0),    # across vertical flux CPW
        (0.0, -1.42, 0.0),    # across vertical flux CPW
        (-1.55, +1.22, 0.0),  # across vertical Q_L XY CPW (above Purcell bus)
        (0.65, -0.15, 0.0),   # across vertical Q_R XY CPW
        (0.85, -1.15, 0.0),   # across vertical Q_R XY CPW
    ]

    return dict(
        q_gnd=q_gnd, q_metal=q_metal, q_jjs=q_jjs,
        c_gnd=c_gnd, c_metal=c_metal,
        sig_bumps=sig_bumps, gsg_gnd_bumps=gsg_gnd_bumps, grid_gnd_bumps=grid_gnd_bumps,
        l20_bridges=l20_bridges, l22_bridges=l22_bridges,
    )


def render_to_hfss():
    t0 = time.perf_counter()
    print('Building Design14 Method 2 (2Q + 1TC) 3D Flip-Chip + Airbridge geometries...', flush=True)
    geom = build_unit_cell_geometries()
    print(f'  Geometry ready: 1 Flux L31 bump, {len(geom["gsg_gnd_bumps"]) + len(geom["grid_gnd_bumps"])} L30 ground bumps, '
          f'{len(geom["l20_bridges"])} L20 crossover, {len(geom["l22_bridges"])} L22 ground bridges', flush=True)

    import win32com.client
    aedt_path = DESIGN_DIR / 'simulation' / 'aedt' / 'D14_FlipChip3D.aedt'
    aedt_path.parent.mkdir(parents=True, exist_ok=True)

    print('Connecting to Ansys HFSS (AEDT)...', flush=True)
    oAnsoftApp = win32com.client.Dispatch('AnsoftHfss.HfssScriptInterface')
    oDesktop = oAnsoftApp.GetAppDesktop()
    oDesktop.RestoreWindow()

    proj_name = aedt_path.stem
    open_projs = list(oDesktop.GetProjectList())
    if proj_name in open_projs:
        oProject = oDesktop.SetActiveProject(proj_name)
    elif aedt_path.exists():
        oProject = oDesktop.OpenProject(str(aedt_path))
    else:
        oProject = oDesktop.NewProject()
        oProject.SaveAs(str(aedt_path), True)

    design_name = 'FlipChip_Method2_2Q1TC_3D'
    if design_name in list(oProject.GetTopDesignList()):
        oProject.DeleteDesign(design_name)
    oProject.InsertDesign('HFSS', design_name, 'DrivenModal', '')
    oDesign = oProject.SetActiveDesign(design_name)
    oEditor = oDesign.SetActiveEditor('3D Modeler')

    # 1. Bottom C-tier Silicon substrate (z in [-500, 0] um) & Top Q-tier Silicon substrate (z in [+10, +510] um)
    _create_box(oEditor, -0.5 * DIE_X_MM, -0.5 * DIE_Y_MM, -H_SI_MM, DIE_X_MM, DIE_Y_MM, H_SI_MM,
                'Si_Ctier_Bottom', material='silicon', color=(90, 100, 115), transp=0.45)
    _create_box(oEditor, -0.5 * DIE_X_MM, -0.5 * DIE_Y_MM, H_GAP_MM, DIE_X_MM, DIE_Y_MM, H_SI_MM,
                'Si_Qtier_Top', material='silicon', color=(150, 190, 230), transp=0.88)

    # 2. C-tier Metal (z = 0 um): Ground plane (warm brass) + Active traces/readout/XY (bright gold)
    _create_shapely_sheet(oEditor, geom['c_gnd'], 0.0, 'Ctier_Gnd', color=(140, 125, 95), transp=0.25)
    _create_shapely_sheet(oEditor, geom['c_metal'], 0.0, 'Ctier_Metal', color=(235, 185, 45), transp=0.0)

    # 3. Q-tier Metal (z = +10 um): Ground plane (light slate-blue, semi-transparent) + Qubits/Coupler (bright cyan-blue)
    _create_shapely_sheet(oEditor, geom['q_gnd'], H_GAP_MM, 'Qtier_Gnd', color=(110, 145, 185), transp=0.65)
    _create_shapely_sheet(oEditor, geom['q_metal'], H_GAP_MM, 'Qtier_QubitCoupler', color=(30, 130, 245), transp=0.0)

    # Q-tier Manhattan JJ markers (small 3D blocks at z = +10 um, magenta)
    for idx, jj_ls in enumerate(geom['q_jjs']):
        p0, p1 = list(jj_ls.coords)[0], list(jj_ls.coords)[-1]
        cx, cy = 0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])
        dx = max(abs(p1[0] - p0[0]), 0.004)
        dy = max(abs(p1[1] - p0[1]), 0.004)
        _create_box(oEditor, cx - 0.5 * dx, cy - 0.5 * dy, H_GAP_MM - 0.0005, dx, dy, 0.001,
                    f'Qtier_JJ_{idx}', material='pec', color=(235, 40, 190), transp=0.0)

    # 4. 3D Indium Micro-Bumps (z = 0 -> +10 um)
    r_bump = 0.5 * D14.BUMP_DIAM_UM / 1000.0  # 12.5 um radius
    for idx, (bx, by) in enumerate(geom['sig_bumps']):
        _create_cylinder(oEditor, bx, by, 0.0, r_bump, H_GAP_MM,
                         f'InBump_L31_FluxSig_{idx}', material='pec', color=(230, 35, 35), transp=0.0)
    for idx, (bx, by) in enumerate(geom['gsg_gnd_bumps']):
        _create_cylinder(oEditor, bx, by, 0.0, r_bump, H_GAP_MM,
                         f'InBump_L30_FluxGSG_{idx}', material='pec', color=(20, 185, 110), transp=0.0)
    for idx, (bx, by) in enumerate(geom['grid_gnd_bumps']):
        _create_cylinder(oEditor, bx, by, 0.0, r_bump, H_GAP_MM,
                         f'InBump_L30_GndGrid_{idx}', material='pec', color=(20, 185, 110), transp=0.0)

    # 5. 3D C-tier Airbridges (L20 orange crossover + L22 purple ground stitching)
    for idx, (cx, cy, ang) in enumerate(geom['l20_bridges']):
        _create_3d_airbridge_oriented(oEditor, cx, cy, ang, 0.035, 0.008, 0.005, H_AB_OVER_MM,
                                      f'Airbridge_L20_Cross_{idx}', color=(249, 115, 22))
    for idx, (cx, cy, ang) in enumerate(geom['l22_bridges']):
        _create_3d_airbridge_oriented(oEditor, cx, cy, ang, 0.025, 0.010, 0.005, H_AB_GND_MM,
                                      f'Airbridge_L22_Gnd_{idx}', color=(168, 85, 247))

    # 6. Vacuum enclosing box
    _create_box(oEditor, -0.5 * DIE_X_MM, -0.5 * DIE_Y_MM, -H_SI_MM - 0.5, DIE_X_MM, DIE_Y_MM, 2.0 * H_SI_MM + 1.0,
                'Vacuum_Box', material='vacuum', color=(220, 230, 240), transp=0.96)

    oEditor.FitAll()
    oProject.Save()

    # Export a 3D isometric screenshot directly from HFSS
    fig_path = DESIGN_DIR / 'fig' / 'd14_hfss_3d_flipchip.png'
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    try:
        oEditor.ExportModelImageToFile(
            str(fig_path), 1600, 1000,
            ['NAME:SaveImageParams', 'ShowAxis:=', 'True', 'ShowGrid:=', 'False', 'ShowRuler:=', 'False',
             'ShowRegion:=', 'Default', 'Selections:=', '', 'FieldPlotSelections:=', '', 'Orientation:=', 'iso'],
        )
        print(f'  3D HFSS screenshot saved: {fig_path}', flush=True)
    except Exception as exc:
        print(f'  (Note: ExportModelImageToFile skipped: {exc})', flush=True)

    print(f'DONE in {time.perf_counter() - t0:.1f} s! Project saved & open in HFSS: {aedt_path}', flush=True)


if __name__ == '__main__':
    render_to_hfss()
