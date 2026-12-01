# -*- coding: utf-8 -*-
r"""3D HFSS DrivenModal Back-to-Back Flip-Chip Indium-Bump Launch Simulator & Sweep.

Builds a true 3D multi-chip Flip-Chip stack inside Ansys HFSS (AEDT 2021 R2)
from `Design15_FlipChipBumpLaunch/layout/build.py`:
  - C-tier high-resistivity Si substrate: z in [-500, 0] um (eps_r = 11.9)
  - C-tier PEC metal sheets (z = 0 um): ground plane + CPW feeds + circular UBM launches
  - 3D Indium micro-bumps (z in [0, h_gap], PEC cylinders):
      * 2x L31 signal bumps (Ø25 um, red)
      * 4x L30 flanking GSG ground-return bumps (Ø25 um, green)
      * L30 ground-stitching bump grid (light green)
  - 3D PEC ground wire-bond straps across CPW feedlines (C-tier) and Q-tier bridge
  - Q-tier PEC metal sheets (z = +h_gap): ground plane + circular UBM launches + CPW bridge
  - Q-tier high-resistivity Si substrate: z in [+h_gap, +h_gap + 500] um (eps_r = 11.9)
  - 2x 50-ohm Lumped Ports across the 6 um OpenToGround gaps at Port 1 (-600 um) & Port 2 (+600 um)
  - DrivenModal setup: 10 GHz adaptive, max 4 passes, explicit 10 um initial mesh on CPW/pad/bump
    objects, Fast sweep 0.1 - 10.0 GHz (0.05 GHz step, 199 pts).

Usage (from repository root, qmetal env):
    $env:AEDT_KEEP_OPEN="1"; & "C:\Users\QEL\miniforge-pypy3\envs\qmetal\python.exe" -I -X utf8 -B Design15_FlipChipBumpLaunch/simulation/general/hfss_bump_sweep.py --mode sweep
"""
from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
import sys
import time
import traceback

os.environ['SI_EPS'] = '11.9'

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / 'code' / 'general'), str(ROOT / 'code' / 'aedt')]
import project_paths  # noqa: E402

project_paths.configure(__file__)
DESIGN_DIR = project_paths.design_dir(__file__)
sys.path[:0] = [str(DESIGN_DIR / 'layout')]

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from shapely.geometry import MultiPolygon, Polygon  # noqa: E402

import build as D15  # noqa: E402
import save_aedt  # noqa: E402
from run_record import create_run, finish_run  # noqa: E402

AEDT_PATH = DESIGN_DIR / 'simulation' / 'aedt' / 'D15_BumpLaunch.aedt'
MESH_LENGTH = '10um'
MAX_PASSES = 4
MIN_PASSES = 2
MAX_DELTA_S = 0.02
ADAPT_FREQ_GHZ = 10.0
SWEEP_START_GHZ = 0.1
SWEEP_STOP_GHZ = 10.0
SWEEP_STEP_GHZ = 0.05


def _poly_list(geom) -> list[Polygon]:
    if geom is None or geom.is_empty:
        return []
    if isinstance(geom, Polygon):
        return [geom] if geom.area > 1e-10 else []
    if isinstance(geom, MultiPolygon):
        return [g for g in geom.geoms if isinstance(g, Polygon) and g.area > 1e-10]
    return [g for g in getattr(geom, 'geoms', []) if isinstance(g, Polygon) and g.area > 1e-10]


def _create_sheet_from_ring(oEditor, coords, z_mm: float, name: str,
                            color=(200, 160, 40), transp=0.0):
    raw_pts = list(coords)
    # Deduplicate consecutive points closer than 0.05 um (prevents HFSS zero-length segment COM error)
    pts = []
    for x, y in raw_pts:
        if not pts or math.hypot(x - pts[-1][0], y - pts[-1][1]) >= 5e-5:
            pts.append((float(x), float(y)))
    while len(pts) > 2 and math.hypot(pts[0][0] - pts[-1][0], pts[0][1] - pts[-1][1]) < 5e-5:
        pts.pop()
    if len(pts) < 3:
        return None
    pts_arr = ['NAME:PolylinePoints']
    segs_arr = ['NAME:PolylineSegments']
    for x, y in pts:
        pts_arr.append(['NAME:PLPoint', 'X:=', f'{x:.6f}mm', 'Y:=', f'{y:.6f}mm', 'Z:=', f'{z_mm:.6f}mm'])
    pts_arr.append(['NAME:PLPoint', 'X:=', f'{pts[0][0]:.6f}mm', 'Y:=', f'{pts[0][1]:.6f}mm', 'Z:=', f'{z_mm:.6f}mm'])
    for k in range(len(pts)):
        segs_arr.append(['NAME:PLSegment', 'SegmentType:=', 'Line', 'StartIndex:=', k, 'NoOfPoints:=', 2])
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


def _create_shapely_sheet(oEditor, geom, z_mm: float, prefix: str,
                          color=(200, 160, 40), transp=0.0) -> list[str]:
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


def _create_box(oEditor, x0, y0, z0, dx, dy, dz, name,
                material='silicon', color=(140, 140, 150), transp=0.6):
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


def _create_cylinder(oEditor, cx, cy, z0, radius, height, name,
                     material='pec', color=(220, 40, 40), transp=0.0):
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


def _create_rect_sheet_xy(oEditor, x0, y0, z0, dx, dy, name, color=(255, 80, 180)):
    oEditor.CreateRectangle(
        [
            'NAME:RectangleParameters',
            'IsCovered:=', True,
            'XStart:=', f'{x0:.6f}mm',
            'YStart:=', f'{y0:.6f}mm',
            'ZStart:=', f'{z0:.6f}mm',
            'Width:=', f'{dx:.6f}mm',
            'Height:=', f'{dy:.6f}mm',
            'WhichAxis:=', 'Z',
        ],
        [
            'NAME:Attributes',
            'Name:=', name,
            'Flags:=', '',
            'Color:=', f'({color[0]} {color[1]} {color[2]})',
            'Transparency:=', 0.2,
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


def _create_ground_strap(oEditor, x_mm: float, z_base_mm: float, direction: float,
                         arch_h_mm: float, span_y_mm: float, width_x_mm: float,
                         pier_y_mm: float, name: str, color=(150, 70, 210)):
    """Create a 3D PEC ground-strap airbridge arching across a CPW along Y."""
    t_mm = 0.0005  # 0.5 um strap thickness
    z_top = z_base_mm + direction * arch_h_mm
    z_span_0 = z_top if direction > 0 else z_top - t_mm
    z_pier_0 = z_base_mm if direction > 0 else z_top

    parts = []
    # Top span
    parts.append(_create_box(
        oEditor,
        x_mm - 0.5 * width_x_mm, -0.5 * span_y_mm - pier_y_mm, z_span_0,
        width_x_mm, span_y_mm + 2.0 * pier_y_mm, t_mm,
        f'{name}_span', material='pec', color=color, transp=0.0,
    ))
    # Two vertical piers landing on ground planes at ±(span_y/2 + pier_y/2)
    for tag, sgn in (('p1', -1.0), ('p2', +1.0)):
        y0 = (0.5 * span_y_mm) if sgn > 0 else (-0.5 * span_y_mm - pier_y_mm)
        parts.append(_create_box(
            oEditor,
            x_mm - 0.5 * width_x_mm, y0, z_pier_0,
            width_x_mm, pier_y_mm, arch_h_mm,
            f'{name}_{tag}', material='pec', color=color, transp=0.0,
        ))
    oEditor.Unite(
        ['NAME:Selections', 'Selections:=', ','.join(parts)],
        ['NAME:UniteParameters', 'KeepOriginals:=', False],
    )
    return parts[0]


def _parse_s2p(path: Path):
    """Parse an HFSS-exported 2-port Touchstone .s2p file (RI, MA, or DB format)."""
    freqs_ghz = []
    s11_list, s21_list, s12_list, s22_list = [], [], [], []
    unit_scale = 1.0
    fmt = 'MA'
    for raw in path.read_text(encoding='utf-8', errors='ignore').splitlines():
        line = raw.strip()
        if not line or line.startswith('!'):
            continue
        if line.startswith('#'):
            toks = line[1:].upper().split()
            for t in toks:
                if t == 'GHZ':
                    unit_scale = 1.0
                elif t == 'MHZ':
                    unit_scale = 1e-3
                elif t == 'KHZ':
                    unit_scale = 1e-6
                elif t == 'HZ':
                    unit_scale = 1e-9
                elif t in ('RI', 'MA', 'DB'):
                    fmt = t
            continue
        vals = [float(x) for x in line.split()]
        if len(vals) < 9:
            continue
        freqs_ghz.append(vals[0] * unit_scale)

        def to_c(a, b):
            if fmt == 'RI':
                return complex(a, b)
            if fmt == 'MA':
                rad = math.radians(b)
                return a * complex(math.cos(rad), math.sin(rad))
            # DB
            mag = 10.0 ** (a / 20.0)
            rad = math.radians(b)
            return mag * complex(math.cos(rad), math.sin(rad))

        s11_list.append(to_c(vals[1], vals[2]))
        s21_list.append(to_c(vals[3], vals[4]))
        s12_list.append(to_c(vals[5], vals[6]))
        s22_list.append(to_c(vals[7], vals[8]))

    return (
        np.asarray(freqs_ghz, dtype=float),
        np.asarray(s11_list, dtype=complex),
        np.asarray(s21_list, dtype=complex),
        np.asarray(s12_list, dtype=complex),
        np.asarray(s22_list, dtype=complex),
    )


def _compute_tdr(freqs_ghz: np.ndarray, s11: np.ndarray, z0: float = 50.0):
    """Compute broadband step-response TDR impedance Z(t) via Hann-windowed IFFT of S11(f)."""
    # Interpolate onto uniform grid starting at DC (0 GHz)
    df_ghz = float(np.median(np.diff(freqs_ghz)))
    n_pos = int(round(freqs_ghz[-1] / df_ghz)) + 1
    f_grid = np.linspace(0.0, freqs_ghz[-1], n_pos)
    s11_re = np.interp(f_grid, freqs_ghz, np.real(s11))
    s11_im = np.interp(f_grid, freqs_ghz, np.imag(s11))
    # DC reflection for continuous galvanic 50-ohm through-line is ~0
    s11_re[0] = 0.0
    s11_im[0] = 0.0
    s_pos = s11_re + 1j * s11_im

    # Apply half-cosine (Hann) taper in frequency to suppress Gibbs ringing
    win = np.cos(0.5 * np.pi * f_grid / f_grid[-1]) ** 2
    s_win = s_pos * win

    # Zero-pad for smooth time interpolation
    n_fft = 2048
    # Impulse response via irfft (conjugate-symmetric real time signal)
    h_imp = np.fft.irfft(s_win, n=n_fft)
    # Normalize so DC step = sum of impulse response
    # Exact scaling: step response rho(t) = cumulative sum of h_imp * (n_fft / (2 * sum(win) / ...))
    # Use analytic unit-step check: if s11(f) = r0 (constant), irfft(r0 * win)[0] = r0 * (mean of full symmetric win)
    norm_factor = float(np.sum(np.fft.irfft(win, n=n_fft)))
    if abs(norm_factor) < 1e-12:
        norm_factor = 1.0
    rho_t = np.cumsum(h_imp) / norm_factor
    rho_t = np.clip(rho_t, -0.95, 0.95)
    z_t = z0 * (1.0 + rho_t) / (1.0 - rho_t)

    dt_ns = 1.0 / (n_fft * df_ghz)  # since f in GHz, 1/GHz = ns
    t_ps = np.arange(n_fft) * dt_ns * 1e3  # ps
    # Keep first 120 ps (round-trip across 1.2 mm line is ~20 ps)
    mask = t_ps <= 80.0
    return t_ps[mask], z_t[mask], rho_t[mask]


def run_single_hfss(overrides: dict, tag: str, *, design_label: str | None = None):
    """Build, mesh, solve, and export a single 3D HFSS DrivenModal run."""
    t0 = time.time()
    bundle = D15.build_design(variant='sim', overrides=overrides)
    cfg = bundle['cfg']
    drc = bundle['drc']

    run_dir = create_run(
        DESIGN_DIR.name,
        'general',
        tag,
        entrypoint=__file__,
        parameters={
            'geometry': cfg,
            'drc': drc,
            'solver': {
                'type': 'HFSS_DrivenModal',
                'adapt_freq_ghz': ADAPT_FREQ_GHZ,
                'max_passes': MAX_PASSES,
                'min_passes': MIN_PASSES,
                'max_delta_s': MAX_DELTA_S,
                'basis_order': 1,
                'initial_mesh_length': MESH_LENGTH,
                'initial_mesh_targets': 'C-tier/Q-tier signal metal, L31 signal bumps, L30 GSG ground bumps',
                'sweep_ghz': [SWEEP_START_GHZ, SWEEP_STOP_GHZ, SWEEP_STEP_GHZ],
                'si_permittivity': 11.9,
            },
        },
    )

    try:
        save_aedt.use_project(str(AEDT_PATH))
        desk = save_aedt._desktop()
        oProj = desk.get_active_project()._project

        # Keep HFSS design name <= 6 chars so .aedtresults stays under Windows MAX_PATH (260)
        dname = (design_label or tag)[:6]
        # Remove existing design with same name if present
        existing = [d.name for d in desk.get_active_project().get_designs()]
        if dname in existing:
            oProj.DeleteDesign(dname)
        oProj.InsertDesign('HFSS', dname, 'DrivenModal', '')
        oDesign = oProj.SetActiveDesign(dname)
        oEditor = oDesign.SetActiveEditor('3D Modeler')
        oModule_bnd = oDesign.GetModule('BoundarySetup')
        oModule_mesh = oDesign.GetModule('MeshSetup')
        oModule_ana = oDesign.GetModule('AnalysisSetup')

        chip_x_mm = cfg['chip_x_um'] * 1e-3
        chip_y_mm = cfg['chip_y_um'] * 1e-3
        h_gap_mm = cfg['h_gap_um'] * 1e-3
        h_si_mm = cfg['h_si_um'] * 1e-3
        r_bump_mm = 0.5 * cfg['bump_diameter_um'] * 1e-3
        port_x_mm = cfg['port_x_um'] * 1e-3
        w_cpw_mm = cfg['cpw_width_um'] * 1e-3
        g_cpw_mm = cfg['cpw_gap_um'] * 1e-3

        # 1. Substrates & Airbox
        _create_box(oEditor, -0.5 * chip_x_mm, -0.5 * chip_y_mm, -h_si_mm,
                    chip_x_mm, chip_y_mm, h_si_mm,
                    'C_tier_Si', material='silicon', color=(90, 95, 110), transp=0.65)
        _create_box(oEditor, -0.5 * chip_x_mm, -0.5 * chip_y_mm, h_gap_mm,
                    chip_x_mm, chip_y_mm, h_si_mm,
                    'Q_tier_Si', material='silicon', color=(110, 150, 190), transp=0.88)
        air_pad_z = 0.300  # 300 um air above and below substrates
        air_name = _create_box(
            oEditor, -0.5 * chip_x_mm, -0.5 * chip_y_mm, -h_si_mm - air_pad_z,
            chip_x_mm, chip_y_mm, 2.0 * h_si_mm + h_gap_mm + 2.0 * air_pad_z,
            'AirBox', material='vacuum', color=(200, 220, 240), transp=0.96,
        )

        # Radiation boundary on all 6 faces of AirBox
        air_faces = [int(f) for f in oEditor.GetFaceIDs(air_name)]
        oModule_bnd.AssignRadiation([
            'NAME:Rad1',
            'Faces:=', air_faces,
            'IsFssReference:=', False,
            'IsForPML:=', False,
        ])

        # 2. C-tier & Q-tier PEC metal sheets
        c_gnd_objs = _create_shapely_sheet(oEditor, bundle['c_geo']['ground_metal'], 0.0,
                                           'C_GND', color=(185, 145, 35), transp=0.15)
        c_sig_objs = _create_shapely_sheet(oEditor, bundle['c_geo']['signal_metal'], 0.0,
                                           'C_SIG', color=(235, 185, 30), transp=0.0)
        q_gnd_objs = _create_shapely_sheet(oEditor, bundle['q_geo']['ground_metal'], h_gap_mm,
                                           'Q_GND', color=(60, 130, 190), transp=0.35)
        q_sig_objs = _create_shapely_sheet(oEditor, bundle['q_geo']['signal_metal'], h_gap_mm,
                                           'Q_SIG', color=(30, 170, 235), transp=0.0)

        all_pec_sheets = c_gnd_objs + c_sig_objs + q_gnd_objs + q_sig_objs
        oModule_bnd.AssignPerfectE([
            'NAME:PerfE_Metal',
            'Objects:=', all_pec_sheets,
            'InfGroundPlane:=', False,
        ])

        # 3. 3D Indium micro-bumps (PEC cylinders z in [0, h_gap])
        sig_bump_objs = []
        for i, (bx, by) in enumerate(bundle['sig_bump_centers_mm']):
            sig_bump_objs.append(_create_cylinder(
                oEditor, bx, by, 0.0, r_bump_mm, h_gap_mm,
                f'InBump_Sig_{i}', material='pec', color=(225, 35, 35), transp=0.0,
            ))
        gsg_bump_objs = []
        for i, (bx, by) in enumerate(bundle['gsg_gnd_centers_mm']):
            gsg_bump_objs.append(_create_cylinder(
                oEditor, bx, by, 0.0, r_bump_mm, h_gap_mm,
                f'InBump_GSG_{i}', material='pec', color=(35, 165, 65), transp=0.0,
            ))
        for i, (bx, by) in enumerate(bundle['stitch_gnd_centers_mm']):
            _create_cylinder(
                oEditor, bx, by, 0.0, r_bump_mm, h_gap_mm,
                f'InBump_Stitch_{i}', material='pec', color=(110, 200, 120), transp=0.1,
            )

        # 4. 3D PEC ground wire-bond straps (skill/em_simulation.md §3)
        # Arch height 2.0 um fits safely inside both h_gap = 5 um and 10 um
        arch_h_mm = min(0.0020, 0.35 * h_gap_mm)
        span_y_mm = w_cpw_mm + 2.0 * g_cpw_mm + 0.010  # 32 um span across 22 um CPW trench
        _create_ground_strap(oEditor, -0.460, 0.0, +1.0, arch_h_mm, span_y_mm, 0.008, 0.008, 'GndStrap_C_L')
        _create_ground_strap(oEditor, +0.460, 0.0, +1.0, arch_h_mm, span_y_mm, 0.008, 0.008, 'GndStrap_C_R')
        _create_ground_strap(oEditor, 0.0, h_gap_mm, -1.0, arch_h_mm, span_y_mm, 0.008, 0.008, 'GndStrap_Q_Mid')

        # 5. 50-ohm Lumped Ports across the 6 um OpenToGround gaps on C-tier (z = 0)
        p1_sheet = _create_rect_sheet_xy(
            oEditor, -port_x_mm - g_cpw_mm, -0.5 * w_cpw_mm, 0.0,
            g_cpw_mm, w_cpw_mm, 'Port1_Sheet',
        )
        p2_sheet = _create_rect_sheet_xy(
            oEditor, +port_x_mm, -0.5 * w_cpw_mm, 0.0,
            g_cpw_mm, w_cpw_mm, 'Port2_Sheet',
        )
        oModule_bnd.AssignLumpedPort([
            'NAME:Port1',
            'Objects:=', [p1_sheet],
            'DoDeembed:=', False,
            'RenormalizeAllTerminals:=', True,
            ['NAME:Modes', [
                'NAME:Mode1',
                'ModeNum:=', 1,
                'UseIntLine:=', True,
                ['NAME:IntLine',
                 'Start:=', [f'{-port_x_mm - g_cpw_mm:.6f}mm', '0mm', '0mm'],
                 'End:=', [f'{-port_x_mm:.6f}mm', '0mm', '0mm']],
                'AlignmentGroup:=', 0,
                'CharImp:=', 'Zpi',
            ]],
            'ShowReporterFilter:=', False,
            'ReporterFilter:=', [True],
            'Impedance:=', '50ohm',
        ])
        oModule_bnd.AssignLumpedPort([
            'NAME:Port2',
            'Objects:=', [p2_sheet],
            'DoDeembed:=', False,
            'RenormalizeAllTerminals:=', True,
            ['NAME:Modes', [
                'NAME:Mode1',
                'ModeNum:=', 1,
                'UseIntLine:=', True,
                ['NAME:IntLine',
                 'Start:=', [f'{+port_x_mm + g_cpw_mm:.6f}mm', '0mm', '0mm'],
                 'End:=', [f'{+port_x_mm:.6f}mm', '0mm', '0mm']],
                'AlignmentGroup:=', 0,
                'CharImp:=', 'Zpi',
            ]],
            'ShowReporterFilter:=', False,
            'ReporterFilter:=', [True],
            'Impedance:=', '50ohm',
        ])

        # 6. Explicit 10 um initial mesh on CPW/pad/bump objects (skill/em_simulation.md §2)
        mesh_targets = c_sig_objs + q_sig_objs + sig_bump_objs + gsg_bump_objs
        oModule_mesh.AssignLengthOp([
            'NAME:Mesh_Signal_Bumps_10um',
            'RefineInside:=', False,
            'Enabled:=', True,
            'Objects:=', mesh_targets,
            'RestrictElem:=', False,
            'NumMaxElem:=', '1000',
            'RestrictLength:=', True,
            'MaxLength:=', MESH_LENGTH,
        ])

        # 7. DrivenModal Setup + Fast Sweep (0.1 - 10 GHz)
        oModule_ana.InsertSetup('HfssDriven', [
            'NAME:Setup1',
            'SolveType:=', 'Single',
            'Frequency:=', f'{ADAPT_FREQ_GHZ}GHz',
            'MaxDeltaS:=', MAX_DELTA_S,
            'UseMatrixConv:=', False,
            'MaximumPasses:=', MAX_PASSES,
            'MinimumPasses:=', MIN_PASSES,
            'MinimumConvergedPasses:=', 1,
            'PercentRefinement:=', 25,
            'IsEnabled:=', True,
            'BasisOrder:=', 1,
            'DoLambdaRefine:=', True,
            'DoMaterialLambda:=', True,
            'SetLambdaTarget:=', False,
            'Target:=', 0.3333,
            'UseMaxTetIncrease:=', False,
            'PortAccuracy:=', 2,
            'UseABCOnPort:=', False,
            'SetPortMinMaxTri:=', False,
            'UseDomains:=', False,
            'UseIterativeSolver:=', False,
            'SaveRadFieldsOnly:=', False,
            'SaveAnyFields:=', True,
        ])
        oModule_ana.InsertFrequencySweep('Setup1', [
            'NAME:Sweep',
            'IsEnabled:=', True,
            'RangeType:=', 'LinearStep',
            'RangeStart:=', f'{SWEEP_START_GHZ}GHz',
            'RangeEnd:=', f'{SWEEP_STOP_GHZ}GHz',
            'RangeStep:=', f'{SWEEP_STEP_GHZ}GHz',
            'Type:=', 'Fast',
            'SaveFields:=', False,
            'SaveRadFields:=', False,
            'GenerateFieldsForAllFreqs:=', False,
        ])

        oProj.Save()
        print(f'[{dname}] Solving HFSS DrivenModal ({MAX_PASSES} passes, {MESH_LENGTH} mesh, '
              f'{SWEEP_START_GHZ}-{SWEEP_STOP_GHZ} GHz)...', flush=True)
        oDesign.Analyze('Setup1')
        oProj.Save()

        # 8. Export S-parameters (.s2p) and convergence profile
        s2p_path = run_dir / 'raw' / f'{dname}.s2p'
        oSol = oDesign.GetModule('Solutions')
        oSol.ExportNetworkData(
            '',
            ['Setup1:Sweep'],
            3,  # Touchstone format
            str(s2p_path),
            ['All'],
            True,
            50.0,
            'S',
            -1,
            0,
            15,
            True,
            True,
            False,
        )

        # Export adaptive convergence log if supported
        conv_text = None
        conv_path = run_dir / 'raw' / 'convergence.txt'
        try:
            oDesign.ExportConvergence('Setup1', '', str(conv_path))
            if conv_path.is_file():
                conv_text = conv_path.read_text(encoding='utf-8', errors='ignore')
        except Exception:
            pass

        # Parse Touchstone and compute metrics + TDR
        freqs_ghz, s11, s21, s12, s22 = _parse_s2p(s2p_path)
        s11_db = 20.0 * np.log10(np.maximum(np.abs(s11), 1e-12))
        s21_db = 20.0 * np.log10(np.maximum(np.abs(s21), 1e-12))
        t_ps, z_tdr, _ = _compute_tdr(freqs_ghz, s11, z0=50.0)

        # Save raw CSV for easy inspection
        csv_path = run_dir / 'raw' / 's_params.csv'
        arr = np.column_stack([freqs_ghz, s11_db, s21_db, np.real(s11), np.imag(s11), np.real(s21), np.imag(s21)])
        np.savetxt(csv_path, arr, delimiter=',',
                   header='freq_GHz,S11_dB,S21_dB,Re_S11,Im_S11,Re_S21,Im_S21', comments='')

        # Extract final delta S from convergence text (pipe-delimited table)
        last_delta_s = None
        passes_done = None
        converged = None
        if conv_text:
            for line in conv_text.splitlines():
                if 'Converged' in line and ':' in line:
                    converged = line.split(':', 1)[1].strip().lower() == 'yes'
                if '|' in line:
                    cols = [c.strip() for c in line.split('|') if c.strip()]
                    if len(cols) >= 3 and cols[0].isdigit():
                        passes_done = int(cols[0])
                        try:
                            last_delta_s = float(cols[2])
                        except ValueError:
                            pass

        # Extract effective characteristic impedance Z_eff & low-freq excess C/L from S-parameters
        # For a symmetric short 2-port line of length l: Z_eff = Z0 * sqrt(((1+S11)^2 - S21^2) / ((1-S11)^2 - S21^2))
        idx_5g = int(np.argmin(np.abs(freqs_ghz - 5.0)))
        s11_5 = s11[idx_5g]
        s21_5 = s21[idx_5g]
        num = (1.0 + s11_5) ** 2 - s21_5 ** 2
        den = (1.0 - s11_5) ** 2 - s21_5 ** 2
        z_eff_5ghz = float(np.real(50.0 * np.sqrt(num / den))) if abs(den) > 1e-12 else 50.0
        # Low-frequency slope of Im(S11) vs omega gives net reactive mismatch:
        # S11 ≈ j*omega*(L_ex/2Z0 - C_ex*Z0/2) => negative Im(S11) = net capacitive (Z_eff < 50)
        idx_1g = int(np.argmin(np.abs(freqs_ghz - 1.0)))
        omega_1g = 2.0 * math.pi * freqs_ghz[idx_1g] * 1e9
        c_net_ff = float(-2.0 * np.imag(s11[idx_1g]) / (omega_1g * 50.0) * 1e15)

        # Compute band metrics
        m_10 = (freqs_ghz >= 0.1) & (freqs_ghz <= 10.0)
        m_8 = (freqs_ghz >= 0.1) & (freqs_ghz <= 8.0)
        m_6 = (freqs_ghz >= 0.1) & (freqs_ghz <= 6.0)
        tdr_win = (t_ps >= 1.0) & (t_ps <= 30.0)
        z_min = float(np.min(z_tdr[tdr_win])) if np.any(tdr_win) else float(np.min(z_tdr))
        z_max = float(np.max(z_tdr[tdr_win])) if np.any(tdr_win) else float(np.max(z_tdr))

        summary = {
            'design_name': dname,
            'tag': tag,
            'run_id': run_dir.name,
            'elapsed_s': round(time.time() - t0, 1),
            'antipad_gap_um': cfg['antipad_gap_um'],
            'taper_length_um': cfg['taper_length_um'],
            'taper_angle_deg': drc['taper_angle_deg'],
            'gsg_pitch_um': cfg['gsg_pitch_um'],
            'gnd_bump_clearance_um': drc['gnd_bump_clearance_um'],
            'h_gap_um': cfg['h_gap_um'],
            'passes_done': passes_done,
            'converged': converged,
            'final_max_delta_s': last_delta_s,
            'max_s11_db_0p1_10ghz': round(float(np.max(s11_db[m_10])), 3),
            'freq_max_s11_ghz': round(float(freqs_ghz[m_10][int(np.argmax(s11_db[m_10]))]), 3),
            'max_s11_db_0p1_8ghz': round(float(np.max(s11_db[m_8])), 3),
            'max_s11_db_0p1_6ghz': round(float(np.max(s11_db[m_6])), 3),
            'min_s21_db_0p1_10ghz': round(float(np.min(s21_db[m_10])), 4),
            's11_lt_neg20db_0_10ghz': bool(float(np.max(s11_db[m_10])) < -20.0),
            'z_eff_5ghz_ohm': round(z_eff_5ghz, 2),
            'net_excess_cap_ff': round(c_net_ff, 2),
            'tdr_z_min_ohm': round(z_min, 2),
            'tdr_z_max_ohm': round(z_max, 2),
            'tdr_max_dev_ohm': round(max(abs(z_min - 50.0), abs(z_max - 50.0)), 2),
        }

        # Plot individual S11/S21 + TDR figure
        fig_dir = run_dir / 'figures'
        fig_dir.mkdir(parents=True, exist_ok=True)
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=180)
        ax1.plot(freqs_ghz, s11_db, label='|S11| (dB)', color='#d62728', lw=1.8)
        ax1.plot(freqs_ghz, s21_db, label='|S21| (dB)', color='#1f77b4', lw=1.8)
        ax1.axhline(-20.0, color='#444444', ls='--', lw=1.0, label='-20 dB target')
        ax1.set_xlim(0, 10)
        ax1.set_ylim(-50, 2)
        ax1.set_xlabel('Frequency (GHz)')
        ax1.set_ylabel('Magnitude (dB)')
        ax1.set_title(
            f"{dname}: max|S11|={summary['max_s11_db_0p1_10ghz']:.2f} dB, "
            f"min|S21|={summary['min_s21_db_0p1_10ghz']:.3f} dB"
        )
        ax1.grid(True, ls=':', alpha=0.45)
        ax1.legend(loc='lower left', fontsize=8.5)

        ax2.plot(t_ps, z_tdr, color='#2ca02c', lw=1.8, label='TDR Z(t)')
        ax2.axhline(50.0, color='#444444', ls='--', lw=1.0, label='50 Ω')
        ax2.set_xlim(0, 50)
        ax2.set_ylim(30, 70)
        ax2.set_xlabel('Time (ps)')
        ax2.set_ylabel('Impedance Z (Ω)')
        ax2.set_title(f"Step TDR (10 GHz Hann): Z in [{z_min:.1f}, {z_max:.1f}] Ω")
        ax2.grid(True, ls=':', alpha=0.45)
        ax2.legend(loc='upper right', fontsize=8.5)
        fig.tight_layout()
        fig.savefig(fig_dir / 's_params_tdr.png', dpi=180)
        plt.close(fig)

        # Save summary JSON inside summaries/
        sum_dir = run_dir / 'summaries'
        sum_dir.mkdir(parents=True, exist_ok=True)
        (sum_dir / 'metrics.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8')

        val_status = 'validated' if (last_delta_s is not None and last_delta_s <= 0.10) else 'recorded'
        finish_run(run_dir, status='completed', validation=val_status, summary=summary)
        print(
            f"DONE [{dname}] ({summary['elapsed_s']}s) | antipad={cfg['antipad_gap_um']}um "
            f"taper={cfg['taper_length_um']}um gsg={cfg['gsg_pitch_um']}um h_gap={cfg['h_gap_um']}um | "
            f"max|S11|={summary['max_s11_db_0p1_10ghz']:.2f} dB | min|S21|={summary['min_s21_db_0p1_10ghz']:.4f} dB | "
            f"Z_eff(5G)={z_eff_5ghz:.2f} Ohm | C_ex={c_net_ff:.1f} fF | passes={passes_done} dS={last_delta_s}",
            flush=True,
        )
        return summary, freqs_ghz, s11_db, s21_db, t_ps, z_tdr

    except Exception:
        try:
            msgs = save_aedt._desktop()._desktop.GetMessages('', '', 0)
            print('=== AEDT Messages ===', flush=True)
            for m in list(msgs)[-15:]:
                print(' ', m, flush=True)
        except Exception:
            pass
        traceback.print_exc()
        finish_run(run_dir, status='failed', validation='unknown')
        raise


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mode', choices=('single', 'antipad', 'fine', 'full_sweep'), default='single')
    parser.add_argument('--antipad', type=float, default=24.0)
    parser.add_argument('--taper', type=float, default=40.0)
    parser.add_argument('--gsg', type=float, default=65.0)
    parser.add_argument('--hgap', type=float, default=10.0)
    parser.add_argument('--tag', type=str, default='ap24')
    args = parser.parse_args()

    if args.mode == 'single':
        run_single_hfss(
            dict(antipad_gap_um=args.antipad, taper_length_um=args.taper,
                 gsg_pitch_um=args.gsg, h_gap_um=args.hgap),
            tag=args.tag,
        )
        return

    if args.mode == 'full_sweep':
        # Part A: Antipad gap sweep (16, 22, 28, 34 um) at h_gap = 10 um, taper = 40 um
        ap_cases = [
            ('ap16', dict(antipad_gap_um=16.0, taper_length_um=40.0, gsg_pitch_um=65.0, h_gap_um=10.0)),
            ('ap22', dict(antipad_gap_um=22.0, taper_length_um=40.0, gsg_pitch_um=65.0, h_gap_um=10.0)),
            ('ap28', dict(antipad_gap_um=28.0, taper_length_um=40.0, gsg_pitch_um=65.0, h_gap_um=10.0)),
            ('ap34', dict(antipad_gap_um=34.0, taper_length_um=40.0, gsg_pitch_um=70.0, h_gap_um=10.0)),
        ]
        ap_results = []
        for lbl, ov in ap_cases:
            s, f, s11_db, s21_db, t_ps, z_tdr = run_single_hfss(ov, tag=lbl, design_label=lbl)
            ap_results.append((lbl, s, f, s11_db, s21_db, t_ps, z_tdr))
        _plot_comparison(ap_results, DESIGN_DIR / 'fig' / 'sweep_antipad_s_params.png',
                         title='Design15 Antipad Gap Sweep (h_gap = 10 µm, taper = 40 µm)')

        # Select best antipad_gap from Part A
        best_ap_entry = min(ap_results, key=lambda x: x[1]['max_s11_db_0p1_10ghz'])
        best_ap = float(best_ap_entry[1]['antipad_gap_um'])
        best_gsg_base = float(best_ap_entry[1]['gsg_pitch_um'])
        print(f'\n>>> Best antipad_gap from Sweep A: {best_ap:.0f} um '
              f'(max|S11| = {best_ap_entry[1]["max_s11_db_0p1_10ghz"]:.2f} dB)\n', flush=True)

        # Part B & C: Taper length, GSG pitch, and h_gap = 5 um sensitivity around best antipad
        fine_cases = [
            ('t50', dict(antipad_gap_um=best_ap, taper_length_um=50.0, gsg_pitch_um=best_gsg_base, h_gap_um=10.0)),
            ('g78', dict(antipad_gap_um=best_ap, taper_length_um=40.0, gsg_pitch_um=78.0, h_gap_um=10.0)),
            ('h5',  dict(antipad_gap_um=best_ap, taper_length_um=40.0, gsg_pitch_um=best_gsg_base, h_gap_um=5.0)),
        ]
        fine_results = [best_ap_entry]
        for lbl, ov in fine_cases:
            s, f, s11_db, s21_db, t_ps, z_tdr = run_single_hfss(ov, tag=lbl, design_label=lbl)
            fine_results.append((lbl, s, f, s11_db, s21_db, t_ps, z_tdr))
        _plot_comparison(fine_results, DESIGN_DIR / 'fig' / 'sweep_taper_gsg_hgap.png',
                         title=f'Design15 Taper / GSG Pitch / h_gap Sensitivity (antipad = {best_ap:.0f} µm)')

        # Pick overall best h_gap = 10 um design and make it active in AEDT + export 3D image
        all_h10 = [r for r in (ap_results + fine_results[1:]) if abs(r[1]['h_gap_um'] - 10.0) < 0.1]
        best_overall = min(all_h10, key=lambda x: x[1]['max_s11_db_0p1_10ghz'])
        best_dname = best_overall[1]['design_name']
        try:
            desk = save_aedt._desktop()
            oProj = desk.get_active_project()._project
            oDesign = oProj.SetActiveDesign(best_dname)
            oEditor = oDesign.SetActiveEditor('3D Modeler')
            oEditor.FitAll()
            oProj.Save()
            img_path = DESIGN_DIR / 'fig' / 'd15_hfss_3d_optimized.png'
            oEditor.ExportModelImageToFile(
                str(img_path), 1600, 1000,
                ['NAME:SaveImageParams', 'ShowAxis:=', 'True', 'ShowGrid:=', 'False', 'ShowRuler:=', 'False',
                 'ShowRegion:=', 'Default', 'Selections:=', '', 'FieldPlotSelections:=', '', 'Orientation:=', 'iso'],
            )
            print(f'Active optimized design in AEDT: {best_dname} | 3D image: {img_path}', flush=True)
        except Exception as exc:
            print(f'(Note: active design / 3D image export note: {exc})', flush=True)

        # Write master sweep summary JSON
        all_summaries = [r[1] for r in ap_results] + [r[1] for r in fine_results[1:]]
        master_path = DESIGN_DIR / 'results' / 'general' / 'sweep_summary.json'
        master_path.write_text(json.dumps({
            'best_h10_design': best_overall[1],
            'runs': all_summaries,
        }, indent=2) + '\n', encoding='utf-8')
        print(f'Master sweep summary saved: {master_path}', flush=True)
        return


def _plot_comparison(results, out_path: Path, title: str):
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.5, 4.5), dpi=200)
    colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b']
    for idx, (lbl, s, f, s11_db, s21_db, t_ps, z_tdr) in enumerate(results):
        col = colors[idx % len(colors)]
        short = (f"ap={s['antipad_gap_um']:.0f}, t={s['taper_length_um']:.0f}, "
                 f"g={s['gsg_pitch_um']:.0f}, h={s['h_gap_um']:.0f} µm "
                 f"(max {s['max_s11_db_0p1_10ghz']:.1f} dB)")
        ax1.plot(f, s11_db, color=col, lw=1.7, label=short)
        ax2.plot(f, s21_db, color=col, lw=1.7, label=short)
        ax3.plot(t_ps, z_tdr, color=col, lw=1.7, label=short)

    ax1.axhline(-20.0, color='black', ls='--', lw=1.0, label='-20 dB target')
    ax1.set_xlim(0, 10)
    ax1.set_ylim(-50, 0)
    ax1.set_xlabel('Frequency (GHz)')
    ax1.set_ylabel('|S11| (dB)')
    ax1.set_title('Return Loss |S11|')
    ax1.grid(True, ls=':', alpha=0.45)
    ax1.legend(loc='lower left', fontsize=7.2)

    ax2.set_xlim(0, 10)
    ax2.set_ylim(-0.5, 0.05)
    ax2.set_xlabel('Frequency (GHz)')
    ax2.set_ylabel('|S21| (dB)')
    ax2.set_title('Insertion Loss |S21|')
    ax2.grid(True, ls=':', alpha=0.45)

    ax3.axhline(50.0, color='black', ls='--', lw=1.0)
    ax3.set_xlim(0, 45)
    ax3.set_ylim(35, 65)
    ax3.set_xlabel('Time (ps)')
    ax3.set_ylabel('TDR Z(t) (Ω)')
    ax3.set_title('Step TDR Impedance Profile')
    ax3.grid(True, ls=':', alpha=0.45)

    fig.suptitle(title, fontsize=11.5, fontweight='bold')
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    print('Saved comparison figure:', out_path, flush=True)


if __name__ == '__main__':
    main()
