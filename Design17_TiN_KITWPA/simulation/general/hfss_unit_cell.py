# -*- coding: utf-8 -*-
r"""Design17_TiN_KITWPA Stage 2 HFSS DrivenModal unit-cell simulation & EM-calibrated 3WM/4WM gain.

Simulates short N-cell (default N = 6, 48 um) straight fishbone sections in 3D HFSS on silicon_eps11p45
with TiN surface kinetic inductance (Impedance boundary: R = 0, X = 2*pi*Freq*Ls, Ls = 4.5 pH/sq):
  1. Unloaded 50 ohm cell (stub = 48.1 um, w = g = 2.0 um)
  2. Loaded   80 ohm cell (load_stub = 17.8 um, w = g = 2.0 um)

From each 2-port HFSS S-parameter sweep (1-28 GHz), extracts the exact per-cell 3D-EM ABCD matrix,
Bloch impedance Z0_EM(f), phase velocity v_p_EM(f), and cascades them into the full Design17 3WM
(76-cell supercell x 369) and 4WM (150-cell supercell x 187) lines to compute HFSS-calibrated
stopbands and 5-8 GHz parametric gain.

Usage (from repository root, qmetal Python):
    python -X utf8 -B Design17_TiN_KITWPA/simulation/general/hfss_unit_cell.py
"""
import argparse
import json
from math import pi
from pathlib import Path
import sys
import traceback

_ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'code' / 'general' / 'project_paths.py').is_file())
sys.path.insert(0, str(_ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)

DESIGN = project_paths.design_dir(__file__)
import numpy as np
from shapely.geometry import LineString, Polygon
from shapely.ops import unary_union
from qiskit_metal import Dict, designs
from qiskit_metal.qlibrary.core import QComponent

import ki_twpa_model as km
from run_record import _long_path, create_run, finish_run

LS_PH_SQ = 4.5
N_CELLS_SIM = 6
DEFAULT_PASSES = 4
DEFAULT_MESH = '2um'


class StraightFishboneSection(QComponent):
    """Straight N-cell fishbone section along x with 'in' (-x) and 'out' (+x) ports."""

    default_options = Dict(
        pos_x='0mm', pos_y='0mm', orientation='0', layer='1',
        width='2um', gap='2um', stub='48.1um', n_cells='6',
    )
    component_metadata = Dict(short_name='fb_sec', _qgeometry_table_poly='True')

    def make(self):
        p = self.p
        w, g, stub = p.width, p.gap, p.stub
        n = int(p.n_cells)
        pitch = 2 * (w + g)
        L = n * pitch
        x0, x1 = -L / 2, L / 2
        shapes = [LineString([(x0, 0.0), (x1, 0.0)]).buffer(w / 2, cap_style=2, join_style=2)]
        for i in range(n):
            xc = x0 + (i + 0.5) * pitch
            shapes.append(Polygon([
                (xc - w / 2, -(w / 2 + stub)), (xc + w / 2, -(w / 2 + stub)),
                (xc + w / 2, +(w / 2 + stub)), (xc - w / 2, +(w / 2 + stub)),
            ]))
        metal = unary_union(shapes)
        # Keep port planes flush at x0 and x1 so lumped ports attach cleanly to the trace ends
        etch_raw = metal.buffer(g, join_style=2)
        from shapely.geometry import box as sbox
        etch = etch_raw.intersection(sbox(x0, -(w / 2 + stub + g), x1, +(w / 2 + stub + g)))
        self.add_qgeometry('poly', {'fb_metal': metal}, layer=p.layer)
        self.add_qgeometry('poly', {'fb_etch': etch}, subtract=True, layer=p.layer)
        # Outward normals: -x at 'in', +x at 'out'
        self.add_pin('in', np.array([(x0 + w / 2, 0.0), (x0, 0.0)]), w, gap=g, input_as_norm=True)
        self.add_pin('out', np.array([(x1 - w / 2, 0.0), (x1, 0.0)]), w, gap=g, input_as_norm=True)


def build_unit_design(stub_um, n_cells=N_CELLS_SIM):
    design = designs.DesignPlanar()
    design.overwrite_enabled = True
    design.chips.main.material = 'silicon_eps11p45'
    design.chips.main.size.size_x = '0.24mm'
    design.chips.main.size.size_y = '0.24mm'
    design.chips.main.size.size_z = '-525um'
    StraightFishboneSection(design, 'sec', options=Dict(
        width='2um', gap='2um', stub=f'{stub_um}um', n_cells=str(n_cells),
    ))
    return design


def assign_tin_impedance(renderer, ls_h_sq):
    """Replace PerfE on TiN signal & ground sheets with frequency-dependent kinetic inductance Impedance boundary."""
    oBoundary = renderer.pinfo.design._design.GetModule('BoundarySetup')
    oModeler = renderer.modeler._modeler
    # Collect all 2D sheet names that are metal (exclude substrate, airbox, and lumped port sheets)
    all_sheets = list(oModeler.GetObjectsInGroup('Sheets'))
    tin_sheets = [s for s in all_sheets if ('fb_metal' in s or 'ground_main_plane' in s)]
    # Remove default PerfE boundary if present
    try:
        bnames = list(oBoundary.GetBoundaries())
        for i in range(0, len(bnames), 2):
            if bnames[i + 1] == 'Perfect E':
                oBoundary.DeleteBoundaries([bnames[i]])
    except Exception as e:
        print(f'  note removing PerfE: {e}', flush=True)
    x_expr = f'2*pi*Freq*{ls_h_sq:.6e}'
    oBoundary.AssignImpedance([
        'NAME:TiN_KineticL',
        'Objects:=', tin_sheets,
        'Resistance:=', '0',
        'Reactance:=', x_expr,
        'InfGroundPlane:=', False,
    ])
    print(f'  Assigned TiN Impedance (R=0, X={x_expr}) to {tin_sheets}', flush=True)
    return tin_sheets


def run_hfss_section(tag, stub_um, ls_pH_sq, n_cells, passes, mesh_length, fmin, fmax, count, raw_dir):
    from qiskit_metal.analyses.simulation import ScatteringImpedanceSim
    import save_aedt

    design = build_unit_design(stub_um, n_cells=n_cells)
    ls_h = ls_pH_sq * 1e-12
    info = {}

    class TiNDrivenSim(ScatteringImpedanceSim):
        def _analyze(self):
            info['tin_sheets'] = assign_tin_impedance(self.renderer, ls_h)
            self.renderer.modeler.mesh_length('tin_signal_mesh', ['fb_metal_sec'], MaxLength=mesh_length)
            self.renderer.modeler.mesh_length('tin_gnd_mesh', ['ground_main_plane'], MaxLength='15um')
            print(f'  Applied mesh_length={mesh_length} on fb_metal_sec, 15um on ground_main_plane', flush=True)
            super()._analyze()

    sim = TiNDrivenSim(design, 'hfss')
    sim.setup.update(
        freq_ghz=10.0,
        max_delta_s=0.01,
        max_passes=passes,
        min_passes=2,
        min_converged=1,
        pct_refinement=25,
        basis_order=1,
        vars=Dict(),
    )
    sim.setup.sweep_setup.update(
        name='Fast_1_28GHz',
        start_ghz=fmin,
        stop_ghz=fmax,
        count=count,
        type='Fast',
        save_fields=False,
    )
    dname = save_aedt.design_name(tag)
    sim.run(
        name=dname,
        components=['sec'],
        open_terminations=[],
        port_list=[('sec', 'in', 50), ('sec', 'out', 50)],
        box_plus_buffer=False,
    )

    s_df = sim.get_scattering_matrix()
    s_csv = raw_dir / f'{tag}_s_params.csv'
    _long_path(s_csv).parent.mkdir(parents=True, exist_ok=True)
    s_df.to_csv(_long_path(s_csv))

    # Convergence table
    conv_df, _ = sim.renderer.get_convergences()
    conv_csv = raw_dir / f'{tag}_convergence.csv'
    conv_df.to_csv(_long_path(conv_csv))
    last_ds = float(conv_df['Max Mag. Delta S'].dropna().iloc[-1])
    tets = int(conv_df['Solved Elements'].dropna().iloc[-1])

    freqs_hz = s_df.index.to_numpy(float) * 1e9
    parse_c = lambda col: col.to_numpy(complex) if np.iscomplexobj(col) else col.map(
        lambda v: complex(str(v).replace('i', 'j').strip())).to_numpy(complex)
    s11 = parse_c(s_df['S11'])
    s21 = parse_c(s_df['S21'])
    s12 = parse_c(s_df['S12'])
    s22 = parse_c(s_df['S22'])

    return dict(
        tag=tag, stub_um=stub_um, n_cells=n_cells, design_name=dname,
        passes=int(len(conv_df)), last_delta_s=round(last_ds, 6), solved_elements=tets,
        freqs_hz=freqs_hz, s11=s11, s21=s21, s12=s12, s22=s22,
    )


def s_to_abcd(s11, s21, s12, s22, z0=50.0):
    """Convert 2-port S-parameters (arrays of length Nf) to ABCD matrices of shape (Nf, 2, 2)."""
    det = s11 * s22 - s12 * s21
    A = ((1 + s11) * (1 - s22) + s12 * s21) / (2 * s21)
    B = z0 * ((1 + s11) * (1 + s22) - s12 * s21) / (2 * s21)
    C = ((1 - s11) * (1 - s22) - s12 * s21) / (2 * z0 * s21)
    D = ((1 - s11) * (1 + s22) + s12 * s21) / (2 * s21)
    M = np.empty((len(s21), 2, 2), complex)
    M[:, 0, 0], M[:, 0, 1], M[:, 1, 0], M[:, 1, 1] = A, B, C, D
    return M


def extract_unit_cell_abcd(M_N, n_cells, freqs_hz, cell_pitch_m):
    """Extract per-cell ABCD, Bloch Z0(f), and phase velocity v_p(f) from an N-cell symmetric section."""
    A, B, C, D = M_N[:, 0, 0], M_N[:, 0, 1], M_N[:, 1, 0], M_N[:, 1, 1]
    half = 0.5 * (A + D)
    # Gamma_N = arccosh(half) = alpha_N + j * beta_N; enforce positive imaginary part (forward wave)
    gamma_N = np.arccosh(half.astype(complex))
    # Ensure Im(gamma_N) > 0 for forward propagation in first passband
    flip = gamma_N.imag < 0
    gamma_N[flip] = -gamma_N[flip]
    # Unwrap beta_N across frequency if needed
    beta_N = np.unwrap(gamma_N.imag)
    alpha_N = np.abs(gamma_N.real)
    gamma_1 = (alpha_N + 1j * beta_N) / n_cells

    # Bloch impedance Z_B = sqrt(B / C), pick Re(Z_B) > 0
    zb = np.sqrt((B / C).astype(complex))
    zb[zb.real < 0] = -zb[zb.real < 0]

    # Reconstruct exact symmetric 1-cell ABCD matrix from (gamma_1, zb)
    M1 = np.empty_like(M_N)
    ch = np.cosh(gamma_1)
    sh = np.sinh(gamma_1)
    M1[:, 0, 0] = ch
    M1[:, 0, 1] = zb * sh
    M1[:, 1, 0] = sh / zb
    M1[:, 1, 1] = ch

    beta_1 = gamma_1.imag
    v_p = 2 * pi * freqs_hz * cell_pitch_m / np.maximum(beta_1, 1e-12)
    return M1, zb.real, v_p, beta_1 / cell_pitch_m


def bloch_from_unit_abcd(M1_50, M1_80, sections_idx, freqs_hz, cell_pitch_m):
    """Cascade per-cell EM ABCD matrices for sections [(n_cells, is_load), ...] -> Bloch k(f), att(f)."""
    M = None
    total_cells = 0
    for n, is_load in sections_idx:
        base = M1_80 if is_load else M1_50
        step = np.linalg.matrix_power(base, int(n))
        M = step if M is None else M @ step
        total_cells += int(n)
    length = total_cells * cell_pitch_m
    half = 0.5 * (M[:, 0, 0] + M[:, 1, 1]).real
    theta = np.arccos(np.clip(half, -1.0, 1.0))
    att = np.arccosh(np.maximum(np.abs(half), 1.0)) / length

    # Unwrap k(f) using the mean 1-cell phase delay as band-index reference
    # Estimate reference delay from low-frequency phase of M1_50/M1_80
    i_ref = np.argmin(np.abs(freqs_hz - 3.0e9))
    b50 = np.arccos(np.clip(M1_50[i_ref, 0, 0].real, -1, 1)) / freqs_hz[i_ref]
    b80 = np.arccos(np.clip(M1_80[i_ref, 0, 0].real, -1, 1)) / freqs_hz[i_ref]
    tau_unit = sum(n * (b80 if is_load else b50) for n, is_load in sections_idx) / (2 * pi)

    k = np.empty_like(theta)
    for i, (th, fi) in enumerate(zip(theta, freqs_hz)):
        ref = 2 * pi * fi * tau_unit
        band = int(ref // (2 * pi))
        cand = [2 * pi * j + s * th for j in (band - 1, band, band + 1) for s in (1, -1)]
        k[i] = min(cand, key=lambda c: abs(c - ref))
    return k / length, att


def gap_edges(f, att):
    i = np.flatnonzero(np.diff((att > 1e-3).astype(int)))
    return [round(float(f[j]) / 1e9, 3) for j in i]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--ls', type=float, default=LS_PH_SQ, help='TiN sheet inductance Ls (pH/sq)')
    ap.add_argument('--ncells', type=int, default=N_CELLS_SIM)
    ap.add_argument('--passes', type=int, default=DEFAULT_PASSES)
    ap.add_argument('--mesh', type=str, default=DEFAULT_MESH)
    ap.add_argument('--fmin', type=float, default=1.0)
    ap.add_argument('--fmax', type=float, default=28.0)
    ap.add_argument('--count', type=int, default=2701)
    args = ap.parse_args()

    placement = json.loads((DESIGN / 'layout' / 'placement.json').read_text(encoding='utf-8'))
    opt = placement['components']['line']['options']
    stub_50 = float(opt['stub'].replace('um', ''))
    stub_80 = float(opt['load_stub'].replace('um', ''))
    pitch_m = 2 * (float(opt['width'].replace('um', '')) + float(opt['gap'].replace('um', ''))) * 1e-6

    params = dict(
        solver='hfss_driven',
        eps_r=11.45,
        material='silicon_eps11p45',
        ls_pH_sq=args.ls,
        n_cells_per_sim=args.ncells,
        stub_50_um=stub_50,
        stub_80_um=stub_80,
        max_passes=args.passes,
        max_delta_s=0.01,
        mesh_length=args.mesh,
        basis_order=1,
        sweep=dict(start_ghz=args.fmin, stop_ghz=args.fmax, count=args.count, type='Fast'),
        geometry_revision=placement['revision'],
    )

    folder = create_run(
        DESIGN.name, 'general', 'hfss_unit_cell',
        entrypoint=__file__, inputs=[DESIGN / 'layout' / 'placement.json'], parameters=params,
    )
    print('RUN_FOLDER=' + str(folder), flush=True)

    try:
        import hfss_dirs
        import save_aedt

        hfss_dirs.use_d_drive()
        short_aedt = Path('D:/HFSS_temp/d17_unit.aedt')
        Path(str(short_aedt) + '.lock').unlink(missing_ok=True)
        save_aedt.use_project(str(short_aedt))

        rec = json.loads(_long_path(folder / 'run.json').read_text(encoding='utf-8'))
        rec['environment']['solver_version'] = save_aedt._desktop().get_version()
        rec['geometry_revision'] = placement['revision']
        _long_path(folder / 'run.json').write_text(json.dumps(rec, indent=2) + '\n', encoding='utf-8')

        raw_dir = folder / 'raw'
        print(f'=== HFSS Sim 1/2: 50 ohm cell (stub={stub_50} um, N={args.ncells}, Ls={args.ls} pH/sq) ===', flush=True)
        r50 = run_hfss_section('cell50', stub_50, args.ls, args.ncells, args.passes, args.mesh,
                               args.fmin, args.fmax, args.count, raw_dir)
        print(f'=== HFSS Sim 2/2: 80 ohm cell (stub={stub_80} um, N={args.ncells}, Ls={args.ls} pH/sq) ===', flush=True)
        r80 = run_hfss_section('cell80', stub_80, args.ls, args.ncells, args.passes, args.mesh,
                               args.fmin, args.fmax, args.count, raw_dir)

        save_aedt.snapshot(str(raw_dir), 'd17_unit_cells')

        # --- Extract EM per-cell ABCD, Z0, v_p ---
        freqs = r50['freqs_hz']
        M1_50, z0_50, vp_50, _ = extract_unit_cell_abcd(
            s_to_abcd(r50['s11'], r50['s21'], r50['s12'], r50['s22']), args.ncells, freqs, pitch_m)
        M1_80, z0_80, vp_80, _ = extract_unit_cell_abcd(
            s_to_abcd(r80['s11'], r80['s21'], r80['s12'], r80['s22']), args.ncells, freqs, pitch_m)

        i6 = np.argmin(np.abs(freqs - 6.5e9))
        z0_50_em = float(z0_50[i6])
        z0_80_em = float(z0_80[i6])
        vp_50_em = float(vp_50[i6])
        vp_80_em = float(vp_80[i6])

        # Effective EM per-length L and C of 50 ohm cell -> EM kinetic inductance fraction alpha_em
        l_tot_em = z0_50_em / vp_50_em
        c_em = 1.0 / (z0_50_em * vp_50_em)
        l_k_trace = (args.ls * 1e-12) / (float(opt['width'].replace('um', '')) * 1e-6)
        alpha_em = min(0.98, l_k_trace / l_tot_em)

        # --- Cascade into Design17 3WM & 4WM supercells ---
        def mode_sections(mode):
            m = placement['modes'][mode]['line']
            per = int(m['load_period'])
            secs = []
            for n in m['load_cells']:
                h = (per - n) // 2
                secs += [(h, False), (n, True), (per - n - h, False)]
            return secs

        # 3WM EM dispersion & gain
        k3_em, att3_em = bloch_from_unit_abcd(M1_50, M1_80, mode_sections('3wm'), freqs, pitch_m)
        kf3 = lambda q: np.interp(q, freqs, k3_em)
        # Find 1st and 2nd stopbands
        m_g1 = (freqs >= 8e9) & (freqs <= 16e9)
        g1_3wm = gap_edges(freqs[m_g1], att3_em[m_g1])[:2]
        m_g2 = (freqs >= 18e9) & (freqs <= 27.9e9)
        g2_3wm = gap_edges(freqs[m_g2], att3_em[m_g2])[:2]

        L3 = 0.224352  # 369 supercells x 76 cells x 8 um
        fs = np.arange(5.0e9, 8.0e9 + 1, 10e6)
        fp3_em = (g1_3wm[0] * 1e9 - 250e6) if len(g1_3wm) >= 2 else 12.0e9
        g3_25 = 10 * np.log10(km.gain_3wm(kf3, fs, fp3_em, L3, alpha_em, 0.18, 0.10))
        g3_32 = 10 * np.log10(km.gain_3wm(kf3, fs, fp3_em, L3, alpha_em, 0.20, 0.12))

        # 4WM EM dispersion & gain
        k4_em, att4_em = bloch_from_unit_abcd(M1_50, M1_80, mode_sections('4wm'), freqs, pitch_m)
        kf4 = lambda q: np.interp(q, freqs, k4_em)
        m_4g1 = (freqs >= 4e9) & (freqs <= 9e9)
        g1_4wm = gap_edges(freqs[m_4g1], att4_em[m_4g1])[:2]
        m_4g3 = (freqs >= 14e9) & (freqs <= 24e9)
        g3_4wm = gap_edges(freqs[m_4g3], att4_em[m_4g3])[:2]

        L4 = 0.224400  # 187 supercells x 150 cells x 8 um
        fp4_em = (g1_4wm[0] * 1e9 - 20e6) if len(g1_4wm) >= 2 else 6.0e9
        m_4f = (np.abs(fs - fp4_em) > 150e6) & (2 * fp4_em - fs > 2.5e9) & (2 * fp4_em - fs < 11.0e9)
        g4_25 = 10 * np.log10(km.gain_4wm(kf4, fs[m_4f], fp4_em, L4, alpha_em, 0.25))
        g4_28 = 10 * np.log10(km.gain_4wm(kf4, fs[m_4f], fp4_em, L4, alpha_em, 0.28))

        # --- Plot EM-calibrated Z0, dispersion stopbands, and 5-8 GHz gain ---
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt

        fig, (ax0, ax1, ax2) = plt.subplots(3, 1, figsize=(9.5, 10.2), dpi=180, facecolor='white')

        # Panel 1: HFSS Bloch Z0(f)
        m_z = (freqs >= 2e9) & (freqs <= 20e9)
        ax0.plot(freqs[m_z] / 1e9, z0_50[m_z], color='#0f766e', lw=2.0, label=f'HFSS 50 ohm cell (stub=48.1 um): Z0@6.5GHz = {z0_50_em:.1f} ohm')
        ax0.plot(freqs[m_z] / 1e9, z0_80[m_z], color='#b45309', lw=2.0, label=f'HFSS 80 ohm load (stub=17.8 um): Z0@6.5GHz = {z0_80_em:.1f} ohm')
        ax0.axhline(50.0, color='#0f766e', ls=':', lw=1.0)
        ax0.axhline(80.0, color='#b45309', ls=':', lw=1.0)
        ax0.set_title(f'Design17 HFSS Unit-Cell Extraction (Ls={args.ls} pH/sq, eps_r=11.45, {args.passes} passes, {args.mesh} mesh)',
                      loc='left', fontsize=9.5, weight='bold', color='#162b49')
        ax0.set_ylabel('Bloch Z0 (ohm)')
        ax0.set_xlabel('Frequency (GHz)')
        ax0.set_ylim(30, 100)
        ax0.grid(True, alpha=0.25)
        ax0.legend(loc='upper right', fontsize=8.0)

        # Panel 2: HFSS-calibrated Stopbands (Bloch attenuation)
        ax1.plot(freqs / 1e9, att3_em, color='#0f766e', lw=1.8, label=f'3WM EM attenuation (gap1={g1_3wm} GHz, gap2={g2_3wm} GHz)')
        ax1.plot(freqs / 1e9, att4_em, color='#d95f02', lw=1.6, ls='--', label=f'4WM EM attenuation (gap1={g1_4wm} GHz, gap3={g3_4wm} GHz)')
        ax1.axvspan(5.0, 8.0, color='#bae6fd', alpha=0.35, label='Target 5–8 GHz signal band')
        ax1.set_title('HFSS-Calibrated Supercell Stopbands (Cascaded 3D-EM Unit-Cell ABCD)', loc='left', fontsize=9.5, weight='bold', color='#162b49')
        ax1.set_ylabel('Bloch Attenuation (Np/m)')
        ax1.set_xlabel('Frequency (GHz)')
        ax1.set_xlim(2, 28)
        ax1.grid(True, alpha=0.25)
        ax1.legend(loc='upper right', fontsize=7.8)

        # Panel 3: HFSS-calibrated 5-8 GHz Gain
        ax2.plot(fs / 1e9, g3_25, color='#0f766e', lw=2.2,
                 label=f'3WM EM (fp={fp3_em/1e9:.2f} GHz, Idc=0.18 I*, Ip=0.10 I*): med {np.median(g3_25):.1f} dB')
        ax2.plot(fs / 1e9, g3_32, color='#064e3b', lw=2.2, ls='--',
                 label=f'3WM EM (fp={fp3_em/1e9:.2f} GHz, Idc=0.20 I*, Ip=0.12 I*): med {np.median(g3_32):.1f} dB')
        g4_full = 10 * np.log10(km.gain_4wm(kf4, fs, fp4_em, L4, alpha_em, 0.25))
        if len(g1_4wm) >= 2:
            g4_full = np.where((fs > g1_4wm[0] * 1e9 - 80e6) & (fs < g1_4wm[1] * 1e9 + 50e6), np.nan, g4_full)
            ax2.axvspan(g1_4wm[0], g1_4wm[1], color='#d95f02', alpha=0.15, label=f'4WM EM stopband ({g1_4wm[0]}–{g1_4wm[1]} GHz)')
        ax2.plot(fs / 1e9, g4_full, color='#d95f02', lw=2.0,
                 label=f'4WM EM (fp={fp4_em/1e9:.2f} GHz, Ip=0.25 I*): med {np.median(g4_25):.1f} dB')
        ax2.set_title('HFSS-Calibrated Parametric Gain (5–8 GHz, Lossless Coupled-Mode)', loc='left', fontsize=9.5, weight='bold', color='#162b49')
        ax2.set_xlabel('Signal Frequency (GHz)')
        ax2.set_ylabel('Power Gain (dB)')
        ax2.set_xlim(5.0, 8.0)
        ax2.set_ylim(0, max(38, float(np.max(g3_32)) + 4))
        ax2.grid(True, alpha=0.25)
        ax2.legend(loc='lower center', fontsize=7.6, frameon=True, facecolor='white')

        fig.tight_layout()
        fig_out = folder / 'figures' / 'em_calibrated_gain.png'
        _long_path(fig_out).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(_long_path(fig_out), dpi=180, bbox_inches='tight', facecolor='white')
        # Also save a copy in Design17/notes/fig/
        notes_fig = DESIGN / 'notes' / 'fig' / 'hfss_em_calibrated_gain.png'
        notes_fig.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(notes_fig, dpi=180, bbox_inches='tight', facecolor='white')
        plt.close(fig)

        summary = {
            'solver': 'HFSS DrivenModal (3D EM unit-cell -> ABCD cascade -> coupled-mode gain)',
            'eps_r': 11.45,
            'ls_pH_sq': args.ls,
            'cell50': {
                'stub_um': stub_50, 'passes': r50['passes'], 'last_delta_s': r50['last_delta_s'],
                'solved_elements': r50['solved_elements'],
                'z0_em_ohm_at_6p5GHz': round(z0_50_em, 2), 'vp_em_m_s_at_6p5GHz': round(vp_50_em),
                'L_tot_em_uH_m': round(l_tot_em * 1e6, 3), 'C_em_pF_m': round(c_em * 1e12, 1),
                'alpha_em_est': round(alpha_em, 3),
            },
            'cell80': {
                'stub_um': stub_80, 'passes': r80['passes'], 'last_delta_s': r80['last_delta_s'],
                'solved_elements': r80['solved_elements'],
                'z0_em_ohm_at_6p5GHz': round(z0_80_em, 2), 'vp_em_m_s_at_6p5GHz': round(vp_80_em),
            },
            '3wm_em': {
                'gap1_GHz': g1_3wm, 'gap2_GHz': g2_3wm,
                'pump_GHz': round(fp3_em / 1e9, 3),
                'two_fp_in_gap2': bool(len(g2_3wm) >= 2 and g2_3wm[0] <= 2 * fp3_em / 1e9 <= g2_3wm[1]),
                'gain_5_8GHz_Idc0p18_Ip0p10_dB': {'min': round(float(g3_25.min()), 1), 'median': round(float(np.median(g3_25)), 1), 'max': round(float(g3_25.max()), 1)},
                'gain_5_8GHz_Idc0p20_Ip0p12_dB': {'min': round(float(g3_32.min()), 1), 'median': round(float(np.median(g3_32)), 1), 'max': round(float(g3_32.max()), 1)},
            },
            '4wm_em': {
                'gap1_GHz': g1_4wm, 'gap3_GHz': g3_4wm,
                'pump_GHz': round(fp4_em / 1e9, 3),
                'three_fp_in_gap3': bool(len(g3_4wm) >= 2 and g3_4wm[0] <= 3 * fp4_em / 1e9 <= g3_4wm[1]),
                'gain_5_8GHz_Ip0p25_dB': {'min': round(float(g4_25.min()), 1), 'median': round(float(np.median(g4_25)), 1), 'max': round(float(g4_25.max()), 1)},
                'gain_5_8GHz_Ip0p28_dB': {'min': round(float(g4_28.min()), 1), 'median': round(float(np.median(g4_28)), 1), 'max': round(float(g4_28.max()), 1)},
            },
            'figure': str(fig_out),
        }
        finish_run(folder, status='completed', summary=summary)
        print(json.dumps(summary, indent=2), flush=True)
    except Exception:
        tb = traceback.format_exc()
        print(tb, flush=True)
        finish_run(folder, status='failed', summary={'error': tb})
        raise


if __name__ == '__main__':
    main()
