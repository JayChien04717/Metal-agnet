# -*- coding: utf-8 -*-
r"""HFSS DrivenModal 3x3 flux mutual inductance and crosstalk of FX1 / TC / FX2 (Design3).

Method (skill/mutual_inductance_analysis.md):
  - Geometry from layout/build.py (variant 'process', flux lines as signal metal), placement_tsri.json + routes_tsri.json.
    Only FX1, TC and FX2 are rendered (local ground, --buffer-mm margin, default 0.2 mm; no routes, so no wire bonds apply).
    The routes are not built here, so a run says nothing about the route DRC (B2, B6, B7); export_draft.py checks it.
  - Ports: the three flux-line pins (50 Ohm) and one junction gap per loop as PORT ONLY (open-loop EMF).
    The other TC junction keeps its lumped Lj; it carries no current while the TC port is open.
  - The array inductance of FX2 is set to 220 nH (FX1: 200 nH) only to tell the two JJ ports apart by Im(Zii)/w
    (TC ~10 nH < FX1 ~200 nH < FX2 ~220 nH). With the JJ ports open it does not change M.
  - M_ij = Im(Z_ij) / (2 pi f) at 10 MHz (loop i, line j). Every loop is oriented so that its own M is positive.

Usage (qmetal env, repository root):
    python -X utf8 -B Design3_FTF_NTHU/simulation/flux/hfss_mutual_matrix.py --tag T_jj1 --line T --tc-port rect_jj1
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import tempfile
import time
import warnings

warnings.filterwarnings('ignore')

ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'code' / 'general' / 'project_paths.py').is_file())
sys.path.insert(0, str(ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)

DESIGN = project_paths.design_dir(__file__)
LAYOUT = DESIGN / 'layout'
sys.path[:0] = [str(LAYOUT), str(ROOT / 'code' / 'aedt')]

import numpy as np
import pandas as pd
from qiskit_metal import Dict

import build as d3_build
from fluxline import B2_FLUX_OPTIONS, T_FLUX_OPTIONS
from run_record import create_run, finish_run

PHI0 = 2.067833848e-15  # Wb
LOOPS = ('FX1', 'TC', 'FX2')
FLUX_PIN = dict(FX1='flux_line', TC='flux_bias_line', FX2='flux_line')
ARRAY_NH = dict(FX1=200, FX2=220)        # FX2: port label only, see the module docstring
PORT_ORDER = ('TC', 'FX1', 'FX2')        # increasing Im(Zii)/w of the JJ ports
LINES = dict(T=T_FLUX_OPTIONS, L=B2_FLUX_OPTIONS)


def build_fixture(line):
    overrides = {name: {'flux_as_ground': 'False', 'l_inductance': f'{nh}nH'} for name, nh in ARRAY_NH.items()}
    overrides['TC'] = {'flux_as_ground': 'False', 'flux_bias_line_options': dict(LINES[line], mirror='True')}
    overrides['TSRI_A12'] = {'ground_opening': 'False', 'include_marks': 'False'}
    with tempfile.TemporaryDirectory() as tmp:
        no_routes = Path(tmp) / 'routes.json'
        no_routes.write_text('{"routes": {}}', encoding='utf-8')
        return d3_build.build_design('process', overrides={'components': overrides},
                                     placement_path=LAYOUT / 'placement_tsri.json', routes_path=no_routes)


def analyse(Z, freqs):
    """Identify the ports, orient the loops and return (summary, {'i<-j': M(f) in pH})."""
    w = 2 * np.pi * freqs
    L0 = Z[0].diagonal().imag / w[0]
    jj = dict(zip(PORT_ORDER, (int(i) for i in sorted(np.argsort(L0)[-3:], key=lambda i: L0[i]))))
    # HFSS exports the ports in alphabetical order, so each flux port sits right before the JJ port of its component
    # (FX1_flux_line, FX1_rect_jj, FX2_..., TC_flux_bias_line, TC_rect_jj*). The JJ ports found by Im(Zii)/w must agree.
    if jj != dict(FX1=1, FX2=3, TC=5):
        raise RuntimeError(f'Unexpected port order: JJ ports {jj}, Im(Zii)/w = {L0 * 1e9} nH')
    fl = dict(FX1=0, FX2=2, TC=4)

    curves, recip, re_im = {}, {}, {}
    for i in LOOPS:
        sign = np.sign(Z[0, jj[i], fl[i]].imag)
        for j in LOOPS:
            a, b = Z[:, jj[i], fl[j]], Z[:, fl[j], jj[i]]
            zm = (a + b) / 2
            curves[f'{i}<-{j}'] = sign * zm.imag / w * 1e12
            recip[f'{i}<-{j}'] = float(np.max(np.abs(a - b) / np.abs(zm)))
            re_im[f'{i}<-{j}'] = float(abs(zm[0].real / zm[0].imag))
    M = {k: float(v[0]) for k, v in curves.items()}
    off = [(i, j) for i in LOOPS for j in LOOPS if i != j]
    L_fl = {d: float(L0[fl[d]] * 1e12) for d in LOOPS}
    fx_mismatch = abs(L_fl['FX1'] - L_fl['FX2']) / ((L_fl['FX1'] + L_fl['FX2']) / 2) * 100
    failed = []
    if min(L_fl.values()) < 10:
        failed.append('flux-line inductance below 10 pH')
    if fx_mismatch > 10:
        failed.append('FX1 / FX2 mirror flux lines differ by more than 10 %')
    failed += [f'{d}: own line does not dominate' for d in LOOPS
               if any(abs(M[f'{d}<-{j}']) >= abs(M[f'{d}<-{d}']) for j in LOOPS if j != d)]
    return dict(
        sanity=dict(passed=not failed, failed=failed, fx_flux_line_mismatch_pct=fx_mismatch),
        M_pH=M,
        M_spread_pct={k: float(np.ptp(v) / abs(v[0]) * 100) for k, v in curves.items()},
        I_phi0_mA={d: PHI0 / (abs(M[f'{d}<-{d}']) * 1e-12) * 1e3 for d in LOOPS},
        # flux in loop i / flux in loop j, for a current in line j (the Design12 convention)
        crosstalk_flux_ratio_pct={f'{i}<-{j}': 100 * M[f'{i}<-{j}'] / M[f'{j}<-{j}'] for i, j in off},
        # flux of line j in loop i / flux of line i in loop i, for equal currents
        crosstalk_equal_current_pct={f'{i}<-{j}': 100 * M[f'{i}<-{j}'] / M[f'{i}<-{i}'] for i, j in off},
        L_fl_pH=L_fl,
        L_loop_nH={d: float(L0[jj[d]] * 1e9) for d in LOOPS},
        reciprocity_rel_err=recip, re_over_im=re_im,
        port_map=dict(jj={k: v + 1 for k, v in jj.items()}, flux={k: v + 1 for k, v in fl.items()}),
        L0_nH_by_port=(L0 * 1e9).tolist(), f_MHz=(freqs / 1e6).tolist(),
    ), curves


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--tag', required=True)
    ap.add_argument('--line', choices=sorted(LINES), required=True, help='TC flux line: T (r14 and later) or L (control)')
    ap.add_argument('--tc-port', choices=('rect_jj1', 'rect_jj2'), default='rect_jj1')
    ap.add_argument('--passes', type=int, default=12, help='fixed number of adaptive passes')
    ap.add_argument('--npts', type=int, default=10, help='discrete points, 10-100 MHz')
    ap.add_argument('--buffer-mm', type=float, default=0.2, help='ground-plane margin around the three devices')
    ap.add_argument('--role', default='result',
                    help='model_check | result | convergence_check | L_control | ground_size_check')
    a = ap.parse_args()

    design = build_fixture(a.line)
    ports = [(d, FLUX_PIN[d], 50) for d in LOOPS]
    jj_ports = [(d, a.tc_port if d == 'TC' else 'rect_jj', 50, False) for d in LOOPS]
    opens = [(d, p) for d in LOOPS for p in ('readout_line', 'charge_line') if p in design.components[d].pins]
    setup = dict(freq_ghz=0.1, max_delta_s=0.0002, max_passes=a.passes, min_passes=a.passes, min_converged=1,
                 pct_refinement=30, basis_order=1)
    run_dir = create_run(
        DESIGN.name, 'flux', f'mutual_{a.tag}', entrypoint=__file__,
        inputs=[DESIGN / 'design.json', LAYOUT / 'build.py', LAYOUT / 'placement_tsri.json',
                LAYOUT / 'routes_tsri.json'],
        parameters=dict(
            revision=design.metadata['layout_revision'], role=a.role, tc_line=a.line,
            tc_flux_options=dict(LINES[a.line], mirror='True'), components=LOOPS, port_list=ports,
            jj_to_port=jj_ports, open_terminations=opens, array_inductance_nH=ARRAY_NH,
            array_note='FX2 220 nH only labels its port (design value 200 nH); no loop current with open JJ ports',
            tc_other_junction_Lj=str(design.components['TC'].options.Lj), setup=setup,
            mesh_seed=None, ground_buffer_mm=a.buffer_mm, sweep=dict(type='Discrete', start_ghz=0.01, stop_ghz=0.1, count=a.npts),
            routes='not built (not part of the local fixture); route DRC not checked by this run',
            wire_bonds='none: no CPW routes in the local fixture'))
    print(f'RUN_FOLDER={run_dir}', flush=True)

    sim = None
    t0 = time.time()
    try:
        import hfss_dirs
        import save_aedt
        from qiskit_metal.analyses.simulation.scattering_impedance import ScatteringImpedanceSim

        hfss_dirs.use_d_drive()
        # Short project and design names keep the .aedtresults paths below 260 characters.
        save_aedt.use_project(DESIGN / 'simulation' / 'aedt' / 'D3F.aedt')
        sim = ScatteringImpedanceSim(design, 'hfss')
        for k, v in dict(setup, sweep_setup=Dict(name='Sweep', start_ghz=0.01, stop_ghz=0.1, count=a.npts,
                                                 step_ghz=None, type='Discrete', save_fields=False)).items():
            sim.setup[k] = v
        sim.renderer._options.update(x_buffer_width_mm=a.buffer_mm, y_buffer_width_mm=a.buffer_mm)
        sim.run_sim(name=f'F_{run_dir.name[-4:]}', components=list(LOOPS), open_terminations=opens,
                    port_list=ports, jj_to_port=jj_ports, box_plus_buffer=True)

        n = 2 * len(LOOPS)
        names = [f'Z{i}{j}' for i in range(1, n + 1) for j in range(1, n + 1)]
        freqs, data, _ = sim.renderer.get_params(names)
        freqs = np.asarray(freqs, float)
        Z = np.stack([np.asarray(c, complex) for c in data], axis=1).reshape(len(freqs), n, n)
        raw = run_dir / 'raw'
        raw.mkdir(parents=True, exist_ok=True)
        np.save(raw / 'Z.npy', Z)
        np.save(raw / 'f.npy', freqs)
        convergence, _ = sim.renderer.pinfo.setup.get_convergence()
        convergence.to_csv(raw / 'convergence.csv')

        summary, curves = analyse(Z, freqs)
        pd.DataFrame({'f_MHz': freqs / 1e6, **{f'M_{k}_pH': v for k, v in curves.items()}}).to_csv(
            raw / 'M.csv', index=False)
        last = convergence.iloc[-1]
        summary.update(
            tag=a.tag, role=a.role, tc_line=a.line, tc_port=a.tc_port, ground_buffer_mm=a.buffer_mm,
            convergence=dict(passes=len(convergence), elements=int(last['Solved Elements']),
                             final_delta_s=float(last['Max Mag. Delta S']), target_delta_s=setup['max_delta_s']),
            minutes=round((time.time() - t0) / 60, 1))
        out = run_dir / 'summaries'
        out.mkdir(parents=True, exist_ok=True)
        (out / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
        save_aedt._desktop().get_active_project()._project.Save()
        finish_run(run_dir, status='completed', summary=summary)
    except Exception as exc:
        if sim is not None:
            try:
                for message in sim.renderer._pinfo.desktop._desktop.GetMessages('D3F', '', 0):
                    print('AEDT:', message, flush=True)
            except Exception as err:
                print('AEDT messages not read:', repr(err), flush=True)
        finish_run(run_dir, status='failed', summary=dict(error=repr(exc)))
        raise
    print(json.dumps(summary, indent=1), flush=True)


if __name__ == '__main__':
    main()
