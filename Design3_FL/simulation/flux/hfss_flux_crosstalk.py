# -*- coding: utf-8 -*-
r"""HFSS DrivenModal 3x3 flux matrix of FX1 / TC / FX2 with complete flux lines (Design3_FL).

Differences from Design3_FTF_NTHU/simulation/flux/hfss_mutual_matrix.py:
  - The three flux lines are drawn up to their launch pads, with a 50 Ohm port at each pad's back gap (pin 'bond').
    A port at the pocket wall cannot show where the return current is grounded.
  - The ground is the whole 10 x 10 mm chip, so the return current has the real ground area.
  - Length-based mesh seeds on the loops and flux lines (the final Delta S does not show the error of M).
  - Fewer passes and 20 % refinement: this model already has about 170k elements in pass 1, so the skill's 12 to 15
    passes at 30 % do not fit in 32 GB. Convergence must be checked by comparing M between pass counts.

--scope flux: FX1, TC, FX2, fl_* and LPP1 / LPP3 / LPP6.   --scope full: also the readout, feed and charge lines and
their pads (no ports; their pads stay open). Their slots also cut the ground.
--bonds: PEC wire bonds about every 350 um across the flux lines (and the feed and charge lines with --scope full), never across the
resonators. The default is none. Both cases are run, because the chip has no
airbridges (user 2026-11-30) and no final wire-bond plan.

Method (skill/mutual_inductance_analysis.md): one junction gap per loop is a port without L (open-loop EMF), and
M_ij = Im(Z_ij) / (2 pi f) at 10 MHz for loop i and line j. Every loop is oriented so that its own M is positive.
The FX2 array is set to 220 nH only to identify its port; with open junction ports it does not change M.

Usage (qmetal env, repository root):
    python -X utf8 -B Design3_FL/simulation/flux/hfss_flux_crosstalk.py --design A --tc-port rect_jj1 --passes 6
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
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

import build as fl_build
from run_record import create_run, finish_run

PHI0 = 2.067833848e-15  # Wb
PROJECT = 'D3FL'
LOOPS = ('FX1', 'TC', 'FX2')
PAD = dict(FX1='LPP1', TC='LPP3', FX2='LPP6')
ARRAY_NH = dict(FX1=200, FX2=220)        # FX2: port label only, see the module docstring
FLUX_SCOPE = ('FX1', 'TC', 'FX2', 'fl_FX1', 'fl_TC', 'fl_FX2', 'LPP1', 'LPP3', 'LPP6')
SEED = ('flux_line_FX1', 'flux_line_FX2', 'array_end_FX1', 'array_end_FX2',
        'flux_bias_line_TC', 'squid_ground_TC', 'tmon_TC')


def build_model(flux_design, bonds, scope, extra=None):
    components = {n: {'flux_as_ground': 'False', 'l_inductance': f'{nh}nH'} for n, nh in ARRAY_NH.items()}
    components['TC'] = {'flux_as_ground': 'False'}
    components['TSRI_A12'] = {'ground_opening': 'False', 'include_marks': 'False'}
    for name, options in (extra or {}).items():
        components[name] = {**components.get(name, {}), **options}
    design = fl_build.build_design('process', overrides={'components': components}, flux_design=flux_design)
    names = [n for n in design.components
             if n in FLUX_SCOPE or (scope == 'full' and n.startswith(('FX', 'TC', 'LPP', 'fl_', 'cl_', 'feed_', 'res_', 'tee_')))]
    table = design.qgeometry.tables['path']
    table['hfss_wire_bonds'] = False
    if bonds:
        bonded = {design.components[n].id for n in names if n.startswith(('fl_', 'cl_', 'feed_'))}
        table.loc[table.component.isin(bonded) & table['subtract'].astype(bool), 'hfss_wire_bonds'] = True
    return design, names


def identify_ports(L0, Z):
    """Ports follow the alphabetical names of the Z matrix. Checked with Im(Zii)/w and the coupling to FX1 and FX2.
    The TC line is not checked by its coupling: another line can couple more strongly to the TC loop."""
    jj, fl = dict(FX1=0, FX2=1, TC=5), dict(FX1=2, TC=3, FX2=4)
    found = dict(zip(('TC', 'FX1', 'FX2'), (int(i) for i in np.argsort(L0)[-3:])))     # ~10, 200, 220 nH
    own = {d: max(fl.values(), key=lambda q: abs(Z[0, jj[d], q].imag)) for d in ('FX1', 'FX2')}
    if found != jj or any(own[d] != fl[d] for d in own):
        raise RuntimeError(f'Unexpected port order: jj {found}, strongest flux port {own}, '
                           f'Im(Zii)/w = {L0 * 1e9} nH')
    return jj, fl


def analyse(Z, freqs):
    """Return (summary, {'i<-j': M(f) in pH})."""
    w = 2 * np.pi * freqs
    L0 = Z[0].diagonal().imag / w[0]
    jj, fl = identify_ports(L0, Z)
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
    mismatch = abs(L_fl['FX1'] - L_fl['FX2']) / ((L_fl['FX1'] + L_fl['FX2']) / 2) * 100
    failed = []
    if min(L_fl.values()) < 10:
        failed.append('flux-line inductance below 10 pH')
    if mismatch > 10:
        failed.append('FX1 / FX2 mirror flux lines differ by more than 10 %')
    return dict(
        sanity=dict(passed=not failed, failed=failed, fx_flux_line_mismatch_pct=mismatch),
        M_pH=M,
        # a result, not a setup error: another line couples to this loop at least as strongly as its own line
        own_line_not_strongest=[d for d in LOOPS
                                if any(abs(M[f'{d}<-{j}']) >= abs(M[f'{d}<-{d}']) for j in LOOPS if j != d)],
        M_spread_pct={k: float(np.ptp(v) / abs(v[0]) * 100) for k, v in curves.items()},
        I_phi0_mA={d: PHI0 / (abs(M[f'{d}<-{d}']) * 1e-12) * 1e3 for d in LOOPS},
        # flux in loop i / flux in loop j, for a current in line j: the crosstalk when line j sets a given flux in
        # its own loop. Independent of the current that design j needs, so it compares designs with different M.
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
    ap.add_argument('--design', required=True, choices=('REF', 'A', 'B', 'C'))
    ap.add_argument('--tc-port', choices=('rect_jj1', 'rect_jj2'), default='rect_jj1')
    ap.add_argument('--passes', type=int, default=6, help='fixed number of adaptive passes (see the docstring)')
    ap.add_argument('--mesh-um', type=float, default=6.0, help='length-based seed on SEED; 0 = none')
    ap.add_argument('--line-mesh-um', type=float, default=20.0, help='length-based seed on the flux-line traces; 0 = none')
    ap.add_argument('--refine-pct', type=float, default=20.0, help='adaptive refinement per pass')
    ap.add_argument('--stop-mhz', type=float, default=100.0, help='last sweep point (the first is 10 MHz)')
    ap.add_argument('--scope', choices=('flux', 'full'), default='flux')
    ap.add_argument('--bonds', action='store_true')
    ap.add_argument('--npts', type=int, default=10, help='discrete points, 10-100 MHz')
    ap.add_argument('--options', default='{}', help='JSON component overrides, e.g. {"FX1": {"fl_loop_width": "25um"}}')
    ap.add_argument('--label', default='', help='extra run label, e.g. the change made with --options')
    ap.add_argument('--role', default='comparison', help='model_check | comparison | convergence_check | ...')
    ap.add_argument('--dry-run', action='store_true', help='build the model and list its parts; no AEDT, no run folder')
    a = ap.parse_args()

    extra = json.loads(a.options)
    design, names = build_model(a.design, a.bonds, a.scope, extra)
    ports = [(PAD[d], 'bond', 50) for d in LOOPS]
    jj_ports = [(d, a.tc_port if d == 'TC' else 'rect_jj', 50, False) for d in LOOPS]
    opens = ([] if a.scope == 'full' else
             [(d, p) for d in LOOPS for p in ('readout_line', 'charge_line') if p in design.components[d].pins])
    table = design.qgeometry.tables['path']
    n_bond_rows = int(table['hfss_wire_bonds'].astype(bool).sum())
    if a.dry_run:
        print(json.dumps(dict(components=names, ports=ports, jj_ports=jj_ports, opens=opens,
                              bonded_path_rows=n_bond_rows, material=design.chips.main.material), indent=1))
        return

    setup = dict(freq_ghz=0.1, max_delta_s=0.0002, max_passes=a.passes, min_passes=a.passes, min_converged=1,
                 pct_refinement=a.refine_pct, basis_order=1)
    tag = '_'.join(x for x in (a.design, a.label, a.scope, 'bonds' if a.bonds else '', a.tc_port[-3:],
                               f'p{a.passes}') if x)
    run_dir = create_run(
        DESIGN.name, 'flux', f'xtalk_{tag}', entrypoint=__file__,
        inputs=[DESIGN / 'design.json', LAYOUT / 'build.py', LAYOUT / 'placement.json', LAYOUT / 'routes.json',
                LAYOUT / 'flux_designs.json'],
        parameters=dict(
            revision=design.metadata['layout_revision'], flux_design=a.design, option_overrides=extra, label=a.label,
            role=a.role, scope=a.scope, components=names, port_list=ports, jj_to_port=jj_ports,
            open_terminations=opens, array_inductance_nH=ARRAY_NH,
            array_note='FX2 220 nH only labels its port (design value 200 nH); no loop current with open JJ ports',
            substrate=dict(material=design.chips.main.material, eps_r=11.45), setup=setup,
            mesh_seed=dict(devices=dict(length_um=a.mesh_um, objects=SEED),
                           lines=dict(length_um=a.line_mesh_um, objects='trace_* and return_trace_* of fl_*, LPP*')),
            chip='whole 10 x 10 mm chip (box_plus_buffer=False)',
            sweep=dict(type='Discrete', start_ghz=0.01, stop_ghz=a.stop_mhz / 1e3, count=a.npts),
            wire_bonds=dict(used=a.bonds, path_rows=n_bond_rows, threshold='350um') if a.bonds else
            'none: no bond positions are defined for this chip', airbridges='none (user, chat 2026-11-30)'))
    print(f'RUN_FOLDER={run_dir}', flush=True)

    sim = None
    seeded = []
    t0 = time.time()
    try:
        import hfss_dirs
        import save_aedt
        from qiskit_metal.analyses.simulation.scattering_impedance import ScatteringImpedanceSim

        class SeededSim(ScatteringImpedanceSim):
            def _analyze(self):
                objects = set(self.renderer.pinfo.get_all_object_names())
                missing = [n for n in SEED if n not in objects]
                if missing:
                    raise RuntimeError(f'Seed objects not in the model: {missing}; model: {sorted(objects)}')
                if a.mesh_um:
                    self.renderer.modeler.mesh_length('flux_seed', list(SEED), MaxLength=f'{a.mesh_um:g}um')
                    seeded.extend(SEED)
                lines = sorted(n for n in objects if n.startswith(('trace_', 'return_trace_'))
                               and ('_fl_' in n or '_LPP' in n))
                if a.line_mesh_um:
                    self.renderer.modeler.mesh_length('line_seed', lines, MaxLength=f'{a.line_mesh_um:g}um')
                    seeded.extend(lines)
                print('model objects:', sorted(objects), flush=True)
                super()._analyze()

        hfss_dirs.use_d_drive()
        # Short project and design names keep the .aedtresults paths below 260 characters. The project has its own
        # name, because save_aedt finds open projects by name.
        save_aedt.use_project(DESIGN / 'simulation' / 'aedt' / f'{PROJECT}.aedt')
        sim = SeededSim(design, 'hfss')
        for k, v in dict(setup, sweep_setup=Dict(name='Sweep', start_ghz=0.01, stop_ghz=a.stop_mhz / 1e3, count=a.npts,
                                                 step_ghz=None, type='Discrete', save_fields=False)).items():
            sim.setup[k] = v
        sim.renderer._options.update(wb_threshold='350um', wb_offset='0um', wb_size=2)
        sim.run_sim(name=f'X_{run_dir.name[-4:]}', components=names, open_terminations=opens,
                    port_list=ports, jj_to_port=jj_ports, box_plus_buffer=False)

        n = 2 * len(LOOPS)
        freqs, data, _ = sim.renderer.get_params([f'Z{i}{j}' for i in range(1, n + 1) for j in range(1, n + 1)])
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
            tag=tag, flux_design=a.design, option_overrides=extra, role=a.role, scope=a.scope, wire_bonds=a.bonds,
            tc_port=a.tc_port, mesh_seed_um=dict(devices=a.mesh_um, lines=a.line_mesh_um), seeded_objects=seeded,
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
                for message in sim.renderer._pinfo.desktop._desktop.GetMessages(PROJECT, '', 0):
                    print('AEDT:', message, flush=True)
            except Exception as err:
                print('AEDT messages not read:', repr(err), flush=True)
        finish_run(run_dir, status='failed', summary=dict(error=repr(exc)))
        raise
    print(json.dumps({k: summary[k] for k in ('tag', 'sanity', 'M_pH', 'own_line_not_strongest', 'crosstalk_flux_ratio_pct', 'L_fl_pH',
                                              'port_map', 'convergence', 'minutes')}, indent=1), flush=True)


if __name__ == '__main__':
    main()
