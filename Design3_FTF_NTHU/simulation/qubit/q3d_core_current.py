# -*- coding: utf-8 -*-
r"""Core Q3D (FX1, TC, FX2) of the current Design3 layout (layout/build.py, placement_tsri.json), saved as a new run.

Local fixture: variant 'process' (flux lines drawn as ground), no routes, open readout and charge pins, 0.2 mm ground
margin set by the renderer. The readout pads carry no resonator, so readout frequencies are not part of this run.
Every pass is saved; the last-pass change of E_C and J is the convergence evidence.

Usage (qmetal env, repository root):
    python -X utf8 -B Design3_FTF_NTHU/simulation/qubit/q3d_core_current.py [--passes 12] [--percent-error 0.5]
"""
import argparse
import json
from pathlib import Path
import sys
import tempfile
import time
import traceback
import warnings

warnings.filterwarnings('ignore')
ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'code' / 'general' / 'project_paths.py').is_file())
sys.path.insert(0, str(ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)
DESIGN = project_paths.design_dir(__file__)
LAYOUT = DESIGN / 'layout'
sys.path[:0] = [str(LAYOUT), str(ROOT / 'code' / 'aedt'), str(ROOT / 'code' / 'qubit')]

import pandas as pd

import build as d3_build
import cap_matrix
from run_record import create_run, finish_run

COMPONENTS = ['FX1', 'TC', 'FX2']
NODES = cap_matrix.DEFAULT_NODES[:5]


def build():
    with tempfile.TemporaryDirectory() as tmp:
        no_routes = Path(tmp) / 'routes.json'
        no_routes.write_text('{"routes": {}}', encoding='utf-8')
        return d3_build.build_design(
            'process', placement_path=LAYOUT / 'placement_tsri.json', routes_path=no_routes,
            overrides={'components': {'TSRI_A12': {'ground_opening': 'False', 'include_marks': 'False'},
                                      'TC': {'flux_as_ground': 'True'}}})


def brief(cmat):
    out = cap_matrix.analyse(cmat, nodes=NODES, verbose=False)
    out['C_sigma [fF]'] = cap_matrix.total_capacitances(cmat, NODES)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--passes', type=int, default=12)
    ap.add_argument('--percent-error', type=float, default=0.5)
    ap.add_argument('--dry-run', action='store_true', help='build only, print the pins and polygons')
    a = ap.parse_args()
    design = build()
    opens = [(c, p) for c in COMPONENTS for p in ('readout_line', 'charge_line') if p in design.components[c].pins]
    if a.dry_run:
        t = design.qgeometry.tables['poly']
        names = {c.id: n for n, c in design.components.items()}
        print(opens, design.chips.main.material)
        print([(names[r.component], r.name, bool(r.subtract)) for r in t.itertuples() if names[r.component] in COMPONENTS])
        return
    setup = dict(max_passes=a.passes, min_passes=2, percent_error=a.percent_error, freq_ghz=5.0,
                 solution_order='Medium', auto_increase_solution_order=False)
    folder = create_run(DESIGN.name, 'qubit', 'q3d_core_r17', entrypoint=__file__,
                        inputs=[DESIGN / 'design.json', LAYOUT / 'build.py', LAYOUT / 'placement_tsri.json'],
                        parameters=dict(revision=design.metadata['layout_revision'], eps_r=11.45, components=COMPONENTS,
                                        chip_material=design.chips.main.material, open_terminations=opens, Q3D=setup,
                                        routes='not built (local fixture)', wire_bonds='none (no CPW routes)'))
    print(f'RUN_FOLDER={folder}', flush=True)
    try:
        import hfss_dirs
        import save_aedt
        from ground_nets import join_squid_grounds
        from qiskit_metal.analyses.quantization import LOManalysis
        hfss_dirs.use_d_drive()
        save_aedt.use_project(DESIGN / 'simulation' / 'aedt' / 'D3F.aedt')
        lom = LOManalysis(design, 'q3d')
        lom.sim.setup.update(setup)
        join_squid_grounds(lom.sim.renderer)
        t0 = time.time()
        lom.sim.run(name=f'Q_{folder.name[-4:]}', components=COMPONENTS, open_terminations=opens)
        cmat = lom.sim.capacitance_matrix
        cmat.to_csv(folder / 'raw' / 'cmat_fF.csv')
        passes = {}
        for k, m in lom.sim.capacitance_all_passes.items():
            f = pd.DataFrame(m, index=cmat.index, columns=cmat.columns) * 1e15      # farad -> fF
            f.to_csv(folder / 'raw' / f'pass_{k}_fF.csv')
            try:
                passes[int(k)] = brief(f)
            except Exception as err:
                passes[int(k)] = dict(error=repr(err)[:200])
        conv, _ = lom.sim.renderer.pinfo.setup.get_convergence()
        conv.to_csv(folder / 'raw' / 'convergence.csv')
        final, ks = brief(cmat), sorted(k for k in passes if 'error' not in passes[k])
        change = {}
        if len(ks) > 1:
            x, y = passes[ks[-1]], passes[ks[-2]]
            change = {n: 100 * (x[n] / y[n] - 1) for n in x if not isinstance(x[n], dict)}
        summary = dict(final=final, last_pass_change_pct=change, by_pass=passes, nets=list(map(str, cmat.index)),
                       last_convergence_row={str(k): str(v) for k, v in conv.iloc[-1].items()},
                       solver_converged=lom.sim.is_converged, minutes=round((time.time() - t0) / 60, 1))
        lom.sim.renderer.pinfo.project._project.Save()
        finish_run(folder, status='completed', summary=summary)
        print(json.dumps({k: v for k, v in summary.items() if k != 'by_pass'}, indent=1, default=str))
        print(cmat.round(3).to_string())
    except Exception:
        finish_run(folder, status='failed', summary=dict(error=traceback.format_exc()))
        raise


if __name__ == '__main__':
    main()
