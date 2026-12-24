# -*- coding: utf-8 -*-
r"""Full-mask Q3D of the current Design2 geometry (r12 / r13: FluxoniumDelftDolan, TC flux offset 3.5 um, SQUID tail 7 um).

Same net mapping as run_q3d.py / simulation/general/analyse.py, but with eps_r 11.45 and a recorded run folder.
Standard wafer launch pads and the ground cheese are not in this model.

Usage (qmetal env, repository root):
    python -X utf8 -B Design2_FTF_Andersen/simulation/qubit/q3d_full_current.py [--passes 8]
"""
import argparse
import json
from pathlib import Path
import sys
import time
import traceback
import warnings

warnings.filterwarnings('ignore')
ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'code' / 'general' / 'project_paths.py').is_file())
sys.path.insert(0, str(ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)
DESIGN = project_paths.design_dir(__file__)
sys.path[:0] = [str(DESIGN / 'layout'), str(ROOT / 'code' / 'aedt'), str(ROOT / 'code' / 'qubit')]

import pandas as pd

import cap_matrix
from layout3_full import build_design
from run_record import create_run, finish_run

SOURCE = DESIGN / 'gds' / 'previous' / 'layout3 ftf.gds'
GEOMETRY = dict(tc_flux_offset_um=3.5, squid_ground_tail_um=7)
NETS = ('fx_left_bottom', 'fx_left_top', 'transmon', 'fx_right_top', 'fx_right_bottom')


def brief(cmat):
    nodes = [cap_matrix.find_node(cmat, 'metal_' + n) for n in NETS]
    out = cap_matrix.analyse(cmat, nodes=nodes, verbose=False)
    out['C_sigma [fF]'] = cap_matrix.total_capacitances(cmat, nodes)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--passes', type=int, default=8)
    ap.add_argument('--percent-error', type=float, default=0.5)
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--coupling', nargs=2, type=float, metavar=('STRIP', 'EXTENSION'),
                    help='feed-resonator ground strip and coupling-leg extension [um] (r14)')
    a = ap.parse_args()
    if a.coupling:
        GEOMETRY.update(coupling_strip_um=a.coupling[0], coupling_extension_um=a.coupling[1])
    design = build_design(SOURCE, **GEOMETRY)
    design.chips.main.material = 'silicon_eps11p45'
    if a.dry_run:
        print(list(design.components), design.chips.main.material)
        return
    setup = dict(max_passes=a.passes, min_passes=2, percent_error=a.percent_error, freq_ghz=6.0,
                 solution_order='Medium', auto_increase_solution_order=False)
    folder = create_run(DESIGN.name, 'qubit', 'q3d_full_r14' if a.coupling else 'q3d_full_r13', entrypoint=__file__,
                        inputs=[DESIGN / 'design.json', SOURCE],
                        parameters=dict(geometry=GEOMETRY, eps_r=11.45, Q3D=setup, wire_bonds='none',
                                        scope='full 10 x 10 mm metal without cheese and wafer launch pads'))
    print(f'RUN_FOLDER={folder}', flush=True)
    try:
        import hfss_dirs
        import save_aedt
        from qiskit_metal.analyses.quantization import LOManalysis
        hfss_dirs.use_d_drive()
        save_aedt.use_project(DESIGN / 'simulation' / 'aedt' / 'D2_r13.aedt')
        sim = LOManalysis(design, 'q3d').sim
        sim.setup.update(setup)
        t0 = time.time()
        sim.run(name=f'Q_{folder.name[-4:]}', open_terminations=[], box_plus_buffer=False)
        cmat = sim.capacitance_matrix
        cmat.to_csv(folder / 'raw' / 'cmat_fF.csv')
        passes = {}
        for k, m in sim.capacitance_all_passes.items():
            f = pd.DataFrame(m, index=cmat.index, columns=cmat.columns) * 1e15      # farad -> fF
            f.to_csv(folder / 'raw' / f'pass_{k}_fF.csv')
            try:
                passes[int(k)] = brief(f)
            except Exception as err:
                passes[int(k)] = dict(error=repr(err)[:200])
        conv, _ = sim.renderer.pinfo.setup.get_convergence()
        conv.to_csv(folder / 'raw' / 'convergence.csv')
        ks = sorted(k for k in passes if 'error' not in passes[k])
        change = {}
        if len(ks) > 1:
            x, y = passes[ks[-1]], passes[ks[-2]]
            change = {n: 100 * (x[n] / y[n] - 1) for n in x if not isinstance(x[n], dict)}
        summary = dict(final=brief(cmat), last_pass_change_pct=change, by_pass=passes, nets=list(map(str, cmat.index)),
                       last_convergence_row={str(k): str(v) for k, v in conv.iloc[-1].items()},
                       solver_converged=sim.is_converged, minutes=round((time.time() - t0) / 60, 1))
        sim.renderer.pinfo.project._project.Save()
        finish_run(folder, status='completed', summary=summary)
        print(json.dumps({k: v for k, v in summary.items() if k != 'by_pass'}, indent=1, default=str))
    except Exception:
        finish_run(folder, status='failed', summary=dict(error=traceback.format_exc()))
        raise


if __name__ == '__main__':
    main()
