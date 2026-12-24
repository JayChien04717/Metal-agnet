# -*- coding: utf-8 -*-
r"""Q3D of the Design3 readout line (feedline, both tees, both resonators) for the feed coupling C_c and kappa.

Qubits are not rendered; resonator qubit ends and feed ends are open. No wire bonds. Every pass is saved.
--space / --lengths override the tees (ground strip, coupling lengths); without them the drawn layout is used (4 um since r18;
the r17 tees are --space 3 --lengths 0.891 0.85 --pos -0.975 1.016).

Usage (qmetal env, repository root):
    python -X utf8 -B Design3_FTF_NTHU/simulation/resonator/q3d_feed_coupling.py [--space 4 --lengths 0.998 0.952 --pos -1.0285 1.067]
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
from run_record import create_run, finish_run

COMPONENTS = ['feed_in', 'tee_FX1', 'feed_FX1_FX2', 'tee_FX2', 'feed_out', 'res_FX1', 'res_FX2']


def build(a):
    tees = {}
    if a.space:
        tees = {f'tee_{q}': dict(coupling_space=f'{a.space}um', coupling_length=f'{l}mm', pos_x=f'{x}mm')
                for q, l, x in zip(('FX1', 'FX2'), a.lengths, a.pos)}
    return d3_build.build_design('sim', placement_path=LAYOUT / 'placement_tsri.json',
                                 routes_path=LAYOUT / 'routes_tsri.json', overrides={'components': tees})


def brief(cmat):
    feed = next(n for n in cmat.index if 'prime_cpw' in n or 'feed' in n)
    return {f'Cc_{q} [fF]': -float(cmat.loc[next(n for n in cmat.index if q in n and n != feed and 'ground' not in n), feed])
            for q in ('FX1', 'FX2')}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--passes', type=int, default=12)
    ap.add_argument('--percent-error', type=float, default=0.5)
    ap.add_argument('--dry-run', action='store_true', help='build only, print the pins and polygons')
    ap.add_argument('--space', type=float)
    ap.add_argument('--lengths', nargs=2, type=float)
    ap.add_argument('--pos', nargs=2, type=float)
    a = ap.parse_args()
    design = build(a)
    opens = [('feed_in', 'start'), ('feed_out', 'end'), ('res_FX1', 'end'), ('res_FX2', 'end')]
    if a.dry_run:
        t = design.qgeometry.tables['poly']
        names = {c.id: n for n, c in design.components.items()}
        print(opens, design.chips.main.material)
        print(design.metadata['route_lengths'], design.metadata.get('keepout_check', {}).get('worst_um'))
        return
    setup = dict(max_passes=a.passes, min_passes=2, percent_error=a.percent_error, freq_ghz=5.0,
                 solution_order='Medium', auto_increase_solution_order=False)
    folder = create_run(DESIGN.name, 'resonator', f'q3d_feed_g{a.space or 4:g}', entrypoint=__file__,
                        inputs=[DESIGN / 'design.json', LAYOUT / 'build.py', LAYOUT / 'placement_tsri.json', LAYOUT / 'routes_tsri.json'],
                        parameters=dict(revision=design.metadata['layout_revision'], eps_r=11.45, components=COMPONENTS,
                                        chip_material=design.chips.main.material, open_terminations=opens, Q3D=setup,
                                        tees=vars(a), wire_bonds='none'))
    print(f'RUN_FOLDER={folder}', flush=True)
    try:
        import hfss_dirs
        import save_aedt
        from qiskit_metal.analyses.quantization import LOManalysis
        hfss_dirs.use_d_drive()
        save_aedt.use_project(DESIGN / 'simulation' / 'aedt' / 'D3F.aedt')
        lom = LOManalysis(design, 'q3d')
        lom.sim.setup.update(setup)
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
