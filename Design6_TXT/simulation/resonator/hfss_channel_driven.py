"""Driven HFSS S21 of one loaded Design6 readout channel: check of J and kappa_p from the eigenmode.

    python -B Design6_TXT/simulation/resonator/hfss_channel_driven.py --channel Q1 --eigen <hfss_channel_eigen run>

Same fixture and 10 um mesh as hfss_channel_eigen.py (qubit and feed included, C_in left out, no straps, no bonds), with
50 Ohm ports at both feed ends. One Fast wide sweep after each entry of --passes on the same, further refined mesh, so
the pass dependence is visible. The absolute frequency of a driven run is not converged (skill/em_simulation.md);
f_p and f_r stay with the eigenmode.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import traceback

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hfss_channel_eigen as E  # noqa: E402  (its configuration already leaves C_in out)

S, L, ROOT = E.S, E.L, E.ROOT
BAND, STEP = 0.4, 0.0005        # sweep half width and step (GHz)


def analyse(folder, tag, f0):
    f, s = S.load_s(folder / 'raw' / f'S_{tag}.csv')
    r = S.s21_channel(f, s, (f0 - 0.2, f0 + 0.15))
    r.pop('f'), r.pop('s'), r.pop('fit')
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--channel', choices=['Q1', 'Q2'], required=True)
    ap.add_argument('--eigen', type=Path, required=True)
    ap.add_argument('--passes', type=int, nargs='+', default=[4, 6])
    a = ap.parse_args()
    q, cfg = a.channel, L.purcell_resonator_pair_config()
    d, comps, ports = E.fixture(q)
    f0 = L.purcell_resonator_pair_lengths(cfg)[q]['f_target_GHz']
    folder = E.create_run('Design6_TXT', 'resonator', f'hfss_channel_driven_{q}', entrypoint=__file__,
                          inputs=[ROOT / 'Design6_TXT/parameters/readout_purcell_resonator_pair.json'],
                          upstream=[str(a.eigen.resolve())],
                          parameters=dict(channel=q, components=comps, ports=ports, passes=a.passes, mesh='10 um, as hfss_channel_eigen',
                                          sweep_GHz=[f0 - BAND, f0 + BAND], step_GHz=STEP, straps=0, wire_bonds=False, config=cfg))
    print('RUN_FOLDER=' + str(folder), flush=True)
    try:
        import hfss_dirs
        import save_aedt
        hfss_dirs.use_d_drive()
        pr = Path(save_aedt.project_file(ROOT / 'Design6_TXT' / 'simulation'))
        save_aedt.use_project(pr)
        rec = json.loads((folder / 'run.json').read_text(encoding='utf-8'))
        rec['geometry_revision'] = cfg['revision']
        S.write(folder / 'run.json', rec)
        kept = {}

        def mesh(renderer, design, _):
            kept['r'] = renderer
            return range(E.local_mesh(renderer, design, q))
        S.draw_straps = lambda *_: []           # the chip has none
        S.mesh_all = mesh
        out = {}
        raw = S.run_driven(folder, d, comps, ports, [(q, 'flux_bias_line')], f0, (f0 - BAND, f0 + BAND),
                           passes=a.passes[0], wide_step_ghz=STEP)
        (folder / 'raw' / 'S_wide.csv').rename(folder / 'raw' / f'S_pass{a.passes[0]}.csv')
        r = kept['r']
        for n in a.passes:
            t0 = time.time()
            if n != a.passes[0]:
                r.pinfo.design._setup_module.EditSetup('Setup', [
                    'NAME:Setup', 'Frequency:=', f'{f0}GHz', 'MaxDeltaS:=', 0.001, 'MaximumPasses:=', n, 'MinimumPasses:=', 1,
                    'MinimumConvergedPasses:=', 1, 'PercentRefinement:=', 20, 'IsEnabled:=', True, 'BasisOrder:=', 1])
                r.analyze_sweep('Wide', 'Setup')
                _, _, sp = r.get_params(['S11', 'S21'])
                sp.to_csv(S.long_path(folder / 'raw' / f'S_pass{n}.csv'))
                r.pinfo.project._project.Save()
            conv = r.pinfo.setup.get_convergence()[0]
            conv.to_csv(S.long_path(folder / 'raw' / f'convergence_pass{n}.csv'))
            try:
                fit = analyse(folder, f'pass{n}', f0)
            except Exception as exc:            # keep the raw sweep and go on; fit again offline
                fit = dict(error=str(exc))
            out[f'pass{n}'] = dict(fit=fit, passes_done=int(len(conv)), last_delta_s=float(conv.iloc[-1, -1]),
                                   minutes=raw['minutes'] if n == a.passes[0] else (time.time() - t0) / 60)
            print('SWEEP ' + json.dumps({f'pass{n}': out[f'pass{n}']}), flush=True)
        E.finish_run(folder, status='completed', summary=dict(channel=q, results=out, eigenmode=str(a.eigen)))
    except Exception:
        (folder / 'error.log').write_text(traceback.format_exc(), encoding='utf-8')
        E.finish_run(folder, status='failed', summary={'error': traceback.format_exc()})
        raise


if __name__ == '__main__':
    main()
