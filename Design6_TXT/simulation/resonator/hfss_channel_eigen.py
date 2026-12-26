"""HFSS eigenmode of one loaded Design6 readout channel, compared with the Q3D + CPW-length estimate.

    python -B Design6_TXT/simulation/resonator/hfss_channel_eigen.py --channel Q1 --q3d <purcell_channel_q3d run> [--passes 8]

Rendered: feed line (waveguide) section with 50 Ohm at both ends (C_in is left out by user choice, 2026-12-25), tee, C_p,
filter + hammer + resonator, open extension and the Xmon with its SQUID as lumped Lj. The coupler, the control
lines and the other channel are left out. No PEC straps and no wire bonds: the chip has none
(--ideal-ground adds them as a diagnostic).
Mesh: 10 um on the resonant lines, their gaps, hammer, C_p and claw. One adaptive pass at a time; stops when both
channel modes move < --early-stop-mhz between passes.
    ... --channel Q1 --head-height 20 --passes 4      how much J is left when the hammer is nearly removed
    ... --channel Q1 --resume <earlier run of this script> --passes 7     adds passes to that run's saved mesh
"""
from contextlib import chdir
from pathlib import Path
import argparse
import json
import re
import sys
import time
import traceback

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / 'code' / 'general'), str(ROOT / 'code' / 'resonator'), str(ROOT / 'Design6_TXT' / 'layout')]
import design6_layout as L  # noqa: E402
import purcell_resonator_pair_sim as S  # noqa: E402
from qiskit_metal import Dict  # noqa: E402
from run_record import create_run, finish_run  # noqa: E402


def without_cin(load=L.purcell_resonator_pair_config):
    cfg = load()
    cfg['cin']['enabled'] = False
    return cfg


L.purcell_resonator_pair_config = without_cin      # simulation only: the layout keeps its C_in; estimates here use a matched feed


def fixture(q):
    d = L.build_design(control_lines=False, coupler=dict(flux_as_ground='True'), marks=False)
    d.qgeometry.tables['path']['hfss_wire_bonds'] = False
    own = [q] + [f'{p}_{q}' for p in ('n0', 'stub_p', 'cp', 'purcell_resonator_pair', 'res_open')]
    if q == 'Q1':
        return d, ['feed_in', 'feed_mid'] + own, [('feed_in', 'start', 50), ('feed_mid', 'end', 50)]
    return d, ['feed_mid', 'feed_out'] + own, [('feed_mid', 'start', 50), ('feed_out', 'start', 50)]


def rings(g):
    for p in getattr(g, 'geoms', [g]):
        if p.geom_type == 'Polygon':
            yield list(p.exterior.coords)[:-1]


def local_mesh(r, d, q):
    names = {c.id: n for n, c in d.components.items()}
    own = {f'{p}_{q}' for p in ('cp', 'purcell_resonator_pair', 'res_open')}
    objs, k = [], 0
    for kind in ('path', 'poly'):
        for row in d.qgeometry.tables[kind].itertuples():
            n = names[int(row.component)]
            if n not in own and not (n == q and 'readout_connector' in row.name):
                continue
            if not row.subtract:
                objs.append(f'{row.name}_{n}')
                continue
            g = row.geometry.buffer(row.width / 2, cap_style=2, join_style=2) if kind == 'path' else row.geometry
            for ring in rings(g.simplify(0.0005)):
                k += 1
                objs.append(str(r.modeler.draw_polyline([[f'{x:.6f}mm', f'{y:.6f}mm', '0mm'] for x, y in ring],
                                                        closed=True, nonmodel=True, name=f'lm_{k}')))
    r.modeler.mesh_length('local_mesh', objs, MaxLength=S.MESH)
    return len(objs)


def read_pass(folder, n):
    """Modes (f + i f'') and element count of adaptive pass n, from the AEDT result files."""
    modes = []
    for f in sorted(folder.glob('*_SOL*_M*_V*.sd')):
        t = f.read_text(encoding='utf-8', errors='replace')
        m = re.search(r'AdaptivePass=(\d+)', t)
        v = re.search(r'Modes\(([^)]*)\)', t)
        if m and int(m.group(1)) == n and v and v.group(1).strip():
            x = [float(a) for a in v.group(1).split(',')]
            modes = [complex(x[i], abs(x[i + 1])) / 1e9 for i in range(0, len(x), 2)]
    el = None
    for f in folder.glob('*.EMConvData'):
        for p, v in re.findall(r'PassNo=(\d+)\s*Intrinsics=\S*\s*SolvedElements\((\d+)', f.read_text(encoding='utf-8', errors='replace')):
            el = int(v) if int(p) == n else el
    return modes, el


CFG = dict(n_modes=4, max_delta_f=0.01, max_passes=1, min_passes=1, min_converged=1, pct_refinement=20, basis_order=1)


def set_passes(module, name, f0, p):
    module.EditSetup(name, [
        'NAME:' + name, 'MinimumFrequency:=', f"{f0 - 0.35}GHz", 'NumModes:=', CFG['n_modes'],
        'MaxDeltaFreq:=', 0.01, 'ConvergeOnRealFreq:=', True, 'MaximumPasses:=', p, 'MinimumPasses:=', 1,
        'MinimumConvergedPasses:=', 1, 'PercentRefinement:=', 20, 'IsEnabled:=', True, 'BasisOrder:=', 1])


def record(folder, hist, res, p, f0, t0, nm=None):
    """Append adaptive pass p to hist and to raw/pass_history.json."""
    z, el = read_pass(res, p)
    if not z:
        raise RuntimeError(f'pass {p}: no modes in {res}')
    near = sorted([v for v in z if abs(v.real - f0) < 0.3 and v.real / (2 * v.imag + 1e-12) > 10],
                  key=lambda v: abs(v.real - f0))[:2]
    near.sort(key=lambda v: v.real)
    rec = dict(pass_no=p, minutes=(time.time() - t0) / 60, elements=el, mesh_objects=nm,
               all_modes=[[v.real, v.imag] for v in z], modes=[[v.real, v.imag] for v in near])
    if len(near) == 2:
        rec.update(S.invert(*near))
        if hist and len(hist[-1]['modes']) == 2:
            rec['move_MHz'] = max(abs(a[0] - b[0]) for a, b in zip(rec['modes'], hist[-1]['modes'])) * 1e3
    hist.append(rec)
    S.write(folder / 'raw' / 'pass_history.json', hist)
    print('PASS ' + json.dumps({k: v for k, v in rec.items() if k not in ('all_modes', 'mesh_objects')}), flush=True)
    return rec


def first_run(run):
    """The run that built the AEDT design, following a chain of --resume runs."""
    p = json.loads((run / 'run.json').read_text(encoding='utf-8'))['parameters'].get('resumed_from')
    return first_run(Path(p)) if p else run


def resume(folder, parent, q, f0, passes, stop, results_root):
    """More adaptive passes on the saved mesh of an earlier run; same setup, only MaximumPasses goes up."""
    import save_aedt
    hist = json.loads((parent / 'raw' / 'pass_history.json').read_text(encoding='utf-8'))
    proj = save_aedt._desktop().get_active_project()._project
    dsn = proj.SetActiveDesign(f'E{q}_{first_run(parent).name[-8:]}_hfss')
    module = dsn.GetModule('AnalysisSetup')
    name = list(module.GetSetups())[0]
    for p in range(hist[-1]['pass_no'] + 1, passes + 1):
        set_passes(module, name, f0, p)
        t0 = time.time()
        dsn.Analyze(name)
        rec = record(folder, hist, results_root / f'{dsn.GetName().split(";")[-1]}.results', p, f0, t0)
        if rec['elements'] is None or rec['elements'] <= hist[-2]['elements']:
            raise RuntimeError(f'pass {p} did not refine the saved mesh: {rec["elements"]} elements')
        proj.Save()
        if rec.get('move_MHz', 1e9) < stop:
            break
    return hist


def solve(folder, d, comps, ports, q, f0, passes, stop, results_root, ideal_ground=None):
    from qiskit_metal.analyses.simulation.eigenmode import EigenmodeSim
    hist = []
    cfg = dict(CFG, min_freq_ghz=f0 - 0.35)

    class Eig(EigenmodeSim):
        def _analyze(self):
            r = self.renderer
            if ideal_ground:                        # diagnostic only: the chip has no straps and no bonds
                n = (len(S.draw_straps(r, d, comps)) if ideal_ground != 'lines' else 0,
                     S.draw_prr_wirebonds(r, d, comps) if ideal_ground != 'hammer' else None)
                S.write(folder / 'raw' / 'ideal_ground.json', dict(straps=n[0], bonds=n[1]))
                print('IDEAL_GROUND', n, flush=True)
            nm = local_mesh(r, d, q)
            name = self.sim_setup_name = r.initialize_eigenmode(**self.setup)
            res = results_root / f'{r.pinfo.design.name}.results'
            for p in range(1, passes + 1):
                if p > 1:
                    set_passes(r.pinfo.design._setup_module, name, f0, p)
                t0 = time.time()
                r.analyze_setup(name)
                rec = record(folder, hist, res, p, f0, t0, nm)
                if rec.get('move_MHz', 1e9) < stop and p >= 3:
                    break
    e = Eig(d, 'hfss')
    for k, v in dict(cfg, vars=Dict()).items():
        e.setup[k] = v
    with chdir(folder / 'raw'):
        e.run(name=f'E{q}_{folder.name[-8:]}', components=comps, open_terminations=[(q, 'flux_bias_line')], port_list=ports)
    e.renderer.pinfo.project._project.Save()
    return hist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--channel', choices=['Q1', 'Q2'], required=True)
    ap.add_argument('--q3d', type=Path)
    ap.add_argument('--passes', type=int, default=8)
    ap.add_argument('--early-stop-mhz', type=float, default=3.0)
    ap.add_argument('--head-height', type=float, help='diagnostic: hammer head height in um, line lengths unchanged')
    ap.add_argument('--ideal-ground', choices=['all', 'hammer', 'lines'],
                    help='diagnostic: PEC straps at the hammer and tees, bonds along the lines, or both')
    ap.add_argument('--resume', type=Path, help='earlier run of this script: continue its adaptive passes')
    ap.add_argument('--build-only', action='store_true')
    a = ap.parse_args()
    if a.head_height:                                   # diagnostic: metal only, so loads and line lengths stay as designed
        load = L.purcell_resonator_pair_config

        def short_head():
            c = load()
            c['hammer']['head_height_um'] = a.head_height
            return c
        L.purcell_resonator_pair_config = short_head
    q, cfg = a.channel, L.purcell_resonator_pair_config()
    if a.resume:
        old = json.loads((a.resume / 'run.json').read_text(encoding='utf-8'))['parameters']
        geo = [{k: v for k, v in c.items() if k != 'cin'} for c in (old['config'], json.loads(json.dumps(cfg)))]
        if old['channel'] != q or old['config']['cin']['enabled'] or geo[0] != geo[1]:      # C_in is not in the fixture
            raise SystemExit('--resume: channel or geometry differs from the current parameters')
    d, comps, ports = fixture(q)
    est = L.purcell_resonator_pair_lengths(cfg)[q]
    f0 = est['f_target_GHz']
    if a.build_only:
        t = d.qgeometry.tables
        ids = {d.components[c].id for c in comps}
        print(q, comps, ports, 'junctions', t['junction'][t['junction'].component.isin(ids)][['name', 'hfss_inductance']].values.tolist(), 'f0', f0)
        return
    folder = create_run('Design6_TXT', 'resonator', f'hfss_channel_eigen_{q}', entrypoint=__file__,
                        inputs=[ROOT / 'Design6_TXT/parameters/readout_purcell_resonator_pair.json'],
                        upstream=[str(x.resolve()) for x in (a.q3d, a.resume) if x],
                        parameters=dict(channel=q, components=comps, ports=ports, passes=a.passes, stop_MHz=a.early_stop_mhz,
                                        estimate=est, resumed_from=str(a.resume.resolve()) if a.resume else None, ideal_ground=a.ideal_ground, head_height_override=a.head_height,
                                        straps='see raw/ideal_ground.json' if a.ideal_ground else 0, wire_bonds=a.ideal_ground in ('all', 'lines'), config=cfg))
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
        root = pr.with_suffix('.aedtresults')
        h = (resume(folder, a.resume.resolve(), q, f0, a.passes, a.early_stop_mhz, root) if a.resume else
             solve(folder, d, comps, ports, q, f0, a.passes, a.early_stop_mhz, root, a.ideal_ground))
        last = h[-1]
        s = dict(channel=q, estimate=est, hfss=last, passes=h,
                 validation='adaptive passes with early stop; see move_MHz per pass')
        if 'f_p_GHz' in last:
            s['difference_MHz'] = dict(f_p=(last['f_p_GHz'] - f0) * 1e3, f_r=(last['f_r_GHz'] - f0) * 1e3)
        print('RESULT ' + json.dumps({k: s[k] for k in ('channel', 'difference_MHz') if k in s}), flush=True)
        finish_run(folder, status='completed', summary=s)
    except Exception:
        (folder / 'error.log').write_text(traceback.format_exc(), encoding='utf-8')
        finish_run(folder, status='failed', summary={'error': traceback.format_exc()})
        raise


if __name__ == '__main__':
    main()
