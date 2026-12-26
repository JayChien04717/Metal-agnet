"""Q3D loads of the drawn Design6 readout channel (hammer with a ground strip), eps_r 11.45.

    python -B Design6_TXT/simulation/resonator/purcell_channel_q3d.py [--cases cp,claw,line1,line2,channel,no_hammer] [--passes 10]

No two-straight-lines hammer coupon is used (user rule 2026-11-26). Cases:
  channel    the real purcell_resonator_pair_Q1 as routed (short ends rendered open): C_j = filter-resonator mutual
  no_hammer  the same channel with both arms, heads and the pocket removed (ground restored)
             head_excess = C_ground(channel) - C_ground(no_hammer) - C' * line_spacing / 2, once per line
  cp, claw   enclosing cap; Q1 readout claw with the cross floating
  line1/2    one straight CPW, 1 and 2 mm: C' = C(2 mm) - C(1 mm)
"""
from pathlib import Path
import argparse
import json
import sys
import traceback

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / 'code' / 'general'), str(ROOT / 'code' / 'resonator'), str(ROOT / 'Design6_TXT' / 'layout'),
                str(Path(__file__).resolve().parent)]
import numpy as np  # noqa: E402
from shapely.geometry import box  # noqa: E402
from qiskit_metal import draw, Dict  # noqa: E402
from qiskit_metal.qlibrary.core import QComponent  # noqa: E402
import design6_layout as L  # noqa: E402
import purcell_resonator_pair_sim as S  # noqa: E402
import purcell_resonator_pair_validate as V  # noqa: E402
from run_record import create_run, finish_run  # noqa: E402

NAME = 'purcell_resonator_pair_Q1'


class OneLine(QComponent):
    default_options = Dict(length='1mm', trace_width='16um', trace_gap='9um')

    def make(self):
        p = self.p
        h = p.length / 2
        self.add_qgeometry('poly', {'line': draw.LineString([(0, -h), (0, h)]).buffer(p.trace_width / 2, cap_style=2)})
        self.add_qgeometry('poly', {'cut': draw.LineString([(0, -h - p.trace_gap), (0, h + p.trace_gap)]).buffer(
            p.trace_width / 2 + p.trace_gap, cap_style=2)}, subtract=True)


def channel(hammer=True):
    d = L.build_design(jj_metal=False, landing_pads=False, control_lines=False, marks=False,
                       coupler=dict(flux_as_ground='True'))
    c = d.components[NAME]
    c.options.short_ends = 'open'
    c.rebuild()
    if not hammer:
        ch = d.metadata['channels']['Q1']
        a, b = sorted((ch['jf_x'], ch['jr_x']))
        y, w, g = ch['y_tap'], c.p.trace_width / 2, c.p.trace_width / 2 + c.p.trace_gap
        t = d.qgeometry.tables['poly']
        for i, r in t[t.component == c.id].iterrows():
            if r['name'] in ('filter_tee', 'resonator_tee', 'tee_cut'):
                e = g if r['subtract'] else w
                t.at[i, 'geometry'] = r['geometry'].difference(box(a + e, y - .3, b - e, y + .3))
        assert t[t.component == c.id].geometry.is_valid.all()
    return d, [NAME], [(NAME, 'cp'), (NAME, 'qubit')], ('filter_open', 'resonator_open')


def line(mm):
    d = V.small_design(1.5, mm + 1)
    OneLine(d, 'one', options=dict(length=f'{mm}mm'))
    return d, ['one'], [], ('line',)


def cases(names):
    out = {}
    for n in names:
        if n in ('channel', 'no_hammer'):
            out[n] = channel(n == 'channel')
        elif n in ('line1', 'line2'):
            out[n] = line(int(n[-1]))
    if {'cp', 'claw'} & set(names):
        old = V.q3d_cases(L.purcell_resonator_pair_config())       # builds geometry only; coupon cases are not solved
        out.update({k: old[k] for k in ('cp', 'claw') if k in names})
    return out


def derive(r, cfg):
    out = V.derive({k: r[k] for k in ('cp', 'claw') if k in r}, cfg)
    cl = r['line2']['maxwell_fF'][0][0] - r['line1']['maxwell_fF'][0][0] if 'line1' in r and 'line2' in r else None
    out['c_line_q3d_fF_per_mm'] = cl
    if 'channel' in r and 'no_hammer' in r:
        out.update(cj=r['channel']['mutual_fF'] - r['no_hammer']['mutual_fF'], parallel_mutual=r['no_hammer']['mutual_fF'])
        side = {k: r['channel']['ground_fF'][k] - r['no_hammer']['ground_fF'][k] for k in ('filter_open', 'resonator_open')}
        from purcell_readout_model import line as cpw_line
        c = cl or cpw_line(cfg['cpw']['model_preset'])['c_line']
        ex = {k: v - c * cfg['module']['line_spacing_um'] / 2000 for k, v in side.items()}
        out.update(head_excess=float(np.mean(list(ex.values()))), head_excess_sides=ex, hammer_ground_total=side)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cases', default='cp,claw,line1,line2,channel,no_hammer')
    ap.add_argument('--passes', type=int, default=10)
    ap.add_argument('--mesh-um', type=float, default=10)
    ap.add_argument('--reuse', type=Path, help='earlier run folder: take its finished cases (raw/<case>/caps.json)')
    ap.add_argument('--build-only', action='store_true')
    a = ap.parse_args()
    names = a.cases.split(',')
    cfg = L.purcell_resonator_pair_config()
    todo = cases(names)
    if a.build_only:
        for k, v in todo.items():
            t = v[0].qgeometry.tables['poly']
            print(k, v[1:], v[0].chips.main.material, round(float(t.geometry.area.sum()), 5))
        return
    folder = create_run('Design6_TXT', 'resonator', 'purcell_channel_q3d', entrypoint=__file__,
                        upstream=[str(a.reuse.resolve())] if a.reuse else [],
                        inputs=[ROOT / 'Design6_TXT/parameters/readout_purcell_resonator_pair.json'],
                        parameters=dict(cases=names, max_passes=a.passes, mesh_um=a.mesh_um, config=cfg))
    print('RUN_FOLDER=' + str(folder), flush=True)
    try:
        import hfss_dirs
        import save_aedt
        hfss_dirs.use_d_drive()
        save_aedt.use_project(save_aedt.project_file(ROOT / 'Design6_TXT' / 'simulation'))
        rec = json.loads((folder / 'run.json').read_text(encoding='utf-8'))
        rec['geometry_revision'] = cfg['revision']
        rec['environment']['solver_version'] = save_aedt._desktop().get_version()
        S.write(folder / 'run.json', rec)
        res = {f.parent.name: json.loads(f.read_text(encoding='utf-8')) for f in a.reuse.glob('raw/*/caps.json')} if a.reuse else {}
        res |= {k: S.q3d_case(k, *todo[k], folder, folder.name[-8:], max_passes=a.passes, mesh_um=a.mesh_um) for k in names}
        summary = dict(results=res, derived=derive(res, cfg), validation='fixed pass budget; last-pass change per case')
        print('DERIVED ' + json.dumps(summary['derived'], default=float), flush=True)
        finish_run(folder, status='completed', summary=summary)
    except Exception:
        (folder / 'error.log').write_text(traceback.format_exc(), encoding='utf-8')
        finish_run(folder, status='failed', summary={'error': traceback.format_exc()})
        raise


if __name__ == '__main__':
    main()
