"""Shared Q3D / HFSS plumbing for PurcellReadout channels (Design5, Design6, Design11 drivers).

Solver rules (skill/em_simulation.md §2 & §4): Q3D 8 passes; HFSS eigenmode 6 passes, driven 4 passes
(wide Fast sweep only, fine=False by default; any Design-specific override must be recorded in run.json),
first order, 10 um length mesh on every rendered metal object, qiskit auto bonds every 350 um on etched paths, plus
PEC straps at every PurcellReadout.strap_points() (hammer stubs and both sides of each T). Driven runs draw no bonds
on the PurcellReadout CPWs by default (prr_wirebonds=False; the caller sets hfss_wire_bonds False on those rows).

Analysis (no fitted lengths or capacitances):
  invert(z1, z2)    two complex modes (GHz, Im = kappa/2 > 0) -> bare f_p, f_r, J, kappa_p (one lossy mode, real J)
  s21_channel(...)  one channel's window of a driven S21: zeros + S21 = 1 point, and a pole fit with fixed zeros
Q3D:
  q3d_case(...)     one local solve; Maxwell sub-matrix of the named nets, pass history, convergence flags
  hammer_loads(...) C_j = mutual(coupon) - mutual(straight reference); head excess per side
"""
from contextlib import chdir
from pathlib import Path
import json
import time

import numpy as np
import pandas as pd
from qiskit_metal import draw, Dict
from qiskit_metal.qlibrary.core import QComponent

WB = dict(wb_threshold='350um', wb_offset='0um', wb_size=2)
MESH = '10um'
STRAP_DIAMETER_MM = 0.010


def long_path(path):
    """Extended-length path near Windows MAX_PATH (shared helper run_record._long_path)."""
    from run_record import _long_path
    return _long_path(path)


def write(path, data):
    Path(long_path(path)).write_text(json.dumps(data, indent=2, default=float) + '\n', encoding='utf-8')


class TwoLines(QComponent):
    """Straight-line reference for the hammer coupon: two CPWs at x = +-spacing/2, y in [-half_length, half_length],
    etched open ends; nets 'line_f' and 'line_r'."""
    default_options = Dict(spacing='400um', half_length='400um', trace_width='10um', trace_gap='6um')

    def make(self):
        p = self.p
        for nm, x in (('line_f', -p.spacing / 2), ('line_r', p.spacing / 2)):
            ln = draw.LineString([(x, -p.half_length), (x, p.half_length)])
            cut = draw.LineString([(x, -p.half_length - p.trace_gap), (x, p.half_length + p.trace_gap)])
            self.add_qgeometry('poly', {nm: ln.buffer(p.trace_width / 2, cap_style=2)}, layer=1)
            self.add_qgeometry('poly', {nm + '_cut': cut.buffer(p.trace_width / 2 + p.trace_gap, cap_style=2)},
                               layer=1, subtract=True)


def geometry_dump(d):
    return {kind: [dict(name=r.name, subtract=bool(r.subtract), wkt=r.geometry.wkt,
                        width=float(getattr(r, 'width', 0) or 0)) for r in d.qgeometry.tables[kind].itertuples()]
            for kind in ('poly', 'path')}


def q3d_case(case, d, comps, opens, keys, folder, tag, max_passes=8, pct_error=0.3, freq_ghz=6.5, mesh_um=None):
    """keys: net selectors, each 'a|b' matches a net whose name contains a or b. Returns the result dict.
    mesh_um: optional length mesh (um) on every rendered metal object (e.g. 10 um, user 2026-11-26)."""
    from qiskit_metal.analyses.quantization import LOManalysis
    out = Path(folder) / 'raw' / case
    out.mkdir(parents=True, exist_ok=False)
    write(out / 'geometry.json', geometry_dump(d))
    lom = LOManalysis(d, 'q3d')
    lom.sim.renderer.options['x_buffer_width_mm'] = 0
    lom.sim.renderer.options['y_buffer_width_mm'] = 0
    lom.sim.setup.update(max_passes=max_passes, min_passes=2, percent_error=pct_error, freq_ghz=freq_ghz,
                         solution_order='Medium', auto_increase_solution_order=False)
    if mesh_um:
        orig_analyze = lom.sim._analyze

        def _analyze_with_mesh():
            lom.sim.renderer.modeler.mesh_length('q3d_metal_mesh', metal_objects(d, comps), MaxLength=f'{mesh_um:g}um')
            return orig_analyze()
        lom.sim._analyze = _analyze_with_mesh
    t0 = time.time()
    lom.sim.run(name=f'Q_{case}_{tag}', components=comps, open_terminations=opens, box_plus_buffer=False)
    cm = lom.sim.capacitance_matrix
    cm.to_csv(out / 'matrix.csv')
    if str(lom.sim.units).lower() not in ('ff', 'femtofarad', 'femtofarads'):
        raise RuntimeError(f'units {lom.sim.units}')
    names = [n for n in cm.index if 'ground' not in n.lower() and not n.startswith('g_wb')]
    signals = []
    for key in keys:
        hit = [n for n in names if any(k in n.lower() for k in key.split('|'))]
        if len(hit) != 1:
            raise RuntimeError(f'{case}: net for {key!r} not unique in {names}')
        signals.append(hit[0])
    others = [n for n in names if n not in signals]
    sub = cm.loc[signals, signals].to_numpy(float)
    passes = []
    for k, m in lom.sim.capacitance_all_passes.items():
        frame = m if isinstance(m, pd.DataFrame) else pd.DataFrame(m, index=cm.index, columns=cm.columns)
        frame.to_csv(out / f'pass_{k}.csv')
        sel = signals or names                       # no selected nets: track the whole matrix
        passes.append(frame.loc[sel, sel].to_numpy(float))
    delta = None
    if len(passes) > 1:
        delta = float(np.max(np.abs(passes[-1] - passes[-2]) / np.maximum(np.abs(passes[-1]), 1e-30)))
    labels = [k.split('|')[0] for k in keys]
    res = dict(case=case, signals=dict(zip(labels, signals)), other_nets=others,
               maxwell_fF=cm.loc[signals + others, signals + others].to_numpy(float).tolist(),
               maxwell_order=signals + others,
               mutual_fF=float(-sub[0, 1]) if len(signals) > 1 else None,
               ground_fF=dict(zip(labels, sub.sum(axis=1).tolist())), max_passes=max_passes, percent_error=pct_error,
               passes_saved=len(passes), last_pass_max_relative_change=delta,
               solver_converged=bool(lom.sim.is_converged), minutes=(time.time() - t0) / 60, mesh_um=mesh_um,
               aedt_design=lom.sim.renderer.pinfo.design.name)
    write(out / 'caps.json', res)
    lom.sim.renderer.pinfo.project._project.Save()
    print(json.dumps({k: v for k, v in res.items() if k != 'maxwell_fF'}), flush=True)
    return res


def hammer_loads(cj_case, ref_case, c_line_fF_per_mm, spacing_mm):
    cj = cj_case['mutual_fF'] - ref_case['mutual_fF']
    ex = [cj_case['ground_fF'][a] - ref_case['ground_fF'][b] - c_line_fF_per_mm * spacing_mm / 2
          for a, b in (('filter', 'line_f'), ('resonator', 'line_r'))]
    return dict(cj=cj, head_excess=float(np.mean(ex)), head_excess_sides=ex, ref_mutual_fF=ref_case['mutual_fF'])


def kron_floating(maxwell, keep, floating):
    """Maxwell matrix (fF) reduced to `keep` with `floating` nets eliminated (net charge 0)."""
    M = np.asarray(maxwell, float)
    K = M[np.ix_(keep, keep)] - M[np.ix_(keep, floating)] @ np.linalg.solve(M[np.ix_(floating, floating)],
                                                                             M[np.ix_(floating, keep)])
    return K


# ---- HFSS ----------------------------------------------------------------------------------------------------------------
def purcell_resonator_pair_components(design, comps):
    return [n for n in comps if type(design.components[n]).__name__ == 'PurcellReadout']


def draw_straps(renderer, design, comps):
    from pyEPR.ansys import parse_units
    names = []
    for c in purcell_resonator_pair_components(design, comps):
        for st in design.components[c].strap_points():
            a = np.radians(st['angle_deg'])
            names.append(renderer.modeler.draw_wirebond(
                pos=parse_units(np.array([st['x'], st['y']])), ori=np.array([np.cos(a), np.sin(a)]),
                width=parse_units(st['span']), height=parse_units(st['span']), z=0,
                wire_diameter=f'{STRAP_DIAMETER_MM}mm', NumSides=6, name='g_wb', material='pec', solve_inside=False))
    return names


def draw_prr_wirebonds(renderer, design, comps, exclude_um=300.0):
    """Wire bonds on the PurcellReadout CPWs with the renderer's auto_wirebonds rule (segments longer than
    WB['wb_threshold'], evenly spaced, size WB['wb_size'] x width), except within exclude_um of the hammer centre
    (component origin): no wire bonds near the hammer (user 2026-11-26). The PEC straps at strap_points() are kept.
    Set hfss_wire_bonds False on these components' path rows so the renderer does not add its own bonds there."""
    from pyEPR.ansys import parse_units
    thr = design.parse_value(WB['wb_threshold'])
    rmin = design.parse_value(f'{exclude_um}um')
    t = design.qgeometry.tables['path']
    names, skipped = [], 0
    for c in purcell_resonator_pair_components(design, comps):
        comp = design.components[c]
        cx, cy = design.parse_value(comp.options.pos_x), design.parse_value(comp.options.pos_y)
        for _, row in t[(t['component'] == comp.id) & t['subtract'].astype(bool)].iterrows():
            pts = np.asarray(row.geometry.coords, float)
            for a, b in zip(pts[:-1], pts[1:]):
                seg = np.linalg.norm(b - a)
                if seg <= thr:
                    continue
                n = int(seg // thr)
                step = (b - a) / (n + 1)
                u = step / np.linalg.norm(step)
                perp = np.array([-u[1], u[0]])
                for k in range(n):
                    p = a + step * (k + 1)
                    if np.hypot(p[0] - cx, p[1] - cy) < rmin:
                        skipped += 1
                        continue
                    w = float(row.width) * WB['wb_size']
                    names.append(renderer.modeler.draw_wirebond(
                        pos=parse_units(p), ori=perp, width=parse_units(w), height=parse_units(w), z=0,
                        wire_diameter='0.015mm', NumSides=6, name='g_wb', material='pec', solve_inside=False))
    return dict(drawn=len(names), skipped_near_hammer=skipped, exclude_um=exclude_um)


def metal_objects(design, comps):
    """Rendered names (<qgeometry name>_<component>) of the non-subtract poly / path objects of comps."""
    id2n = {c.id: n for n, c in design.components.items()}
    return [f'{r.name}_{id2n[int(r.component)]}' for kind in ('path', 'poly')
            for r in design.qgeometry.tables[kind].itertuples()
            if not bool(r.subtract) and id2n[int(r.component)] in comps]


def mesh_all(renderer, design, comps):
    id2n = {c.id: n for n, c in design.components.items()}
    objs = [f'{r.name}_{id2n[int(r.component)]}' for kind in ('path', 'poly')
            for r in design.qgeometry.tables[kind].itertuples()
            if not bool(r.subtract) and id2n[int(r.component)] in comps]
    renderer.modeler.mesh_length('metal_mesh', objs, MaxLength=MESH)
    return objs


def run_eigen(folder, d, comps, ports, opens, minf, n_modes, passes=6, tag='E'):
    """Eigenmode run; uniform MESH length mesh only (no local refinement, user 2026-11-26)."""
    from qiskit_metal.analyses.simulation.eigenmode import EigenmodeSim
    info = {}

    class Eig(EigenmodeSim):
        def _analyze(self):
            info['straps'] = draw_straps(self.renderer, d, comps)
            info['mesh_objects'] = len(mesh_all(self.renderer, d, comps))
            super()._analyze()
    eig = Eig(d, 'hfss')
    eig.renderer._options.update(WB)
    for k, v in dict(min_freq_ghz=minf, n_modes=n_modes, max_delta_f=0.1, max_passes=passes, min_passes=min(2, passes),
                     min_converged=1, pct_refinement=20, basis_order=1, vars=Dict()).items():
        eig.setup[k] = v
    t0 = time.time()
    # The qiskit-metal renderer exports hfss_eig_f_convergence.csv to the current directory: keep it in this run.
    with chdir(Path(folder) / 'raw'):
        eig.run(name=f'{tag}_{Path(folder).name[-8:]}', components=comps, open_terminations=opens, port_list=ports)
    setup = eig.renderer.pinfo.setup
    conv = setup.get_convergence()[0]
    conv.to_csv(long_path(Path(folder) / 'raw' / 'eigen_convergence.csv'))
    f, im = setup.get_solutions().eigenmodes()
    eig.renderer.pinfo.project._project.Save()
    raw = dict(frequencies_GHz=list(map(float, f)), imag_GHz=list(map(float, im)), passes=int(len(conv)),
               last_delta_f_pct=float(conv.iloc[-1, -1]), minutes=(time.time() - t0) / 60,
               aedt_design=eig.renderer.pinfo.design.name, n_straps=len(info['straps']),
               mesh_objects=info['mesh_objects'], max_passes=passes, min_freq_GHz=minf)
    write(Path(folder) / 'raw' / 'eigen_modes.json', raw)
    return raw


def run_driven(folder, d, comps, ports, opens, f0, band, passes=4, fine_step_ghz=0.00005, tag='S', max_delta_s=0.02,
               fine=False, wide_step_ghz=0.001, iterative=False, rel_residual=1e-6,
               hammer_wb_exclude_um=300.0, prr_wirebonds=False):
    """Driven S21. fine=False: one Fast wide sweep at wide_step_ghz only; raw['s_file'] names the sweep to analyse.
    Mesh: uniform MESH length mesh on every object only; no local refinement (user 2026-11-26).
    PurcellReadout CPWs: no wire bonds by default (prr_wirebonds=False) because the fabricated chip has no air
    bridges on the filter / resonator lines (user 2026-11-26); only the PEC straps at strap_points() (hammer air
    bridges) are drawn. prr_wirebonds=True adds bonds via draw_prr_wirebonds (none within hammer_wb_exclude_um).
    The caller must set hfss_wire_bonds False on the PurcellReadout (and resonator-extension) path rows.
    If the Fast sweep fails or returns no data (AEDT Analyze / ExportNetworkData error, seen on Design11 r16), an Interpolating sweep
    'WideI' over the same band and step is added on the same adaptive solution; raw['sweep_type'] records it.
    iterative=True: HFSS iterative matrix solver (UseIterativeSolver, relative residual rel_residual) instead of the
    direct solver, to cut solver memory (Design11 r16 hit SOLVER_OUT_OF_MEMORY with the direct solver at ~1 M
    elements on a 32 GB machine); the wide sweep is then Interpolating (iterative solver + Fast sweep not used)."""
    from qiskit_metal.analyses.simulation import ScatteringImpedanceSim
    from scipy.signal import find_peaks
    info = {}

    class Drv(ScatteringImpedanceSim):
        def _analyze(self):
            info['straps'] = draw_straps(self.renderer, d, comps)
            info['prr_wirebonds'] = (draw_prr_wirebonds(self.renderer, d, comps, hammer_wb_exclude_um)
                                     if prr_wirebonds else dict(drawn=0, note='no bonds on filter / resonator CPWs'))
            info['mesh_objects'] = len(mesh_all(self.renderer, d, comps))
            self.sim_setup_name, self.sweep_name = self.renderer.initialize_drivenmodal(**self.setup)
            if iterative:
                st = self.setup
                self.renderer.pinfo.design._setup_module.EditSetup(self.sim_setup_name, [
                    'NAME:' + self.sim_setup_name, 'Frequency:=', f"{st['freq_ghz']}GHz",
                    'MaxDeltaS:=', st['max_delta_s'], 'MaximumPasses:=', st['max_passes'],
                    'MinimumPasses:=', st['min_passes'], 'MinimumConvergedPasses:=', st['min_converged'],
                    'PercentRefinement:=', st['pct_refinement'], 'IsEnabled:=', True,
                    'BasisOrder:=', st['basis_order'], 'UseIterativeSolver:=', True,
                    'RelativeResidual:=', rel_residual])
                info['solver'] = dict(iterative=True, relative_residual=rel_residual)
            try:
                self.renderer.analyze_sweep(self.sweep_name, self.sim_setup_name)
            except Exception as exc:               # sweep / solver error: handled by the fallback below
                info['sweep_error'] = str(exc)
    sim = Drv(d, 'hfss')
    sim.renderer._options.update(WB)
    lo, hi = band
    sim.setup.update(freq_ghz=f0, max_delta_s=max_delta_s, max_passes=passes, min_passes=1, min_converged=1,
                     pct_refinement=20, basis_order=1, vars=Dict())
    sim.setup.sweep_setup.update(name='Wide', start_ghz=lo, stop_ghz=hi, count=int(round((hi - lo) / wide_step_ghz)) + 1,
                                 type='Interpolating' if iterative else 'Fast', save_fields=False)
    t0 = time.time()
    sim.run(name=f'{tag}_{Path(folder).name[-8:]}', components=comps, open_terminations=opens, port_list=ports)
    sweep_type, sweep_note = ('Interpolating' if iterative else 'Fast'), ''
    if iterative and 'sweep_error' in info:        # no Fast -> Interpolating fallback for the iterative solver
        raise RuntimeError(f"iterative-solver sweep failed: {info['sweep_error']}")
    try:
        if 'sweep_error' in info:
            raise RuntimeError(f"Fast sweep analysis failed: {info['sweep_error']}")
        _, _, S = sim.renderer.get_params(['S11', 'S21'])
    except Exception as exc:                       # Fast sweep without data: fall back to an Interpolating sweep
        sweep_type, sweep_note = 'Interpolating', f'Fast sweep failed: {exc}'
        sim.renderer.add_sweep(setup_name='Setup', name='WideI', start_ghz=lo, stop_ghz=hi,
                               count=int(round((hi - lo) / wide_step_ghz)) + 1, type='Interpolating',
                               save_fields=False)
        sim.renderer.analyze_sweep('WideI', 'Setup')
        _, _, S = sim.renderer.get_params(['S11', 'S21'])
    S.to_csv(long_path(Path(folder) / 'raw' / 'S_wide.csv'))
    conv = sim.renderer.pinfo.setup.get_convergence()[0]
    conv.to_csv(long_path(Path(folder) / 'raw' / 'hfss_convergence.csv'))
    fw, sw = S.index.to_numpy(float), S['S21'].to_numpy(complex)
    idx, _ = find_peaks(-20 * np.log10(np.maximum(abs(sw), 1e-12)), prominence=1)
    if fine:
        flo, fhi = (max(lo, fw[idx].min() - 0.06), min(hi, fw[idx].max() + 0.06)) if len(idx) else (lo, hi)
        count = min(int(np.ceil((fhi - flo) / fine_step_ghz)) + 1, 25000)
        sim.renderer.add_sweep(setup_name='Setup', name='Fine', start_ghz=flo, stop_ghz=fhi, count=count, type='Fast',
                               save_fields=False)
        sim.renderer.analyze_sweep('Fine', 'Setup')
        _, _, S = sim.renderer.get_params(['S11', 'S21'])
        S.to_csv(long_path(Path(folder) / 'raw' / 'S_fine.csv'))
    else:
        flo, fhi, count = None, None, 0
    sim.renderer.pinfo.project._project.Save()
    raw = dict(passes=int(len(conv)), max_passes=passes, last_delta_s=float(conv.iloc[-1, -1]),
               minutes=(time.time() - t0) / 60, wide_GHz=[lo, hi], fine_GHz=[flo, fhi], fine_points=count,
               wide_step_GHz=wide_step_ghz, s_file='S_fine.csv' if fine else 'S_wide.csv',
               sweep_type=sweep_type, sweep_note=sweep_note, solver=info.get('solver', dict(iterative=False)),
               wide_dips_GHz=fw[idx].tolist(), aedt_design=sim.renderer.pinfo.design.name,
               n_straps=len(info['straps']), mesh_objects=info['mesh_objects'],
               prr_wirebonds=info.get('prr_wirebonds'))
    write(Path(folder) / 'raw' / 'driven.json', raw)
    return raw


# ---- analysis ------------------------------------------------------------------------------------------------------
def invert(z1, z2):
    s, p = z1 + z2, z1 * z2
    fr = p.imag / s.imag
    fp = s.real - fr
    j2 = fp * fr - p.real
    return dict(f_p_GHz=float(fp), f_r_GHz=float(fr), J_MHz=float(np.sign(j2) * np.sqrt(abs(j2)) * 1e3),
                kappa_p_MHz=float(2 * abs(s.imag) * 1e3))


def load_s(path):
    S = pd.read_csv(path, index_col=0)
    return S.index.to_numpy(float), S['S21'].map(lambda v: complex(str(v).replace('i', 'j'))).to_numpy()


def channel_windows(f, s, targets):
    """{name: (lo, hi)} S21 windows. targets: {name: f_target_GHz}. If the trace has exactly two dips (>= 3 dB
    prominence) per channel, split halfway between neighbouring dip pairs (robust to common frequency offsets);
    otherwise split halfway between the targets."""
    from scipy.signal import find_peaks
    names = sorted(targets, key=targets.get)
    idx, _ = find_peaks(-20 * np.log10(np.maximum(abs(s), 1e-12)), prominence=3)
    dips = np.sort(f[idx])
    if len(dips) == 2 * len(names):
        cuts = [(dips[2 * i + 1] + dips[2 * i + 2]) / 2 for i in range(len(names) - 1)]
    else:
        fr = [targets[q] for q in names]
        cuts = [(x + y) / 2 for x, y in zip(fr, fr[1:])]
    edges = [f.min()] + cuts + [f.max()]
    return {q: (float(edges[i]), float(edges[i + 1])) for i, q in enumerate(names)}


def s21_channel(f, s, window):
    """Bare f_p, f_r, J (and kappa_p from the pole fit) of the one channel inside `window` (GHz)."""
    from scipy.optimize import least_squares
    from scipy.signal import find_peaks
    m = (f >= window[0]) & (f <= window[1])
    f, s = f[m], s[m]
    # Dips in dB (a low off-resonance baseline at coarse meshes hides them in linear |S21|); keep the two most
    # prominent ones (the channel's zeros) and report any weaker extra dip in the window.
    idx, props = find_peaks(-20 * np.log10(np.maximum(abs(s), 1e-12)), prominence=3)
    if len(idx) < 2:
        raise RuntimeError(f'window {window}: expected two dips, found {len(idx)} at {f[idx]}')
    order = np.argsort(props['prominences'])[::-1]
    extra = [dict(f_GHz=float(f[idx[i]]), prominence_dB=float(props['prominences'][i])) for i in order[2:]]
    idx = np.sort(idx[order[:2]])
    z = []
    for i in idx:
        sl = slice(max(i - 3, 0), i + 4)
        b, a = np.polyfit(f[sl] - f[i], s[sl], 1)
        z.append(f[i] - a / b)
    k = idx[0] + int(np.argmax(abs(s[idx[0]:idx[1]])))
    sl = slice(k - 3, k + 4)
    c = np.polyfit(f[sl] - f[k], abs(s[sl]), 2)
    fr0 = f[k] - c[1] / (2 * c[0])
    fp0 = z[0].real + z[1].real - fr0
    j2 = fp0 * fr0 - (z[0] * z[1]).real
    zeros = dict(zeros_GHz=[[v.real, v.imag] for v in z], f_r_GHz=float(fr0), f_p_GHz=float(fp0),
                 J_MHz=float(np.sqrt(abs(j2)) * 1e3), J2_sign=int(np.sign(j2)))
    cen = f.mean()
    x = (f - cen) * 1e3
    zz = [(v - cen) * 1e3 for v in z]
    num = (x - zz[0]) * (x - zz[1])

    def model(q):
        p1, p2 = q[0] + 1j * q[1], q[2] + 1j * q[3]
        shape = num / ((x - p1) * (x - p2))
        B = np.column_stack([shape, shape * x / 100])
        return B @ np.linalg.lstsq(B, s, rcond=None)[0]

    def res(q):
        r = model(q) - s
        return np.r_[r.real, r.imag]
    best = min((least_squares(res, [zz[0].real, sg * 10, zz[1].real, sg * 10], max_nfev=20000) for sg in (1, -1)),
               key=lambda r: r.cost)
    q = best.x
    poles = [cen + complex(q[0], q[1]) / 1e3, cen + complex(q[2], q[3]) / 1e3]
    if np.mean([p.imag for p in poles]) < 0:
        poles = [p.conjugate() for p in poles]
    rms = float(np.sqrt(np.mean(abs(model(q) - s) ** 2)))
    return dict(window_GHz=list(window), zeros=zeros, extra_dips=extra,
                poles=dict(poles_GHz=[[p.real, p.imag] for p in poles], fit_rms=rms, **invert(*poles)),
                f=f, s=s, fit=model(q))


def eigen_channels(raw, targets, half_window=0.12):
    """Group eigenmodes by channel (two modes nearest each target, within half_window GHz) and invert each pair."""
    z = [complex(a, b) for a, b in zip(raw['frequencies_GHz'], raw['imag_GHz'])]
    out = {}
    for name, f0 in targets.items():
        near = sorted([v for v in z if abs(v.real - f0) < half_window], key=lambda v: abs(v.real - f0))[:2]
        out[name] = invert(*near) if len(near) == 2 else dict(error=f'{len(near)} modes within {half_window} GHz')
        out[name]['modes_GHz'] = [[v.real, v.imag] for v in near]
    return out
