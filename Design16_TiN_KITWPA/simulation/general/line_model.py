# -*- coding: utf-8 -*-
r"""First-order dispersion / 4WM gain of the drawn Design16 line, and its sensitivity to Ls. Not an EM simulation.

    python -X utf8 -B Design16_TiN_KITWPA/simulation/general/line_model.py

Reads the geometry from layout/placement.json. The geometry stays fixed while Ls is varied.
"""
import json
from pathlib import Path
import sys

_ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'code' / 'general' / 'project_paths.py').is_file())
sys.path.insert(0, str(_ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)

import numpy as np

import ki_twpa_model as km
import run_record

DESIGN = project_paths.design_dir(__file__)
PLACEMENT = DESIGN / 'layout' / 'placement.json'
FILM = dict(rs_ohm_sq=5.7, tc_k=4.5, thickness_nm=100.0,
            source='arXiv:2109.06491v1 Table 1, 100 nm PVD TiN on Si; NOT the user film')
# Fixed-geometry cases (pH/sq). 1.0: text value in the same paper; 4.4: 140 uOhm cm, 4.39 K (Oxford/Paris film)
LS_CASES = [1.0, 1.3, None, 3.0, 4.4]
TARGET_GAIN_DB, OFFSETS_MHZ = 20.0, [5, 10, 20, 30, 40, 60]


def edges(f, att):
    i = np.flatnonzero(np.diff((att > 1e-3).astype(int)))
    return [round(float(f[j]) / 1e9, 3) for j in i]


def analyse(opt, ls, length):
    um = lambda key: float(opt[key].replace('um', '')) * 1e-6
    line = km.FishboneLine(ls, um('width'), um('gap'))
    stub, load, period = um('stub'), um('load_stub'), int(opt['load_period'])
    sections = []
    for n in opt['load_cells']:
        h = (period - n) // 2
        sections += [(h, stub), (n, load), (period - n - h, stub)]
    l, c, alpha = line.cell(stub)
    f = np.arange(2.0e9, 11.0e9, 0.25e6)
    k, att = km.bloch_k(line, sections, f)
    kf = lambda q: np.interp(q, f, k)
    gap1 = edges(f, att)[:2]
    fh = np.arange(2.5 * gap1[0] * 1e9, 3.6 * gap1[0] * 1e9, 2e6)
    fp = gap1[0] * 1e9 - 20e6
    g20 = np.arccosh(10 ** (TARGET_GAIN_DB / 20))
    ratio = float(np.sqrt(8 * g20 / (alpha * kf(fp) * length)))
    i_star = float(km.i_star_bcs(ls, FILM['tc_k'], line.w, FILM['thickness_nm'] * 1e-9))
    fs = np.arange(4e9, 8e9 + 1, 10e6)
    gains = {}
    for off in OFFSETS_MHZ:
        p = gap1[0] * 1e9 - off * 1e6
        m = (2 * p - fs > 2.2e9) & (2 * p - fs < 10.8e9)
        gains[str(off)] = round(float(np.median(10 * np.log10(km.gain_4wm(kf, fs[m], p, length, alpha, ratio)))), 1)
    return {
        'ls_pH_sq': round(ls * 1e12, 3), 'z0_ohm': round(float(line.z0(stub)), 1),
        'z0_load_ohm': round(float(line.z0(load)), 1),
        'L_cell_pH': round(l * 1e12, 2), 'C_cell_fF': round(c * 1e15, 2), 'alpha': round(alpha, 3),
        'v_m_s': round(float(line.p / np.sqrt(l * c))), 'gap1_GHz': gap1,
        'third_harmonic_gap_GHz': edges(fh, km.bloch_k(line, sections, fh)[1]),
        'pump_GHz_20MHz_below_gap': round(fp / 1e9, 3), 'three_fp_GHz': round(3 * fp / 1e9, 3),
        'Ip_over_Istar_for_20dB_if_phase_matched': round(ratio, 3),
        'I_star_mA_bcs_estimate': round(i_star * 1e3, 1),
        'Ip_peak_mA': round(ratio * i_star * 1e3, 2),
        'pump_dBm_into_z0': round(float(10 * np.log10((ratio * i_star) ** 2 * line.z0(stub) / 2 * 1e3)), 1),
        'median_gain_dB_4_8GHz_vs_pump_offset_MHz': gains,
    }


def main():
    opt = json.loads(PLACEMENT.read_text(encoding='utf-8'))['components']['line']['options']
    cells = (2 * (int(opt['lead_cells']) + int(opt['n_turn']) // 2 + int(opt['first_row_cells']))
             + (int(opt['n_rows']) - 2) * int(opt['row_cells']) + (int(opt['n_rows']) - 1) * int(opt['n_turn']))
    pitch = 2 * (float(opt['width'][:-2]) + float(opt['gap'][:-2])) * 1e-6
    supercell = 3 * int(opt['load_period'])
    length = cells // supercell * supercell * pitch            # loaded part only
    nominal = km.sheet_inductance(FILM['rs_ohm_sq'], FILM['tc_k'])
    run = run_record.create_run(DESIGN.name, 'general', 'line_model', entrypoint=__file__, inputs=[PLACEMENT],
                                parameters=dict(film=FILM, ls_cases_pH_sq=LS_CASES, loaded_length_m=length,
                                                eps_r=11.45, target_gain_db=TARGET_GAIN_DB))
    folder = run if isinstance(run, Path) else Path(run)
    result = {
        'model': 'lossless first-order analytic model (code/resonator/ki_twpa_model.py); no EM simulation',
        'cells': cells, 'loaded_length_mm': round(length * 1e3, 3),
        'nominal_ls_pH_sq': round(nominal * 1e12, 3),
        'cases': [analyse(opt, nominal if v is None else v * 1e-12, length) for v in LS_CASES],
    }
    run_record.finish_run(folder, status='completed', summary=result)
    print(json.dumps(result, indent=1))
    print(folder)


if __name__ == '__main__':
    main()
