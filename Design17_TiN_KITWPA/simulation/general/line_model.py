# -*- coding: utf-8 -*-
r"""First-order dispersion and gain model of Design17 (3WM and 4WM variants) and sensitivity to Ls. Not an EM run.

    python -X utf8 -B Design17_TiN_KITWPA/simulation/general/line_model.py

Reads geometry from layout/placement.json. Geometry stays fixed while Ls is varied.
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

# Assumed nominal ~50 nm TiN film (Ls = 4.5 pH/sq at Tc = 4.3 K -> Rs = 14.05 ohm/sq); NOT user-measured
FILM = dict(
    rs_ohm_sq=14.05, tc_k=4.3, thickness_nm=50.0, nominal_ls_pH_sq=4.5,
    source='Design assumption for ~50 nm TiN on Si (user selected Ls ~ 4-5 pH/sq); NOT measured on user film',
)
LS_CASES_PH = [3.5, 4.0, 4.5, 5.0, 5.5]
TARGET_GAIN_DB = 20.0


def edges(f, att):
    i = np.flatnonzero(np.diff((att > 1e-3).astype(int)))
    return [round(float(f[j]) / 1e9, 3) for j in i]


def make_sections(stub, load, period, load_cells):
    secs = []
    for n in load_cells:
        h = (period - n) // 2
        secs += [(h, stub), (n, load), (period - n - h, stub)]
    return secs


def analyse_3wm(opt, ls, length):
    um = lambda key: float(opt[key].replace('um', '')) * 1e-6
    line = km.FishboneLine(ls, um('width'), um('gap'))
    stub, load, period = um('stub'), um('load_stub'), int(opt['load_period'])
    secs = make_sections(stub, load, period, opt['load_cells'])
    l, c, alpha = line.cell(stub)
    f = np.arange(3.0e9, 17.0e9, 1.0e6)
    k, att = km.bloch_k(line, secs, f)
    kf = lambda q: np.interp(q, f, k)
    gap1 = edges(f, att)[:2]
    fh = np.arange(max(18e9, 1.7 * gap1[0] * 1e9), 2.5 * gap1[0] * 1e9, 4e6)
    gap2 = edges(fh, km.bloch_k(line, secs, fh)[1])[:2]

    fs = np.arange(5.0e9, 8.0e9 + 1, 10e6)
    # Choose pump offset below gap1 maximizing median gain at reference drive (Idc=0.18 I*, Ip=0.10 I*)
    best_off, best_med = 120, -1.0
    for off in (40, 80, 120, 160, 200, 250):
        fp_try = gap1[0] * 1e9 - off * 1e6
        med = float(np.median(10 * np.log10(km.gain_3wm(kf, fs, fp_try, length, alpha, 0.18, 0.10))))
        if med > best_med:
            best_med, best_off = med, off
    fp = gap1[0] * 1e9 - best_off * 1e6
    i_star = float(km.i_star_bcs(ls, FILM['tc_k'], line.w, FILM['thickness_nm'] * 1e-9))

    g_25 = 10 * np.log10(km.gain_3wm(kf, fs, fp, length, alpha, 0.18, 0.10))
    g_32 = 10 * np.log10(km.gain_3wm(kf, fs, fp, length, alpha, 0.20, 0.12))
    # Required Ip/I* at Idc = 0.18 I* for 20 dB (phase-matched estimate at fp/2)
    g20 = np.arccosh(10 ** (TARGET_GAIN_DB / 20))
    ip_for_20 = float(2 * g20 / (alpha * kf(fp / 2) * length * 0.18))
    return {
        'ls_pH_sq': round(ls * 1e12, 3),
        'z0_ohm': round(float(line.z0(stub)), 1),
        'z0_load_ohm': round(float(line.z0(load)), 1),
        'alpha': round(alpha, 3),
        'v_m_s': round(float(line.p / np.sqrt(l * c))),
        'gap1_GHz': gap1,
        'second_harmonic_gap_GHz': gap2,
        'pump_GHz': round(fp / 1e9, 3),
        'pump_offset_below_gap1_MHz': best_off,
        'two_fp_GHz': round(2 * fp / 1e9, 3),
        'two_fp_in_gap2': bool(len(gap2) >= 2 and gap2[0] <= 2 * fp / 1e9 <= gap2[1]),
        'I_star_mA_bcs_estimate': round(i_star * 1e3, 2),
        'Ip_over_Istar_for_20dB_at_Idc_0p18': round(ip_for_20, 3),
        'pump_dBm_for_20dB_at_Idc_0p18': round(float(10 * np.log10((ip_for_20 * i_star) ** 2 * line.z0(stub) / 2 * 1e3)), 1),
        'gain_dB_5_8GHz_at_Idc0p18_Ip0p10': {'min': round(float(g_25.min()), 1), 'median': round(float(np.median(g_25)), 1), 'max': round(float(g_25.max()), 1)},
        'gain_dB_5_8GHz_at_Idc0p20_Ip0p12': {'min': round(float(g_32.min()), 1), 'median': round(float(np.median(g_32)), 1), 'max': round(float(g_32.max()), 1)},
    }


def analyse_4wm(opt, ls, length):
    um = lambda key: float(opt[key].replace('um', '')) * 1e-6
    line = km.FishboneLine(ls, um('width'), um('gap'))
    stub, load, period = um('stub'), um('load_stub'), int(opt['load_period'])
    secs = make_sections(stub, load, period, opt['load_cells'])
    l, c, alpha = line.cell(stub)
    f = np.arange(2.5e9, 11.5e9, 0.5e6)
    k, att = km.bloch_k(line, secs, f)
    kf = lambda q: np.interp(q, f, k)
    gap1 = edges(f, att)[:2]
    fh = np.arange(2.5 * gap1[0] * 1e9, 3.6 * gap1[0] * 1e9, 2e6)
    gap3 = edges(fh, km.bloch_k(line, secs, fh)[1])[:2]

    fp = gap1[0] * 1e9 - 15e6
    g20 = np.arccosh(10 ** (TARGET_GAIN_DB / 20))
    ratio_20 = float(np.sqrt(8 * g20 / (alpha * kf(fp) * length)))
    i_star = float(km.i_star_bcs(ls, FILM['tc_k'], line.w, FILM['thickness_nm'] * 1e-9))

    fs = np.arange(5.0e9, 8.0e9 + 1, 10e6)
    m = (np.abs(fs - fp) > 150e6) & (2 * fp - fs > 3.0e9) & (2 * fp - fs < 11.0e9)
    g_25 = 10 * np.log10(km.gain_4wm(kf, fs[m], fp, length, alpha, 0.25))
    g_28 = 10 * np.log10(km.gain_4wm(kf, fs[m], fp, length, alpha, 0.28))
    return {
        'ls_pH_sq': round(ls * 1e12, 3),
        'z0_ohm': round(float(line.z0(stub)), 1),
        'z0_load_ohm': round(float(line.z0(load)), 1),
        'alpha': round(alpha, 3),
        'v_m_s': round(float(line.p / np.sqrt(l * c))),
        'gap1_GHz': gap1,
        'third_harmonic_gap_GHz': gap3,
        'pump_GHz_15MHz_below_gap': round(fp / 1e9, 3),
        'three_fp_GHz': round(3 * fp / 1e9, 3),
        'three_fp_in_gap3': bool(len(gap3) >= 2 and gap3[0] <= 3 * fp / 1e9 <= gap3[1]),
        'Ip_over_Istar_for_20dB_if_phase_matched': round(ratio_20, 3),
        'I_star_mA_bcs_estimate': round(i_star * 1e3, 2),
        'Ip_peak_mA_for_20dB': round(ratio_20 * i_star * 1e3, 2),
        'pump_dBm_for_20dB': round(float(10 * np.log10((ratio_20 * i_star) ** 2 * line.z0(stub) / 2 * 1e3)), 1),
        'gain_dB_5_8GHz_at_Ip0p25': {'min': round(float(g_25.min()), 1), 'median': round(float(np.median(g_25)), 1), 'max': round(float(g_25.max()), 1)},
        'gain_dB_5_8GHz_at_Ip0p28': {'min': round(float(g_28.min()), 1), 'median': round(float(np.median(g_28)), 1), 'max': round(float(g_28.max()), 1)},
    }


def main():
    placement = json.loads(PLACEMENT.read_text(encoding='utf-8'))
    base_opt = placement['components']['line']['options']
    cells = (2 * (int(base_opt['lead_cells']) + int(base_opt['n_turn']) // 2 + int(base_opt['first_row_cells']))
             + (int(base_opt['n_rows']) - 2) * int(base_opt['row_cells']) + (int(base_opt['n_rows']) - 1) * int(base_opt['n_turn']))
    pitch = 2 * (float(base_opt['width'][:-2]) + float(base_opt['gap'][:-2])) * 1e-6

    run = run_record.create_run(
        DESIGN.name, 'general', 'line_model', entrypoint=__file__, inputs=[PLACEMENT],
        parameters=dict(film=FILM, ls_cases_pH_sq=LS_CASES_PH, eps_r=11.45, target_gain_db=TARGET_GAIN_DB),
    )
    folder = run if isinstance(run, Path) else Path(run)

    modes_out = {}
    for mode, fn in (('3wm', analyse_3wm), ('4wm', analyse_4wm)):
        opt = {**base_opt, **placement['modes'][mode]['line']}
        supercell = len(opt['load_cells']) * int(opt['load_period'])
        length = cells // supercell * supercell * pitch
        modes_out[mode] = {
            'cells': cells,
            'supercell_cells': supercell,
            'supercells': cells // supercell,
            'loaded_length_mm': round(length * 1e3, 3),
            'cases': [fn(opt, v * 1e-12, length) for v in LS_CASES_PH],
        }

    result = {
        'model': 'lossless first-order analytic model (code/resonator/ki_twpa_model.py); no EM simulation',
        'film_assumption': FILM,
        'modes': modes_out,
    }
    run_record.finish_run(folder, status='completed', summary=result)
    print(json.dumps(result, indent=1))
    print(folder)


if __name__ == '__main__':
    main()
