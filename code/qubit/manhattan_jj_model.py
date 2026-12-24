"""Manhattan JJ: square size <-> overlap area <-> Rn <-> EJ, with RA fitted from measured resistances.

Rules: skill/ebeam_junction.md section 6. Mask: ``TransmonJunctionManhattan``
(``junction_style='square'``). Every quantity is per single JJ, including each
SQUID branch. EJ is a design input, never an HFSS result.

Which layout edge sets the area (PCM ``Allspice_PCM_PAD120_LineGap_v3``): the
finger widths stay fixed (``jjN_finger_x_width`` 120 nm, ``jjN_finger_y_width``
100 nm). Only the **junction square** ``jjN_square_size`` changes (0.6-5.5 um on
the PCM, 1.8 um reference row). Its top-left corner is pinned at the finger
crossing and it grows to +x / -y. The square receives both evaporation angles, so

    A [um^2]    = (S + growth)^2                 S = jjN_square_size, growth default 0 (not calibrated)
    Rn [Ohm]    = RA / A
    EJ/h [GHz]  = 140.433954 / Rn [kOhm]         Ambegaokar-Baratoff, Al Delta = 180 ueV, T -> 0

Legacy ``junction_style='stub'``: A = (wx + growth) * (wy + growth) (finger crossing).

RA calibration (``fit_ra``): measured 4-probe resistances from
``W_TiN_FTF_batch2_summary.xlsx`` (sheet ``Comparison``, batch rows; built in
below as CALIBRATION_ROWS, or reload with ``--xlsx``). The sheet's ``Design JJ
width`` "W1-W2" is read, as the user specified on 2026-12-03, as two widths in
nm with A = W1 * W2 for both device types T and F. Rows are rejected when the
between-run std > 5 %, Rn < 1 kOhm (short) or Rn > 100 kOhm (open). RA is the
median of Rn * A over the **T rows** by default (all 8 accepted, IQR 2.5-3.2
kOhm um^2; F rows have 4 of 9 shorts/opens and RA 3.7x higher). The interquartile
range is reported as an EJ band. Status: estimate. These junctions are not the PCM v3 Manhattan
squares (junction type of the FTF batch not recorded here), and T and F give
different RA (see ``--fit``). Refit with Manhattan PCM square data when it exists.

Usage (standard library only; ``--xlsx`` needs openpyxl, e.g. the scqenv env)::

    python -I code/qubit/manhattan_jj_model.py --fit                    # RA from the built-in data
    python -I code/qubit/manhattan_jj_model.py --sweep                  # PCM squares -> A -> Rn -> EJ
    python -I code/qubit/manhattan_jj_model.py --ej 12 18               # designer EJ/h (GHz) -> fab request table
    python -I code/qubit/manhattan_jj_model.py --square 0.6 0.75        # EJ for square size (um)
    python -I code/qubit/manhattan_jj_model.py --squid 30 0.3           # EJ_sum, asymmetry d -> jj1/jj2 squares
    python -I code/qubit/manhattan_jj_model.py --ej 15 --ra 1500 --growth-nm -20 --type T
"""
from __future__ import annotations

import argparse
import statistics
import sys
from math import isfinite, sqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import jj_resistance_model as jjm  # noqa: E402  (Ambegaokar-Baratoff constants shared with Dolan)

DELTA_UEV = jjm.DELTA_UEV
GRID_NM = 1.0
PCM_SQUARES_UM = (0.6, 0.7, 0.8, 0.9, 1.0, 1.5, 1.8, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5)
FINGER_X_NM, FINGER_Y_NM = 120.0, 100.0     # PCM v3 fixed finger widths
FILTER = dict(max_std_pct=5.0, r_min_ohm=1e3, r_max_ohm=1e5)
SOURCE = 'W_TiN_FTF_batch2_summary.xlsx (sheet Comparison, batch rows)'
DEFAULT_TYPES = ('T',)   # T rows: all 8 accepted and consistent; F rows: 4 of 9 shorted/open (see module doc)

# (die, location, design width "W1-W2", mean R [Ohm], between-run std [%]) - batch rows only.
CALIBRATION_ROWS = (
    ('D08', 'D2_V09_T', '950-300', 13813.7, 0.4303),
    ('D08', 'D2_V09_F', '950-300', 40611.0, 0.4087),
    ('D08', 'D2_V09_F', '950-300', 40484.1, 0.4576),
    ('D13', 'D2_V07_F', '950-220', 48230.9, 0.7037),
    ('D13', 'D2_V07_F', '950-220', 48627.1, 0.3506),
    ('D13', 'D2_V07_T', '950-220', 13858.7, 0.3036),
    ('D12', 'D3-3_V9_T', '950-300', 9029.02, 0.3183),
    ('D12', 'D3-3_V9_F', '950-300', 763723.0, 156.8),
    ('D12', 'D3-3_V9_F', '950-300', 558.981, 39.92),
    ('D29', 'D3-3_V5_T', '950-260', 7878.13, 4.061),
    ('D29', 'D3-3_V5_F', '950-260', 645.588, 3.946),
    ('D29', 'D3-3_V5_T', '950-260', 10028.4, 0.3437),
    ('D29', 'D3-3_V5_F', '950-260', 509.388, 0.8599),
    ('D21', 'D6_V3_T', '850-300', 38632.6, 0.2163),
    ('D21', 'D6_V3_F', '850-300', 12850.5, 0.4832),
    ('D13', 'D3-3_V3_F', '850-300', 142190.0, 1.732),
    ('D13', 'D3-3_V3_F', '850-300', 137881.0, 1.469),
    ('D13', 'D3-3_V3_T', '850-300', 9524.56, 1.087),
    ('D40', 'D2_V6_T', '900-300', 10785.7, 4.203),
    ('D40', 'D2_V6_F', '900-300', 56769.7, 31.44),
    ('D40', 'D2_V6_F', '900-300', 287.386, 0.159),
)


# ---------------------------------------------------------------- calibration
def parse_rows(rows):
    """Rows -> dicts with widths (nm), area (um^2, W1*W2), type ('T'/'F') and Rn*A."""
    out = []
    for die, loc, width, r, std in rows:
        if not width or '-' not in str(width):
            continue
        w1, w2 = (float(s) for s in str(width).split('-'))
        area = w1 * w2 * 1e-6
        out.append(dict(die=die, location=loc, type=loc.rsplit('_', 1)[-1], w1_nm=w1, w2_nm=w2,
                        area_um2=area, r_ohm=float(r), std_pct=float(std), ra=float(r) * area))
    return out


def accepted(row, max_std_pct=FILTER['max_std_pct'], r_min_ohm=FILTER['r_min_ohm'],
             r_max_ohm=FILTER['r_max_ohm']):
    return row['std_pct'] <= max_std_pct and r_min_ohm <= row['r_ohm'] <= r_max_ohm


def fit_ra(rows=CALIBRATION_ROWS, types=('T', 'F'), **filt):
    """Median RA [Ohm um^2] over accepted rows of the given device types, with spread."""
    keep = [r for r in parse_rows(rows) if r['type'] in types and accepted(r, **filt)]
    if not keep:
        raise ValueError(f'no accepted calibration rows for types {types}')
    ras = sorted(r['ra'] for r in keep)
    return dict(ra=statistics.median(ras), n=len(ras), ra_min=ras[0], ra_max=ras[-1],
                rel_spread=(ras[-1] - ras[0]) / statistics.median(ras), types=list(types), rows=keep)


def load_xlsx(path):
    """Batch rows of a summary workbook in the W_TiN_FTF format (needs openpyxl)."""
    import openpyxl
    ws = openpyxl.load_workbook(path, data_only=True).worksheets[0]
    head = [str(c) for c in next(ws.iter_rows(values_only=True))]
    col = {k: next(i for i, h in enumerate(head) if h.startswith(k))
           for k in ('Row type', 'Die ID', 'Location', 'Design JJ width', 'Mean R', 'Between-run')}
    rows = []
    for row in ws.iter_rows(min_row=2, values_only=True):
        if row[col['Row type']] != 'Batch':
            continue
        std = row[col['Between-run']]
        rows.append((row[col['Die ID']], row[col['Location']], row[col['Design JJ width']],
                     row[col['Mean R']], float(std) if isinstance(std, (int, float)) else float('inf')))
    return tuple(rows)


# ---------------------------------------------------------------- junction model
def area_square(square_um, growth_nm=0.0):
    side = square_um + growth_nm * 1e-3
    if side <= 0:
        raise ValueError('square size + growth must be positive')
    return side * side


def area_stub(wx_nm, wy_nm, growth_nm=0.0):
    return (wx_nm + growth_nm) * (wy_nm + growth_nm) * 1e-6


def ej_from_square(square_um, ra, growth_nm=0.0, delta_uev=DELTA_UEV):
    area = area_square(square_um, growth_nm)
    rn = ra / area
    return dict(square_um=square_um, area_um2=area, rn_ohm=rn, ej_ghz=jjm.ej_ghz(rn / 1e3, delta_uev))


def square_from_ej(ej_ghz, ra, growth_nm=0.0, delta_uev=DELTA_UEV, finger_x_nm=FINGER_X_NM,
                   finger_y_nm=FINGER_Y_NM):
    """Mask square side (um, rounded to the 1 nm grid) for a target EJ/h of one JJ."""
    _positive(ej_ghz=ej_ghz, ra=ra)
    rn = jjm.rn_kohm(ej_ghz, delta_uev) * 1e3
    area = ra / rn
    side = sqrt(area) - growth_nm * 1e-3
    applied = round(side * 1e3 / GRID_NM) * GRID_NM * 1e-3
    if applied * 1e3 < max(finger_x_nm, finger_y_nm):
        raise ValueError(f'EJ/h = {ej_ghz} GHz needs square {applied * 1e3:.0f} nm, smaller than the fingers; '
                         'use junction_style="stub" or a higher-RA process')
    got = ej_from_square(applied, ra, growth_nm, delta_uev)
    return dict(ej_target_ghz=ej_ghz, rn_target_ohm=rn, area_target_um2=area, square_um=applied,
                ej_applied_ghz=got['ej_ghz'], rn_applied_ohm=got['rn_ohm'], area_applied_um2=got['area_um2'])


def ra_band(rows=CALIBRATION_ROWS, types=DEFAULT_TYPES, **filt):
    """Interquartile RA range (Ohm um^2) of the accepted rows: the EJ uncertainty band."""
    ras = sorted(r['ra'] for r in fit_ra(rows, types, **filt)['rows'])
    q = statistics.quantiles(ras, n=4, method='inclusive') if len(ras) > 1 else [ras[0]] * 3
    return q[0], q[2]


def design_request(ej_ghz, ra, band=None, growth_nm=0.0, delta_uev=DELTA_UEV):
    """Designer EJ -> the one fab parameter to change, nearest PCM test square, and EJ band."""
    r = square_from_ej(ej_ghz, ra, growth_nm, delta_uev)
    s = r['square_um']
    near = min(PCM_SQUARES_UM, key=lambda p: abs(p - s))
    out = dict(r, nearest_pcm_square_um=near,
               option=f'jj_square_size={s * 1e3:.0f}nm')
    if band:
        lo, hi = (ej_from_square(s, ra_x, growth_nm, delta_uev)['ej_ghz'] for ra_x in (band[1], band[0]))
        out['ej_band_ghz'] = (lo, hi)
    return out


def component_options(ej1, ej2=None, **kw):
    """``TransmonJunctionManhattan`` options for one JJ (ej2=None) or a SQUID."""
    opts = dict(junction_style='square', squid='False' if ej2 is None else 'True',
                jj1_square_size=f"{square_from_ej(ej1, **kw)['square_um'] * 1e3:.0f}nm")
    if ej2 is not None:
        opts['jj2_square_size'] = f"{square_from_ej(ej2, **kw)['square_um'] * 1e3:.0f}nm"
    return opts


def load_calibration(path=None) -> dict:
    """Load Manhattan calibration block from ``calibration/jj_calibration.json`` if present."""
    import json

    cal_path = Path(path) if path else Path(__file__).resolve().parents[2] / 'calibration' / 'jj_calibration.json'
    if not cal_path.is_file():
        return dict(delta_uev=DELTA_UEV, default_types=list(DEFAULT_TYPES), growth_nm=0.0,
                    filter=dict(FILTER), source=SOURCE, rows=[list(r) for r in CALIBRATION_ROWS],
                    status='builtin_fallback')
    data = json.loads(cal_path.read_text(encoding='utf-8'))
    return dict(data['manhattan'])


def _positive(**values):
    bad = [k for k, v in values.items() if not (isfinite(v) and v > 0)]
    if bad:
        raise ValueError(f'{", ".join(bad)} must be positive and finite')


# ---------------------------------------------------------------- CLI
def _print_fit(rows):
    parsed = parse_rows(rows)
    print(f'Source: {SOURCE}; A = W1 * W2; filter: std <= {FILTER["max_std_pct"]} %, '
          f'{FILTER["r_min_ohm"]/1e3:g}-{FILTER["r_max_ohm"]/1e3:g} kOhm')
    print('| die | location | W1-W2 (nm) | A (um^2) | Rn (Ohm) | std (%) | Rn*A (Ohm um^2) | Rn*W1 / Rn*W2 (kOhm um) | used |')
    print('|---|---|---|---:|---:|---:|---:|---:|---|')
    for r in parsed:
        print(f"| {r['die']} | {r['location']} | {r['w1_nm']:.0f}-{r['w2_nm']:.0f} | {r['area_um2']:.4f} | "
              f"{r['r_ohm']:.0f} | {r['std_pct']:.2f} | {r['ra']:.0f} | "
              f"{r['r_ohm'] * r['w1_nm'] * 1e-6:.2f} / {r['r_ohm'] * r['w2_nm'] * 1e-6:.2f} | "
              f"{'yes' if accepted(r) else 'no'} |")
    for types in (('T',), ('F',), ('T', 'F')):
        f = fit_ra(rows, types)
        print(f"RA[{'+'.join(types)}] = {f['ra']:.0f} Ohm um^2 (median of {f['n']}; "
              f"range {f['ra_min']:.0f}-{f['ra_max']:.0f})")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n', 1)[0])
    ap.add_argument('--ej', type=float, nargs='+', help='target EJ/h per JJ (GHz) -> square size')
    ap.add_argument('--square', type=float, nargs='+', help='square size (um) -> EJ')
    ap.add_argument('--squid', type=float, nargs=2, metavar=('EJ_SUM', 'D'), help='SQUID EJ_sum (GHz), asymmetry d')
    ap.add_argument('--sweep', action='store_true', help='PCM v3 square sizes -> A, Rn, EJ')
    ap.add_argument('--fit', action='store_true', help='print the RA calibration table')
    ap.add_argument('--xlsx', help='reload calibration rows from a summary workbook (openpyxl)')
    ap.add_argument('--type', choices=('T', 'F', 'all'), default='T', help='device types used for RA (default T)')
    ap.add_argument('--ra', type=float, help='override RA (Ohm um^2)')
    ap.add_argument('--growth-nm', type=float, default=0.0, help='square side growth (nm), default 0')
    ap.add_argument('--delta-uev', type=float, default=DELTA_UEV)
    a = ap.parse_args()

    rows = load_xlsx(a.xlsx) if a.xlsx else CALIBRATION_ROWS
    if a.fit:
        _print_fit(rows)
    types = ('T', 'F') if a.type == 'all' else (a.type,)
    ra = a.ra if a.ra else fit_ra(rows, types)['ra']
    band = None if a.ra else ra_band(rows, types)
    src = 'user --ra' if a.ra else (f"median of {'+'.join(types)} rows, IQR {band[0]:.0f}-{band[1]:.0f}; "
                                    'estimate, not Manhattan-square data')
    kw = dict(ra=ra, growth_nm=a.growth_nm, delta_uev=a.delta_uev)
    print(f'RA = {ra:.0f} Ohm um^2 ({src}); growth = {a.growth_nm:g} nm; Delta = {a.delta_uev:g} ueV')

    if a.sweep or not (a.ej or a.square or a.squid or a.fit):
        print('| square (um) | A (um^2) | Rn (Ohm) | EJ/h (GHz) |\n|---:|---:|---:|---:|')
        for s in PCM_SQUARES_UM:
            r = ej_from_square(s, **kw)
            print(f"| {s:g} | {r['area_um2']:.3f} | {r['rn_ohm']:.0f} | {r['ej_ghz']:.2f} |")
    for s in a.square or ():
        r = ej_from_square(s, **kw)
        print(f"square {s:g} um: A = {r['area_um2']:.4f} um^2, Rn = {r['rn_ohm']:.0f} Ohm, EJ/h = {r['ej_ghz']:.3f} GHz")
    requests = [(f'EJ/h {ej:g} GHz', ej) for ej in a.ej or ()]
    if a.squid:
        ej1, ej2 = jjm.squid_branches(*a.squid)
        requests += [(f'SQUID branch jj1 (EJ1 = {ej1:.3f} GHz)', ej1), (f'SQUID branch jj2 (EJ2 = {ej2:.3f} GHz)', ej2)]
    if requests:
        print('\nFab request - PCM v3 Manhattan: change ONLY the junction square side; fingers stay 120 / 100 nm.')
        print('| request | Rn target (Ohm) | junction square side | TransmonJunctionManhattan option '
              '| nearest PCM test square | EJ/h if RA in IQR (GHz) |')
        print('|---|---:|---:|---|---:|---|')
        for label, ej in requests:
            r = design_request(ej, ra, band, a.growth_nm, a.delta_uev)
            b = f"{r['ej_band_ghz'][0]:.1f}-{r['ej_band_ghz'][1]:.1f}" if band else '-'
            opt = r['option'].replace('jj_', 'jj2_' if 'jj2' in label else 'jj1_')
            print(f"| {label} | {r['rn_applied_ohm']:.0f} | {r['square_um'] * 1e3:.0f} nm x "
                  f"{r['square_um'] * 1e3:.0f} nm | `{opt}` | {r['nearest_pcm_square_um']:g} um | {b} |")


if __name__ == '__main__':
    main()
