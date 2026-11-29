# -*- coding: utf-8 -*-
r"""Design13 Surface-17 wrapper for the general `code/flux/flux_crosstalk_model.py` library.

Feeds Design13 r9's 24 FloatingTunableCoupler positions and straight-T dimensions into the shared
Biot-Savart predictor, calibrates to the r9 HFSS benchmark (`M_own=0.732 pH`, `0.20% / 0.03%`),
and evaluates r9 vs. optimized 24-coupler orientations.
"""
from __future__ import annotations

from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'code' / 'general'))
import project_paths
project_paths.configure(__file__)
DESIGN = project_paths.design_dir(__file__)

import build as d13_build
from flux_crosstalk_model import (
    FluxSite, MagnetostaticCrosstalkModel, SquidLoop, make_t_flux_line, plot_crosstalk_report,
)


def _r9_coupler_elements(arm_imbalance: float = 0.0):
    """Build Design13 r9 rail-SQUID loop + straight-T flux line elements (um)."""
    W, H, gp, gab, Rc = 230.0, 180.0, 12.0, 6.0, 24.0
    w_r, sq_gap, sq_sp, lb = 8.0, 20.0, 60.0, 6.0
    y_rail_top = -(0.5 * H - gp) + w_r
    y_a = y_rail_top + sq_gap
    x_s = -(0.5 * gab + 6.0 + 0.5 * lb + 0.5 * sq_sp)

    squid = SquidLoop.from_rect(x_s - 0.5 * sq_sp, x_s + 0.5 * sq_sp, y_rail_top, y_a)
    fbl_x = x_s + 0.5 * sq_sp + 15.0
    half = min(fbl_x - (x_s - 0.5 * sq_sp - 15.0), (0.5 * W - Rc) - fbl_x)
    y_bar = -(0.5 * H + 6.0 + 5.0)
    fbl = make_t_flux_line(half, half, y_bar, feed_x_um=fbl_x, arm_imbalance=arm_imbalance)
    return fbl, squid


def build_surface17_sites(arm_imbalance: float = 0.0) -> list[FluxSite]:
    fbl, squid = _r9_coupler_elements(arm_imbalance)
    sites = []
    for na, nb in d13_build._surface17_edges():
        qa, qb = d13_build.SURFACE17_QUBITS[na], d13_build.SURFACE17_QUBITS[nb]
        xm = 0.5 * (qa['i'] + qb['i']) * d13_build.PITCH_MM
        ym = 0.5 * (qa['j'] + qb['j']) * d13_build.PITCH_MM
        is_horiz = (qa['j'] == qb['j'])
        ori = float(d13_build._coupler_orientation(na, nb, xm, ym, is_horiz))
        allowed = (0.0, 180.0) if is_horiz else (90.0, 270.0)
        sites.append(FluxSite(f'TC_{na}_{nb}', (xm, ym), ori, allowed, fbl, squid))
    return sites


def main():
    def _ref_pair(imb):
        fbl, sq = _r9_coupler_elements(imb)
        return (FluxSite('TC_E', (1.0, 0.0), 0.0, (0.0, 180.0), fbl, sq),
                FluxSite('TC_N', (0.0, 1.0), 270.0, (90.0, 270.0), fbl, sq))

    model = MagnetostaticCrosstalkModel()
    sa0, sb0 = _ref_pair(0.0)
    cal = model.calibrate_own_and_far(sa0, sb0, 0.732, 0.20, 0.03, rebuild_pair_for_imbalance=_ref_pair)
    print('Calibrated to r9 HFSS:', {k: round(v, 4) for k, v in cal.items()})

    sites = build_surface17_sites(arm_imbalance=cal['arm_imbalance'])
    oris_r9 = [s.orientation_deg for s in sites]
    _, xt_r9 = model.crosstalk_matrix(sites, oris_r9)
    oris_opt, xt_opt = model.optimize_orientations(sites, neighbor_cutoff_mm=2.1, seed=13)

    for label, mat in (('r9 current', xt_r9), ('optimized ', xt_opt)):
        off = mat[~np.eye(len(mat), dtype=bool)]
        print(f'  {label}: max = {np.max(off):.4f} %, p95 = {np.percentile(off, 95):.4f} %, mean = {np.mean(off):.4f} %')
    flips = [(s.name, int(oris_r9[i]), int(oris_opt[i]))
             for i, s in enumerate(sites) if abs(oris_r9[i] - oris_opt[i]) > 1.0]
    print(f'  Flipped ({len(flips)}/{len(sites)}): {flips}')

    out_png = DESIGN / 'fig' / 'flux_crosstalk_map.png'
    plot_crosstalk_report(sites, oris_r9, xt_r9, oris_opt, xt_opt, out_png,
                          title='Design13 Surface-17 — General Biot-Savart 24x24 Flux Crosstalk & Orientation Optimizer')
    print(f'SAVED: {out_png}')


if __name__ == '__main__':
    main()
