"""Unit tests for core physics models: JJ sizing, Purcell readout, Q3D cap matrix, flux & London PEEC."""
from __future__ import annotations

import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
for sub in ('code/qubit', 'code/resonator', 'code/flux'):
    p = str(ROOT / sub)
    if p not in sys.path:
        sys.path.insert(0, p)

import cap_matrix  # noqa: E402
import flux_crosstalk_model as fcm  # noqa: E402
import flux_peec_london as fpl  # noqa: E402
import jj_resistance_model as jjm  # noqa: E402
import manhattan_jj_model as mjm  # noqa: E402
import purcell_readout_model as prm  # noqa: E402


class TestJJModels(unittest.TestCase):
    def test_dolan_self_check_and_calibration(self):
        self.assertTrue(jjm.self_check())
        cal = jjm.load_calibration()
        self.assertAlmostEqual(cal['ra_ohm_um2'], 625.0)
        band = jjm.ej_uncertainty_band(80.0, 200.0, ra_rel_std=0.1, growth_std_nm=5.0)
        self.assertLess(band['ej_band_ghz'][0], band['ej_ghz'])
        self.assertGreater(band['ej_band_ghz'][1], band['ej_ghz'])

    def test_manhattan_calibration_and_roundtrip(self):
        cal = mjm.load_calibration()
        self.assertGreater(len(cal['rows']), 10)
        fit = mjm.fit_ra(cal['rows'], types=('T',))
        self.assertEqual(fit['n'], 8)
        sq = mjm.square_from_ej(12.0, ra=fit['ra'])
        self.assertAlmostEqual(sq['ej_applied_ghz'], 12.0, delta=0.15)


class TestPurcellReadoutModel(unittest.TestCase):
    def test_tapped_lambda4_roundtrip_and_heavy_load(self):
        for c_end in (5.0, 40.0, 120.0):
            f_target = 6.5
            L = prm.length_for_f(f_target, tap_mm=0.5, c_end_fF=c_end, stub_mm=0.1, c_stub_fF=2.0)
            f_got = prm.tapped_lambda4_f(L, tap_mm=0.5, c_end_fF=c_end, stub_mm=0.1, c_stub_fF=2.0)
            self.assertAlmostEqual(f_got, f_target, places=5)

    def test_trim_slope_negative_and_realistic(self):
        L = prm.length_for_f(6.8, tap_mm=0.4, c_end_fF=10.0)
        s = prm.trim_slope(L, tap_mm=0.4, c_end_fF=10.0)
        self.assertLess(s, -0.8)
        self.assertGreater(s, -3.0)

    def test_coupling_helpers(self):
        kp = prm.kappa_hanger(6.5, 40.0)
        kr = prm.kappa_readout(15.0, kp, delta_mhz=0.0)
        self.assertGreater(kp, 5.0)
        self.assertAlmostEqual(kr, 4.0 * 15.0**2 / kp, places=6)
        j = prm.j_hammer(6.5, 2.0, 4.4, 0.3, 15.0, 4.4, 0.3, 15.0)
        self.assertGreater(j, 1.0)
        pj = prm.parallel_j(6.5, [dict(spacing_um=200.0, zp=(0.0, 0.3), zr=(0.3, 0.0))], 4.4, 15.0, 4.4, 15.0)
        self.assertGreater(pj['J_max'], 0.0)
        self.assertLess(pj['J_max'], 1.0)


class TestCapMatrix(unittest.TestCase):
    def _synthetic_ftf(self):
        nodes = cap_matrix.DEFAULT_NODES
        n = len(nodes)
        C = np.eye(n) * 60.0
        for i in range(n - 1):
            C[i, i + 1] = C[i + 1, i] = -3.0
        C[0, 1] = C[1, 0] = -15.0
        C[3, 4] = C[4, 3] = -15.0
        # Direct readout coupling to FX1 / FX2 pads
        C[1, 5] = C[5, 1] = -2.5
        C[4, 6] = C[6, 4] = -2.5
        return pd.DataFrame(C, index=nodes, columns=nodes)

    def test_analyse_matches_analyse_modes(self):
        cmat = self._synthetic_ftf()
        old = cap_matrix.analyse(cmat, verbose=False)
        gen = cap_matrix.analyse_modes(
            cmat,
            {
                'FX1': ('pad_bot_FX1', 'pad_top_FX1'),
                'TC': 'tmon_TC',
                'FX2': ('pad_top_FX2', 'pad_bot_FX2'),
                'R1': 'readout_line_FX1',
                'R2': 'readout_line_FX2',
            },
        )
        self.assertAlmostEqual(old['Ec_FX1 [GHz]'], gen['Ec_GHz']['FX1'], places=9)
        self.assertAlmostEqual(old['Ec_TC [GHz]'], gen['Ec_GHz']['TC'], places=9)
        self.assertAlmostEqual(old['J_1c [MHz]'], gen['J_MHz']['FX1-TC'], places=9)
        self.assertAlmostEqual(old['J_12 [MHz]'], gen['J_MHz']['FX1-FX2'], places=9)

    def test_readout_g_default_z0_and_lam4(self):
        cmat = self._synthetic_ftf()
        g2 = cap_matrix.readout_g(cmat, ('pad_bot_FX1', 'pad_top_FX1'), 'readout_line_FX1',
                                  f_r=6.5e9, lam=2, verbose=False)
        g4 = cap_matrix.readout_g(cmat, ('pad_bot_FX1', 'pad_top_FX1'), 'readout_line_FX1',
                                  f_r=6.5e9, lam=4, verbose=False)
        self.assertGreater(abs(g2['g/2pi [MHz]']), 0.1)
        self.assertAlmostEqual(g4['g/2pi [MHz]'] / g2['g/2pi [MHz]'], math.sqrt(2.0), places=6)


class TestFluxAndLondonPEEC(unittest.TestCase):
    def _sites(self):
        fl_t = fcm.make_t_flux_line(40.0, 40.0, 10.0)
        # Offset SQUID loop under the right T-arm (matches real coupler SQUID coupling)
        sq = fcm.SquidLoop.from_rect(5.0, 35.0, 15.0, 40.0)
        return [
            fcm.FluxSite('S0', (-0.6, 0.0), 0.0, (0.0, 180.0), fl_t, sq),
            fcm.FluxSite('S1', (0.6, 0.0), 180.0, (0.0, 180.0), fl_t, sq),
        ]

    def test_biot_savart_and_optimizer(self):
        sites = self._sites()
        model = fcm.MagnetostaticCrosstalkModel()
        M, xt = model.crosstalk_matrix(sites)
        self.assertEqual(M.shape, (2, 2))
        self.assertGreater(abs(M[0, 0]), 0.1)
        opt_oris, xt_opt = model.optimize_orientations(sites, n_restarts=5)
        self.assertEqual(len(opt_oris), 2)
        self.assertLessEqual(np.max(xt_opt - np.eye(2) * 100.0), np.max(xt - np.eye(2) * 100.0) + 1e-9)

    def test_london_peec_screens_far_field(self):
        sites = self._sites()
        gnd = fpl.LondonGroundPlane(-1200.0, 1200.0, -800.0, 800.0, cell_um=300.0, sheet_inductance_pH_sq=0.2)
        res = gnd.mutual_pH_screened(sites[0], sites[1])
        self.assertIn('m_screen_pH', res)
        # Screening opposes free-space magnetic coupling in a solid superconducting sheet
        self.assertLessEqual(abs(res['m_total_pH']), abs(res['m_free_pH']) * 1.15)
        M, xt = gnd.crosstalk_matrix_screened(sites)
        self.assertEqual(M.shape, (2, 2))
        self.assertAlmostEqual(xt[0, 0], 100.0)

    def test_fasthenry_export_and_zc_parse(self):
        sites = self._sites()
        with tempfile.TemporaryDirectory() as td:
            inp = fpl.export_fasthenry_inp(sites, Path(td) / 'xtalk.inp', freq_hz=1e8)
            txt = inp.read_text(encoding='utf-8')
            self.assertIn('.Units um', txt)
            self.assertIn('.external', txt)

            zc = Path(td) / 'Zc.mat'
            zc.write_text(
                'Impedance matrix for frequency = 1e+08 2 x 2\n'
                'Row 0:\n'
                '0.0 + 1.25663706e-01j  0.0 + 6.28318531e-04j\n'
                'Row 1:\n'
                '0.0 + 6.28318531e-04j  0.0 + 1.25663706e-01j\n',
                encoding='utf-8',
            )
            parsed = fpl.parse_fasthenry_zc(zc)
            self.assertAlmostEqual(parsed['L_pH'][0, 0], 200.0, places=3)
            self.assertAlmostEqual(parsed['L_pH'][0, 1], 1.0, places=4)


if __name__ == '__main__':
    unittest.main()
