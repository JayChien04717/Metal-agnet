"""Unit tests for routing, DRC engine, fab orchestrator helpers, optimizer, and gdstk XMark."""
from __future__ import annotations

import math
from pathlib import Path
import sys
import tempfile
import unittest

import gdstk
import numpy as np
from shapely.geometry import LineString, Polygon, box

ROOT = Path(__file__).resolve().parents[1]
for sub in ('code/layout', 'code/fab', 'code/general', 'code/resonator', 'pattern design', 'pattern design/marker'):
    p = str(ROOT / sub)
    if p not in sys.path:
        sys.path.insert(0, p)

import chip_drc_engine as drc  # noqa: E402
import cpw_clearance  # noqa: E402
import deliver_wafer  # noqa: E402
import metal_width  # noqa: E402
import octi_accel  # noqa: E402
import octi_pathfinder as opf  # noqa: E402
import param_optimizer as popt  # noqa: E402
import purcell_readout_model as prm  # noqa: E402
import wafer_tone_helpers as wth  # noqa: E402
import xmark  # noqa: E402


class TestOctiPathfinder(unittest.TestCase):
    def test_numba_matches_python_astar(self):
        g = opf.FastOctiGrid(-2.0, 2.0, -2.0, 2.0, h=0.2)
        g.add_static_hard(box(-0.3, -0.8, 0.3, 0.8))
        p_numba, _ = g.route('n1', (-1.4, 0.0), 0, [((1.4, 0.0), 0, 'g')],
                             start_is_anchor=True, allow_crossings=False, use_accel=True)
        p_py, _ = g.route('n1', (-1.4, 0.0), 0, [((1.4, 0.0), 0, 'g')],
                          start_is_anchor=True, allow_crossings=False, use_accel=False)
        len_numba = LineString(p_numba).length
        len_py = LineString(p_py).length
        self.assertAlmostEqual(len_numba, len_py, places=5)

    def test_congestion_history_detours(self):
        g = opf.FastOctiGrid(-2.0, 2.0, -2.0, 2.0, h=0.2)
        p_direct, _ = g.route('n1', (-1.4, 0.0), 0, [((1.4, 0.0), 0, 'g')],
                              start_is_anchor=True, allow_crossings=False)
        g.bump_congestion([(0.0, 0.0)], radius=0.6, weight=20.0)
        p_detour, _ = g.route('n1', (-1.4, 0.0), 0, [((1.4, 0.0), 0, 'g')],
                              start_is_anchor=True, allow_crossings=False)
        self.assertGreater(LineString(p_detour).distance(LineString([(0, 0), (0, 0.001)])), 0.3)
        self.assertLess(LineString(p_direct).distance(LineString([(0, 0), (0, 0.001)])), 0.05)

    def test_bundle_offsets_keep_constant_pitch(self):
        guide = [(0.0, 0.0), (1.0, 0.0), (2.0, 1.0), (3.0, 1.0)]
        lanes = opf.offset_bundle_polylines(guide, n_lanes=3, pitch_mm=0.2)
        self.assertEqual(len(lanes), 3)
        for k in range(2):
            d = LineString(lanes[k]).distance(LineString(lanes[k + 1]))
            self.assertAlmostEqual(d, 0.2, places=6)

    def test_enforce_min_segment_respects_clearance(self):
        poly = [(0.0, 0.0), (1.0, 0.0), (1.05, 0.05), (1.05, 1.0)]
        obs = box(0.95, -0.05, 1.02, 0.02)
        out_unsafe = opf.enforce_min_segment(poly, 0.2, obstacle_geom=None)
        out_safe = opf.enforce_min_segment(poly, 0.2, obstacle_geom=obs, clearance_mm=0.15)
        self.assertEqual(len(out_unsafe), 3)
        self.assertGreaterEqual(len(out_safe), len(out_unsafe))


class TestCpwClearanceAndDrc(unittest.TestCase):
    def test_channel_aware_priority0_clearance(self):
        nets = {
            'p1': {'polys': [[(0, 0), (2, 0)]], 'priority': 0, 'channel': 'ch1'},
            'r1': {'polys': [[(0, 0.05), (2, 0.05)]], 'priority': 0, 'channel': 'ch1'},
            'r2': {'polys': [[(0, 0.12), (2, 0.12)]], 'priority': 0, 'channel': 'ch2'},
        }
        bad = cpw_clearance.clearance_violations(nets, d_min=0.18)
        pairs = {frozenset((a, b)) for _, a, b, _, _ in bad}
        self.assertNotIn(frozenset(('p1', 'r1')), pairs)
        self.assertIn(frozenset(('p1', 'r2')), pairs)

    def test_ground_island_detection_and_gds_drc(self):
        die = box(-5000, -5000, 5000, 5000)
        moat = box(-300, -300, 300, 300)
        island = box(-150, -150, 150, 150)
        metal = die.difference(moat).union(island)
        found = drc.find_isolated_ground_islands(metal, min_island_area_um2=100.0)
        self.assertEqual(len(found), 1)
        self.assertAlmostEqual(found[0]['gap_to_ground_um'], 150.0, delta=0.5)

        with tempfile.TemporaryDirectory() as td:
            gds_p = Path(td) / 'chip.gds'
            lib = gdstk.Library(unit=1e-6, precision=1e-9)
            top = lib.new_cell('TOP')
            for g in (metal.geoms if hasattr(metal, 'geoms') else [metal]):
                if isinstance(g, Polygon):
                    if not g.interiors:
                        top.add(gdstk.Polygon(list(g.exterior.coords)[:-1], layer=1))
                    else:
                        outer = gdstk.Polygon(list(g.exterior.coords)[:-1], layer=1)
                        holes = [gdstk.Polygon(list(h.coords)[:-1], layer=1) for h in g.interiors]
                        top.add(*gdstk.boolean([outer], holes, 'not', layer=1))
            lib.write_gds(str(gds_p))
            rep = drc.check_gds(gds_p)
            rules = {i.rule for i in rep.issues}
            self.assertIn('B9', rules)
            html_out = drc.write_html_report(rep, Path(td) / 'drc.html')
            self.assertTrue(html_out.is_file())
            lydrc_out = drc.write_klayout_drc(Path(td) / 'rules.lydrc')
            self.assertIn('B9_isolated_ground_island', lydrc_out.read_text(encoding='utf-8'))

    def test_ground_island_l22_and_l30_stitching(self):
        die = box(-2000, -2000, 2000, 2000)
        moat = box(-300, -300, 300, 300)
        island = box(-150, -150, 150, 150)
        metal = die.difference(moat).union(island)

        # Unstitched -> 1 isolated island
        self.assertEqual(len(drc.find_isolated_ground_islands(metal, die_box_um=(-2000, -2000, 2000, 2000))), 1)

        # Bridged by an L22 ground-stitching airbridge -> 0 isolated islands
        bridge = box(100, -10, 350, 10)
        self.assertEqual(len(drc.find_isolated_ground_islands(
            metal, die_box_um=(-2000, -2000, 2000, 2000), tie_polys=[bridge]
        )), 0)

        # Cross-tier L30 bump stitching to a solid facing ground plane -> 0 isolated islands
        bump = box(-20, -20, 20, 20)
        self.assertEqual(len(drc.find_isolated_ground_islands(
            metal, die_box_um=(-2000, -2000, 2000, 2000),
            cross_tier_metal_parts=[die], cross_tier_ties=[bump]
        )), 0)

    def test_metal_width_and_etch_gap_3_4_um_rules(self):
        import warnings

        self.assertEqual(metal_width.MIN_METAL_WIDTH_UM, 3.0)
        self.assertEqual(metal_width.RECOMMENDED_METAL_WIDTH_UM, 4.0)
        self.assertEqual(metal_width.MIN_ETCH_GAP_UM, 3.0)
        self.assertEqual(metal_width.RECOMMENDED_ETCH_GAP_UM, 4.0)

        # < 3 um raises hard error
        with self.assertRaises(metal_width.MetalWidthError):
            metal_width.require_strip('test', 'strip', 2.8, metal_width.MIN_METAL_WIDTH_UM,
                                      recommended=metal_width.RECOMMENDED_METAL_WIDTH_UM)

        # 3..4 um emits warning (passes hard gate)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            metal_width.require_strip('test', 'strip', 3.5, metal_width.MIN_METAL_WIDTH_UM,
                                      recommended=metal_width.RECOMMENDED_METAL_WIDTH_UM)
            self.assertEqual(len(w), 1)

        # >= 4 um passes silently
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            metal_width.require_strip('test', 'strip', 4.2, metal_width.MIN_METAL_WIDTH_UM,
                                      recommended=metal_width.RECOMMENDED_METAL_WIDTH_UM)
            self.assertEqual(len(w), 0)

        # Etch gap detection via narrow_gaps()
        slot_2p5 = box(-10.0, -1.25, 10.0, 1.25)
        self.assertGreaterEqual(len(metal_width.narrow_gaps(slot_2p5, 3.0)), 1)
        slot_3p5 = box(-10.0, -1.75, 10.0, 1.75)
        self.assertEqual(len(metal_width.narrow_gaps(slot_3p5, 3.0)), 0)
        self.assertGreaterEqual(len(metal_width.narrow_gaps(slot_3p5, 4.0)), 1)

        with tempfile.TemporaryDirectory() as td:
            lydrc = drc.write_klayout_drc(Path(td) / 'rules.lydrc')
            txt = lydrc.read_text(encoding='utf-8')
            self.assertIn('metal.width(3.00.um', txt)
            self.assertIn('metal.width(4.00.um', txt)
            self.assertIn('metal.space(3.00.um', txt)
            self.assertIn('metal.space(4.00.um', txt)

    def test_xmark_gdstk_text_geometry(self):
        g = xmark.text_geometry('FTF07', 150.0)
        self.assertFalse(g.is_empty)
        self.assertGreater(g.area, 1000.0)


class TestFabHelpers(unittest.TestCase):
    def test_wafer_helpers_and_delivery_dry_run(self):
        info = {
            'street_width_um': 200.0,
            'pitch_um': [10200.0, 10200.0],
            'die_slot_size_um': [10000.0, 10000.0],
            'dies': [
                {'die_id': 'D00', 'design': 'D2', 'cell': 'W_D00', 'centre_um': [0.0, 10200.0]},
                {'die_id': 'D01', 'design': 'D3', 'cell': 'W_D01', 'centre_um': [0.0, 0.0]},
            ],
            'alignment_cross': {'span_um': 250.0, 'centres_um': [[5100.0, 5100.0]]},
        }
        self.assertEqual(wth.validate_street_geometry(info), 200_000)
        self.assertEqual(wth.check_die_id_order(info), ['D00', 'D01'])
        self.assertEqual(wth.cross_reach_nm(info['alignment_cross']), 125_000)
        exp = wth.expected_placements(info)
        self.assertEqual(sum(exp.values()), 3)

        rc = deliver_wafer.main([
            '--date', '20261224', '--source', 'test', '--site', 'NTHU',
            '--input', 'D2=dummy.gds', '--dry-run',
        ])
        self.assertEqual(rc, 0)


class TestClosedLoopOptimizer(unittest.TestCase):
    def test_hybrid_purcell_spec_optimization_with_drc(self):
        params = [
            popt.ParamSpec('L_p', 3.5, 5.2, 4.0),
            popt.ParamSpec('L_r', 3.5, 5.2, 4.8),
            popt.ParamSpec('c_p_fF', 20.0, 80.0, 35.0),
            popt.ParamSpec('cj_fF', 0.5, 5.0, 1.5),
        ]
        targets = [
            popt.TargetSpec('f_p', 6.50, tolerance=0.005),
            popt.TargetSpec('f_r', 6.60, tolerance=0.005),
            popt.TargetSpec('kappa_p', 20.0, tolerance=0.2),
            popt.TargetSpec('J', 12.0, tolerance=0.2),
        ]

        def evaluator(p, _design):
            f_p = prm.tapped_lambda4_f(p['L_p'], 0.3, c_end_fF=p['c_p_fF'])
            f_r = prm.tapped_lambda4_f(p['L_r'], 0.3, c_end_fF=25.0)
            kp = prm.kappa_hanger(f_p, p['c_p_fF'])
            j = prm.j_hammer(0.5 * (f_p + f_r), p['cj_fF'], p['L_p'], 0.3, p['c_p_fF'], p['L_r'], 0.3, 25.0)
            return {'f_p': f_p, 'f_r': f_r, 'kappa_p': kp, 'J': j}

        res = popt.closed_loop_optimize(
            params, targets, evaluator, method='hybrid',
            builder=lambda p: p,
            drc_fn=lambda p: p['L_p'] >= 3.6 and p['L_r'] >= 3.6,
            n_init=6, n_iter=8, max_nfev=40, seed=42,
        )
        self.assertTrue(res.drc_passed)
        self.assertTrue(res.success, f'Optimizer failed: {res.best_metrics}')
        self.assertAlmostEqual(res.best_metrics['f_p'], 6.50, delta=0.005)
        self.assertAlmostEqual(res.best_metrics['f_r'], 6.60, delta=0.005)
        self.assertAlmostEqual(res.best_metrics['kappa_p'], 20.0, delta=0.2)
        self.assertAlmostEqual(res.best_metrics['J'], 12.0, delta=0.2)


if __name__ == '__main__':
    unittest.main()
