#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Alp Albayrak
# SPDX-License-Identifier: MIT
"""Unit tests for BLG-1BBA2187 Exact Spectral Surprise & Inverted-U Audit."""

from __future__ import annotations

import ast
import math
import pathlib
import sys
import unittest

HERE = pathlib.Path(__file__).resolve().parent
TOOLS_DIR = HERE.parent / "tools"
for candidate_dir in (HERE, TOOLS_DIR):
    if candidate_dir.is_dir() and str(candidate_dir) not in sys.path:
        sys.path.insert(0, str(candidate_dir))

import konu12_blg_1bba2187_exact_spectral_surprise_20261222 as mod


class TestBlg1bba2187ExactSpectralSurprise(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.report = mod.run_exact_spectral_audit(
            max_n=12, verify_sturm_up_to=6, full_jacobi_up_to=8
        )

    def test_01_a000055_census_and_pair_counts(self) -> None:
        self.assertEqual(self.report["total_trees_checked"], 984)
        self.assertEqual(self.report["total_non_edge_pairs_checked"], 46744)
        self.assertEqual(self.report["by_n"]["10"]["unlabeled_trees_A000055"], 106)
        self.assertEqual(self.report["by_n"]["10"]["non_edge_pairs"], 3816)

    def test_02_three_engine_agreement(self) -> None:
        checks = self.report["cross_engine_checks"]
        self.assertGreaterEqual(checks["jacobi_full_matrix_pairs_checked"], 732)
        self.assertLess(checks["max_jacobi_full_matrix_vs_golub_secular"], 1e-10)
        self.assertEqual(checks["sturm_rational_pairs_checked"], 84)
        self.assertLess(checks["max_sturm_rational_vs_golub_secular"], 1e-11)

    def test_03_rank1_surrogate_one_sided_bias_and_audit_metrics(self) -> None:
        forensics = self.report["rank1_surrogate_forensics"]
        self.assertEqual(forensics["positive_bias_violations_all"], 0)
        self.assertEqual(forensics["n4_10_pairs"], 5864)
        self.assertAlmostEqual(forensics["n4_10_mae"], 0.030763, places=5)
        self.assertAlmostEqual(forensics["n4_10_max_err"], 0.185632, places=5)
        self.assertEqual(forensics["n4_10_err_gt_005_count"], 1400)
        self.assertEqual(forensics["n4_10_err_gt_010_count"], 249)
        self.assertGreater(
            forensics["n4_10_mae_l2_component"], 4.0 * forensics["n4_10_mae_ln_component"]
        )

    def test_04_ensemble_monotonicity_S_and_abs_S(self) -> None:
        simp = self.report["simpson_aggregation_discovery"]
        self.assertTrue(simp["ensemble_monotone_decreasing_all_n"])
        self.assertTrue(simp["ensemble_abs_S_monotone_increasing_all_n"])

    def test_05_exact_unclipped_n9_and_n10_tables(self) -> None:
        n10_d = self.report["by_n"]["10"]["by_distance"]
        expected_n10 = {
            "2": -0.07026,
            "3": -0.17093,
            "4": -0.31601,
            "5": -0.44387,
            "6": -0.54909,
            "7": -0.63167,
            "8": -0.68022,
            "9": -0.73730,
        }
        for d_key, val in expected_n10.items():
            self.assertAlmostEqual(n10_d[d_key]["mean_S_exact"], val, places=5)

    def test_06_single_tree_s222_inverted_u_witness(self) -> None:
        simp = self.report["simpson_aggregation_discovery"]
        inv_seq = simp["single_tree_inverted_u_seq_n1_to_max_n"]
        self.assertEqual(inv_seq[:12], [0, 0, 0, 0, 0, 0, 1, 0, 1, 4, 9, 17])
        w0 = simp["sample_inverted_u_witnesses"][0]
        self.assertEqual(w0["n"], 7)
        self.assertEqual(w0["peak_distance"], 3)
        self.assertGreater(w0["mean_S_exact_by_d"][1], w0["mean_S_exact_by_d"][0])
        self.assertAlmostEqual(w0["mean_S_exact_by_d"][2], 0.0, places=6)

    def test_07_s222_charpoly_factorization_and_rational_bracket(self) -> None:
        edges_s222 = [(0, 1), (0, 2), (0, 3), (1, 4), (2, 5), (3, 6)]
        l_a = [[int(round(x)) for x in row] for row in mod.laplacian_list(edges_s222 + [(0, 4)], 7)]
        l_c = [[int(round(x)) for x in row] for row in mod.laplacian_list(edges_s222 + [(1, 5)], 7)]
        _, lam_a = mod.exact_sturm_l2_ln(l_a)
        _, lam_c = mod.exact_sturm_l2_ln(l_c)
        lam_0 = 3.0 + math.sqrt(2.0)
        self.assertGreater(2.0 * lam_c, lam_a + lam_0)

    def test_08_ensemble_braess_rate_peaks_at_d3(self) -> None:
        for n in range(7, 13):
            by_d = self.report["by_n"][str(n)]["by_distance"]
            rates = {int(d): by_d[d]["braess_pos_rate"] for d in by_d}
            best_d = max(rates, key=lambda d: rates[d])
            self.assertEqual(best_d, 3)

    def test_09_fiedler_and_kemeny_wiring_efficiency_interior_peaks(self) -> None:
        by_d = self.report["by_n"]["12"]["by_distance"]
        etas = {int(d): by_d[d]["mean_eta2_fiedler_per_d"] for d in by_d}
        kems = {int(d): by_d[d]["mean_kemeny_eff_per_d"] for d in by_d}
        self.assertEqual(max(etas, key=lambda d: etas[d]), 7)
        self.assertEqual(max(kems, key=lambda d: kems[d]), 10)

    def test_10_source_hygiene_zero_assert_and_zero_dollar(self) -> None:
        mod_path = pathlib.Path(mod.__file__).resolve()
        raw = mod_path.read_bytes()
        tree = ast.parse(raw.decode("utf-8"))
        assert_nodes = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))
        self.assertEqual(assert_nodes, 0)
        self.assertEqual(raw.count(36), 0)


if __name__ == "__main__":
    unittest.main()
