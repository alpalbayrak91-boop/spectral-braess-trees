#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Alp Albayrak
# SPDX-License-Identifier: MIT
"""Unit tests for exact Kemeny-Braess vs normalised-Laplacian sg-Braess census."""

from __future__ import annotations

import ast
import json
import pathlib
import sys
import unittest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from tools import kemeny_vs_sg_braess_census as mod


class TestKemenyVsSgBraessCensus(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.data_path = REPO_ROOT / "data" / "kemeny_vs_sg_braess_n14.json"
        cls.saved = json.loads(cls.data_path.read_text(encoding="utf-8"))
        cls.live_stdlib = mod.run_census(max_n=9, orbit_max_n=9, engine="stdlib")

    def test_01_p7_minimal_divergence_witness_exact(self) -> None:
        w = self.live_stdlib["p7_minimal_sg_only_witness"]
        self.assertEqual(w["graph"], "P_7 + (v_0, v_2)")
        self.assertEqual(w["kappa_P7_exact"], "73/6")
        self.assertEqual(w["kappa_P7_plus_v0v2_exact"], "254/21")
        self.assertEqual(w["delta_kappa_exact"], "-1/14")
        self.assertEqual(w["delta_sg_sign_exact"], -1)
        self.assertAlmostEqual(w["Fq_sign_flip_q_star"], 1.134657, places=5)
        self.assertEqual(w, self.saved["p7_minimal_sg_only_witness"])

    def test_02_live_stdlib_matches_saved_rows_n4_to_n9(self) -> None:
        self.assertEqual(self.live_stdlib["engine"], "stdlib")
        self.assertEqual(self.live_stdlib["per_n"], self.saved["per_n"][:6])

    def test_03_exact_aut_chord_orbits_n10(self) -> None:
        trees_10 = mod.generate_unlabeled_trees(10)[10]
        self.assertEqual(len(trees_10), 106)
        orbits_10 = 0
        for edges_t in trees_10:
            edge_set = {(u, v) if u < v else (v, u) for u, v in edges_t}
            adj = [[] for _ in range(10)]
            for u, v in edges_t:
                adj[u].append(v)
                adj[v].append(u)
            nonedges = [
                (u, v) for u in range(10) for v in range(u + 1, 10) if (u, v) not in edge_set
            ]
            orbits_10 += mod.count_chord_orbits_stdlib(adj, 10, nonedges)
        self.assertEqual(orbits_10, 1987)

    def test_04_saved_n14_invariants_and_one_way_inclusion(self) -> None:
        rows = self.saved["per_n"]
        self.assertEqual([r["n"] for r in rows], list(range(4, 15)))
        tot = self.saved["totals"]
        self.assertEqual(tot["trees"], 5444)
        self.assertEqual(tot["labeled_nonedges"], 379012)
        self.assertEqual(tot["kappa_braess_total"], 47234)
        self.assertEqual(tot["kappa_braess_with_strict_sg_decrease"], 46424)
        self.assertEqual(tot["kappa_braess_with_exact_sg_tie"], 810)
        self.assertEqual(tot["kappa_braess_with_strict_sg_increase"], 0)
        self.assertEqual(tot["sg_braess_total"], 91651)
        self.assertEqual(
            tot["sg_only_with_strict_kappa_improvement_dk_neg_cumulative"], 45062
        )
        self.assertEqual(tot["sg_only_with_exact_kappa_tie_dk_zero_cumulative"], 165)

        for r in rows:
            self.assertEqual(
                r["kappa_braess"],
                r["both_braess_dk_pos_dsg_neg"] + r["kappa_pos_sg_exact_tie"],
            )
            self.assertEqual(
                r["sg_braess"],
                r["both_braess_dk_pos_dsg_neg"]
                + r["sg_only_dk_neg"]
                + r["sg_only_dk_zero"],
            )

        self.assertEqual(sum(r["trees"] for r in rows), tot["trees"])
        self.assertEqual(sum(r["labeled_nonedges"] for r in rows), tot["labeled_nonedges"])
        self.assertEqual(sum(r["kappa_braess"] for r in rows), tot["kappa_braess_total"])
        self.assertEqual(sum(r["sg_braess"] for r in rows), tot["sg_braess_total"])

    def test_05_no_bare_asserts_and_svg_figure_present(self) -> None:
        src_py = (REPO_ROOT / "tools" / "kemeny_vs_sg_braess_census.py").read_text(
            encoding="utf-8"
        )
        tree = ast.parse(src_py)
        assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        self.assertEqual(assert_nodes, [])

        svg_path = REPO_ROOT / "figures" / "kemeny_vs_sg_braess_n14.svg"
        self.assertTrue(svg_path.is_file())
        svg_txt = svg_path.read_text(encoding="utf-8")
        self.assertIn("379,012", svg_txt)
        self.assertIn("P_7 + (v_0, v_2)", svg_txt)


    def test_06_n15_unique_counterexample_witness_exact(self) -> None:
        w = mod.verify_n15_counterexample_exact(use_numpy=False)
        self.assertEqual(w["graph"], "T_15* + (6, 7)")
        self.assertEqual(w["kappa_T_exact"], "577/14")
        self.assertEqual(w["kappa_T_plus_chord_exact"], "1237/30")
        self.assertEqual(w["delta_kappa_exact"], "2/105")
        self.assertEqual(w["delta_sg_sign_exact"], 1)
        self.assertEqual(w["sturm_separator_exact"], "167/4000")
        self.assertEqual(w["sturm_roots_T_in_0_to_sep"], 1)
        self.assertEqual(w["sturm_roots_G_in_0_to_sep"], 0)
        self.assertAlmostEqual(w["Fq_sign_flip_q_star_star"], 2.641967, places=5)
        saved_n15 = json.loads(
            (REPO_ROOT / "data" / "kemeny_vs_sg_braess_n15_witness.json").read_text(
                encoding="utf-8"
            )
        )
        self.assertEqual(w, saved_n15["n15_minimal_counterexample_witness"])

    def test_07_n15_tree_generation_and_saved_n15_census_invariants(self) -> None:
        trees_15 = mod.generate_unlabeled_trees(15)[15]
        self.assertEqual(len(trees_15), 7741)
        saved15 = json.loads(
            (REPO_ROOT / "data" / "kemeny_vs_sg_braess_n15.json").read_text(encoding="utf-8")
        )
        self.assertEqual(saved15["max_n"], 15)
        tot = saved15["totals"]
        self.assertEqual(tot["trees"], 13185)
        self.assertEqual(tot["labeled_nonedges"], 1083443)
        self.assertEqual(tot["kappa_braess_total"], 130273)
        self.assertEqual(
            tot["kappa_braess_total"],
            tot["kappa_braess_with_strict_sg_decrease"]
            + tot["kappa_braess_with_exact_sg_tie"]
            + tot["kappa_braess_with_strict_sg_increase"],
        )
        self.assertEqual(tot["kappa_braess_with_strict_sg_increase"], 1)
        rows15 = saved15["per_n"]
        self.assertEqual([r["n"] for r in rows15], list(range(4, 16)))
        for r in rows15:
            self.assertEqual(
                r["kappa_braess"],
                r["both_braess_dk_pos_dsg_neg"]
                + r["kappa_pos_sg_exact_tie"]
                + r["kappa_pos_sg_strict_inc"],
            )

if __name__ == "__main__":
    unittest.main()
