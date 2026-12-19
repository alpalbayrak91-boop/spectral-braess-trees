# SPDX-License-Identifier: MIT
"""Unittest suite for COI=0 Double Braess n = 4..16 verifier and n* = 16 conjecture refutation.

Runs cleanly under python3 -O -W error -m unittest. Zero ASCII-36 characters. Zero assert statements.
"""
from __future__ import annotations

import ast
import pathlib
import unittest
from fractions import Fraction

from tools import coi0_double_braess_n4_16_verifier as mod


class TestCoi0DoubleBraessN4To16(unittest.TestCase):
    def test_01_oeis_19dba7_1_db_n4_15_exact_match(self) -> None:
        expected_12 = [1, 2, 4, 7, 19, 41, 100, 230, 546, 1296, 3153, 7735]
        actual_12 = [row["db"] for row in mod.VERIFIED_CENSUS_N4_16[:12]]
        self.assertEqual(actual_12, expected_12)

    def test_02_oeis_19dba7_2_dbfree_n4_15_exact_match(self) -> None:
        expected_12 = [1, 1, 2, 4, 4, 6, 6, 5, 5, 5, 6, 6]
        actual_12 = [row["db_free"] for row in mod.VERIFIED_CENSUS_N4_16[:12]]
        self.assertEqual(actual_12, expected_12)

    def test_03_n16_extension_values(self) -> None:
        row16 = mod.VERIFIED_CENSUS_N4_16[12]
        self.assertEqual(row16["n"], 16)
        self.assertEqual(row16["trees"], 19320)
        self.assertEqual(row16["db"], 19314)
        self.assertEqual(row16["db_free"], 6)
        self.assertEqual(row16["ko"], 451)
        self.assertEqual(row16["so"], 18246)
        self.assertEqual(row16["e_db"], 229877)
        self.assertEqual(row16["chords"], 2028600)

    def test_04_ledger_partition_identities_all_n(self) -> None:
        tot_trees = 0
        tot_chords = 0
        for idx, row in enumerate(mod.VERIFIED_CENSUS_N4_16):
            n = row["n"]
            self.assertEqual(row["trees"], mod.A000055_N4_16[idx])
            self.assertEqual(row["db"] + row["db_free"], row["trees"])
            exp_chords = row["trees"] * (n - 1) * (n - 2) // 2
            self.assertEqual(row["chords"], exp_chords)
            self.assertEqual(
                row["e_db"] + row["e_ko"] + row["e_so"] + row["e_ww"],
                exp_chords,
            )
            tot_trees += row["trees"]
            tot_chords += row["chords"]
        self.assertEqual(tot_trees, 32505)
        self.assertEqual(tot_chords, 3112043)

    def test_05_jordan_free_tree_generator_matches_a000055_n4_12(self) -> None:
        free = mod.generate_free_trees_up_to(12)
        for idx, n in enumerate(range(4, 13)):
            self.assertEqual(len(free[n]), mod.A000055_N4_16[idx])

    def test_06_moment_kemeny_matches_markov_fundamental_n4_6(self) -> None:
        free = mod.generate_free_trees_up_to(6)
        for n in (4, 5, 6):
            for edges in free[n]:
                adj, _deg, dist, parent, sub_deg, s0, row_wd = mod.tree_precompute(n, edges)
                self.assertEqual(Fraction(s0, 2 * (n - 1)), mod.exact_kemeny_markov_fundamental(adj))
                for a in range(n):
                    for b in range(a + 1, n):
                        if adj[a][b]:
                            continue
                        km = mod.unicyclic_kemeny_moment(n, dist, parent, sub_deg, s0, row_wd, a, b)
                        adj[a][b] = 1
                        adj[b][a] = 1
                        kf = mod.exact_kemeny_markov_fundamental(adj)
                        adj[a][b] = 0
                        adj[b][a] = 0
                        self.assertEqual(km, kf)

    def test_07_pure_python_census_n4_8_matches_ledger(self) -> None:
        py_rows = mod.run_independent_census(8)
        self.assertEqual(py_rows, list(mod.VERIFIED_CENSUS_N4_16[:5]))

    def test_08_subdivided_star_7_orbit_polynomials_and_db_freeness(self) -> None:
        for a in (2, 3, 4, 5):
            for b in (0, 1, 2, 3, 4):
                n, edges, orbits = mod.build_subdivided_star(a, b)
                adj, _deg, dist, parent, sub_deg, s0, row_wd = mod.tree_precompute(n, edges)
                k0 = Fraction(s0, 2 * (n - 1))
                polys = mod.star_orbit_polynomials(a, b)
                for name, (u, v) in orbits.items():
                    l_cyc, p_num = polys[name]
                    k1 = mod.unicyclic_kemeny_moment(n, dist, parent, sub_deg, s0, row_wd, u, v)
                    self.assertEqual(k1 - k0, Fraction(p_num, 2 * n * (n - 1) * l_cyc))
                    if name == "ll":
                        self.assertGreater(p_num, 0)
                    else:
                        self.assertLess(p_num, 0)

    def test_09_ds_n12_and_n14_are_db_free_witnesses(self) -> None:
        r12_a = mod.evaluate_ds_phase_transition(3, 2)
        r12_b = mod.evaluate_ds_phase_transition(2, 3)
        r14 = mod.evaluate_ds_phase_transition(3, 3)
        self.assertEqual(r12_a["p_tip_side"], -445)
        self.assertEqual(r12_b["p_tip_side"], -5)
        self.assertEqual(r14["p_tip_side"], -155)
        self.assertFalse(bool(r12_a["is_double_braess"]))
        self.assertFalse(bool(r12_b["is_double_braess"]))
        self.assertFalse(bool(r14["is_double_braess"]))

    def test_10_ds_n16_refutes_even_n_conjecture(self) -> None:
        r16 = mod.evaluate_ds_phase_transition(3, 4)
        self.assertEqual(r16["n"], 16)
        self.assertEqual(r16["k0"], "991/30")
        self.assertEqual(r16["p_tip_side"], 295)
        self.assertEqual(r16["delta_k"], "59/480")
        self.assertLess(float(r16["d_lam2"]), -0.011)
        self.assertTrue(bool(r16["is_double_braess"]))

    def test_11_ds_n18_balanced_also_fails_db_free(self) -> None:
        r18 = mod.evaluate_ds_phase_transition(4, 4)
        self.assertEqual(r18["n"], 18)
        self.assertEqual(r18["p_tip_side"], 145)
        self.assertTrue(bool(r18["is_double_braess"]))

    def test_12_all_57_catalog_trees_certified_db_free(self) -> None:
        self.assertEqual(len(mod.DB_FREE_CATALOG_N4_16), 57)
        summary = mod.verify_all()
        self.assertEqual(summary["status"], "OK")
        self.assertEqual(summary["db_free_total_kb_chords"], 424)

    def test_13_hygiene_zero_dollar_and_zero_ast_assert(self) -> None:
        repo_root = pathlib.Path(__file__).resolve().parents[1]
        targets = [
            repo_root / "tools" / "coi0_double_braess_n4_16_verifier.py",
            repo_root / "tools" / "coi0_double_braess_n4_16.cpp",
            repo_root / "formal" / "Konu4DoubleBraessTreesN16Soundness20261219.lean",
            pathlib.Path(__file__).resolve(),
        ]
        for p in targets:
            text = p.read_text(encoding="utf-8")
            self.assertNotIn(chr(36), text, f"Forbidden chr(36) in {p.name}")
            if p.suffix == ".py":
                tree = ast.parse(text)
                assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
                self.assertEqual(len(assert_nodes), 0, f"ast.Assert found in {p.name}")


if __name__ == "__main__":
    unittest.main()
