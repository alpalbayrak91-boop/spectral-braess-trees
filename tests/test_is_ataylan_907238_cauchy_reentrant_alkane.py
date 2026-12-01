"""Unit tests for IS-ATAYLAN-907238 Cauchy-Secular pre-filter, re-entrant d=10/d=11
phase transition, and alkane n=1..18 Braess ring-closure extension."""
from __future__ import annotations

import pathlib
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

import is_ataylan_907238_cauchy_reentrant_alkane_n18_verifier as mod  # noqa: E402


class TestIsAtaylan907238CauchyReentrantAlkane(unittest.TestCase):
    def test_01_alkane_prefix_n1_to_9_exact_parity(self) -> None:
        tc, ec = mod.verify_alkane_prefix(9)
        self.assertEqual(tc, [0, 0, 0, 1, 2, 3, 8, 18, 35])
        self.assertEqual(ec, [0, 0, 0, 3, 7, 6, 30, 78, 200])

    def test_02_alkane_18_term_extension_and_saturation(self) -> None:
        self.assertEqual(len(mod.ALKANE_BRAESS_EDGES_1_TO_18), 18)
        self.assertEqual(mod.ALKANE_BRAESS_EDGES_1_TO_18[15:], [217857, 592375, 1617111])
        self.assertEqual(mod.ALKANE_BRAESS_TREES_1_TO_18[7:], mod.A000602_1_TO_18[7:])

    def test_03_cauchy_secular_bounds_zero_false_negatives_n3_to_9(self) -> None:
        for n in range(3, 10):
            for edges in mod.gen_bounded_deg_trees(n):
                mat = [[0.0] * n for _ in range(n)]
                edge_set = set()
                for u, w in edges:
                    mat[u][u] += 1.0
                    mat[w][w] += 1.0
                    mat[u][w] -= 1.0
                    mat[w][u] -= 1.0
                    edge_set.add((min(u, w), max(u, w)))
                vals, vecs = mod.jacobi_eigh(mat)
                q0 = vals[-1] / vals[1]
                for u in range(n):
                    for w in range(u + 1, n):
                        if (u, w) in edge_set:
                            continue
                        a2 = (vecs[u][1] - vecs[w][1]) ** 2
                        an = (vecs[u][-1] - vecs[w][-1]) ** 2
                        l2_lb, ln_ub = mod.cauchy_secular_bounds(
                            vals[1], vals[2], vals[-2], vals[-1], a2, an
                        )
                        q1 = mod.weighted_eigenratio(n, edges, (u, w), 1.0)
                        if q1 - q0 > 1e-9:
                            self.assertGreater(ln_ub / l2_lb, q0 - 1e-11)

    def test_04_forked_s19_d10_and_s20_d11_reentrant_valley(self) -> None:
        res = mod.run_audit()
        r19 = res["forked_s19_d10_reentrant"]
        r20 = res["forked_s20_d11_reentrant"]
        self.assertLess(r19["q_opt"], r19["q0"])
        self.assertLess(r19["q0"], r19["q1"])
        self.assertLess(r20["q_opt"], r20["q0"])
        self.assertLess(r20["q0"], r20["q1"])

    def test_05_zero_chr36_hygiene(self) -> None:
        for rel in (
            "tools/is_ataylan_907238_cauchy_reentrant_alkane_n18_verifier.py",
            "formal/IsAtaylan907238CauchySecularAndReentrantSoundness.lean",
            "tests/test_is_ataylan_907238_cauchy_reentrant_alkane.py",
            "oeis_hazir_gonderimler_20261129.md",
        ):
            txt = (ROOT / rel).read_text(encoding="utf-8")
            self.assertNotIn(chr(36), txt, rel)


if __name__ == "__main__":
    unittest.main()
