"""Unit tests for IS-AMAHOKA-927361: Spectral Braess n=18 exact census,
d>=10 zero-Braess conservation up to n=18, universal 2^k*R_k(9/2)=1 law,
and n=19 S(6,6,6) first d=10 / d=11 Z[X] breakdown.
"""
from __future__ import annotations

import pathlib
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools import konu12_spectral_braess_n18_and_s666_verifier as mod  # noqa: E402


class TestKonu12SpectralBraessN18AndS666(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.report = mod.run_verification()

    def test_01_jordan_centroid_a000055_counts_up_to_n18(self) -> None:
        pool, sz_start, sz_end = mod.build_rooted_pool(9)
        counts = [mod.count_jordan_free_trees(n, pool, sz_start, sz_end) for n in range(1, 19)]
        self.assertEqual(counts, mod.EXACT_T_1_TO_18)
        self.assertEqual(counts[-1], 123867)

    def test_02_n18_census_and_distance_conservation(self) -> None:
        c18 = self.report["n18_exact_census"]
        self.assertEqual(c18["B"] + c18["I"], 123867)
        self.assertEqual(c18["B"], 120029)
        self.assertEqual(c18["I"], 3838)
        self.assertEqual(c18["B_edges"], 1773496)
        self.assertEqual(c18["total_chords"], 16845912)
        self.assertEqual(c18["d10_plus_chords"], 0)
        self.assertEqual(c18["d10_plus_total_chords"], 182936)

    def test_03_universal_spider_9_2_unit_law_k1_to_6(self) -> None:
        rows = self.report["universal_spider_9_2_law"]
        self.assertEqual(len(rows), 6)
        for r in rows:
            k = r["k"]
            self.assertEqual(r["2k_Pk_9_2"], 2 * (4 ** k) - 1)
            self.assertEqual(r["2k_Rk_9_2"], 1)

    def test_04_s666_first_d10_and_d11_breakout_and_d12_tie(self) -> None:
        ch = self.report["n19_s666_first_d10_d11_breakout"]
        self.assertEqual(ch["d10_asym_6_10"]["scaled_2_12_H_9_2"], -41281)
        self.assertEqual(ch["d10_sym_5_11"]["scaled_2_12_H_9_2"], -1357)
        self.assertEqual(ch["d11_bip_6_11"]["scaled_2_12_H_9_2"], -17745)
        self.assertEqual(ch["d12_leaf_6_12"]["scaled_2_12_H_9_2"], 2731)
        self.assertGreater(ch["d10_sym_5_11"]["inc_pct"], 4.66)
        self.assertGreater(ch["d11_bip_6_11"]["inc_pct"], 0.15)
        self.assertAlmostEqual(ch["d12_leaf_6_12"]["inc_pct"], 0.0, places=9)

    def test_05_kural3_zero_dollar_and_lean_file_hygiene(self) -> None:
        self.assertEqual(self.report["kural3_chr36_bytes"], 0)
        lean_path = ROOT / "formal" / "Konu12SpectralBraessN18CensusAndS666Soundness.lean"
        self.assertTrue(lean_path.exists())
        src = lean_path.read_text(encoding="utf-8")
        self.assertNotIn(chr(36), src)
        self.assertEqual(src.count("#print axioms "), 22)


if __name__ == "__main__":
    unittest.main()
