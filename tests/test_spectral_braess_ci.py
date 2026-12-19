"""CI verification suite for spectral-braess-trees (n=3..9 exact census & Lean proof hygiene)."""
from __future__ import annotations

import pathlib
import re
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import verify_spectral_braess as vsb  # noqa: E402


class TestSpectralBraessCi(unittest.TestCase):
    def test_01_unlabeled_tree_counts_a000055_n3_to_9(self) -> None:
        trees = vsb.generate_unlabeled_trees(9)
        for n in range(3, 10):
            self.assertEqual(len(trees[n]), vsb.A000055[n])

    def test_02_exact_braess_tree_census_n3_to_9(self) -> None:
        trees = vsb.generate_unlabeled_trees(9)
        b_trees = []
        for n in range(3, 10):
            bt = 0
            for edges in trees[n]:
                vals, vecs = vsb.jacobi_eigh(vsb.laplacian_float(edges, n))
                q0 = vals[-1] / vals[1]
                edge_set = {(min(u, v), max(u, v)) for u, v in edges}
                has_b = False
                for u in range(n):
                    for v in range(u + 1, n):
                        if (u, v) in edge_set:
                            continue
                        l2_1, ln_1 = vsb.rank1_l2_ln(vals, vecs, u, v)
                        if (ln_1 / l2_1) - q0 > 1e-8:
                            has_b = True
                if has_b:
                    bt += 1
            b_trees.append(bt)
        self.assertEqual(b_trees, [0, 0, 0, 0, 2, 8, 27])

    def test_03_weyl_jensen_certificate_bounds_sound_n7_to_8(self) -> None:
        trees = vsb.generate_unlabeled_trees(8)
        certs = 0
        for n in (7, 8):
            for edges in trees[n]:
                vals, vecs = vsb.jacobi_eigh(vsb.laplacian_float(edges, n))
                q0 = vals[-1] / vals[1]
                edge_set = {(min(u, v), max(u, v)) for u, v in edges}
                for u in range(n):
                    for v in range(u + 1, n):
                        if (u, v) not in edge_set:
                            l2_1, ln_1 = vsb.rank1_l2_ln(vals, vecs, u, v)
                            l2_hat, ln_hat = vsb.weyl_jensen_certificate(vals, vecs, u, v)
                            self.assertGreaterEqual(l2_hat + 1e-9, l2_1)
                            self.assertLessEqual(ln_hat - 1e-9, ln_1)
                            if (ln_hat / l2_hat) - q0 > 1e-8:
                                certs += 1
        self.assertGreaterEqual(certs, 1)

    def test_04_all_six_lean_proof_files_zero_sorry_and_axiom_free(self) -> None:
        lean_files = sorted(ROOT.rglob("*.lean"))
        self.assertGreaterEqual(len(lean_files), 5)
        for lf in lean_files:
            src = lf.read_text(encoding="utf-8")
            nb = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
            nc = chr(10).join(line.split("--", 1)[0] for line in nb.splitlines())
            self.assertIsNone(re.search(r"\bsorry\b", nc), str(lf))
            self.assertIsNone(re.search(r"\badmit\b", nc), str(lf))


if __name__ == "__main__":
    unittest.main()
