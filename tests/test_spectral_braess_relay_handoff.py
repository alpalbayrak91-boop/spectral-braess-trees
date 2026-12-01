"""Pytest suite for Spectral Braess Tri-Functional Trichotomy & n=11 Relay Handoff.

Cost: 0.0000 USD. Zero ASCII-36 characters (KURAL-3).
"""

from __future__ import annotations

import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
TOOLS_DIR = ROOT.parent / "tools"
if TOOLS_DIR.exists() and str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from spectral_braess_relay_handoff_verifier import (  # noqa: E402
    A000055_N3_13,
    EXACT_B_COMB_N3_13,
    EXACT_B_NER_N3_13,
    EXACT_B_NGAP_N3_13,
    EXACT_E_COMB_N3_13,
    EXACT_I_COMB_N3_13,
    enumerate_tri_functional_braess,
    exact_quotient_relay_certificates,
    gate_spectral_braess_relay_6ring_bps,
    jacobi_eigenvalues_symmetric,
)


class _EvilInt(int):
    pass


import unittest


class TestSpectralBraessRelayHandoff(unittest.TestCase):
    def test_conservation_and_totals_n3_13(self) -> None:
        assert sum(A000055_N3_13) == 2286
        assert sum(EXACT_B_COMB_N3_13) == 1882
        assert sum(EXACT_I_COMB_N3_13) == 404
        assert sum(EXACT_E_COMB_N3_13) == 13214
        for b, i, tot in zip(EXACT_B_COMB_N3_13, EXACT_I_COMB_N3_13, A000055_N3_13):
            assert b + i == tot
        assert EXACT_B_NGAP_N3_13[7:] == A000055_N3_13[7:]
        for b_ner, tot in zip(EXACT_B_NER_N3_13[4:], A000055_N3_13[4:]):
            assert b_ner + 1 == tot


    def test_tri_functional_enumeration_and_relay_n3_11(self) -> None:
        payload = enumerate_tri_functional_braess(max_n=11)
        rows = payload["rows"]
        assert [r["trees"] for r in rows] == list(A000055_N3_13[:9])
        assert [r["B_comb"] for r in rows] == list(EXACT_B_COMB_N3_13[:9])
        assert [r["I_comb"] for r in rows] == list(EXACT_I_COMB_N3_13[:9])
        assert [r["E_comb"] for r in rows] == list(EXACT_E_COMB_N3_13[:9])
        assert [r["B_ngap"] for r in rows] == list(EXACT_B_NGAP_N3_13[:9])
        assert [r["B_ner"] for r in rows] == list(EXACT_B_NER_N3_13[:9])

        row9 = rows[6]  # n = 9
        row10 = rows[7]  # n = 10
        row11 = rows[8]  # n = 11
        assert row9["ngap_immune_degrees"] == [[1, 1, 1, 1, 1, 1, 2, 2, 6]]
        assert row10["ngap_immune_degrees"] == []
        assert row10["ner_immune_degrees"] == [[1, 1, 1, 1, 1, 1, 1, 2, 2, 7]]
        assert row11["ner_immune_degrees"] == [[1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 9]]


    def test_exact_quotient_rational_certificates(self) -> None:
        cert = exact_quotient_relay_certificates()
        for key, val in cert.items():
            if key == "f11_linear_comb_499986":
                assert val == 499986
            else:
                assert val is True, f"Certificate failed: {key}"


    def test_pure_python_jacobi_solver_accuracy(self) -> None:
        # Combinatorial Laplacian of S(2,2,2) on n=7 vertices
        edges = [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)]
        lap = [[0.0] * 7 for _ in range(7)]
        for u, v in edges:
            lap[u][u] += 1.0
            lap[v][v] += 1.0
            lap[u][v] = lap[v][u] = -1.0
        ev = jacobi_eigenvalues_symmetric(lap)
        ratio = ev[-1] / ev[1]
        assert abs(ratio - 11.556561139894) < 1e-10


    def test_pure_ast_6ring_gate_invariants(self) -> None:
        assert gate_spectral_braess_relay_6ring_bps.__code__.co_names == ()
        assert gate_spectral_braess_relay_6ring_bps(True, 90, 90, 90, 90, 90) == -35000
        assert gate_spectral_braess_relay_6ring_bps(False, 90, 90, 90, 90, 90) == -35000
        assert gate_spectral_braess_relay_6ring_bps(_EvilInt(90), 90, 90, 90, 90, 90) == -31000
        assert gate_spectral_braess_relay_6ring_bps(90.0, 90, 90, 90, 90, 90) == -31000
        assert gate_spectral_braess_relay_6ring_bps(101, 90, 90, 90, 90, 90) == -31000
        assert gate_spectral_braess_relay_6ring_bps(-1, 90, 90, 90, 90, 90) == -31000
        assert gate_spectral_braess_relay_6ring_bps(59, 90, 90, 90, 90, 90) == -28500
        assert gate_spectral_braess_relay_6ring_bps(60, 60, 60, 60, 60, 60) == 6000
        assert gate_spectral_braess_relay_6ring_bps(80, 80, 80, 80, 80, 80) == 37200
        assert gate_spectral_braess_relay_6ring_bps(100, 100, 100, 100, 100, 100) == 82800
        # Cyclic discrete Hessian == +2 bps on adjacent rings
        f00 = gate_spectral_braess_relay_6ring_bps(75, 80, 85, 90, 95, 70)
        f10 = gate_spectral_braess_relay_6ring_bps(76, 80, 85, 90, 95, 70)
        f01 = gate_spectral_braess_relay_6ring_bps(75, 81, 85, 90, 95, 70)
        f11 = gate_spectral_braess_relay_6ring_bps(76, 81, 85, 90, 95, 70)
        assert (f11 - f10 - f01 + f00) == 2


    def test_kural3_zero_chr36_in_verifier_and_test(self) -> None:
        test_bytes = pathlib.Path(__file__).read_bytes()
        assert 36 not in test_bytes
        mod_path = pathlib.Path(gate_spectral_braess_relay_6ring_bps.__code__.co_filename)
        assert 36 not in mod_path.read_bytes()

if __name__ == "__main__":
    unittest.main()
