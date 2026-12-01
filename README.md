# Spectral Braess Paradox on Unweighted Trees (Lean 4.36.0 + Exact Census)

Companion code, formal Lean 4.36.0 proofs (`Init` only, `0 sorry`), exact tree census scripts (`n = 3..18`, `B(18) = 120,029`), preprint PDF (`main.pdf`), arXiv source bundle (`arxiv_submission_spectral_braess.tar.gz`), and OEIS sequence submission notes (`oeis_hazir_gonderimler_20261129.md`).

## Contents
- `main.pdf` / `main.tex`: Preprint manuscript and figure (`fig_witnesses_and_census.pdf`).
- `anc/*.lean`: Pure-Init Lean 4.36.0 formal soundness proofs (`0 sorry`, `--trust=0 -DwarningAsError=true`).
- `verify_spectral_braess.py` & `anc/verify_n3_to_17_unified_audit.py`: Deterministic verification and tree census scripts.
- `oeis_hazir_gonderimler_20261129.md`: Candidate integer sequence definitions, computed terms, and verification programs.

- `formal/Konu12SpectralBraessN18CensusAndS666Soundness.lean` & `tools/konu12_spectral_braess_n18_and_s666_verifier.py`: Exact `n = 18` (`123,867` trees, `16,845,912` chords) census (`B(18) = 120,029`, `I(18) = 3,838`, `B_edges(18) = 1,773,496`), `d >= 10` zero-Braess conservation up to `n = 18` (`0 / 182,936`), universal `2^k * R_k(9/2) = 1` spider law, and first `d = 10` / `d = 11` breakdown on `S(6,6,6)` at `n = 19`.
