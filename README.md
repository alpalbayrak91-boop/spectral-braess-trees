# Spectral Braess Paradox on Unweighted Trees (Lean 4.36.0 + Exact Census)

Companion code, formal Lean 4.36.0 proofs (`Init` only, `0 sorry`), exact tree census scripts (`n = 3..17`), preprint PDF (`main.pdf`), arXiv source bundle (`arxiv_submission_spectral_braess.tar.gz`), and OEIS sequence submission notes (`oeis_hazir_gonderimler_20261129.md`).

## Contents
- `main.pdf` / `main.tex`: Preprint manuscript and figure (`fig_witnesses_and_census.pdf`).
- `anc/*.lean`: Pure-Init Lean 4.36.0 formal soundness proofs (`0 sorry`, `--trust=0 -DwarningAsError=true`).
- `verify_spectral_braess.py` & `anc/verify_n3_to_17_unified_audit.py`: Deterministic verification and tree census scripts.
- `oeis_hazir_gonderimler_20261129.md`: Candidate integer sequence definitions, computed terms, and verification programs.
