# Synchronizability Braess Paradox on Trees

Companion repository of the preprint *Synchronizability Braess Paradox on Trees: A Computational
Census up to Order 17 and Alkane Carbon Skeletons* (Alp Albayrak).

## Contents (paper)
- `main.tex`, `main.pdf`, `references.bib`, `fig_witnesses_and_census.{tex,pdf}`: the manuscript.
- `scripts/certify_census.py`: tree census. Floating-point pass (LAPACK) plus exact
  certification (python-flint) of every chord with `|dQ/Q| <= 1e-6`; `--exact-all` certifies every
  chord. For `n <= 10` every chord is certified exactly; for `n >= 11` chords outside the band are
  classified by floating point.
- `scripts/alkane_census.py`: normalized-Laplacian census on trees of maximum degree 4 (Table 3).
- `scripts/check_paper_claims.py`: exact / numerical checks of the individual theorems,
  propositions, observations and of the cubic facts behind the conjecture.
- `data/census_summary.json`, `data/alkane_census.json`: per-order results.
- `verify_spectral_braess.py` (copy in `anc/`): standard-library floating-point cross-check for
  `3 <= n <= 12` (threshold `1e-8`, not an exact certification).
- `anc/S222Witness.lean`, `anc/S321Witness.lean`, `anc/ForkedSpiderCubics.lean`,
  `anc/StarChordNormalizedLaplacian.lean`: Lean 4.36.0 (`Init` only, no `sorry`) checks of finite
  algebraic certificates. They do not formalize the analytic steps and do not verify the census;
  see Section 6 of the paper for exactly what each file checks.
- `arxiv_submission_spectral_braess.tar.gz`, `README_ARXIV.txt`: arXiv source bundle.

Requirements for the scripts: Python 3, `numpy`, `networkx`, `python-flint` (and `sympy` for
`check_paper_claims.py`).

## Other material (not part of the paper's claims)
- `anc/CensusTotalsArithmetic.lean`, `anc/verify_n3_to_17_unified_audit.py`: arithmetic consistency
  checks of hard-coded table values (they do not recompute the census for `n >= 11`).
- `anc/konu10_n3_13_eigenratio_change_census.py`, `anc/Konu10EigenratioChangeCensusN3To13Soundness.lean`:
  a separate census of all changes of the eigenratio for `n <= 13`.
- `formal/`, `tools/`, `tests/`: later extensions (e.g. an `n = 18` census). These have not been
  independently re-verified and are not used in the paper.
- `oeis_hazir_gonderimler_20261129.md`: draft OEIS sequence notes.

## License
Manuscript: CC BY 4.0. Code and Lean files: MIT (see `LICENSE`).
