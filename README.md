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
  propositions, observations and of the cubic facts behind Theorem 4.3.
- `proofs/theorem_4_3/`: scripts and outputs behind the proof of Theorem 4.3 (Appendix A of the
  paper): interval-arithmetic certificate of the constants, exact checks for small k, and
  lemma-by-lemma counterexample searches; see the README there.
- `data/census_summary.json`, `data/alkane_census.json`: per-order results.
- `verify_spectral_braess.py` (copy in `anc/`): standard-library floating-point cross-check for
  `3 <= n <= 12` (threshold `1e-8`, not an exact certification).
- `anc/S222Witness.lean`, `anc/S321Witness.lean`, `anc/ForkedSpiderCubics.lean`,
  `anc/StarChordNormalizedLaplacian.lean`: Lean 4.36.0 (`Init` only, no `sorry`) checks of finite
  algebraic certificates. They do not formalize the analytic steps and do not verify the census;
  see Section 6 of the paper for exactly what each file checks.
- `arxiv_submission_spectral_braess.tar.gz`, `README_ARXIV.txt`: arXiv source bundle of version 1.0.

Requirements for the scripts: Python 3, `numpy`, `networkx`, `python-flint` (and `sympy` for
`check_paper_claims.py`).

## Version 1.1 (December 2, 2026)
Conjecture 4.3 of version 1.0 (asymptotic forked-spider amplification) is now Theorem 4.3, with a
complete proof in Appendix A; see the "Version 1.1" paragraph on the first page of the paper.

## Note
Earlier exploratory files (not independently verified, not used in the paper) were moved to the
branch `archive/unverified-agent-files-20261201`.

## Second preprint: average-mixing Braess chords in trees
`amb_chords/` holds the paper source, scripts and small summary files of *Average-mixing Braess chords in
trees: a complete census up to order 15 and a twin-arm theorem* (Alp Albayrak),
[doi:10.5281/zenodo.24736200](https://doi.org/10.5281/zenodo.24736200). The large CSV census files are in
the Zenodo record only. See `amb_chords/README.md`.

## License
Manuscript: CC BY 4.0. Code and Lean files: MIT (see `LICENSE`).
