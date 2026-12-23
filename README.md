# Synchronizability Braess Paradox on Trees

[![Preprint I DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24741215.svg)](https://doi.org/10.5281/zenodo.24741215)
[![Preprint II DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24736200.svg)](https://doi.org/10.5281/zenodo.24736200)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

Companion repository of the preprint *Synchronizability Braess Paradox on Trees: A Computational
Census up to Order 17 and Alkane Carbon Skeletons* (Alp Albayrak, Independent researcher, Istanbul, Türkiye; ORCID [0009-0008-9737-4477](https://orcid.org/0009-0008-9737-4477); **v1.1 Zenodo DOI:** [10.5281/zenodo.24741215](https://doi.org/10.5281/zenodo.24741215), concept DOI resolving to latest version: [10.5281/zenodo.24728791](https://doi.org/10.5281/zenodo.24728791)).

## Overview for reviewers

- **Two companion preprints (not peer reviewed):**
  1. **Classical synchronizability Braess paradox on trees** (root directory, v1.1, [doi:10.5281/zenodo.24741215](https://doi.org/10.5281/zenodo.24741215)): exhaustive tree census up to order `n = 17` and alkane carbon-skeleton trees (maximum degree `<= 4`), exact ball/algebraic certification (`python-flint`) for all chords at `n <= 10` and near-threshold chords (`|dQ/Q| <= 1e-6`), and a proved asymptotic forked-spider amplification ratio (Theorem 4.3, Appendix A).
  2. **Average-mixing Braess chords in continuous-time quantum walks on trees** (`amb_chords/`, v1.0, [doi:10.5281/zenodo.24736200](https://doi.org/10.5281/zenodo.24736200)): exhaustive tree census up to order `n = 15` (adjacency and Laplacian average mixing matrices) and an analytical twin-arm theorem classifying exact Laplacian ties.
- **Quick verification (Python standard library only, ~2 s):**
  ```bash
  python3 verify_spectral_braess.py
  python3 -W error::DeprecationWarning -m unittest discover -s tests -v
  ```
- **Scope and AI disclosure:** Lean 4.36.0 (`Init` only, `--trust=0`, `0 sorry`) modules in `anc/` verify specific finite algebraic certificates (Section 6) and do not formalize the full tree census or analytic limit steps. Computations, scripts, Lean certificates, and manuscripts were produced with AI assistance (Claude and Gemini) under the direction, verification, and responsibility of Alp Albayrak.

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

## Kemeny-Braess vs normalised-Laplacian spectral-gap census (`4 <= n <= 14`)

`tools/kemeny_vs_sg_braess_census.py`, `data/kemeny_vs_sg_braess_n14.json`, and `figures/kemeny_vs_sg_braess_n14.svg` compare random-walk Kemeny-Braess nonedges (`Delta kappa > 0`, cf. Bodirsky, Ciardo, and Kang, [arXiv:2610.24143](https://arxiv.org/abs/2610.24143)) against normalised-Laplacian spectral-gap Braess nonedges (`Delta(1 - lambda_2) < 0`) across all `5,444` non-isomorphic trees and `379,012` labeled nonedges on `4 <= n <= 14` vertices:

- **Zero-exception empirical one-way inclusion (`4 <= n <= 14`):** Among all `47,234` Kemeny-Braess nonedges (`Delta kappa > 0`), `46,424` strictly decrease the spectral gap (`1 - lambda_2`), `810` leave `1 - lambda_2` exactly unchanged (certified via square-free polynomial GCD and Sturm chains in `Z[w]`), and `0` strictly increase `1 - lambda_2`.
- **Converse failure from order `n = 7`:** `45,062` nonedges strictly decrease `1 - lambda_2` while strictly decreasing Kemeny's constant (`Delta kappa < 0`), plus `165` exact `Delta kappa = 0` ties. The minimal witness is `P_7 + (v_0, v_2)` (`kappa: 73/6 -> 254/21`, `Delta kappa = -1/14 < 0`; `1 - lambda_2: 1 - sqrt(3)/2 -> 0.128281393`, `Delta(1 - lambda_2) < 0`; spectral-moment crossover `q* = 1.134657`).
- **Zero-dependency reproduction (`Python 3` standard library):**
  ```bash
  python3 tools/kemeny_vs_sg_braess_census.py --max-n 10 --engine stdlib
  ```
