arXiv upload checklist -- Synchronizability Braess Paradox on Trees (revised 2026-12-01, second revision)
=====================================================================================

1. Upload file:
   ./arxiv_submission_spectral_braess.tar.gz

2. Metadata:
   - Title: Synchronizability Braess Paradox on Trees: A Computational Census up to Order 17 and Alkane Carbon Skeletons
   - Authors: Alp Albayrak
   - Primary category: math.CO
   - Cross-list: nlin.AO
   - MSC-class: 05C50, 05C05, 05C30, 34D06
   - License: CC BY 4.0 (manuscript); ancillary code and Lean files are MIT-licensed
   - Comments: 12 pages, 1 figure, 5 tables. Ancillary files: Python scripts for the census
     (floating point plus exact certification of near-ties), the alkane census and the checks of
     individual claims; per-order result tables (JSON); four Lean 4 files checking finite
     algebraic certificates.
   - The paper contains a statement on the use of AI tools (arXiv policy).
   - First submission to math.CO requires an endorsement; arrange it before submitting.

3. Contents of arxiv_submission_spectral_braess.tar.gz:
   - main.tex
   - main.bbl (pre-built BibTeX output for AutoTeX)
   - references.bib
   - fig_witnesses_and_census.pdf
   - anc/scripts/certify_census.py      tree census, n = 3..17 (exact for n <= 10; exact band
                                         |dQ/Q| <= 1e-6 plus floating point for n >= 11)
   - anc/scripts/alkane_census.py       Table 3 (normalized Laplacian, max degree 4)
   - anc/scripts/check_paper_claims.py  checks of Thm 2.1, Prop 2.2, Prop 3.1, Obs 4.1/4.2,
                                         Conj 4.3 cubic facts, Thm 5.1
   - anc/verify_spectral_braess.py      standard-library floating-point cross-check, n = 3..12
   - anc/data/census_summary.json       per-order census results (n = 3..17)
   - anc/data/alkane_census.json        per-order alkane results (n = 1..15)
   - anc/data/PROVENANCE.md             origin of the data files
   - anc/S222Witness.lean
   - anc/S321Witness.lean
   - anc/ForkedSpiderCubics.lean
   - anc/StarChordNormalizedLaplacian.lean

4. Build check: pdflatex, bibtex, pdflatex, pdflatex -- no undefined references, no overfull boxes (12 pages).
