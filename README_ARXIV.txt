arXiv Upload Checklist — Synchronizability Braess Paradox on Trees (2026-11-29)
===============================================================================

1. Upload File:
   ./arxiv_submission_spectral_braess.tar.gz

2. Metadata Fields (Copy-Paste):
   - Title: Synchronizability Braess Paradox on Trees: Exact Census up to Order 17, Alkane Carbon Skeletons, and Zero-Sorry Lean 4 Formal Certification
   - Authors: Alp Albayrak
   - Primary Category: math.CO (Combinatorics)
   - Cross-List Categories: math.SP, nlin.AO, cs.LO
   - MSC-class: 05C50, 05C05, 34D06, 68V20
   - License: CC BY 4.0
   - Comments: 8 pages, 1 figure, 4 tables; ancillary directory anc/ contains standalone Python 3 exact verification script and 5 pure-Init Lean 4.36.0 zero-sorry formal proof modules.

3. Contents of arxiv_submission_spectral_braess.tar.gz:
   - main.tex (chr(36) = 0, uses standard LaTeX \( ... \) and \[ ... \] delimiters)
   - main.bbl (pre-built BibTeX output required by arXiv AutoTeX, chr(36) = 0)
   - references.bib (chr(36) = 0)
   - fig_witnesses_and_census.pdf (vector figure)
   - anc/verify_spectral_braess.py (zero-dependency Python 3 verifier)
   - anc/Konu10SpectralBraessS222Soundness.lean
   - anc/Konu10SpectralBraessS321AndWeylJensen.lean
   - anc/Konu10SpectralBraessN3To17UnifiedSoundness.lean
   - anc/Konu10SpectralBraessN17ForkedSkSoundness.lean
   - anc/Konu10AlkaneSpectralBraessStarChord.lean
