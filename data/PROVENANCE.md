# Provenance of the data files

`census_summary.json` (trees, 3 <= n <= 17)
- Produced by an independent reproduction run (December 2026) of the procedure implemented in
  `scripts/certify_census.py`: trees from nauty `gentreeg`, floating-point pass with
  numpy/LAPACK `eigvalsh`, exact python-flint certification of every chord with
  |dQ/Q| <= 1e-6 (and of every chord for n <= 10).
- The same run produced the per-order out-of-band re-check (`out_of_band_ball_recheck`:
  random chords with |dQ/Q| > 1e-6 re-classified with Arb ball arithmetic; 4,181 chords for
  4 <= n <= 17, 0 mismatches) and the smallest certified positive shifts in the band
  (`band_braess_min_rel_dQ`, `band_braess_min_abs_dQ`), used in Table 2 of the paper.
- Re-running `scripts/certify_census.py` in this repository reproduces n <= 13 identically
  (`rerun_with_scripts_certify_census_py`); n = 14..17 were not re-run with the repository script
  (about 0.3 to 5.8 million chords per order).

`alkane_census.json` (trees of maximum degree 4, 1 <= n <= 15)
- Produced by `python scripts/alkane_census.py 15 --json data/alkane_census.json`
  (single core, about 6 minutes); identical to an earlier independent run.

`kemeny_vs_sg_braess_n14.json` (trees, 4 <= n <= 14; Kemeny-Braess vs normalised-Laplacian sg-Braess)
- Produced by `python3 tools/kemeny_vs_sg_braess_census.py --max-n 14 --out-json data/kemeny_vs_sg_braess_n14.json` and independently cross-checked row-by-row from scratch across all 11 orders (`5,444` non-isomorphic trees, `379,012` labeled nonedges; exact `Aut(T)` chord-orbit counts `3, 9, 27, 79, 233, 679, 1987` for `4 <= n <= 10`).
- Every nonedge with `|Delta kappa| <= 1e-5` (`176` nonedges, all exact `0`) is certified over `Q` via Faddeev-LeVerrier on `I - D^(-1) A`; every Kemeny-Braess nonedge with `Delta(1 - lambda_2) > -1e-6` (`812` nonedges: `810` exact `GCD` ties and `2` tiny strict decreases) is certified over `Z[w]` via polynomial GCD and rational Sturm root isolation.
