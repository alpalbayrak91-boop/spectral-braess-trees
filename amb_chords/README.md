# Average-mixing Braess chords in trees: paper source, code and data

Preprint: Alp Albayrak, "Average-mixing Braess chords in trees: a complete census up to order 15 and a
twin-arm theorem", Zenodo, https://doi.org/10.5281/zenodo.24736200 (CC BY 4.0).

**The large census files (`data/trees_nXX.csv.gz`, `data/graphs_nXX.csv.gz`, about 137 MB in total) are not
in this repository; they are in the Zenodo record above** (archive `amb_chords_code_and_data.tar.gz`).
This folder holds the paper source (`paper/`), all scripts and the small summary and log files from
`data/`. Scripts that read the row-level CSV files (`analyze.py`, `makale_tablolar.py`, `referee_checks/`,
`hakem/hakem_kesinlik.py`, ...) need them: unpack the Zenodo archive and copy its `data/*.csv.gz` into
`amb_chords/data/`.

Differences from the Zenodo archive: `paper/` additionally contains `main.tex`, `references.bib`,
`Makefile` and `main.pdf`; the default of `BRAESS_REPO` in `scripts/qbraess.py` and
`scripts/qbraess_v1_loop.py` is now the root of this repository (the folder that holds
`scripts/certify_census.py`), instead of a local path; the CSV files are omitted.

For a connected graph G, Hamiltonian H in {A, L} and a non-edge uv, the chord uv is an
average-mixing Braess (AMB) chord if adding it strictly lowers the entry Mbar(u,v) of Godsil's
average mixing matrix Mbar = sum_r E_r o E_r. The census covers all chords of all unlabeled trees with
3 <= n <= 15 and of all connected non-complete graphs with n <= 8.

## Contents

- `data/trees_nXX.csv.gz` (n = 3..15), `data/graphs_nXX.csv.gz` (n = 3..8): one row per chord.
  Columns: `g6` (graph6 of the representative), `u`, `v`, `d` (distance), `PA0`/`PA1` and `PL0`/`PL1`
  (Mbar(u,v) before/after for A and L, floating point), `sA`, `sL` (+1 = AMB chord, 0 = exact tie,
  -1 = increase), secondary quantities `ret*`, `dev*`, `sup*`, the synchronizability label (`dQrel`,
  `sync`), the Kemeny label (`dK`, `kem`), and `exact` (bit mask: 1 = A decided exactly, 2 = L decided
  exactly).
- `data/tables_trees.json`, `data/tables_graphs.json`: aggregated counts used for all tables
  (authoritative; `tables_*.txt` are older human-readable summaries in Turkish and may cover fewer n).
- `data/eta_counts.json`, `data/eta_tables.md`: trapped transport efficiency comparison (trees n <= 10).
  Revised version (December 2026): ordered (start, trap) pairs pooled and the symmetric combinations
  "drops in at least one / both directions"; ties (|d eta| <= 1e-9) count as no drop; both methods run for all n.
  The earlier split into u->v and v->u depended on the vertex numbering and was removed.
- `data/examples_exact.json`, `data/families_exact.json`, `data/structure_trees.json`: exact examples,
  paths and stars, structural breakdown.
- `data/esitlik_ikizkol_n14.txt`, `data/esitlik_ikizkol_n15.txt`: structural twin-arm classification
  of the Laplacian ties; `data/ikiz_yaprak_A.txt`: exact A-signs of twin-leaf chords, n <= 8.
- `data/log_*.txt`, `data/summary_*.json`: run logs (cluster gaps, timings).
- `scripts/`: census and analysis code.
  - `qbraess.py`: the census (floating point with exact classification of near ties).
  - `analyze.py`: aggregation into `data/tables_*.json`.
  - `eta_trap.py`, `eta_tables.py`: trapped efficiency.
  - `makale_tablolar.py`: writes every LaTeX table of the preprint into `paper/` from `data/`.
  - `makale_ornekler.py`: exact twin-arm examples (`paper/ornekler.json`).
  - `ikiz_yaprak_A.py`, `esitlik_ikizkol_n15.py`, `yildiz_kapali_form.py` (star closed form, sympy).
  - `hakem/`: exact checks of the propositions (`hakem_aileler.py`, `hakem_ikiz.py`) and the precision
    checks of the census (`hakem_kesinlik.py` for n = 10..13, `kesinlik_n14_15.py` for n = 14, 15) with
    their outputs `cikti_*.txt` and per-part JSON files in `kesinlik_parcalar/`; `ggs_lemma41_ornek.py`
    (sympy; exact check of the two examples in the Monotonicity paragraph, output `ggs_lemma41_ornek.txt`).
  - `qbraess_v1_loop.py`, `structure.py`, `families.py`, `examples.py`, `merge_parts.py`, `run_colab.sh`:
    earlier cross-check version and helpers.
- `referee_checks/`: independent referee scripts and outputs (exact recomputation for n <= 9, recount
  of all tables from the CSV files, exact tie mechanism `tie_mech.py` with outputs
  `cikti_tie_mech*.txt` for n = 5..15, star closed form for k <= 80). Their data path was made
  relative to this package; otherwise they are unchanged.
- `paper/`: LaTeX source of the preprint (`main.tex`, `references.bib`, `Makefile`, compiled `main.pdf`), the generated table fragments (`tab_*.tex`), number macros (`sayilar.tex`) and examples (`ornekler.json`). Build with `make` in `paper/` (needs pdflatex and bibtex).

File and variable names partly use Turkish words (e.g. `cikti` = output, `kesinlik` = precision,
`esitlik` = tie, `ikiz kol` = twin arm, `ikiz yaprak` = twin leaf, `yildiz` = star).

## Environment

Python 3.11 with numpy 2.4.6, networkx 3.6.1, python-flint 0.9.0, sympy 1.14.0; nauty 2.8.6
(`nauty-gentreeg`, `nauty-geng` on PATH). Single-threaded BLAS is recommended
(`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`).

`qbraess.py` imports `certify_census.py` from the earlier synchronizability census, which lives in this
repository (`../scripts/certify_census.py`, doi:10.5281/zenodo.24728792); `BRAESS_REPO` defaults to the
repository root and can be overridden.

## Reproduction

```
cd scripts
python qbraess.py trees 3 13 --exact-upto 9
python qbraess.py graphs 3 8 --exact-upto 6
# n = 14, 15 were run in parts (QB_PART=r/m, nauty res/mod split) on a cloud CPU instance; see run_colab.sh, merge_parts.py
python analyze.py trees 3 15 ; python analyze.py graphs 3 8
python eta_trap.py 3 10 && python eta_tables.py
python makale_ornekler.py 8 && python makale_tablolar.py      # -> ../paper/
python hakem/hakem_aileler.py ; python hakem/hakem_ikiz.py ; python hakem/hakem_kesinlik.py 10 13
python ikiz_yaprak_A.py 8 ; python esitlik_ikizkol_n15.py 15 ; python yildiz_kapali_form.py
cd ../referee_checks && python exact_check.py 3 9 && python tie_mech.py 5 6 7 8 9 10 11 12 13 14 15
```

Timings on one core: the tree census up to n = 13 takes minutes; n = 14, 15 took about 10 minutes
(wall clock) on a multi-core cloud CPU instance; the exact tie mechanism check for n = 11..15 takes about one CPU minute.

## Precision

Ties are decided in exact rational arithmetic. Signs away from ties are exact for trees with n <= 9
and graphs with n <= 6. For trees with 10 <= n <= 15 they are floating point, supported by a per-chord
first-order error bound, an exact count of distinct eigenvalues and an exact sample
(`scripts/hakem/cikti_kesinlik*.txt`); this is not a rigorous proof. For graphs with n = 7, 8 these
checks were not run.
