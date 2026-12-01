# Response to the referee report (revision of 1 December 2026)

I thank the referee for a careful and reproducible report. Every item of the numbered list
(Section 7 of the report) is addressed below. Status: **done**, **weakened** (claim reduced to
what is supported), or **not done**. Line numbers refer to the revised `main.tex`.

Commands below are run from the repository root with a Python environment providing
`numpy`, `networkx`, `sympy` and `python-flint` (tested: numpy 2.4.6, networkx 3.6.1,
sympy 1.14, python-flint 0.9.0) and Lean 4.36.0.

## Blocking items

### 1. Totals — done
- Abstract (l. 55-58): 81,135 trees and 8,947,524 chords; Table 1 now has a total row (l. 164)
  (81,135 / 8,947,524 / 937,788 Braess chords).
- Section 5 (l. 345): 7,671 alkane skeletons and 624,381 chords.
- Verification: totals summed by script from the per-order results
  (`data/census_summary.json`, key `totals`: trees 81135, chords 8947524, band chords 473509;
  `data/alkane_census.json`: `total_trees` 7671, `total_chords` 624381). The alkane totals were
  also recomputed from scratch with `python scripts/alkane_census.py 15` (340 s, identical).

### 2. Proposition 3.1 — done
- Both signs corrected; the proposition is now stated for distinct eigenvalues with projection
  weights (so repeated eigenvalues are handled), with a complete proof (l. 194-205).
  "Sandwich" replaced by "Both bounds are one-sided"; the proposition is explicitly marked as a
  sufficient filter that is not used for the classification.
- The sentence about "zero violations ... 7.05e-14" (which described a different certificate and
  a 51-chord Jacobi check) is replaced by the actual test of the printed proposition (l. 207).
- The code now implements exactly the printed proposition: `weyl_jensen_certificate` in
  `verify_spectral_braess.py` (and its copy in `anc/`) was rewritten (robust bisection for the
  quadratic roots).
- Verification:
  - `python scripts/check_paper_claims.py prop-2pole` -> 41,603 chords with W2, Wm > 0
    (4 <= n <= 12): 0 violations of either bound; certificate fires on 990 chords, all Braess.
  - `python verify_spectral_braess.py` -> `WEYL_JENSEN_BOUNDS: 46745 violations= 0`,
    B_3_12 = [0,0,0,0,2,8,27,69,180,453], B_edges_3_12 = [0,0,0,0,10,33,107,354,1022,2947].
  - `python -m unittest tests.test_spectral_braess_ci` -> OK (4 tests).

### 3. Theorem 2.1 proof — done
- v2 = (0,0,1,-1,0,phi,-phi); p1 = x(x-3)(x^2-3x+1)(x^3-8x^2+16x-7) is now stated in the
  theorem; root locations (1/2,1), (2,3), {3}, (3+sqrt2,6) with the sign evaluations of the
  cubic c (c(1/2) = -7/8, c(1) = 2, c(2) = 1, c(3) = -4, c(3+sqrt2) = -2-3sqrt2, c(6) = 17)
  (l. 107-118). The false claim q1(3) = 6 is removed.
- Verification: `python scripts/check_paper_claims.py thm-s222` -> sympy factorizations,
  `L0 v - lam2 v = 0` and `L1 v - lam2 v = 0` exactly, old vector residual 1.0275,
  q1(3) = 0, q1(3+sqrt2) = -6-2sqrt2, real roots 0.6086, 2.2271, 3, 5.1642;
  gains 16.99135 % and 10.11714 %.

### 4. Proposition 2.2 — done
- lambda_3 corrected to 0.626210; the certificate chain is now
  13/50 < lambda_2(L0), lambda_7(L0) < 217/50, lambda_2(L1) < 3/10, lambda_7(L1) > 101/20,
  217/13 < 101/6, with a proof by exact root counting (l. 122-132).
- Verification: `python scripts/check_paper_claims.py prop-s321` -> Sturm counts
  0, 0, 1, 1 as required; Q0 = 16.649338, Q1 = 17.245185 (+3.5788 %). The Lean file
  `anc/S321Witness.lean` contains the integer sign-alternation certificates.

### 5. Section 4 mechanism — done
- The orthogonality argument is removed; the text now states that orthogonality to the top
  eigenvector does not imply that lambda_n is unchanged, and gives the counterexample chord
  {a_{k-1}, b_{k-1}} (Braess for 3 <= k <= 8) and the k = 2 exception (exact tie)
  as Observation 4.1 (l. 241-250).
- Verification: `python scripts/check_paper_claims.py skkk` -> exact signs for k = 2..8:
  leaf-leaf exact tie; (a_k,b_{k-1}) positive (lambda_2 pinned, lambda_n up);
  (a_{k-1},b_{k-1}) exact tie for k = 2 and positive (Arb) for k >= 3
  (+3.7914 %, +4.5405 %, +4.6514 %, +4.6679 %, +4.6700 %, ...).

### 6. Theorem 4.1 — weakened (relabelled as Conjecture 4.3 + Observation 4.2)
- I could not produce a proof valid for all k. The statement is now Observation 4.2 (numerical,
  3 <= k <= 30; exact multiplicity-1 check for 3 <= k <= 12) and Conjecture 4.3 (the limits).
  Only the exact facts are claimed as proved: the cubics have unique real roots
  mu_fork = 5.18438717, mu_sym = 4.71015054, and 3.2564 < R_inf < 3.2569. The heuristic origin of
  9/2 (localized mode of the infinite 3-arm spider) is stated as a heuristic (l. 256-282).
- Abstract and introduction: "prove/establish" for this result removed ("observe ... conjectured
  limit ... verified numerically for k <= 30").
- Verification: `python scripts/check_paper_claims.py conj-fork` -> table k = 3..30
  (R(30) = 3.2545, gains 15.19858 % / 4.67001 %, (l3-l2)/l2 = 3.456e-4 at k = 30,
  multiplicity 1 and lambda_2 = 2-2cos(pi/(2k+1)) for k <= 12); R_inf = 3.25665193569;
  bounds True; infinite-spider equation gives t = 1/2, lambda = 9/2.

### 7. n = 17 witness — done
- Named explicitly: Forked-S(6,5,4+1) with chord {b_5, c_3}, +14.2476 %; the family
  Forked-S(k,k,k-1+1) is stated to have n = 3k+1, and the general notation
  Forked-S(k1,k2,k3-1+1) is introduced (l. 254). The n = 16 maximum (+12.9124 %,
  Forked-S(5,5,4+1), chord {a_5, c_3}) is also given.
- Verification: direct computation of all d = 8 chords on Forked-S(6,5,4+1): best gain
  14.2476 % at the chord between the leaf of a length-5 arm and the fork vertex.

### 8. Theorem 5.1 — done
- Denominator corrected to 4(k-2)^2 + 16(k-2); the k = 3 and k = 4 test vectors
  (-1; 2, 2; -5) -> 17/22 and (-1; 3, 3; -4, -4) -> 25/36 are given explicitly, together with the
  exact values (15 - sqrt33)/12 and (5 - sqrt5)/4; "sharp" removed; stars with k >= 5 are noted
  not to be alkanes; a full proof is included (l. 294-315).
- Verification: `python scripts/check_paper_claims.py thm-star` -> D-orthogonality 0, numerator
  and denominator identities, ratio (k+6)/(2(k+2)), den - num = 2(k-2)^2; the printed old
  denominator would give (k+6)/(4k); exact normalized-Laplacian spectra of K_{1,k}+e, k = 2,3,4.

### 9. Table 3 "Max Chem. Drop" — done
- Defined in the caption as the largest absolute drop of lambda_2 over chemically valid Braess
  chords; column recomputed (n = 6..15: 0.070738, 0.068348, 0.049375, 0.058938, 0.052783,
  0.044630, 0.045850, 0.048828, 0.027886, 0.025265; n = 4, 5 unchanged).
- Verification: `python scripts/alkane_census.py 15 --json data/alkane_census.json`
  (all other Table 3 columns identical to the previous version; 2,768 near-tie chords decided
  exactly, 3 of them genuine Braess chords, 0 unresolved).

### 10. Lean claims — done
- Title no longer mentions Lean. Section 6 and Table 5 state exactly what each file checks and
  what it does not (no census verification, no analytic steps).
- The census-totals module is no longer presented as a verification: renamed to
  `anc/CensusTotalsArithmetic.lean`, header says "arithmetic consistency checks only", removed
  from the paper and from the arXiv bundle.
- The unused-variable issue in the S(3,2,1) file was already fixed on `main` (`_hd`).
- Files renamed (`S222Witness`, `S321Witness`, `ForkedSpiderCubics`,
  `StarChordNormalizedLaplacian`), headers rewritten to state scope honestly; the duplicate
  top-level copy of the S(2,2,2) file was removed (test inventory count updated 10 -> 9).
- Verification: `lean --trust=0 -DwarningAsError=true <file>` for all five renamed files and the
  separate eigenratio-change file: exit 0 for each (S222 26 s, S321 34 s, others < 11 s).

### 11. "Exact census" wording — done (with precise scope)
- Title: "A Computational Census up to Order 17". Abstract and Section 3 state exactly what is
  exact: every chord for n <= 10 (5,865 chords); for n >= 11 every chord with
  |dQ/Q| <= 1e-6 (472,711 chords for 11 <= n <= 17), the rest by floating point, plus 4,181
  random out-of-band chords re-checked with ball arithmetic (0 disagreements).
  "Precision-certified" / "without numerical ambiguity" removed. The unverifiable 80-bit QL
  paragraph (206,293 / 291,596 chords, 4.43e-15) and the "splicing" remark were removed.
- New Table 2 lists the exactly classified near-ties per order (ties, positive, negative,
  smallest positive shift) and the text notes that B(15), B(17) each depend on one tree with tiny
  shifts.
- The certification method is now in the repository as `scripts/certify_census.py`
  (adapted from the referee's flint-based method).
- Verification:
  - `python scripts/certify_census.py 3 4 5 6 7 8 9 10 --exact-all` -> identical to Table 1
    (every chord exact, 0 unresolved; 68 s).
  - `python scripts/certify_census.py 11 12 13 --sample 200` -> identical to Table 1;
    band 1074 / 2632 / 6598 chords, all exact ties; samples 103 / 200 / 200, 0 mismatches.
  - n = 14..17: values in `data/census_summary.json` come from an independent run of the same
    procedure (nauty trees); they were not re-run in this revision because of machine load.
- Limitation stated in the paper: the code that originally produced the n = 13..17 numbers
  (C++/80-bit) is not included; the paper now relies only on the included procedure.

### 12. Literature — done
- Added (each verified against Crossref metadata or the arXiv API; abstracts checked where the
  paper is described): Duan-Chen-Huang PRE 76 056103 (2007); Duan-Wang-Liu-Chen
  arXiv:0711.2442 (Lemma 4 = Mechanism I, read in the PDF; cycle result); Hagberg-Schult Chaos
  18 037105 (2008); Schultz et al. PRE 93 062211 (2016); Wang-Wu-Dong-Chen IJMPC 21 67-77 (2010);
  Eldan-Racz-Schramm RSA 50 584-611 (2017); Kirkland-Zeng ELA 31 444-464 (2016); You-Liu AML 25
  1245-1250 (2012); Lin-Miao JIOS 42 711-718 (2021); Lin-Wang-Cai arXiv:2302.10491;
  Nishikawa-Motter-Lai-Hoppensteadt PRL 91 014101 (2003); Motter-Zhou-Kurths PRE 71 016116
  (2005); Pade-Pereira Sci. Rep. 5 9968 (2015); Duan-Chen Chin. Phys. B 21 080506 (2012).
- Mechanism I is attributed to Lemma 4 of Duan et al. (l. 92). No "first" claims; the
  contribution is described as computational.
- Fazlyab-Dorfler-Preciado removed (not about the eigenratio). BibTeX umlauts fixed.

### 13. AI-use statement — done
- Section "Statement on the Use of AI Tools" before the references.

### 14. Ancillary files and README — done
- Internal metadata (project codes, account names, cost lines, internal tags) removed from all
  files in `anc/`, from `verify_spectral_braess.py`, from README files and from the arXiv bundle;
  author name unified to "Alp Albayrak"; personal e-mail removed from the paper.
- `README_ARXIV.txt` lists every ancillary file with its real scope; the "Ancillary Material"
  paragraph is replaced by a Reproducibility section that describes each script correctly.
- License situation stated (manuscript CC BY 4.0, code MIT).

## Recommended items

15. Bounded single-interval stability region assumption and the Duan-Chen (2012) caveat — done
    (l. 65-69).
16. "Threshold law" replaced by an observation for k = 2..5; S(6,6,6) d = 10 chord stated as
    certified by ball arithmetic, giving n_min(d >= 10) in {18, 19}; n = 18 not computed here.
17. Cross-lists cs.LO and math.SP removed (README_ARXIV: math.CO, cross-list nlin.AO).
18. Figure: caption crop and legend overlap fixed; `\texorpdfstring` used; Lean table reflowed;
    build has no undefined references and no overfull boxes.
19. Endorsement: noted in README_ARXIV; must be arranged by the author before submission.

## Not verified / open
- OEIS absence of the new sequences was checked only against a local copy.
- Conjecture 4.3 remains unproved.

---

# Second referee (minor revision)

## Blocking items

### E1. Proof of Proposition 3.1 — done
- The claim "lambda_2(L1) is its root in (nu_2, nu_3)" was wrong when W_3 = 0
  (e.g. P4 plus the chord joining its ends is C4, with lambda_2 = 2 = nu_3). The proof now
  takes r = the root of g in (nu_2, nu_{j*}), j* = min{j >= 3 : W_j > 0}; then
  lambda_2(L1) <= r because r is a positive eigenvalue of L1, and g_2(r) <= g(r) = 0 because every
  term of g with 3 <= j <= m-1 is positive at r, so r <= hat-lambda_2. The C4 example is
  mentioned in the proof. Part (2) now says explicitly why lambda_n(L1) is the secular root above
  nu_m. The statement of the proposition is unchanged.
- Verification: `python scripts/check_paper_claims.py prop-2pole` now also counts chords
  where lambda_2(L1) equals some nu_j (j >= 3, W_j = 0), checks lambda_2(L1) <= r <= hat-lambda_2
  on every tested chord, and prints the C4 example (results in the PR description).

### E2. "degree-preserving ring closure" — done
- Abstract now reads "a ring closure respecting the valence bound (both ends of degree at most 3)".
  The body already uses "chemically valid" = Delta(T+e) <= 4.

### E3. Description of R_inf — done
- Abstract: "R_inf = (mu_fork - 9/2)/(mu_sym - 9/2), an explicit expression in the real roots of
  two cubics (supported numerically for k <= 30)".

### E4. Public repository — done
- The `main` branch as of today (0fec9ac) was pushed unchanged to
  `archive/unverified-agent-files-20261201`; nothing was deleted from history.
- Removed from the PR branch: `formal/`, `tools/`, the tests of those files,
  `anc/CensusTotalsArithmetic.lean`, `anc/Konu10EigenratioChangeCensusN3To13Soundness.lean`,
  `anc/konu10_n3_13_eigenratio_change_census.py`, `anc/verify_n3_to_17_unified_audit.py`,
  `oeis_hazir_gonderimler_20261129.md`. The remaining test inventory counts 4 Lean files.
- README rewritten to the paper, reproduction and certificate scope, with one line pointing to
  the archive branch. GitHub description updated to "Computational census of synchronizability
  Braess chords on trees up to order 17; code, data and Lean-checked algebraic certificates";
  the topic "formal-verification" was removed.
- Commit history was not rewritten (the author's decision).

## Recommended items
1. Section 4: the antisymmetric modes give 2 - 2cos(pi/(2k+1)) with multiplicity two
   (Dirichlet path argument); that it is lambda_2 is stated as numerical for 2 <= k <= 30
   (checked with numpy).
2. The vague sentence "the minimum is attained by S(k,k,k) or a close relative" was removed.
3. Discriminants -1328 and -152 added (sympy).
4. `anc/ForkedSpiderCubics.lean`: the arithmetic bookkeeping theorems were removed; only the
   cubic sign changes and the R_inf bounds remain; header refers to Conjecture 4.3; compiles with
   `lean --trust=0 -DwarningAsError=true` (exit 0), no axioms used.
5. Figure 1(a): S(3,2,1) relabelled to match Proposition 2.2 (arms 0-1-2-3, 0-4-5, 0-6; chord {0,5}).
6. Added Jang, Kempton, Kim, Knudson, Madras, Song, "Kemeny's constant and enumerating Braess
   edges in trees", Linear Multilinear Algebra 73(8) 1529-1565, doi:10.1080/03081087.2024.2435403,
   arXiv:2309.02977 (checked with Crossref and the arXiv API); cited in Section 1 and Section 3.
7. `data/PROVENANCE.md` states where the n = 14..17 values and the 4,181-chord out-of-band
   re-check come from; `data/census_summary.json` now contains, per order, the smallest certified
   positive shifts (Table 2) and the out-of-band re-check counts.
8. The line referring to the old misprinted denominator was removed from `check_paper_claims.py`.
9. AI statement now says that the verification scripts were also written with AI assistance.

## Priority check
- L. Eriksson, "Exact Quantitative Laws for the Spectral Braess Paradox: Multiplicative Weyl Bounds,
  Degeneracy Immunity, and the Asymmetric Cheeger-Spectral Rift", Zenodo,
  doi:10.5281/zenodo.24641969 (v1, 28 November 2026). Found through OpenAlex (W7240930335) and the
  Zenodo record page. It proves general lower bounds for the normalized-Laplacian eigenvalue
  ratios lambda_j(G+H)/lambda_j(G) after adding a graph H. It does not treat the combinatorial
  eigenratio, tree enumeration, the order-7 witnesses, stars with a chord, or alkanes. It is cited
  as related work in Section 5; no claim of the paper had to be changed.
