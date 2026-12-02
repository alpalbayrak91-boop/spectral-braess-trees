# Theorem 4.3: scripts and outputs

This folder contains the computations behind the proof of Theorem 4.3 (asymptotic forked-spider amplification) in Appendix A of `main.tex`. Every script is run from this directory with a system Python that has `mpmath`, `sympy` and `numpy` installed, for example `python3 certify_bounds.py`. Each `.out` file is the recorded output of the script with the same name.

| script | role in the proof | status |
|---|---|---|
| `certify_bounds.py` | Interval-arithmetic certificate (`mpmath.iv`, outward rounding) of the four bounds in Theorem 4.3(2), with constants 5/4, 33/4, 30 and 116, for **all** k ≥ 3. The cases 3 ≤ k ≤ 39 are checked one by one; k ≥ 40 uses the tail inequality of Appendix A.5. | [P-CA], part of the proof |
| `hand_bounds_check.py` | Interval re-check of the numbers used in the hand-checkable bounds (Appendix A.4). | arithmetic check |
| `assemble_R.py` | Interval check of the gain and R(k) estimates in Theorem 4.3(3) for 4 ≤ k ≤ 2000, and the identity for f_F(9/2). | arithmetic check |
| `derive_closed_forms.py` | Symbolic derivation (sympy) of the closed-form secular functions, of the decomposition of E_k, and of the limit cubics (resultants). | derivation check |
| `check_full_functions.py` | Closed-form secular functions compared, **as functions of λ**, with the Schur complement computed from the Laplacian; k = 3..12, random λ. | verification |
| `check_secular_vs_laplacian.py` | Closed-form roots compared with the Laplacian eigenvalues (mpmath, 50 digits), k = 3..40; also checks λ₂ and the gains. | verification |
| `exact_small_k.py` | Exact characteristic polynomials and rational root isolation (sympy) for k = 3..12. Gives R(3), …, R(12) and is independent of the closed forms. | verification |
| `lemma_tests.py` | Counterexample search for every lemma, k = 3..200. Run `python3 lemma_tests.py 200 mpmath` for the closed-form, sign, threshold and Sturm checks, and `python3 lemma_tests.py 200 numpy` for the full-Laplacian λ₂ checks in double precision. | verification |
| `r_asymptotics_numeric.py` | Numerical behaviour of R_∞ − R(k) and of λ₂(F_k⁺)/θ_k − 1. Not used in the proof. | numerics only |

`common.py` holds the shared graph constructions and closed forms (vertex 0 is the hub; a_r = r, b_r = k + r, c_r = 2k + r).

None of these scripts is needed for the limits themselves, which follow from the hand-checkable bounds of Appendix A.4. The scripts certify the sharp constants and cross-check the formulas.
