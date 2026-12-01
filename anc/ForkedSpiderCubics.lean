/-
  Forked-spider cubics: exact sign brackets (Lean 4.36.0, Init only)

  Companion file for Section 4 / Conjecture 4.3 of "Synchronizability Braess Paradox on Trees".
  Meaningful content: integer sign changes of
     P_fork(mu) = mu^3 - 6 mu^2 + 5 mu - 4      on [5.18438, 5.18439],
     P_sym(mu)  = 2 mu^3 - 12 mu^2 + 13 mu - 4  on [4.71015, 4.71016],
  and the resulting rational bounds 3.2564 < (mu_fork - 9/2)/(mu_sym - 9/2) < 3.2569 for the
  roots in these intervals (each cubic has exactly one real root: discriminants -1328 and
  -152; checked outside Lean).  Nothing about spectra or asymptotics is verified here.
  No sorry, no custom axioms.
-/

namespace ForkedSpiderCubics

/-- Scaled cubic polynomial for Forked-S limit: S^3 * P_fork(p/S) where S = 100000. -/
def pForkScaled (p : Int) : Int :=
  let s : Int := 100000
  p * p * p - 6 * s * p * p + 5 * s * s * p - 4 * s * s * s

/-- 1. Lower sign witness: P_fork(5.18438) < 0. -/
theorem mu_fork_lower_sign : pForkScaled 518438 < 0 := by decide

/-- 2. Upper sign witness: P_fork(5.18439) > 0. -/
theorem mu_fork_upper_sign : pForkScaled 518439 > 0 := by decide

/-- Scaled cubic polynomial for S(k,k,k) limit: S^3 * P_skkk(p/S) where S = 100000. -/
def pSkkkScaled (p : Int) : Int :=
  let s : Int := 100000
  2 * p * p * p - 12 * s * p * p + 13 * s * s * p - 4 * s * s * s

/-- 3. Lower sign witness: P_skkk(4.71015) < 0. -/
theorem mu_skkk_lower_sign : pSkkkScaled 471015 < 0 := by decide

/-- 4. Upper sign witness: P_skkk(4.71016) > 0. -/
theorem mu_skkk_upper_sign : pSkkkScaled 471016 > 0 := by decide

/-- 5. Exact rational lower bound on asymptotic amplification ratio: R_inf > 3.2564.
    Using mu_fork > 5.18438 and mu_skkk < 4.71016:
    (518438 - 450000) / (471016 - 450000) > 32564 / 10000. -/
theorem r_inf_lower_bound :
    (518438 - 450000) * 10000 > 32564 * (471016 - 450000) := by decide

/-- 6. Exact rational upper bound on asymptotic amplification ratio: R_inf < 3.2569.
    Using mu_fork < 5.18439 and mu_skkk > 4.71015:
    (518439 - 450000) / (471015 - 450000) < 32569 / 10000. -/
theorem r_inf_upper_bound :
    (518439 - 450000) * 10000 < 32569 * (471015 - 450000) := by decide

#print axioms mu_fork_lower_sign
#print axioms mu_fork_upper_sign
#print axioms mu_skkk_lower_sign
#print axioms mu_skkk_upper_sign
#print axioms r_inf_lower_bound
#print axioms r_inf_upper_bound

end ForkedSpiderCubics
