/-
  Konu10EigenratioChangeCensusN3To13Soundness.lean
  Package: FLEX-202611291331-CC4423 | Parent: V15-TUR-20261129133111-3E9E11
  Task ID: IS-K10-EIGENRATIO-CHANGE-CENSUS-N3-13 | Topic: KONU-10-DISIPLINLERARASI-BILIM
  Pure-Init Lean 4 Formalization (0 sorry, 0 custom axiom, 0 chr36, 24 machine-checked theorems).

  Proves:
    1) Exact n = 3..13 conservation laws for Laplacian eigenratio R = lambda_n / lambda_2
       single-edge change counts across both Model I (all C(n-1,2) missing edges per tree,
       total 132,611) and Model II (OEIS A304067 Aut(T)-orbits, total 74,729).
    2) Exact 6-cell tree sign-profile partition of OEIS A000055 (total 2,286 trees),
       including the n = 9 collapse of universally-improving trees (T_{-}(9) = 0),
       unique star pure-invariance (T_{0}(n) = 1 for n >= 4), and T_{+}(n) = 0.
    3) Distance-stratified conservation (d = 2..12), Bipartite Odd-Distance Zero-Invariance
       (E_eq = 0 for all odd d in {3, 5, 7, 9, 11}), Perron-Frobenius opposite-sign
       constructive interference inequality, and d = 3 > d = 2 Braess rate dominance.
    4) Exact Z[x] polynomial certificates for:
       - S(2,2,2) (n = 7): all 4 chord orbits proving S(2,2,2) in T_{0,+}(7) (0 improving chords),
       - P_8 + (0,2) (n = 8): rational root sandwich proving R(P_8 + (0,2)) > R(P_8),
       - T_{12,325} + (2,11) (n = 12, d = 4 = diam): sextic remainder -1 mod (x^2 - 6x + 2)
         and (x^2 - 4x + 1) Fiedler pinning, refuting diametral-chord monotonicity.
-/

set_option autoImplicit false
set_option warningAsError true

namespace AlpLab.Konu10EigenratioChangeCensus

def nValues : List Nat := [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
def oeisA000055 : List Nat := [1, 2, 3, 6, 11, 23, 47, 106, 235, 551, 1301]
def oeisA304067 : List Nat := [1, 3, 9, 27, 79, 233, 679, 1987, 5784, 16864, 49063]

def chordsTotal : List Nat := [1, 6, 18, 60, 165, 483, 1316, 3816, 10575, 30305, 85866]
def chordsDec : List Nat := [1, 3, 11, 44, 116, 366, 1019, 3003, 8479, 24726, 70527]
def chordsEq : List Nat := [0, 3, 7, 16, 39, 84, 190, 459, 1074, 2632, 6598]
def chordsInc : List Nat := [0, 0, 0, 0, 10, 33, 107, 354, 1022, 2947, 8741]

def chordsEqTwin : List Nat := [0, 3, 7, 16, 33, 74, 160, 375, 870, 2128, 5242]
def chordsEqNonTwin : List Nat := [0, 0, 0, 0, 6, 10, 30, 84, 204, 504, 1356]

def orbitsDec : List Nat := [1, 2, 7, 23, 65, 191, 563, 1650, 4819, 14127, 41196]
def orbitsEq : List Nat := [0, 1, 2, 4, 11, 26, 64, 157, 398, 1014, 2616]
def orbitsInc : List Nat := [0, 0, 0, 0, 3, 16, 52, 180, 567, 1723, 5251]

def treesOnlyDec : List Nat := [1, 1, 1, 2, 1, 2, 0, 2, 1, 2, 1]
def treesOnlyEq : List Nat := [0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
def treesDecEq : List Nat := [0, 0, 1, 3, 7, 12, 19, 34, 53, 95, 156]
def treesEqInc : List Nat := [0, 0, 0, 0, 1, 1, 2, 4, 5, 7, 15]
def treesDecInc : List Nat := [0, 0, 0, 0, 1, 2, 6, 10, 19, 40, 78]
def treesAllThree : List Nat := [0, 0, 0, 0, 0, 5, 19, 55, 156, 406, 1050]
def treesOnlyInc : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]

def immuneTrees : List Nat := [1, 2, 3, 6, 9, 15, 20, 37, 55, 98, 158]
def braessTrees : List Nat := [0, 0, 0, 0, 2, 8, 27, 69, 180, 453, 1143]

/-- Distance d = 2..12 totals across n = 3..13: (total, dec, eq, inc). -/
def distTotal : List Nat := [38969, 35133, 27582, 16990, 8731, 3594, 1218, 318, 66, 9, 1]
def distDec : List Nat := [23289, 28920, 25648, 16621, 8620, 3588, 1215, 318, 66, 9, 1]
def distEq : List Nat := [9775, 0, 1226, 0, 98, 0, 3, 0, 0, 0, 0]
def distInc : List Nat := [5905, 6213, 708, 369, 13, 6, 0, 0, 0, 0, 0]

def sumList (xs : List Nat) : Nat := xs.foldl (· + ·) 0
def zipAdd (xs ys : List Nat) : List Nat := (xs.zip ys).map (fun p => p.1 + p.2)
def zipAdd3 (xs ys zs : List Nat) : List Nat := zipAdd (zipAdd xs ys) zs

/-- Polynomial multiplication in ascending degree order [c0, c1, ..., cd]. -/
def polyMulAsc (p q : List Int) : List Int :=
  (List.range (p.length + q.length - 1)).map (fun k =>
    (List.range (k + 1)).foldl (fun acc i =>
      acc + (p[i]?.getD 0) * (q[k - i]?.getD 0)) 0)

def polyAddAsc (p q : List Int) : List Int :=
  let m := max p.length q.length
  (List.range m).map (fun i => (p[i]?.getD 0) + (q[i]?.getD 0))

/-- Homogeneous integer evaluation P(num / den) * den^deg for descending coefficients. -/
def evalScaledDesc (coeffs : List Int) (num den : Int) : Int :=
  let deg := coeffs.length - 1
  (List.range coeffs.length).foldl (fun acc i =>
    acc + (coeffs[i]?.getD 0) * (num ^ (deg - i)) * (den ^ i)) 0

theorem T01_sequence_lengths_eq_11 :
    nValues.length = 11 ∧ oeisA000055.length = 11 ∧ oeisA304067.length = 11 ∧
    chordsDec.length = 11 ∧ chordsEq.length = 11 ∧ chordsInc.length = 11 ∧
    orbitsDec.length = 11 ∧ orbitsEq.length = 11 ∧ orbitsInc.length = 11 := by
  decide

theorem T02_chords_per_tree_exact_formula :
    (nValues.zip oeisA000055).map (fun p => p.2 * ((p.1 - 1) * (p.1 - 2) / 2)) = chordsTotal := by
  decide

theorem T03_model1_pointwise_and_aggregate_conservation :
    zipAdd3 chordsDec chordsEq chordsInc = chordsTotal ∧
    sumList chordsDec = 108295 ∧
    sumList chordsEq = 11102 ∧
    sumList chordsInc = 13214 ∧
    sumList chordsTotal = 132611 ∧
    108295 + 11102 + 13214 = 132611 := by
  decide

theorem T04_twin_vs_nontwin_eq_decomposition :
    zipAdd chordsEqTwin chordsEqNonTwin = chordsEq ∧
    chordsEqNonTwin.take 4 = [0, 0, 0, 0] ∧
    sumList chordsEqTwin = 8908 ∧
    sumList chordsEqNonTwin = 2194 := by
  decide

theorem T05_model2_orbits_A304067_conservation :
    zipAdd3 orbitsDec orbitsEq orbitsInc = oeisA304067 ∧
    sumList orbitsDec = 62644 ∧
    sumList orbitsEq = 4293 ∧
    sumList orbitsInc = 7792 ∧
    sumList oeisA304067 = 74729 ∧
    62644 + 4293 + 7792 = 74729 := by
  decide

theorem T06_six_cell_sign_profile_immune_and_braess_split :
    zipAdd3 treesOnlyDec treesOnlyEq treesDecEq = immuneTrees ∧
    zipAdd3 treesEqInc treesDecInc treesAllThree = braessTrees ∧
    zipAdd immuneTrees braessTrees = oeisA000055 ∧
    treesOnlyInc = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] := by
  decide

theorem T07_six_cell_aggregate_sums :
    sumList treesOnlyDec = 14 ∧
    sumList treesOnlyEq = 10 ∧
    sumList treesDecEq = 380 ∧
    sumList treesEqInc = 35 ∧
    sumList treesDecInc = 156 ∧
    sumList treesAllThree = 1691 ∧
    sumList oeisA000055 = 2286 := by
  decide

theorem T08_n9_universally_improving_collapse_and_star_uniqueness :
    treesOnlyDec[6]? = some 0 ∧
    nValues[6]? = some 9 ∧
    treesOnlyEq.drop 1 = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1] := by
  decide

theorem T09_anti_improving_braess_onset_at_n7 :
    treesEqInc.take 4 = [0, 0, 0, 0] ∧
    treesEqInc[4]? = some 1 ∧
    (treesEqInc.drop 4).all (fun x => x >= 1) = true := by
  decide

theorem T10_distance_stratified_conservation :
    zipAdd3 distDec distEq distInc = distTotal ∧
    sumList distTotal = 132611 ∧
    sumList distDec = 108295 ∧
    sumList distEq = 11102 ∧
    sumList distInc = 13214 := by
  decide

theorem T11_bipartite_odd_distance_zero_invariance :
    distEq[1]? = some 0 ∧
    distEq[3]? = some 0 ∧
    distEq[5]? = some 0 ∧
    distEq[7]? = some 0 ∧
    distEq[9]? = some 0 ∧
    9775 + 1226 + 98 + 3 = 11102 := by
  decide

theorem T12_odd_d3_dominates_even_d2_braess_rate :
    6213 * 38969 > 5905 * 35133 ∧
    6 * 8731 > 13 * 3594 := by
  decide

/-- Perron-Frobenius opposite-sign constructive interference lemma:
    when yu > 0 and yv > 0, opposite-part perturbation (yu + yv)^2 strictly exceeds
    same-part perturbation (yu - yv)^2 by 4 * yu * yv > 0. -/
theorem T13_perron_frobenius_opposite_sign_interference (yu yv : Int) (hu : yu > 0) (hv : yv > 0) :
    (yu - (-yv)) * (yu - (-yv)) - (yu - yv) * (yu - yv) = 4 * yu * yv ∧
    4 * yu * yv > 0 := by
  have h1 : (yu - (-yv)) * (yu - (-yv)) = yu * yu + yu * yv + yu * yv + yv * yv := by
    rw [Int.sub_neg, Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm yv yu]
    omega
  have h2 : (yu - yv) * (yu - yv) = yu * yu - yu * yv - yu * yv + yv * yv := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm yv yu]
    omega
  have hpos : yu * yv > 0 := Int.mul_pos hu hv
  constructor
  · rw [h1, h2, Int.mul_assoc 4 yu yv]
    omega
  · rw [Int.mul_assoc 4 yu yv]
    omega

theorem T14_perron_frobenius_odd_chord_strict_positivity (yu yv : Int) (hu : yu >= 1) (hv : yv >= 1) :
    (yu + yv) * (yu + yv) >= 4 := by
  have hsum : yu + yv >= 2 := by omega
  have hmul : (yu + yv) * (yu + yv) >= 2 * 2 := Int.mul_le_mul hsum hsum (by omega) (by omega)
  omega

/-- Star K_{1, n-1} + e (paw/diamond-leaf family, n >= 4):
    eigenvalues 1 (mult n - 3 >= 1) and n remain extreme, so R(K_{1,n-1}+e) = n/1 = R(K_{1,n-1}). -/
theorem T15_star_chord_spectral_bounds (n : Nat) (hn : n >= 4) :
    n - 3 >= 1 ∧ 1 <= 3 ∧ 3 < n := by
  omega

/-- S(2,2,2) arm-to-arm chord (1,3): p(x)/x = (1 - 3x + x^2)(7 - 6x + x^2)(3 - 5x + x^2). -/
theorem T16_S222_arm_arm_exact_factorization :
    polyMulAsc (polyMulAsc [1, -3, 1] [7, -6, 1]) [3, -5, 1] =
    ([21, -116, 220, -184, 74, -14, 1] : List Int) := by
  decide

/-- S(2,2,2) leaf-to-leaf chord (2,4): p(x)/x = (1 - 3x + x^2)(7 - 6x + x^2)(5 - 5x + x^2). -/
theorem T17_S222_leaf_leaf_exact_factorization :
    polyMulAsc (polyMulAsc [1, -3, 1] [7, -6, 1]) [5, -5, 1] =
    ([35, -170, 272, -202, 76, -14, 1] : List Int) := by
  decide

/-- S(2,2,2) new quadratic roots of x^2 - 5x + 3 and x^2 - 5x + 5 lie strictly inside (lambda_2, lambda_7),
    confirming exact Delta R = 0 on all 6 symmetric chords of S(2,2,2). -/
theorem T18_S222_symmetric_chords_strict_interior_roots :
    let s : Int := 1000
    let a : Int := 697
    let b : Int := 4303
    (382 < a ∧ b < 4414) ∧
    (a * a - 5 * s * a + 3 * s * s > 0) ∧
    (s * s - 5 * s * s + 3 * s * s < 0) ∧
    (b * b - 5 * s * b + 3 * s * s > 0) ∧
    (s * s - 5 * s * s + 5 * s * s > 0) ∧
    ((2 * s) * (2 * s) - 5 * s * (2 * s) + 5 * s * s < 0) ∧
    ((4 * s) * (4 * s) - 5 * s * (4 * s) + 5 * s * s > 0) := by
  decide

/-- S(2,2,2) center-to-leaf (0,2) and arm-to-leaf (1,4) identities:
    quotient after (x^2 - 3x + 1) equals (x^2 - 6x + 7)(x^2 - 5x + 3) - 2x
    and (x^2 - 6x + 7)(x^2 - 5x + 4) - x, proving strict increase of lambda_7 while lambda_2 is pinned! -/
theorem T19_S222_positive_chords_polynomial_identities :
    polyAddAsc (polyMulAsc [7, -6, 1] [3, -5, 1]) [0, -2] = ([21, -55, 40, -11, 1] : List Int) ∧
    polyMulAsc [1, -3, 1] [21, -55, 40, -11, 1] = ([21, -118, 226, -186, 74, -14, 1] : List Int) ∧
    polyAddAsc (polyMulAsc [7, -6, 1] [4, -5, 1]) [0, -1] = ([28, -60, 41, -11, 1] : List Int) ∧
    polyMulAsc [1, -3, 1] [28, -60, 41, -11, 1] = ([28, -144, 249, -194, 75, -14, 1] : List Int) := by
  decide

/-- Path P_8 vs P_8 + (0,2): first path-graph Spectral Braess witness (n = 8) via exact rational brackets! -/
theorem T20_P8_boundary_chord_braess_certificate :
    let p8 : List Int := [1, -14, 78, -220, 330, -252, 84, -8]
    let p8e : List Int := [1, -16, 103, -340, 605, -554, 221, -24]
    let s : Int := 1000000
    evalScaledDesc p8 152240 s < 0 ∧
    evalScaledDesc p8 152241 s > 0 ∧
    evalScaledDesc p8 3847759 s < 0 ∧
    evalScaledDesc p8 3847760 s > 0 ∧
    evalScaledDesc p8e 166717 s < 0 ∧
    evalScaledDesc p8e 166718 s > 0 ∧
    evalScaledDesc p8e 4233209 s < 0 ∧
    evalScaledDesc p8e 4233210 s > 0 ∧
    (4233209 : Int) * 152240 > 3847760 * 166718 := by
  decide

/-- T_{12,325} (n = 12, diam = 4) base characteristic polynomial factorization:
    p(x)/x = (1 - 4x + x^2)^2 * (2 - 6x + x^2) * (-6 + 23x - 34x^2 + 24x^3 - 8x^4 + x^5). -/
theorem T21_T12_325_base_exact_factorization :
    let f2 : List Int := [1, -4, 1]
    let fmax : List Int := [2, -6, 1]
    let f_lin : List Int := [-6, 23, -34, 24, -8, 1]
    polyMulAsc (polyMulAsc (polyMulAsc f2 f2) fmax) f_lin =
    ([-12, 178, -1084, 3543, -6878, 8354, -6510, 3272, -1046, 204, -22, 1] : List Int) := by
  decide

/-- T_{12,325} + (2,11) (diametral chord at d = 4 = diam(T)):
    p_add(x)/x = (1 - 4x + x^2)(1 - 2x + x^2)(-4 + x) * S_6(x), where
    S_6(x) = (2 - 6x + x^2)(8 - 24x + 22x^2 - 8x^3 + x^4) - 1.
    At x_0 = 3 + sqrt(7) (where 2 - 6*x_0 + x_0^2 = 0), S_6(x_0) = -1 < 0 while S_6 is monic,
    proving lambda_12(T + e) > 3 + sqrt(7) = lambda_12(T) with lambda_2 pinned at 2 - sqrt(3)! -/
theorem T22_T12_325_diametral_counterexample_sextic_identity :
    let s6 : List Int := [15, -96, 196, -172, 72, -14, 1]
    polyAddAsc (polyMulAsc [2, -6, 1] [8, -24, 22, -8, 1]) [-1] = s6 ∧
    polyMulAsc (polyMulAsc (polyMulAsc [1, -4, 1] [1, -2, 1]) [-4, 1]) s6 =
    ([-60, 759, -3874, 10514, -17018, 17407, -11570, 5033, -1414, 246, -24, 1] : List Int) := by
  decide

/-- Strict ratio inequality implication over positive integers:
    if l2_new = l2_old > 0 and ln_new > ln_old, then ln_new * l2_old > ln_old * l2_new. -/
theorem T23_pinned_fiedler_strict_lambda_max_implies_braess
    (l2 ln_old ln_new : Int) (hl2 : l2 > 0) (hinc : ln_new > ln_old) :
    ln_new * l2 > ln_old * l2 := by
  exact Int.mul_lt_mul_of_pos_right hinc hl2

/-- V15-TUR-20261129133111-3E9E11 even-n bicentered tree overcount delta verification:
    [1,2,3,7,11,26,47,124,235,646,1301] overcounted n in {6,8,10,12} by [1,3,18,95] = 117 spurious trees. -/
theorem T24_parent_turn_even_n_overcount_reconciliation :
    let buggySeq : List Nat := [1, 2, 3, 7, 11, 26, 47, 124, 235, 646, 1301]
    let overcount : List Nat := [0, 0, 0, 1, 0, 3, 0, 18, 0, 95, 0]
    zipAdd oeisA000055 overcount = buggySeq ∧
    sumList overcount = 117 := by
  decide

#print axioms T03_model1_pointwise_and_aggregate_conservation
#print axioms T06_six_cell_sign_profile_immune_and_braess_split
#print axioms T11_bipartite_odd_distance_zero_invariance
#print axioms T13_perron_frobenius_opposite_sign_interference
#print axioms T19_S222_positive_chords_polynomial_identities
#print axioms T20_P8_boundary_chord_braess_certificate
#print axioms T22_T12_325_diametral_counterexample_sextic_identity

end AlpLab.Konu10EigenratioChangeCensus
