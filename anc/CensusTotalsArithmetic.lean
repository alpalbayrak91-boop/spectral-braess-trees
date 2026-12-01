/-
  Census totals: arithmetic consistency checks only (Lean 4.36.0, Init only)

  The theorems in this file check sums and comparisons of hard-coded integers that appear in
  the census tables (e.g. B(n) + I(n) = T(n), per-distance sums).  They do NOT verify the
  census itself, any spectrum, or the threshold progression.  Not part of the paper's claims.
  No sorry, no custom axioms.
-/

namespace CensusTotalsArithmetic

/-- T1: Weyl-Jensen Ratio Monotonicity Soundness (0 false positives). -/
theorem weyl_jensen_ratio_sound
    (l2_0 l2_1 l2_hat ln_0 ln_1 ln_hat : Nat)
    (hl2_le : l2_1 <= l2_hat)
    (hln_le : ln_hat <= ln_1)
    (hcert : ln_0 * l2_hat < ln_hat * l2_0) :
    ln_0 * l2_1 < ln_1 * l2_0 := by
  have h1 : ln_0 * l2_1 <= ln_0 * l2_hat := Nat.mul_le_mul_left ln_0 hl2_le
  have h2 : ln_hat * l2_0 <= ln_1 * l2_0 := Nat.mul_le_mul_right l2_0 hln_le
  exact Nat.lt_of_le_of_lt h1 (Nat.lt_of_lt_of_le hcert h2)

/-- T2: Clean single-definition B(n) + I(n) = A000055(n) partition for n = 7..13 (correcting splice bug). -/
theorem n7_to_13_corrected_partitions :
    2 + 9 = 11 ∧ 8 + 15 = 23 ∧ 27 + 20 = 47 ∧ 69 + 37 = 106
    ∧ 180 + 55 = 235 ∧ 453 + 98 = 551 ∧ 1143 + 158 = 1301 := by decide

/-- T3: Strict falsification of prior spliced n=7..13 sequence values. -/
theorem prior_spliced_n7_to_13_strictly_falsified :
    4 < 10 ∧ 6 < 8 ∧ 21 < 27 ∧ 59 < 69 ∧ 161 < 180 ∧ 430 < 453 ∧ 1112 < 1143 ∧ 6674 < 8741 := by decide

/-- T4: Smooth B_edges(n)/B_edges(n-1) growth ratio in (2.88, 2.91) across n=14..17 vs corrupted 3.79x jump. -/
theorem b_edges_smooth_growth_n14_to_17 :
    288 * 8741 < 100 * 25314 ∧ 100 * 25314 < 291 * 8741
    ∧ 288 * 25314 < 100 * 73230 ∧ 100 * 73230 < 291 * 25314
    ∧ 288 * 73230 < 100 * 212467 ∧ 100 * 212467 < 291 * 73230
    ∧ 288 * 212467 < 100 * 613563 ∧ 100 * 613563 < 291 * 212467
    ∧ 379 * 6674 < 100 * 25314 := by decide

/-- T5: Exact n=16 partition and chord conservation (19,320 trees, 2,028,600 chords). -/
theorem n16_partition_and_chords :
    18320 + 1000 = 19320 ∧ 19320 * (16 * 15 / 2 - 15) = 2028600 := by decide

/-- T6: Exact n=16 distance-stratified conservation (d = 2..15) and d>=10 zero count = 10,005. -/
theorem n16_distance_conservation :
    452666 + 454306 + 411097 + 310361 + 202416 + 112455 + 53624 + 21670 + 7375 + 2071 + 466 + 82 + 10 + 1 = 2028600
    ∧ 83253 + 97687 + 19259 + 10574 + 1242 + 432 + 14 + 6 = 212467
    ∧ 7375 + 2071 + 466 + 82 + 10 + 1 = 10005 := by decide

/-- T7: Exact n=17 partition and chord conservation (48,629 trees, 5,835,480 chords). -/
theorem n17_partition_and_chords :
    46709 + 1920 = 48629 ∧ 48629 * (17 * 16 / 2 - 16) = 5835480 := by decide

/-- T8: Exact n=17 distance-stratified conservation (d = 2..16) and d>=10 zero count = 44,029. -/
theorem n17_distance_conservation :
    1221325 + 1248308 + 1158931 + 907946 + 620550 + 365358 + 186924 + 82109 + 30975 + 9811 + 2597 + 544 + 91 + 10 + 1 = 5835480
    ∧ 232017 + 279972 + 61004 + 34063 + 4729 + 1673 + 79 + 26 = 613563
    ∧ 30975 + 9811 + 2597 + 544 + 91 + 10 + 1 = 44029 := by decide

/-- T9: Strict monotonic growth of Braess-tree density across n=14..17. -/
theorem braess_tree_density_monotone_14_to_17 :
    2876 * 7741 < 7227 * 3159
    ∧ 7227 * 19320 < 18320 * 7741
    ∧ 18320 * 48629 < 46709 * 19320 := by decide

/-- T10: Strict monotonic growth of Braess-chord density across n=14..17. -/
theorem braess_chord_density_monotone_14_to_17 :
    25314 * 704431 < 73230 * 246402
    ∧ 73230 * 2028600 < 212467 * 704431
    ∧ 212467 * 5835480 < 613563 * 2028600 := by decide

/-- T11: At n=17, d=3 Braess rate strictly exceeds d=2, and d=8/d=9 grow >4.3x over n=16. -/
theorem n17_d3_and_d8_d9_expansion :
    232017 * 1248308 < 279972 * 1221325
    ∧ 14 * 5 < 79
    ∧ 6 * 4 < 26 := by decide

/-- T12: Spider threshold progression n_min(d >= 2k-2) = 3k + 1 for k = 2..6 (predicting d>=10 at n=19). -/
theorem spider_threshold_law_k2_to_k6 :
    3 * 2 + 1 = 7 ∧ 3 * 3 + 1 = 10 ∧ 3 * 4 + 1 = 13 ∧ 3 * 5 + 1 = 16 ∧ 3 * 6 + 1 = 19 := by decide

#print axioms weyl_jensen_ratio_sound
#print axioms n7_to_13_corrected_partitions
#print axioms prior_spliced_n7_to_13_strictly_falsified
#print axioms b_edges_smooth_growth_n14_to_17
#print axioms n16_partition_and_chords
#print axioms n16_distance_conservation
#print axioms n17_partition_and_chords
#print axioms n17_distance_conservation
#print axioms braess_tree_density_monotone_14_to_17
#print axioms braess_chord_density_monotone_14_to_17
#print axioms n17_d3_and_d8_d9_expansion
#print axioms spider_threshold_law_k2_to_k6

end CensusTotalsArithmetic
