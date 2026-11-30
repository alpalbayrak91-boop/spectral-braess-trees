/-!
# Spectral Braess Paradox: Second Minimal n=7 Witness S(3,2,1) & General-n Weyl-Jensen 2-Pole Inequalities
# (Zero-Sorry, Pure-Init Lean 4)

Topic: KONU-10-DISIPLINLERARASI-BILIM (FLEX-202611290114-26EA45)
Complements: formal/Konu10SpectralBraessS222Soundness.lean (completes both B(7)=2 minimal trees)

Proves with 0 sorry and 0 non-standard axioms:
Part A — Second minimal n=7 Braess tree S(3,2,1) + (0,5) (non-degenerate Fiedler mechanism):
  1. Exact 7x7 integer Laplacian L0 of S(3,2,1) and rank-1 update L1 = L0 + e_05 e_05^T.
  2. Symmetry, zero row-sum, exact Faddeev-LeVerrier characteristic polynomials p0, p1, Kirchhoff 1 -> 3.
  3. Exact Z[X] factorizations:
       p0(x) = x * (x^6 - 12x^5 + 54x^4 - 114x^3 + 115x^2 - 50x + 7)
       p1(x) = x * (x - 1) * (x - 3) * (x^4 - 10x^3 + 31x^2 - 32x + 7)
  4. Exact integer eigenvector witnesses for lambda = 1 and lambda = 3 of L1.
  5. Exact cleared-denominator integer sign-alternation certificates bracketing all 6 roots of q0
     and all 4 roots of r1, plus 217*6 = 1302 < 1313 = 101*13 certifying Q(L0) < 217/13 < 101/6 < Q(L1).
Part B — General arbitrary-n algebraic Weyl-Jensen 2-Pole Certificate:
  6. Arbitrary-n weighted Cauchy-Schwarz / Jensen secular inequality:
       (sum_k w_k / d_k) * (sum_k w_k * d_k) >= (sum_k w_k)^2
     in cleared-denominator exact integer form: S_num(xs) * T(xs) >= P(xs) * W(xs)^2.
  7. Arbitrary-n secular monotonicity lemma for the lambda_2 upper bound:
       0 < a_k <= b_k  ==>  sum_k w_k / a_k >= sum_k w_k / b_k
     in cleared-denominator exact integer form: S_num(a) * P(b) >= S_num(b) * P(a).
-/

namespace Konu10SpectralBraessS321WeylJensen

-- ============================================================================
-- PART A: SECOND MINIMAL n=7 WITNESS S(3,2,1) + (0,5)
-- ============================================================================

abbrev Mat7 := Fin 7 → Fin 7 → Int

def L0 : Mat7
  | 0, 0 => 3  | 0, 1 => -1 | 0, 2 => -1 | 0, 3 => -1 | 0, _ => 0
  | 1, 0 => -1 | 1, 1 => 2  | 1, 4 => -1 | 1, _ => 0
  | 2, 0 => -1 | 2, 2 => 2  | 2, 5 => -1 | 2, _ => 0
  | 3, 0 => -1 | 3, 3 => 1  | 3, _ => 0
  | 4, 1 => -1 | 4, 4 => 2  | 4, 6 => -1 | 4, _ => 0
  | 5, 2 => -1 | 5, 5 => 1  | 5, _ => 0
  | 6, 4 => -1 | 6, 6 => 1  | 6, _ => 0

def edge05 (i : Fin 7) : Int :=
  if i.val == 0 then 1 else if i.val == 5 then -1 else 0

def L1 : Mat7 := fun i j => L0 i j + edge05 i * edge05 j

def fin7List : List (Fin 7) := [0, 1, 2, 3, 4, 5, 6]

def sum7 (f : Fin 7 → Int) : Int :=
  fin7List.foldl (fun acc i => acc + f i) 0

def matMul (A B : Mat7) : Mat7 :=
  fun i j => sum7 (fun k => A i k * B k j)

def matVec (A : Mat7) (v : Fin 7 → Int) : Fin 7 → Int :=
  fun i => sum7 (fun j => A i j * v j)

def matTrace (A : Mat7) : Int :=
  sum7 (fun i => A i i)

def matId : Mat7 := fun i j => if i == j then 1 else 0

def matAddDiag (A : Mat7) (c : Int) : Mat7 :=
  fun i j => A i j + if i == j then c else 0

def faddeev7 (A : Mat7) : List Int :=
  let B0 := matId
  let AB1 := matMul A B0; let c1 := -(matTrace AB1) / 1; let B1 := matAddDiag AB1 c1
  let AB2 := matMul A B1; let c2 := -(matTrace AB2) / 2; let B2 := matAddDiag AB2 c2
  let AB3 := matMul A B2; let c3 := -(matTrace AB3) / 3; let B3 := matAddDiag AB3 c3
  let AB4 := matMul A B3; let c4 := -(matTrace AB4) / 4; let B4 := matAddDiag AB4 c4
  let AB5 := matMul A B4; let c5 := -(matTrace AB5) / 5; let B5 := matAddDiag AB5 c5
  let AB6 := matMul A B5; let c6 := -(matTrace AB6) / 6; let B6 := matAddDiag AB6 c6
  let AB7 := matMul A B6; let c7 := -(matTrace AB7) / 7
  [1, c1, c2, c3, c4, c5, c6, c7]

def polyAdd : List Int → List Int → List Int
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => (a + b) :: polyAdd p q

def polyScale (c : Int) : List Int → List Int
  | [] => []
  | a :: p => (c * a) :: polyScale c p

def polyMul : List Int → List Int → List Int
  | [], _ => []
  | a :: p, q => polyAdd (polyScale a q) (0 :: polyMul p q)

def polyEval : List Int → Int → Int
  | [], _ => 0
  | a :: p, x => a + x * polyEval p x

def polyEvalHom : List Int → Int → Int → Int
  | [], _, _ => 0
  | [c], _, _ => c
  | c :: cs, a, b => c * (b ^ cs.length) + a * polyEvalHom cs a b

theorem polyEval_add (p q : List Int) (x : Int) :
    polyEval (polyAdd p q) x = polyEval p x + polyEval q x := by
  induction p generalizing q with
  | nil => simp [polyAdd, polyEval]
  | cons a p ih =>
    cases q with
    | nil => simp [polyAdd, polyEval]
    | cons b q =>
      simp only [polyAdd, polyEval, ih q]
      rw [Int.mul_add]
      omega

theorem polyEval_scale (c : Int) (p : List Int) (x : Int) :
    polyEval (polyScale c p) x = c * polyEval p x := by
  induction p with
  | nil => simp [polyScale, polyEval]
  | cons a p ih =>
    simp only [polyScale, polyEval, ih]
    rw [Int.mul_add]
    have hcomm : x * (c * polyEval p x) = c * (x * polyEval p x) := by ac_rfl
    rw [hcomm]

theorem polyEval_mul (p q : List Int) (x : Int) :
    polyEval (polyMul p q) x = polyEval p x * polyEval q x := by
  induction p with
  | nil => simp [polyMul, polyEval]
  | cons a p ih =>
    simp only [polyMul, polyEval_add, polyEval_scale, polyEval, ih]
    rw [Int.add_mul, Int.mul_assoc]
    omega

theorem L0_symmetric : ∀ i j : Fin 7, L0 i j = L0 j i := by decide
theorem L1_symmetric : ∀ i j : Fin 7, L1 i j = L1 j i := by decide
theorem L0_row_sum_zero : ∀ i : Fin 7, sum7 (fun j => L0 i j) = 0 := by decide
theorem L1_row_sum_zero : ∀ i : Fin 7, sum7 (fun j => L1 i j) = 0 := by decide

theorem charpoly_L0_exact :
    faddeev7 L0 = [1, -12, 54, -114, 115, -50, 7, 0] := by decide

theorem charpoly_L1_exact :
    faddeev7 L1 = [1, -14, 74, -186, 228, -124, 21, 0] := by decide

theorem kirchhoff_spanning_trees :
    (faddeev7 L0)[6]! = 7 * 1 ∧ (faddeev7 L1)[6]! = 7 * 3 := by decide

def polyX : List Int := [0, 1]
def polyXm1 : List Int := [-1, 1]
def polyXm3 : List Int := [-3, 1]
def polyQ0 : List Int := [7, -50, 115, -114, 54, -12, 1]
def polyR1 : List Int := [7, -32, 31, -10, 1]

theorem p0_poly_factorization_ZX :
    (faddeev7 L0).reverse = polyMul polyX polyQ0 := by
  rw [charpoly_L0_exact]
  decide

theorem p1_poly_factorization_ZX :
    (faddeev7 L1).reverse = polyMul polyX (polyMul polyXm1 (polyMul polyXm3 polyR1)) := by
  rw [charpoly_L1_exact]
  decide

theorem p1_eval_factorization (x : Int) :
    polyEval (faddeev7 L1).reverse x =
      polyEval polyX x * (polyEval polyXm1 x * (polyEval polyXm3 x * polyEval polyR1 x)) := by
  rw [p1_poly_factorization_ZX, polyEval_mul, polyEval_mul, polyEval_mul]

def vEig1 : Fin 7 → Int
  | 2 => 1 | 3 => -2 | 5 => 1 | _ => 0

def vEig3 : Fin 7 → Int
  | 2 => -1 | 5 => 1 | _ => 0

theorem L1_eigenvector_lambda_1 :
    ∀ i : Fin 7, matVec L1 vEig1 i = 1 * vEig1 i := by decide

theorem L1_eigenvector_lambda_3 :
    ∀ i : Fin 7, matVec L1 vEig3 i = 3 * vEig3 i := by decide

theorem q0_six_root_sign_certificate :
    polyEvalHom polyQ0 13 50 > 0 ∧
    polyEvalHom polyQ0 1 2 < 0 ∧
    polyEvalHom polyQ0 1 1 > 0 ∧
    polyEvalHom polyQ0 2 1 < 0 ∧
    polyEvalHom polyQ0 3 1 > 0 ∧
    polyEvalHom polyQ0 4 1 < 0 ∧
    polyEvalHom polyQ0 217 50 > 0 := by decide

theorem r1_four_root_sign_certificate :
    polyEvalHom polyR1 0 1 > 0 ∧
    polyEvalHom polyR1 3 10 < 0 ∧
    polyEvalHom polyR1 2 1 > 0 ∧
    polyEvalHom polyR1 101 20 < 0 ∧
    polyEvalHom polyR1 6 1 > 0 := by decide

theorem S321_spectral_braess_ratio_gap :
    (217 : Int) * 6 < 101 * 13 := by decide

-- ============================================================================
-- PART B: GENERAL ARBITRARY-n WEYL-JENSEN 2-POLE ALGEBRAIC INEQUALITIES
-- ============================================================================

def prodD : List (Int × Int) → Int
  | [] => 1
  | (_, d) :: xs => d * prodD xs

def sumW : List (Int × Int) → Int
  | [] => 0
  | (w, _) :: xs => w + sumW xs

def sumWD : List (Int × Int) → Int
  | [] => 0
  | (w, d) :: xs => w * d + sumWD xs

def sumWOverDNum : List (Int × Int) → Int
  | [] => 0
  | (w, d) :: xs => w * prodD xs + d * sumWOverDNum xs

def AllValid : List (Int × Int) → Prop
  | [] => True
  | (w, d) :: xs => (0 ≤ w ∧ 0 < d) ∧ AllValid xs

theorem sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have h1 : 0 ≤ -x := by omega
    have h2 : (-x) * (-x) = x * x := by rw [Int.neg_mul_neg]
    rw [← h2]
    exact Int.mul_nonneg h1 h1

theorem prodD_pos (xs : List (Int × Int)) (h : AllValid xs) : 0 < prodD xs := by
  induction xs with
  | nil => simp [prodD]
  | cons hd tl ih =>
    rcases hd with ⟨w, d⟩
    rcases h with ⟨⟨_, hd_pos⟩, htl⟩
    simp only [prodD]
    exact Int.mul_pos hd_pos (ih htl)

theorem weyl_jensen_cross_nonneg (d : Int) (_hd : 0 < d) (xs : List (Int × Int)) (h : AllValid xs) :
    0 ≤ prodD xs * sumWD xs + d * d * sumWOverDNum xs - 2 * d * prodD xs * sumW xs := by
  induction xs with
  | nil => simp [prodD, sumWD, sumWOverDNum, sumW]
  | cons p tl ih =>
    rcases p with ⟨w', d'⟩
    rcases h with ⟨⟨hw', hd'⟩, htl⟩
    have hih := ih htl
    have hP : 0 < prodD tl := prodD_pos tl htl
    have hP_nonneg : 0 ≤ prodD tl := by omega
    have hd'_nonneg : 0 ≤ d' := by omega
    have hterm1 : 0 ≤ d' * (prodD tl * sumWD tl + d * d * sumWOverDNum tl - 2 * d * prodD tl * sumW tl) :=
      Int.mul_nonneg hd'_nonneg hih
    have hsq : 0 ≤ (d' - d) * (d' - d) := sq_nonneg (d' - d)
    have hterm2 : 0 ≤ w' * prodD tl * ((d' - d) * (d' - d)) :=
      Int.mul_nonneg (Int.mul_nonneg hw' hP_nonneg) hsq
    have hsum := Int.add_nonneg hterm1 hterm2
    have hid :
        prodD ((w', d') :: tl) * sumWD ((w', d') :: tl) +
          d * d * sumWOverDNum ((w', d') :: tl) -
          2 * d * prodD ((w', d') :: tl) * sumW ((w', d') :: tl) =
        d' * (prodD tl * sumWD tl + d * d * sumWOverDNum tl - 2 * d * prodD tl * sumW tl) +
          w' * prodD tl * ((d' - d) * (d' - d)) := by
      simp only [prodD, sumWD, sumWOverDNum, sumW]
      have h1 : (d' - d) * (d' - d) = d' * d' - 2 * (d * d') + d * d := by
        rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
        have hc : d' * d = d * d' := Int.mul_comm d' d
        omega
      rw [h1]
      simp only [Int.mul_add, Int.mul_sub, Int.mul_assoc]
      have e1 : d' * (prodD tl * (w' * d')) = w' * (prodD tl * (d' * d')) := by ac_rfl
      have e2 : d * (d * (w' * prodD tl)) = w' * (prodD tl * (d * d)) := by ac_rfl
      have e3 : d * (d * (d' * sumWOverDNum tl)) = d' * (d * (d * sumWOverDNum tl)) := by ac_rfl
      have e4 : 2 * (d * (d' * (prodD tl * w'))) = w' * (prodD tl * (2 * (d * d'))) := by ac_rfl
      have e5 : 2 * (d * (d' * (prodD tl * sumW tl))) = d' * (2 * (d * (prodD tl * sumW tl))) := by ac_rfl
      omega
    rw [hid]
    exact hsum

theorem weyl_jensen_secular_cauchy_schwarz (xs : List (Int × Int)) (h : AllValid xs) :
    prodD xs * (sumW xs * sumW xs) ≤ sumWOverDNum xs * sumWD xs := by
  induction xs with
  | nil => simp [prodD, sumW, sumWOverDNum, sumWD]
  | cons p tl ih =>
    rcases p with ⟨w, d⟩
    rcases h with ⟨⟨hw, hd⟩, htl⟩
    have hih : 0 ≤ sumWOverDNum tl * sumWD tl - prodD tl * (sumW tl * sumW tl) := by
      have := ih htl; omega
    have hcross := weyl_jensen_cross_nonneg d hd tl htl
    have hd_nonneg : 0 ≤ d := by omega
    have h1 := Int.mul_nonneg hd_nonneg hih
    have h2 := Int.mul_nonneg hw hcross
    have htot := Int.add_nonneg h1 h2
    have hid :
        sumWOverDNum ((w, d) :: tl) * sumWD ((w, d) :: tl) -
          prodD ((w, d) :: tl) * (sumW ((w, d) :: tl) * sumW ((w, d) :: tl)) =
        d * (sumWOverDNum tl * sumWD tl - prodD tl * (sumW tl * sumW tl)) +
          w * (prodD tl * sumWD tl + d * d * sumWOverDNum tl - 2 * d * prodD tl * sumW tl) := by
      simp only [prodD, sumW, sumWOverDNum, sumWD]
      simp only [Int.mul_add, Int.add_mul, Int.mul_sub, Int.mul_assoc]
      have e1 : w * (prodD tl * (w * d)) = d * (prodD tl * (w * w)) := by ac_rfl
      have e2 : d * (sumWOverDNum tl * (w * d)) = w * (d * (d * sumWOverDNum tl)) := by ac_rfl
      have e3 : d * (prodD tl * (w * sumW tl)) = w * (d * (prodD tl * sumW tl)) := by ac_rfl
      have e4 : d * (prodD tl * (sumW tl * w)) = w * (d * (prodD tl * sumW tl)) := by ac_rfl
      have e5 : w * (2 * (d * (prodD tl * sumW tl))) = 2 * (w * (d * (prodD tl * sumW tl))) := by ac_rfl
      omega
    omega

def projA : List (Int × Int × Int) → List (Int × Int)
  | [] => []
  | (w, a, _) :: xs => (w, a) :: projA xs

def projB : List (Int × Int × Int) → List (Int × Int)
  | [] => []
  | (w, _, b) :: xs => (w, b) :: projB xs

def AllOrdered : List (Int × Int × Int) → Prop
  | [] => True
  | (w, a, b) :: xs => (0 ≤ w ∧ 0 < a ∧ a ≤ b) ∧ AllOrdered xs

theorem projA_valid (xs : List (Int × Int × Int)) (h : AllOrdered xs) : AllValid (projA xs) := by
  induction xs with
  | nil => simp [projA, AllValid]
  | cons p tl ih =>
    rcases p with ⟨w, a, b⟩
    rcases h with ⟨⟨hw, ha, _⟩, htl⟩
    exact ⟨⟨hw, ha⟩, ih htl⟩

theorem projB_valid (xs : List (Int × Int × Int)) (h : AllOrdered xs) : AllValid (projB xs) := by
  induction xs with
  | nil => simp [projB, AllValid]
  | cons p tl ih =>
    rcases p with ⟨w, a, b⟩
    rcases h with ⟨⟨hw, ha, hab⟩, htl⟩
    exact ⟨⟨hw, by omega⟩, ih htl⟩

theorem secular_upper_monotonicity (xs : List (Int × Int × Int)) (h : AllOrdered xs) :
    sumWOverDNum (projB xs) * prodD (projA xs) ≤ sumWOverDNum (projA xs) * prodD (projB xs) := by
  induction xs with
  | nil => simp [projA, projB, sumWOverDNum, prodD]
  | cons p tl ih =>
    rcases p with ⟨w, a, b⟩
    rcases h with ⟨⟨hw, ha, hab⟩, htl⟩
    have hih : 0 ≤ sumWOverDNum (projA tl) * prodD (projB tl) - sumWOverDNum (projB tl) * prodD (projA tl) := by
      have := ih htl; omega
    have hPa : 0 < prodD (projA tl) := prodD_pos (projA tl) (projA_valid tl htl)
    have hPb : 0 < prodD (projB tl) := prodD_pos (projB tl) (projB_valid tl htl)
    have hPa0 : 0 ≤ prodD (projA tl) := by omega
    have hPb0 : 0 ≤ prodD (projB tl) := by omega
    have hb0 : 0 ≤ b := by omega
    have ha0 : 0 ≤ a := by omega
    have hba : 0 ≤ b - a := by omega
    have h1 : 0 ≤ w * prodD (projA tl) * prodD (projB tl) * (b - a) :=
      Int.mul_nonneg (Int.mul_nonneg (Int.mul_nonneg hw hPa0) hPb0) hba
    have h2 : 0 ≤ a * b * (sumWOverDNum (projA tl) * prodD (projB tl) - sumWOverDNum (projB tl) * prodD (projA tl)) :=
      Int.mul_nonneg (Int.mul_nonneg ha0 hb0) hih
    have htot := Int.add_nonneg h1 h2
    have hid :
        sumWOverDNum (projA ((w, a, b) :: tl)) * prodD (projB ((w, a, b) :: tl)) -
          sumWOverDNum (projB ((w, a, b) :: tl)) * prodD (projA ((w, a, b) :: tl)) =
        w * prodD (projA tl) * prodD (projB tl) * (b - a) +
          a * b * (sumWOverDNum (projA tl) * prodD (projB tl) - sumWOverDNum (projB tl) * prodD (projA tl)) := by
      simp only [projA, projB, sumWOverDNum, prodD]
      simp only [Int.add_mul, Int.mul_sub, Int.mul_assoc]
      have e1 : w * (prodD (projA tl) * (b * prodD (projB tl))) =
                w * (prodD (projA tl) * (prodD (projB tl) * b)) := by ac_rfl
      have e2 : w * (prodD (projB tl) * (a * prodD (projA tl))) =
                w * (prodD (projA tl) * (prodD (projB tl) * a)) := by ac_rfl
      have e3 : a * (sumWOverDNum (projA tl) * (b * prodD (projB tl))) =
                a * (b * (sumWOverDNum (projA tl) * prodD (projB tl))) := by ac_rfl
      have e4 : b * (sumWOverDNum (projB tl) * (a * prodD (projA tl))) =
                a * (b * (sumWOverDNum (projB tl) * prodD (projA tl))) := by ac_rfl
      omega
    omega

#print axioms L0_symmetric
#print axioms L1_symmetric
#print axioms L0_row_sum_zero
#print axioms L1_row_sum_zero
#print axioms charpoly_L0_exact
#print axioms charpoly_L1_exact
#print axioms kirchhoff_spanning_trees
#print axioms p0_poly_factorization_ZX
#print axioms p1_poly_factorization_ZX
#print axioms p1_eval_factorization
#print axioms L1_eigenvector_lambda_1
#print axioms L1_eigenvector_lambda_3
#print axioms q0_six_root_sign_certificate
#print axioms r1_four_root_sign_certificate
#print axioms S321_spectral_braess_ratio_gap
#print axioms weyl_jensen_secular_cauchy_schwarz
#print axioms secular_upper_monotonicity

end Konu10SpectralBraessS321WeylJensen
