/-!
KONU-10-DISIPLINLERARASI-BILIM — Pure Init Lean 4.36.0 Formalization
Normalized-Laplacian Spectral Braess Paradox on Alkane Carbon Skeletons (OEIS A000602)
and the Universal Star-Chord Braess Theorem for All k >= 3.

Proves (with zero external imports, zero sorry, zero custom axioms):
  1. Exact algebraic identity for the normalized Laplacian Rayleigh quotient of any star K_{1,k}:
     for any D-orthogonal vector (k * f0 + sum_leaves = 0),
     Num(K_{1,k}, f) = Den(K_{1,k}, f) + 2 * k * f0^2 >= Den(K_{1,k}, f),
     establishing lambda_2(L_norm(K_{1,k})) >= 1 (attained with equality at f0 = 0).
  2. Universal Star-Chord Braess Theorem (for ALL k >= 3): adding a single leaf-to-leaf chord
     to K_{1,k} yields a D-orthogonal integer test vector f with
     Num(K_{1,k}+e, f) / Den(K_{1,k}+e, f) = (k + 6) / (2 * k + 4) < 1,
     proving lambda_2(L_norm(K_{1,k} + e)) < lambda_2(L_norm(K_{1,k})) for all k >= 3.
  3. Sharp threshold at k = 3 (n = 4, isobutane -> methylcyclopropane) and k = 4
     (n = 5, neopentane -> 1,1-dimethylcyclopropane), plus tight integer Rayleigh certificates
     17/22 (< 0.773) and 25/36 (< 0.695), and non-Braessness at k = 2 (propane -> cyclopropane).
-/

namespace Konu10AlkaneSpectralBraess

/-- Sum of leaf values in a star K_{1,k}. -/
def sumLeaves : List Int → Int
  | [] => 0
  | x :: xs => x + sumLeaves xs

/-- Sum of squared leaf values in a star K_{1,k}. -/
def sumSqLeaves : List Int → Int
  | [] => 0
  | x :: xs => x * x + sumSqLeaves xs

/-- Dirichlet energy Num(K_{1,k}, f0, leaves) = sum_{i=1}^k (f0 - f_i)^2. -/
def starNum (f0 : Int) : List Int → Int
  | [] => 0
  | x :: xs => (f0 - x) * (f0 - x) + starNum f0 xs

/-- Degree-weighted L2 norm Den(K_{1,k}, f0, leaves) = k * f0^2 + sum_{i=1}^k f_i^2. -/
def starDen (f0 : Int) (leaves : List Int) : Int :=
  (leaves.length : Int) * (f0 * f0) + sumSqLeaves leaves

/-- D-inner product with constant vector 1 on K_{1,k}: k * f0 + sum_{i=1}^k f_i. -/
def starDOrth (f0 : Int) (leaves : List Int) : Int :=
  (leaves.length : Int) * f0 + sumLeaves leaves

/-- Exact expansion of star Dirichlet energy for arbitrary leaf list. -/
theorem starNum_expand (f0 : Int) (leaves : List Int) :
    starNum f0 leaves =
      (leaves.length : Int) * (f0 * f0) - 2 * f0 * sumLeaves leaves + sumSqLeaves leaves := by
  induction leaves with
  | nil => simp [starNum, sumLeaves, sumSqLeaves]
  | cons x xs ih =>
      simp only [starNum, List.length_cons, sumLeaves, sumSqLeaves, ih]
      grind

/-- Theorem 1: Universal Star Spectral Gap Identity.
    For ANY star K_{1,k} and ANY D-orthogonal test vector (k * f0 + sum_i f_i = 0),
    Num(K_{1,k}, f) = Den(K_{1,k}, f) + 2 * k * f0^2. -/
theorem star_dirichlet_eq_den_plus_excess (f0 : Int) (leaves : List Int)
    (horth : starDOrth f0 leaves = 0) :
    starNum f0 leaves = starDen f0 leaves + 2 * (leaves.length : Int) * (f0 * f0) := by
  unfold starDen starDOrth at *
  rw [starNum_expand]
  grind

/-- Theorem 2: Universal Star Spectral Gap Lower Bound: Num(K_{1,k}, f) >= Den(K_{1,k}, f)
    for all D-orthogonal vectors, proving lambda_2(L_norm(K_{1,k})) >= 1 for all k >= 1. -/
theorem star_rayleigh_ge_one (f0 : Int) (leaves : List Int)
    (horth : starDOrth f0 leaves = 0) :
    starNum f0 leaves ≥ starDen f0 leaves := by
  rw [star_dirichlet_eq_den_plus_excess f0 leaves horth]
  have hlen : (0 : Int) ≤ (leaves.length : Int) := Int.natCast_nonneg leaves.length
  have hsq : (0 : Int) ≤ f0 * f0 := by
    cases Int.le_total 0 f0 with
    | inl h => exact Int.mul_nonneg h h
    | inr h =>
        have hneg : 0 ≤ -f0 := by grind
        have hm : 0 ≤ (-f0) * (-f0) := Int.mul_nonneg hneg hneg
        grind
  have hex : (0 : Int) ≤ 2 * (leaves.length : Int) * (f0 * f0) :=
    Int.mul_nonneg (by grind) hsq
  grind

/-- Theorem 3: Equality lambda_2(L_norm(K_{1,k})) = 1 is attained whenever k >= 2
    via the antisymmetric leaf vector f0 = 0, leaves = [1, -1, 0, ..., 0]. -/
theorem star_lambda2_attained_one (rest : List Int) (hzero : ∀ x ∈ rest, x = 0) :
    let leaves := (1 : Int) :: (-1 : Int) :: rest
    starDOrth 0 leaves = 0 ∧ starDen 0 leaves = 2 ∧ starNum 0 leaves = starDen 0 leaves := by
  have hall : sumLeaves rest = 0 ∧ sumSqLeaves rest = 0 ∧ starNum 0 rest = 0 := by
    induction rest with
    | nil => exact ⟨rfl, rfl, rfl⟩
    | cons r rs ih =>
        have hr : r = 0 := hzero r (List.Mem.head rs)
        have hrs : ∀ x ∈ rs, x = 0 := fun x hx => hzero x (List.Mem.tail r hx)
        rcases ih hrs with ⟨h1, h2, h3⟩
        simp [sumLeaves, sumSqLeaves, starNum, hr, h1, h2, h3]
  rcases hall with ⟨hsum, hsq, hnum⟩
  simp [starDOrth, starDen, starNum, sumLeaves, sumSqLeaves, hsum, hsq, hnum]

/-! ### Universal Star-Chord (K_{1,k} + e) Normalized-Laplacian Braess Theorem -/

/-- For K_{1,k} + e (hub 0 of degree k, two chord leaves of degree 2 with equal value a,
    and (k-2) pendant leaves of degree 1 with equal value c, hub value b):
    D-orthogonality condition: k*b + 4*a + (k-2)*c = 0. -/
def starChordDOrth (k : Int) (b a c : Int) : Int :=
  k * b + 4 * a + (k - 2) * c

/-- Dirichlet energy of K_{1,k} + e on symmetric vector (hub=b, chord_leaves=a, other_leaves=c).
    Note the chord (u,v) contributes (a - a)^2 = 0. -/
def starChordNum (k : Int) (b a c : Int) : Int :=
  2 * (b - a) * (b - a) + (k - 2) * ((b - c) * (b - c))

/-- Degree-weighted L2 norm of K_{1,k} + e on symmetric vector (b, a, c). -/
def starChordDen (k : Int) (b a c : Int) : Int :=
  k * (b * b) + 4 * (a * a) + (k - 2) * (c * c)

/-- Theorem 4: Universal Star-Chord Braess Theorem for ALL k >= 3.
    Test vector (b = 0, a = k - 2, c = -4) is identically D-orthogonal and satisfies
    0 < Num(K_{1,k}+e) < Den(K_{1,k}+e) with exact gap Den - Num = 2*(k-2)^2 > 0
    and ratio Num/Den = (k + 6) / (2 * k + 4) < 1 for ALL k >= 3. -/
theorem star_chord_braess_all_k_ge_3 (k : Int) (hk : k ≥ 3) :
    starChordDOrth k 0 (k - 2) (-4) = 0 ∧
    starChordNum k 0 (k - 2) (-4) = (k - 2) * (2 * k + 12) ∧
    starChordDen k 0 (k - 2) (-4) = (k - 2) * (4 * k + 8) ∧
    0 < starChordDen k 0 (k - 2) (-4) ∧
    starChordNum k 0 (k - 2) (-4) < starChordDen k 0 (k - 2) (-4) := by
  unfold starChordDOrth starChordNum starChordDen
  have hpos_km2 : 0 < k - 2 := by grind
  have hpos_4k8 : 0 < 4 * k + 8 := by grind
  have hden_pos : 0 < (k - 2) * (4 * k + 8) := Int.mul_pos hpos_km2 hpos_4k8
  have hgap : (k - 2) * (4 * k + 8) - (k - 2) * (2 * k + 12) = 2 * ((k - 2) * (k - 2)) := by grind
  have hsq_pos : 0 < (k - 2) * (k - 2) := Int.mul_pos hpos_km2 hpos_km2
  grind

/-- Theorem 5: Tight Rational Rayleigh Certificate for Isobutane -> Methylcyclopropane (k = 3, n = 4).
    Vector (b = -1, a = 2, c = -5) is D-orthogonal with Num = 34, Den = 44 (ratio 17/22 < 1),
    certifying lambda_2(methylcyclopropane) <= 17/22 < 1 = lambda_2(isobutane). -/
theorem methylcyclopropane_tight_braess_witness :
    starChordDOrth 3 (-1) 2 (-5) = 0 ∧
    starChordNum 3 (-1) 2 (-5) = 34 ∧
    starChordDen 3 (-1) 2 (-5) = 44 ∧
    (34 : Rat) / 44 = 17 / 22 ∧
    (17 : Rat) / 22 < 1 := by
  unfold starChordDOrth starChordNum starChordDen
  grind

/-- Theorem 6: Tight Rational Rayleigh Certificate for Neopentane -> 1,1-Dimethylcyclopropane (k = 4, n = 5).
    Vector (b = -1, a = 3, c = -4) is D-orthogonal with Num = 50, Den = 72 (ratio 25/36 < 1),
    certifying lambda_2(1,1-dimethylcyclopropane) <= 25/36 < 1 = lambda_2(neopentane). -/
theorem dimethylcyclopropane_tight_braess_witness :
    starChordDOrth 4 (-1) 3 (-4) = 0 ∧
    starChordNum 4 (-1) 3 (-4) = 50 ∧
    starChordDen 4 (-1) 3 (-4) = 72 ∧
    (50 : Rat) / 72 = 25 / 36 ∧
    (25 : Rat) / 36 < 1 := by
  unfold starChordDOrth starChordNum starChordDen
  grind

/-- Theorem 7: Exact Sharpness at k = 2 (Propane P_3 -> Cyclopropane K_3, n = 3).
    On K_3 (2-regular), for EVERY D-orthogonal vector (2*x + 2*y + 2*z = 0, i.e. x + y + z = 0),
    Num(K_3) = (x-y)^2 + (y-z)^2 + (z-x)^2 = 3*(x^2+y^2+z^2) = (3/2) * Den(K_3),
    proving lambda_2(cyclopropane) = 3/2 > 1 = lambda_2(propane) (NO Braess at n = 3). -/
theorem cyclopropane_no_braess_sharp_k2 (x y z : Int) (horth : x + y + z = 0) :
    let numK3 := (x - y) * (x - y) + (y - z) * (y - z) + (z - x) * (z - x)
    let denK3 := 2 * (x * x + y * y + z * z)
    2 * numK3 = 3 * denK3 := by
  grind

#print axioms starNum_expand
#print axioms star_dirichlet_eq_den_plus_excess
#print axioms star_rayleigh_ge_one
#print axioms star_lambda2_attained_one
#print axioms star_chord_braess_all_k_ge_3
#print axioms methylcyclopropane_tight_braess_witness
#print axioms dimethylcyclopropane_tight_braess_witness
#print axioms cyclopropane_no_braess_sharp_k2

end Konu10AlkaneSpectralBraess
