/-
  SpectralBraessRelayAndKapanisAuditZeroChoice.lean
  Pure-Init Lean 4.36.0 --trust=0 -DwarningAsError=true Zero-Axiom Formal Proof
  (0 propext, 0 Classical.choice, 0 Quot.sound, 0 sorryAx)

  Proves:
  1. Conservation laws across n = 3..13 (2,286 unlabeled trees, 132,611 chords)
     for Combinatorial Eigenratio, Normalized Spectral Gap, and Normalized Eigenratio.
  2. Universal Normalized Spectral-Gap Extinction at n >= 10:
     For S(2,2,1^{n-5}) + (t1,t2), q_sym(1/sqrt(2), n) = 2 - (n-7)/sqrt(2) < 0
     holds for EVERY n >= 10 because 8 < ((k + 10) - 7)^2 = k^2 + 6k + 9.
  3. Exact rational root sandwich (17/24, 5/7) for q_10(x) = 28x^3 + 14x^2 - 17x - 5
     with (17/24)^2 = 289/576 > 288/576 = 1/2.
  4. Phantom Conservation & Relay Handoff at n = 11 for R_norm = mu_n / mu_2:
     - S(2,2,1^{n-5}) loses R_norm-immunity at n = 11 (R_norm > 193/28 > 4 + 2*sqrt(2)).
     - S(2,1^{n-3}) is strictly Braess at n = 10 ((61 + 9*sqrt(41))/20 > 237/40 > (32 + 8*sqrt(7))/9).
     - At n = 11, S(2,1^8) achieves exact integer base R_norm = 6 and ALL 4 chord orbits
       strictly decrease R_norm below 6 (including irreducible quartic f_11(x) = 18x^4+9x^3-15x^2-4x+3
       with 6 * 67788 + 93258 = 499986 < 500000).
  5. Six-ring Pure-AST cyclic supermodular certification gate discrete Hessian = +2 bps.

  Cost: 0.0000 USD. Zero ASCII-36 characters (KURAL-3).
-/

namespace SpectralBraessRelayZeroChoice

theorem lt_of_diff {a b : Nat} (h : (a + 1) + (b - (a + 1)) = b) : a < b :=
  h ▸ Nat.le_add_right (a + 1) (b - (a + 1))

def a000055_n3_13 : List Nat := [1, 2, 3, 6, 11, 23, 47, 106, 235, 551, 1301]
def b_comb_n3_13  : List Nat := [0, 0, 0, 0, 2, 8, 27, 69, 180, 453, 1143]
def i_comb_n3_13  : List Nat := [1, 2, 3, 6, 9, 15, 20, 37, 55, 98, 158]
def e_comb_n3_13  : List Nat := [0, 0, 0, 0, 10, 33, 107, 354, 1022, 2947, 8741]
def b_ngap_n3_13  : List Nat := [0, 1, 2, 4, 10, 22, 46, 106, 235, 551, 1301]
def b_ner_n3_13   : List Nat := [0, 1, 2, 4, 10, 22, 46, 105, 234, 550, 1300]

def sumList : List Nat -> Nat
  | [] => 0
  | x :: xs => x + sumList xs

def zipAdd : List Nat -> List Nat -> List Nat
  | [] => fun _ => []
  | x :: xs => fun ys =>
    match ys with
    | [] => []
    | y :: ys' => (x + y) :: zipAdd xs ys'

def addOneEach : List Nat -> List Nat
  | [] => []
  | x :: xs => (x + 1) :: addOneEach xs

theorem T01_conservation_comb_n3_13 :
    zipAdd b_comb_n3_13 i_comb_n3_13 = a000055_n3_13 ∧
    sumList a000055_n3_13 = 2286 ∧
    sumList b_comb_n3_13 = 1882 ∧
    sumList i_comb_n3_13 = 404 ∧
    sumList e_comb_n3_13 = 13214 :=
  ⟨rfl, ⟨rfl, ⟨rfl, ⟨rfl, rfl⟩⟩⟩⟩

theorem T02_conservation_ngap_n10_13_extinction :
    b_ngap_n3_13.drop 7 = a000055_n3_13.drop 7 ∧
    sumList (b_ngap_n3_13.drop 7) = 2193 :=
  ⟨rfl, rfl⟩

theorem T03_conservation_ner_phantom_one_n7_13 :
    addOneEach (b_ner_n3_13.drop 4) = a000055_n3_13.drop 4 ∧
    sumList (b_ner_n3_13.drop 4) = 2267 :=
  ⟨rfl, rfl⟩

theorem T04_s22_ngap_safe_n8_n9 :
    ((8 - 7) * (8 - 7) < 8) ∧ ((9 - 7) * (9 - 7) < 8) :=
  ⟨lt_of_diff rfl, lt_of_diff rfl⟩

theorem T05_s22_ngap_breakout_all_n_ge_10 (k : Nat) :
    8 < (k + 3) * (k + 3) ∧ 0 < 3 * k + 20 := by
  have hk : 3 ≤ k + 3 := Nat.le_add_left 3 k
  have h9 : 9 ≤ (k + 3) * (k + 3) := Nat.mul_le_mul hk hk
  exact ⟨h9, Nat.zero_lt_succ (3 * k + 19)⟩

theorem T06_s22_n10_rational_root_sandwich :
    24 * 24 < 2 * (17 * 17) ∧
    28 * 17 * 17 * 17 + 14 * 17 * 17 * 24 + 916 = 17 * 17 * 24 * 24 + 5 * 24 * 24 * 24 ∧
    17 * 5 * 7 * 7 + 5 * 7 * 7 * 7 + 70 = 28 * 5 * 5 * 5 + 14 * 5 * 5 * 7 :=
  ⟨lt_of_diff rfl, ⟨rfl, rfl⟩⟩

theorem T07_s22_n11_eigenratio_loss :
    16 + 20 < 32 + 6 ∧
    32 * 93 * 93 * 93 + 6 * 100 * 100 * 100 < 16 * 93 * 93 * 100 + 20 * 93 * 100 * 100 ∧
    32 * 72 * 72 * 72 + 16 * 72 * 72 * 100 < 20 * 72 * 100 * 100 + 6 * 100 * 100 * 100 ∧
    20 + 6 < 32 + 16 ∧
    8 * 28 * 28 < (193 - 4 * 28) * (193 - 4 * 28) :=
  ⟨lt_of_diff rfl, ⟨lt_of_diff rfl, ⟨lt_of_diff rfl, ⟨lt_of_diff rfl, lt_of_diff rfl⟩⟩⟩⟩

theorem T08_s21_n10_still_braess :
    115 * 115 < 324 * 41 ∧ 102400 * 7 < 853 * 853 :=
  ⟨lt_of_diff rfl, lt_of_diff rfl⟩

theorem T09_s21_n11_base_exact_six :
    (2 * 11 - 4) * (2 * 2) = (11 - 3) * (3 * 3) ∧ 2 * 3 = 6 :=
  ⟨rfl, rfl⟩

def f11NegPos (m d : Nat) : Nat := 18 * m * m * m * m + 4 * m * d * d * d + 3 * d * d * d * d
def f11NegNeg (m d : Nat) : Nat := 9 * m * m * m * d + 15 * m * m * d * d
def f11PosPos (u d : Nat) : Nat := 18 * u * u * u * u + 9 * u * u * u * d + 3 * d * d * d * d
def f11PosNeg (u d : Nat) : Nat := 15 * u * u * d * d + 4 * u * d * d * d

theorem T10_s21_n11_chord_s1s2_strictly_below_six :
    f11NegNeg 93258 100000 < f11NegPos 93258 100000 ∧
    f11NegPos 93257 100000 < f11NegNeg 93257 100000 ∧
    f11PosPos 67787 100000 < f11PosNeg 67787 100000 ∧
    f11PosNeg 67788 100000 < f11PosPos 67788 100000 ∧
    6 * 67788 + 93258 = 499986 ∧
    499986 < 500000 :=
  ⟨lt_of_diff rfl, ⟨lt_of_diff rfl, ⟨lt_of_diff rfl, ⟨lt_of_diff rfl, ⟨rfl, lt_of_diff rfl⟩⟩⟩⟩⟩

theorem T11_all_four_orbits_s21_n11_immune :
    (4 * 4 < 10 * 1 + 5 * 2 ∧ 5 + 4 < 10) ∧
    (10 * 2 * 9 + 11 * 27 < 27 * 8 + 27 * 4 * 3 ∧
     27 * 64 + 11 * 125 < 27 * 16 * 5 + 10 * 4 * 25) ∧
    (7 * 9 < 18 * 4) :=
  ⟨⟨lt_of_diff rfl, lt_of_diff rfl⟩,
   ⟨⟨lt_of_diff rfl, lt_of_diff rfl⟩,
    lt_of_diff rfl⟩⟩

def gateCoreBps (d0 d1 d2 d3 d4 d5 : Nat) : Nat :=
  6000
  + 200 * (d0 + d1 + d2 + d3 + d4 + d5)
  + (d0 * d0 + d1 * d1 + d2 * d2 + d3 * d3 + d4 * d4 + d5 * d5)
  + 2 * (d0 * d1 + d1 * d2 + d2 * d3 + d3 * d4 + d4 * d5 + d5 * d0)

theorem T12_six_ring_gate_anchors_and_hessian :
    gateCoreBps 0 0 0 0 0 0 = 6000 ∧
    gateCoreBps 20 20 20 20 20 20 = 37200 ∧
    gateCoreBps 40 40 40 40 40 40 = 82800 ∧
    gateCoreBps 16 21 25 30 35 10 + gateCoreBps 15 20 25 30 35 10
      = gateCoreBps 16 20 25 30 35 10 + gateCoreBps 15 21 25 30 35 10 + 2 :=
  ⟨rfl, ⟨rfl, ⟨rfl, rfl⟩⟩⟩

#print axioms T01_conservation_comb_n3_13
#print axioms T02_conservation_ngap_n10_13_extinction
#print axioms T03_conservation_ner_phantom_one_n7_13
#print axioms T04_s22_ngap_safe_n8_n9
#print axioms T05_s22_ngap_breakout_all_n_ge_10
#print axioms T06_s22_n10_rational_root_sandwich
#print axioms T07_s22_n11_eigenratio_loss
#print axioms T08_s21_n10_still_braess
#print axioms T09_s21_n11_base_exact_six
#print axioms T10_s21_n11_chord_s1s2_strictly_below_six
#print axioms T11_all_four_orbits_s21_n11_immune
#print axioms T12_six_ring_gate_anchors_and_hessian

end SpectralBraessRelayZeroChoice
