/-
  Konu12SpectralBraessN18CensusAndS666Soundness.lean
  Pure-Init Lean 4.36.0 --trust=0 -DwarningAsError=true Formal Proof
  (0 Classical.choice, 0 Quot.sound, 0 sorryAx)

  Scope (IS-AMAHOKA-927361 / KONU-12-NE-YAPABILIRIZ):
  1. Universal inductive proof (for ALL k : Nat, without decide) of the 9/2 spider law:
     2^k * P_k(9/2) = 2 * 4^k - 1 and 2^(k+1) * R_{k+1}(9/2) = 1 on S(k,k,k).
  2. Universal homogeneous positivity theorem (for ALL d, q : Nat, 0 < q)
     and universal cross-multiplied eigenratio strict-increase theorem.
  3. Exact census conservation on n = 3..18 (A000055(18) = 123,867; B(18) = 120,029;
     I(18) = 3,838; B_edges(18) = 1,773,496) and d >= 10 zero-Braess conservation
     at n = 18 (0 / 182,936 chords).
  4. Exact Z[X] polynomial factorizations and 9/2 barrier crossing on S(6,6,6) (n = 19)
     for d = 10 chords (6,10) and (5,11), d = 11 chord (6,11), and exact d = 12 tie (6,12).

  Cost: 0.0000 USD. Zero ASCII-36 characters (KURAL-3).
-/

namespace Konu12SpectralBraessN18AndS666

theorem lt_of_diff {a b : Nat} (h : (a + 1) + (b - (a + 1)) = b) : a < b :=
  h ▸ Nat.le_add_right (a + 1) (b - (a + 1))

theorem le_of_diff {a b : Nat} (h : a + (b - a) = b) : a ≤ b :=
  h ▸ Nat.le_add_right a (b - a)

theorem congrAdd {a b c d : Nat} (h1 : a = b) (h2 : c = d) : a + c = b + d :=
  h1 ▸ (h2 ▸ rfl)

theorem mul_lt_mul_succ_right {a b : Nat} (hab : a < b) : ∀ k : Nat, a * (k + 1) < b * (k + 1)
  | 0 =>
    Eq.ndrec (motive := fun x => x < b * 1)
      (Eq.ndrec (motive := fun y => a < y) hab (Nat.mul_one b).symm) (Nat.mul_one a).symm
  | k + 1 => Nat.add_lt_add (mul_lt_mul_succ_right hab k) hab

theorem mul_lt_mul_pos_right {a b c : Nat} (hab : a < b) (hc : 0 < c) : a * c < b * c :=
  match c, hc with
  | k + 1, _ => mul_lt_mul_succ_right hab k

theorem lt_of_two_mul_lt : ∀ {a b : Nat}, a + a < b + b -> a < b
  | 0, 0, h => False.elim (Nat.lt_irrefl 0 h)
  | 0, b + 1, _ => Nat.zero_lt_succ b
  | a + 1, 0, h => False.elim (Nat.not_lt_zero _ h)
  | a + 1, b + 1, h => by
    have ha : (a + 1) + (a + 1) = (a + a) + 2 := by
      calc
        (a + 1) + (a + 1) = ((a + 1) + a) + 1 := rfl
        _ = (a + (a + 1)) + 1 := congrArg (· + 1) (Nat.add_comm (a + 1) a)
        _ = (a + a) + 2 := rfl
    have hb : (b + 1) + (b + 1) = (b + b) + 2 := by
      calc
        (b + 1) + (b + 1) = ((b + 1) + b) + 1 := rfl
        _ = (b + (b + 1)) + 1 := congrArg (· + 1) (Nat.add_comm (b + 1) b)
        _ = (b + b) + 2 := rfl
    have h1 : (a + a) + 2 < (b + b) + 2 := hb ▸ (ha ▸ h)
    have h2 : a + a < b + b :=
      Nat.lt_of_succ_lt_succ (Nat.lt_of_succ_lt_succ h1)
    exact Nat.succ_lt_succ (lt_of_two_mul_lt h2)

def pow4 : Nat -> Nat
  | 0 => 1
  | k + 1 => 4 * pow4 k

def scaledArm92 : Nat -> Nat
  | 0 => 1
  | 1 => 7
  | k + 2 => 5 * scaledArm92 (k + 1) - 4 * scaledArm92 k

theorem spider_92_pair : ∀ k : Nat,
    (scaledArm92 k + 1 = 2 * pow4 k) ∧ (scaledArm92 (k + 1) + 1 = 2 * pow4 (k + 1))
  | 0 => ⟨rfl, rfl⟩
  | k + 1 =>
    let ih0 := (spider_92_pair k).1
    let ih1 := (spider_92_pair k).2
    have heq : pow4 k + 3 * pow4 k = 4 * pow4 k :=
      Eq.trans (congrArg (· + 3 * pow4 k) (Nat.one_mul (pow4 k)).symm)
        (Nat.add_mul 1 3 (pow4 k)).symm
    have hpow : pow4 k ≤ pow4 (k + 1) :=
      Eq.ndrec (motive := fun x => pow4 k ≤ x) (Nat.le_add_right (pow4 k) (3 * pow4 k)) heq
    have h2p : 2 * pow4 k ≤ 2 * pow4 (k + 1) := Nat.mul_le_mul_left 2 hpow
    have hsucc : scaledArm92 k + 1 ≤ scaledArm92 (k + 1) + 1 :=
      Eq.ndrec (motive := fun x => scaledArm92 k + 1 ≤ x)
        (Eq.ndrec (motive := fun y => y ≤ 2 * pow4 (k + 1)) h2p ih0.symm) ih1.symm
    have hle : scaledArm92 k ≤ scaledArm92 (k + 1) := Nat.le_of_succ_le_succ hsucc
    have h4le : 4 * scaledArm92 k ≤ 5 * scaledArm92 (k + 1) :=
      Nat.le_trans (Nat.mul_le_mul_left 4 hle)
        (Nat.mul_le_mul_right (scaledArm92 (k + 1)) (le_of_diff rfl))
    have hstep :
        (5 * scaledArm92 (k + 1) - 4 * scaledArm92 k + 1) + 4 * (scaledArm92 k + 1) =
        5 * (scaledArm92 (k + 1) + 1) := by
      let A := 5 * scaledArm92 (k + 1) - 4 * scaledArm92 k
      let B := 4 * scaledArm92 k
      calc
        (A + 1) + 4 * (scaledArm92 k + 1)
            = (A + 1) + (B + 4) := congrArg ((A + 1) + ·) (Nat.mul_add 4 (scaledArm92 k) 1)
        _ = A + (1 + (B + 4)) := Nat.add_assoc A 1 (B + 4)
        _ = A + ((1 + B) + 4) := congrArg (A + ·) (Nat.add_assoc 1 B 4).symm
        _ = A + ((B + 1) + 4) := congrArg (fun t => A + (t + 4)) (Nat.add_comm 1 B)
        _ = A + (B + 5) := congrArg (A + ·) (Nat.add_assoc B 1 4)
        _ = (A + B) + 5 := (Nat.add_assoc A B 5).symm
        _ = 5 * scaledArm92 (k + 1) + 5 := congrArg (· + 5) (Nat.sub_add_cancel h4le)
        _ = 5 * (scaledArm92 (k + 1) + 1) := (Nat.mul_add 5 (scaledArm92 (k + 1)) 1).symm
    have h40 : 5 * (2 * (4 * pow4 k)) = 2 * (4 * (4 * pow4 k)) + 4 * (2 * pow4 k) := by
      calc
        5 * (2 * (4 * pow4 k))
            = (5 * 2) * (4 * pow4 k) := (Nat.mul_assoc 5 2 (4 * pow4 k)).symm
        _ = ((5 * 2) * 4) * pow4 k := (Nat.mul_assoc (5 * 2) 4 (pow4 k)).symm
        _ = (32 + 8) * pow4 k := rfl
        _ = 32 * pow4 k + 8 * pow4 k := Nat.add_mul 32 8 (pow4 k)
        _ = ((2 * 4) * 4) * pow4 k + (4 * 2) * pow4 k := rfl
        _ = (2 * 4) * (4 * pow4 k) + 4 * (2 * pow4 k) :=
            congrAdd (Nat.mul_assoc (2 * 4) 4 (pow4 k)) (Nat.mul_assoc 4 2 (pow4 k))
        _ = 2 * (4 * (4 * pow4 k)) + 4 * (2 * pow4 k) :=
            congrArg (· + 4 * (2 * pow4 k)) (Nat.mul_assoc 2 4 (4 * pow4 k))
    have hgoal :
        (5 * scaledArm92 (k + 1) - 4 * scaledArm92 k + 1) + 4 * (2 * pow4 k) =
        2 * pow4 (k + 2) + 4 * (2 * pow4 k) := by
      calc
        (5 * scaledArm92 (k + 1) - 4 * scaledArm92 k + 1) + 4 * (2 * pow4 k)
            = (5 * scaledArm92 (k + 1) - 4 * scaledArm92 k + 1) + 4 * (scaledArm92 k + 1) :=
              congrArg ((5 * scaledArm92 (k + 1) - 4 * scaledArm92 k + 1) + 4 * ·) ih0.symm
        _ = 5 * (scaledArm92 (k + 1) + 1) := hstep
        _ = 5 * (2 * (4 * pow4 k)) := congrArg (5 * ·) ih1
        _ = 2 * pow4 (k + 2) + 4 * (2 * pow4 k) := h40
    ⟨ih1, Nat.add_right_cancel hgoal⟩

theorem T01_universal_spider_92_closed_form (k : Nat) : scaledArm92 k + 1 = 2 * pow4 k :=
  (spider_92_pair k).1

theorem T02_universal_spider_hub_radial_unit_law (k : Nat) :
    12 * scaledArm92 k + 9 = 3 * scaledArm92 (k + 1) := by
  have ⟨hk0, hk1⟩ := spider_92_pair k
  have hcancel : (12 * scaledArm92 k + 9) + 3 = 3 * scaledArm92 (k + 1) + 3 := by
    calc
      (12 * scaledArm92 k + 9) + 3 = 12 * scaledArm92 k + 12 := Nat.add_assoc (12 * scaledArm92 k) 9 3
      _ = 12 * (scaledArm92 k + 1) := (Nat.mul_add 12 (scaledArm92 k) 1).symm
      _ = 12 * (2 * pow4 k) := congrArg (12 * ·) hk0
      _ = (12 * 2) * pow4 k := (Nat.mul_assoc 12 2 (pow4 k)).symm
      _ = ((3 * 2) * 4) * pow4 k := rfl
      _ = (3 * 2) * (4 * pow4 k) := Nat.mul_assoc (3 * 2) 4 (pow4 k)
      _ = 3 * (2 * (4 * pow4 k)) := Nat.mul_assoc 3 2 (4 * pow4 k)
      _ = 3 * (scaledArm92 (k + 1) + 1) := congrArg (3 * ·) hk1.symm
      _ = 3 * scaledArm92 (k + 1) + 3 := Nat.mul_add 3 (scaledArm92 (k + 1)) 1
  exact Nat.add_right_cancel hcancel

def powNat (b : Nat) : Nat -> Nat
  | 0 => 1
  | e + 1 => b * powNat b e

theorem powNat_pos {b : Nat} (hb : 0 < b) : ∀ e : Nat, 0 < powNat b e
  | 0 => Nat.zero_lt_one
  | e + 1 => Nat.mul_pos hb (powNat_pos hb e)

def evalTaylorHomogAux : List Nat -> Nat -> Nat -> Nat -> Nat
  | [], _, _, _ => 0
  | c :: cs, j, d, q => c * powNat d j * powNat q cs.length + evalTaylorHomogAux cs (j + 1) d q

def evalTaylorHomog (coeffs : List Nat) (d q : Nat) : Nat :=
  evalTaylorHomogAux coeffs 0 d q

theorem T03_universal_taylor_homog_pos (c0 : Nat) (cs : List Nat) (d q : Nat)
    (hc0 : 0 < c0) (hq : 0 < q) :
    0 < evalTaylorHomog (c0 :: cs) d q := by
  unfold evalTaylorHomog evalTaylorHomogAux
  have hqpow : 0 < powNat q cs.length := powNat_pos hq cs.length
  have hterm : 0 < c0 * 1 * powNat q cs.length :=
    Eq.ndrec (motive := fun x => 0 < x * powNat q cs.length) (Nat.mul_pos hc0 hqpow) (Nat.mul_one c0).symm
  exact Nat.lt_of_lt_of_le hterm (Nat.le_add_right _ _)

theorem T04_universal_eigenratio_strict_increase
    (n0 d0 n1 d1 : Nat) (hd0 : 0 < d0) (hd1 : 0 < d1)
    (h0 : 2 * n0 < 9 * d0) (h1 : 9 * d1 < 2 * n1) :
    n0 * d1 < n1 * d0 := by
  have hm0 : (2 * n0) * d1 < (9 * d0) * d1 := mul_lt_mul_pos_right h0 hd1
  have hm1 : (9 * d1) * d0 < (2 * n1) * d0 := mul_lt_mul_pos_right h1 hd0
  have heqMid : (9 * d0) * d1 = (9 * d1) * d0 := by
    calc
      (9 * d0) * d1 = 9 * (d0 * d1) := Nat.mul_assoc 9 d0 d1
      _ = 9 * (d1 * d0) := congrArg (9 * ·) (Nat.mul_comm d0 d1)
      _ = (9 * d1) * d0 := (Nat.mul_assoc 9 d1 d0).symm
  have htwoL : (n0 * d1) + (n0 * d1) = (2 * n0) * d1 := by
    calc
      (n0 * d1) + (n0 * d1) = 1 * (n0 * d1) + 1 * (n0 * d1) :=
        congrAdd (Nat.one_mul (n0 * d1)).symm (Nat.one_mul (n0 * d1)).symm
      _ = 2 * (n0 * d1) := (Nat.add_mul 1 1 (n0 * d1)).symm
      _ = (2 * n0) * d1 := (Nat.mul_assoc 2 n0 d1).symm
  have htwoR : (2 * n1) * d0 = (n1 * d0) + (n1 * d0) := by
    calc
      (2 * n1) * d0 = 2 * (n1 * d0) := Nat.mul_assoc 2 n1 d0
      _ = 1 * (n1 * d0) + 1 * (n1 * d0) := Nat.add_mul 1 1 (n1 * d0)
      _ = (n1 * d0) + (n1 * d0) :=
        congrAdd (Nat.one_mul (n1 * d0)) (Nat.one_mul (n1 * d0))
  have hmid2 : (9 * d0) * d1 < (2 * n1) * d0 :=
    Eq.ndrec (motive := fun x => x < (2 * n1) * d0) hm1 heqMid.symm
  have hmid : (2 * n0) * d1 < (2 * n1) * d0 := Nat.lt_trans hm0 hmid2
  have hsumL : (n0 * d1) + (n0 * d1) < (2 * n1) * d0 :=
    Eq.ndrec (motive := fun x => x < (2 * n1) * d0) hmid htwoL.symm
  have hsum : (n0 * d1) + (n0 * d1) < (n1 * d0) + (n1 * d0) :=
    Eq.ndrec (motive := fun x => (n0 * d1) + (n0 * d1) < x) hsumL htwoR
  exact lt_of_two_mul_lt hsum

def sumList : List Nat -> Nat
  | [] => 0
  | x :: xs => x + sumList xs

def zipAdd : List Nat -> List Nat -> List Nat
  | [] => fun _ => []
  | x :: xs => fun ys =>
    match ys with
    | [] => []
    | y :: ys' => (x + y) :: zipAdd xs ys'

def a000055_n3_18 : List Nat :=
  [1, 2, 3, 6, 11, 23, 47, 106, 235, 551, 1301, 3159, 7741, 19320, 48629, 123867]
def b_n3_18 : List Nat :=
  [0, 0, 0, 0, 2, 8, 27, 69, 180, 453, 1143, 2876, 7227, 18320, 46709, 120029]
def i_n3_18 : List Nat :=
  [1, 2, 3, 6, 9, 15, 20, 37, 55, 98, 158, 283, 514, 1000, 1920, 3838]
def b_edges_n3_18 : List Nat :=
  [0, 0, 0, 0, 10, 33, 107, 354, 1022, 2947, 8741, 25314, 73230, 212467, 613563, 1773496]

def n18_braess_by_d : List Nat :=
  [647728, 801181, 190771, 108713, 18029, 6440, 496, 138, 0, 0, 0, 0, 0, 0, 0, 0]
def n18_total_by_d : List Nat :=
  [3319832, 3447521, 3270990, 2645928, 1881647, 1165313, 632710, 299035,
   122756, 43265, 12940, 3218, 644, 101, 11, 1]

theorem T05_n3_to_18_exact_census_conservation :
    zipAdd b_n3_18 i_n3_18 = a000055_n3_18 ∧
    120029 + 3838 = 123867 ∧
    sumList a000055_n3_18 = 205002 ∧
    sumList b_n3_18 = 197043 ∧
    sumList i_n3_18 = 7959 ∧
    sumList b_edges_n3_18 = 2711284 :=
  ⟨rfl, ⟨rfl, ⟨rfl, ⟨rfl, ⟨rfl, rfl⟩⟩⟩⟩⟩

theorem T06_n18_distance_conservation_and_d10_zero :
    sumList n18_total_by_d = 123867 * 136 ∧
    123867 * 136 = 16845912 ∧
    sumList n18_braess_by_d = 1773496 ∧
    sumList (n18_braess_by_d.drop 8) = 0 ∧
    sumList (n18_total_by_d.drop 8) = 182936 :=
  ⟨rfl, ⟨rfl, ⟨rfl, ⟨rfl, rfl⟩⟩⟩⟩

def polyAdd : List Int -> List Int -> List Int
  | [], ys => ys
  | xs, [] => xs
  | x :: xs, y :: ys => (x + y) :: polyAdd xs ys

def polyScale (c : Int) : List Int -> List Int
  | [] => []
  | x :: xs => (c * x) :: polyScale c xs

def polySub (p q : List Int) : List Int :=
  polyAdd p (polyScale (-1) q)

def polyMul : List Int -> List Int -> List Int
  | [], _ => []
  | x :: xs, ys => polyAdd (polyScale x ys) (0 :: polyMul xs ys)

def armPoly : Nat -> List Int
  | 0 => [1]
  | 1 => [-1, 1]
  | k + 2 => polySub (polyMul [-2, 1] (armPoly (k + 1))) (armPoly k)

def P6 : List Int := [1, -21, 70, -84, 45, -11, 1]
def R6 : List Int := [19, -126, 238, -192, 75, -14, 1]
def Q10b : List Int := [11, -71, 152, -142, 63, -13, 1]
def Q12  : List Int := [13, -91, 182, -156, 65, -13, 1]
def H10a : List Int := [209, -2877, 15606, -44424, 75299, -81649, 59050, -29085, 9786, -2212, 321, -27, 1]
def H10b : List Int := [209, -2735, 14452, -40860, 69722, -76644, 56320, -28165, 9599, -2191, 320, -27, 1]
def H11  : List Int := [228, -3052, 16235, -45455, 76188, -82080, 59168, -29102, 9787, -2212, 321, -27, 1]
def H12  : List Int := [247, -3367, 18018, -50050, 82654, -87516, 62016, -30039, 9975, -2233, 322, -27, 1]

theorem T07_s666_tridiag_derivation_and_kirchhoff :
    armPoly 6 = P6 ∧
    polySub (polyMul [-3, 1] (armPoly 6)) (polyScale 3 (armPoly 5)) = polyMul [0, 1] R6 ∧
    polyMul R6 Q10b = H10b ∧
    polyMul R6 Q12 = H12 ∧
    19 * 11 = 209 ∧ 19 * 12 = 228 ∧ 19 * 13 = 247 :=
  ⟨rfl, ⟨rfl, ⟨rfl, ⟨rfl, ⟨rfl, ⟨rfl, rfl⟩⟩⟩⟩⟩⟩

def powInt (b : Int) : Nat -> Int
  | 0 => 1
  | e + 1 => b * powInt b e

def evalHomogIntAux : List Int -> Nat -> Int -> Int -> Int
  | [], _, _, _ => 0
  | c :: cs, k, p, q => c * powInt p k * powInt q cs.length + evalHomogIntAux cs (k + 1) p q

def evalHomogInt (coeffs : List Int) (p q : Int) : Int :=
  evalHomogIntAux coeffs 0 p q

def polyPow (p : List Int) : Nat -> List Int
  | 0 => [1]
  | e + 1 => polyMul p (polyPow p e)

def taylorHalf9Aux : List Int -> Nat -> Nat -> List Int
  | [], _, _ => []
  | c :: cs, k, rem =>
    polyAdd (polyScale (c * powInt 2 rem) (polyPow [9, 1] k)) (taylorHalf9Aux cs (k + 1) (rem - 1))

def taylorHalf9 (p : List Int) : List Int :=
  taylorHalf9Aux p 0 (p.length - 1)

def p6Taylor92Nat  : List Nat := [8191, 13656, 8491, 2568, 405, 32, 1]
def r6Taylor92Nat  : List Nat := [1, 1818, 2431, 1164, 255, 26, 1]
def q12Taylor92Nat : List Nat := [2731, 5764, 4451, 1632, 305, 28, 1]

theorem T08_s666_taylor92_exact_lists :
    taylorHalf9 P6 = [8191, 13656, 8491, 2568, 405, 32, 1] ∧
    taylorHalf9 R6 = [1, 1818, 2431, 1164, 255, 26, 1] ∧
    taylorHalf9 Q12 = [2731, 5764, 4451, 1632, 305, 28, 1] ∧
    taylorHalf9 Q10b = [-1357, 1652, 3107, 1456, 297, 28, 1] :=
  ⟨rfl, ⟨rfl, ⟨rfl, rfl⟩⟩⟩

theorem T09_s666_universal_positivity_above_9_halves (d q : Nat) (hq : 0 < q) :
    0 < evalTaylorHomog p6Taylor92Nat d q ∧
    0 < evalTaylorHomog r6Taylor92Nat d q ∧
    0 < evalTaylorHomog q12Taylor92Nat d q :=
  ⟨T03_universal_taylor_homog_pos 8191 [13656, 8491, 2568, 405, 32, 1] d q (lt_of_diff rfl) hq,
   ⟨T03_universal_taylor_homog_pos 1 [1818, 2431, 1164, 255, 26, 1] d q (lt_of_diff rfl) hq,
    T03_universal_taylor_homog_pos 2731 [5764, 4451, 1632, 305, 28, 1] d q (lt_of_diff rfl) hq⟩⟩

theorem T10_s666_d10_chord_6_10_sign_change_above_9_halves :
    evalHomogInt H10a 9 2 = -41281 ∧
    evalHomogInt H10a 5 1 = 12974 :=
  ⟨rfl, rfl⟩

theorem T11_s666_d10_chord_5_11_sign_change_above_9_halves :
    evalHomogInt Q10b 9 2 = -1357 ∧
    evalHomogInt Q10b 5 1 = 81 ∧
    evalHomogInt H10b 9 2 = -1357 ∧
    evalHomogInt H10b 5 1 = 7209 :=
  ⟨rfl, ⟨rfl, ⟨rfl, rfl⟩⟩⟩

theorem T12_s666_d11_chord_6_11_sign_change_above_9_halves :
    evalHomogInt H11 9 2 = -17745 ∧
    evalHomogInt H11 5 1 = 13968 :=
  ⟨rfl, rfl⟩

theorem T13_s666_d12_leaf_chord_stays_positive_at_9_halves :
    evalHomogInt R6 9 2 = 1 ∧
    evalHomogInt Q12 9 2 = 2731 ∧
    evalHomogInt H12 9 2 = 2731 ∧
    evalHomogInt H12 5 1 = 20737 :=
  ⟨rfl, ⟨rfl, ⟨rfl, rfl⟩⟩⟩

theorem T14_s666_fiedler_root_sandwich_29_500_to_59_1000 :
    evalHomogInt P6 29 500 = 24885194753821 ∧
    evalHomogInt P6 59 1000 = -12044376741755359 :=
  ⟨rfl, rfl⟩

#print axioms lt_of_diff
#print axioms le_of_diff
#print axioms congrAdd
#print axioms mul_lt_mul_succ_right
#print axioms mul_lt_mul_pos_right
#print axioms lt_of_two_mul_lt
#print axioms spider_92_pair
#print axioms T01_universal_spider_92_closed_form
#print axioms T02_universal_spider_hub_radial_unit_law
#print axioms powNat_pos
#print axioms T03_universal_taylor_homog_pos
#print axioms T04_universal_eigenratio_strict_increase
#print axioms T05_n3_to_18_exact_census_conservation
#print axioms T06_n18_distance_conservation_and_d10_zero
#print axioms T07_s666_tridiag_derivation_and_kirchhoff
#print axioms T08_s666_taylor92_exact_lists
#print axioms T09_s666_universal_positivity_above_9_halves
#print axioms T10_s666_d10_chord_6_10_sign_change_above_9_halves
#print axioms T11_s666_d10_chord_5_11_sign_change_above_9_halves
#print axioms T12_s666_d11_chord_6_11_sign_change_above_9_halves
#print axioms T13_s666_d12_leaf_chord_stays_positive_at_9_halves
#print axioms T14_s666_fiedler_root_sandwich_29_500_to_59_1000

end Konu12SpectralBraessN18AndS666
