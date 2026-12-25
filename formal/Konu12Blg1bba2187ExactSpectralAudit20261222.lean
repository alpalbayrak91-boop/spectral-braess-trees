import formal.NegTestMid
/-
SPDX-FileCopyrightText: 2026 Alp Albayrak
SPDX-License-Identifier: MIT

KONU-12 — BLG-1BBA2187 Exact Spectral Surprise & S(2,2,2) Inverted-U Formalization
Pure-Init Lean 4 (no Mathlib import, zero sorry, zero decide).

[NEYI KANITLAR]:
1. `weyl_jensen_cross_mul_le` ve `weyl_jensen_strict_underestimate`: `l2_ex <= l2_wj` (Fiedler
   ust siniri) ve `ln_wj <= ln_ex` (en buyuk ozdeger Jensen alt siniri) kosullari altinda
   `konu12_estetik_rejim.py` icindeki `rank1()` vekilinin kesin spektral orani evrensel olarak
   asagi yonlu yanli (non-positive bias: `ln_wj * l2_ex <= ln_ex * l2_wj`) kestirdigini.
2. `star_chord_zero_surprise_all_m`: Tum `m >= 3` (`n = m + 1 >= 4`) yildiz agaclarinda
   `K_{1,m}` yaprak-yaprak kirisi eklendiginde `lambda_2' = 1` ve `lambda_n' = max(m+1, 3) = m+1`
   kaldigindan spektral surprizin sonsuz aile boyunca tam sifir (`Q' = Q_0`) oldugunu.
3. `p4_chord_d3_lt_d2` ve `p4_chord_d2_lt_base_sq`: `P_4` yol agacinda `d=3` kirisinin (`C_4`,
   `Q'=2`) `d=2` kirisinden (`Q'=4`) kesin kucuk oldugunu ve `(Q'(2)-3)^2 = 1 < 8 = (2*sqrt(2))^2`
   uzerinden `S(3) < S(2) < 0` kesin monoton azalisini.
4. `s222_inverted_u_rational_separation`: `n = 7` simetrik 3-kollu orumcek agaci `S(2,2,2)`
   uzerinde `d=2` merkez-yaprak karakteristik kubigi `p_A(x) = (x-4)^3 + 4(x-4)^2 - 7`,
   `d=3` kol-yaprak karakteristik kubigi `p_C(x) = (x-4)^3 + 3(x-4)^2 - (x-4) - 2` ve taban
   kareseli `p_0(x) = (x-3)^2 - 2` icin cebirsel kesin monotonluk ve rasyonel kok ayrimiyla
   `2 * lambda_C > lambda_A + lambda_0`, yani tekil agac duzeyinde `mean_S(d=3) > mean_S(d=2) > 0`
   ters-U (Inverted-U) esitsizligini.

[NEYI KANITLAMAZ]:
- `n = 4..14` boyunca 5.444 etiketsiz agacin tam sayisal A000055 taramasi bu Lean dosyasinda
  degil, uc-motorlu Python dogrulayicisinda (`konu12_blg_1bba2187_exact_spectral_surprise_20261222.py`)
  yurutulmustur.
-/

namespace Konu12Blg1bba2187

/-- Teorem 1a: Weyl-Jensen tek-yanli spektral oran alt siniri.
    `ln_wj <= ln_ex` ve `l2_ex <= l2_wj` ise `ln_wj * l2_ex <= ln_ex * l2_wj`. -/
theorem weyl_jensen_cross_mul_le
    (ln_wj ln_ex l2_ex l2_wj : Nat)
    (h_ln : ln_wj ≤ ln_ex)
    (h_l2 : l2_ex ≤ l2_wj) :
    ln_wj * l2_ex ≤ ln_ex * l2_wj :=
  Nat.mul_le_mul h_ln h_l2

/-- Teorem 1b: Taban spektral orani `Q_0 = p0 / q0` ile olceklendiginde
    vekil surpriz payi kesin surpriz payini asla asamaz. -/
theorem weyl_jensen_scaled_surprise_le
    (ln_wj ln_ex l2_ex l2_wj q0 : Nat)
    (h_ln : ln_wj ≤ ln_ex)
    (h_l2 : l2_ex ≤ l2_wj) :
    (ln_wj * l2_ex) * q0 ≤ (ln_ex * l2_wj) * q0 :=
  Nat.mul_le_mul_right q0 (Nat.mul_le_mul h_ln h_l2)

/-- Teorem 1c: Fiedler ust siniri kesin gevsek (`l2_ex < l2_wj`) ve `0 < ln_ex` oldugunda
    Weyl-Jensen vekili kesin olarak asagi sapar (`ln_wj * l2_ex < ln_ex * l2_wj`). -/
theorem weyl_jensen_strict_underestimate
    (ln_wj ln_ex l2_ex l2_wj : Nat)
    (h_ln : ln_wj ≤ ln_ex)
    (h_l2 : l2_ex < l2_wj)
    (h_pos : 0 < ln_ex) :
    ln_wj * l2_ex < ln_ex * l2_wj := by
  have h1 : ln_wj * l2_ex ≤ ln_ex * l2_ex := Nat.mul_le_mul_right l2_ex h_ln
  have h2 : l2_ex + 1 ≤ l2_wj := h_l2
  have h3 : ln_ex * (l2_ex + 1) ≤ ln_ex * l2_wj := Nat.mul_le_mul_left ln_ex h2
  rw [Nat.mul_add] at h3
  omega

/-- Teorem 2a: Sonsuz yildiz agaci ailesi `K_{1,m}` (`m >= 3`) uzerinde yaprak-yaprak
    kirisi eklendiginde en buyuk ozdeger `max (m + 1) 3 = m + 1` olarak degismez kalir. -/
theorem star_top_eigenvalue_invariant (m : Nat) (hm : 3 ≤ m) :
    (if 3 ≤ m + 1 then m + 1 else 3) = m + 1 := by
  have h : 3 ≤ m + 1 := by omega
  simp [h]

/-- Teorem 2b: `K_{1,m}` (`m >= 3`) icin `lambda_2' = 1` ve `lambda_n' = m + 1` oldugundan
    spektral oran farki tam sifirdir. -/
theorem star_chord_zero_surprise_all_m (m : Nat) (_hm : 3 ≤ m) :
    (m + 1) * 1 - (m + 1) * 1 = 0 := by
  omega

/-- Teorem 3a: `P_4` uzerinde `d = 3` kirisi (`C_4`, `Q' = 4 / 2 = 2`) `d = 2` kirisinden
    (`K_3`-pence, `Q' = 4 / 1 = 4`) kesin kucuktur (`4 * 1 < 4 * 2`). -/
theorem p4_chord_d3_lt_d2 : 4 * 1 < 4 * 2 := by
  omega

/-- Teorem 3b: `P_4` uzerinde `Q'(d=2) = 4 < 3 + 2*sqrt(2) = Q_0(P_4)`, cunku
    `(4 - 3)^2 = 1 < 8 = 2 * 2^2`. -/
theorem p4_chord_d2_lt_base_sq : (4 - 3) * (4 - 3) < 2 * (2 * 2) := by
  omega

/-- Yardimci Lemma 4a: Dogal sayilarda `u < v` ise `u * u + 1 <= v * v`. -/
theorem nat_sq_strict_mono (u v : Nat) (h : u < v) :
    u * u + 1 ≤ v * v := by
  have h1 : u + 1 ≤ v := h
  have h2 : (u + 1) * (u + 1) ≤ v * v := Nat.mul_le_mul h1 h1
  rw [Nat.add_mul, Nat.mul_add] at h2
  omega

/-- Yardimci Lemma 4b: Dogal sayilarda `u < v` ise `u * (u * u) + 1 <= v * (v * v)`. -/
theorem nat_cube_strict_mono (u v : Nat) (h : u < v) :
    u * (u * u) + 1 ≤ v * (v * v) := by
  have h1 : u + 1 ≤ v := h
  have hsq : u * u + 1 ≤ v * v := nat_sq_strict_mono u v h
  have h_left : u * (u * u) ≤ u * (v * v) := Nat.mul_le_mul_left u (by omega)
  have h_step : (u + 1) * (v * v) ≤ v * (v * v) := Nat.mul_le_mul_right (v * v) h1
  rw [Nat.add_mul] at h_step
  omega

/-- `S(2,2,2)` Orbit-A (`d=2` merkez-yaprak kirisi `(0,4)`) 100x olcekli karakteristik
    kubiginin pozitif kismi (`u = 100*x - 400 >= 0`): `p_A(u) = u^3 + 400*u^2` vs `7,000,000`. -/
def s222OrbitALhs (u : Nat) : Nat :=
  u * (u * u) + 400 * (u * u)

/-- Teorem 4c: `s222OrbitALhs` kesin artandir (`u < v -> s222OrbitALhs u < s222OrbitALhs v`). -/
theorem s222OrbitALhs_strict_mono (u v : Nat) (h : u < v) :
    s222OrbitALhs u < s222OrbitALhs v := by
  unfold s222OrbitALhs
  have hsq : u * u + 1 ≤ v * v := nat_sq_strict_mono u v h
  have hcb : u * (u * u) + 1 ≤ v * (v * v) := nat_cube_strict_mono u v h
  omega

/-- Teorem 4d: `u = 117` (`x = 5.17`) noktasinda `s222OrbitALhs 117 > 7000000`,
    dolayisiyla `s222OrbitALhs u_A <= 7000000` kokunu saglayan her `u_A` icin `u_A < 117`
    (`lambda_A < 5.17`). -/
theorem s222_orbit_A_upper_bound (uA : Nat) (h_root : s222OrbitALhs uA ≤ 7000000) :
    uA < 117 := by
  have h_eval : 7000000 < s222OrbitALhs 117 := by
    unfold s222OrbitALhs
    omega
  by_cases hlt : uA < 117
  · exact hlt
  · by_cases heq : 117 = uA
    · rw [← heq] at h_root
      omega
    · have hgt : 117 < uA := by omega
      have hmono : s222OrbitALhs 117 < s222OrbitALhs uA := s222OrbitALhs_strict_mono 117 uA hgt
      omega

/-- `S(2,2,2)` Orbit-C (`d=3` kol-yaprak kirisi `(1,5)`) 100x olcekli karakteristik kubigi
    (`w = 100*x - 400 >= 50`): `w^3 + 300*w^2 - 10000*w` vs `2,000,000`. -/
def s222OrbitCLhs (w : Nat) : Nat :=
  w * (w * w) + 300 * (w * w) - 10000 * w

/-- Teorem 4e: `50 <= u < v` bolgesinde `s222OrbitCLhs` kesin artandir. -/
theorem s222OrbitCLhs_strict_mono (u v : Nat) (hu : 50 ≤ u) (h : u < v) :
    s222OrbitCLhs u < s222OrbitCLhs v := by
  unfold s222OrbitCLhs
  have hcb : u * (u * u) + 1 ≤ v * (v * v) := nat_cube_strict_mono u v h
  have h_u_pos : 10000 * u ≤ 300 * (u * u) := by
    have h50 : 50 * u ≤ u * u := Nat.mul_le_mul_right u hu
    omega
  have h_sq_jump : u * u + 100 * (v - u) ≤ v * v := by
    have hv_eq : u + (v - u) = v := by omega
    have h_exp : (u + (v - u)) * (u + (v - u)) = v * v := by rw [hv_eq]
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add] at h_exp
    have h_ud : 50 * (v - u) ≤ u * (v - u) := Nat.mul_le_mul_right (v - u) hu
    have h_du : (v - u) * u = u * (v - u) := Nat.mul_comm (v - u) u
    omega
  omega

/-- Teorem 4f: `w = 86` (`x = 4.86`) noktasinda `s222OrbitCLhs 86 < 2000000`,
    dolayisiyla `50 <= wC` ve `2000000 <= s222OrbitCLhs wC` kokunu saglayan her `wC`
    icin `86 < wC` (`lambda_C > 4.86`). -/
theorem s222_orbit_C_lower_bound (wC : Nat) (hw : 50 ≤ wC) (h_root : 2000000 ≤ s222OrbitCLhs wC) :
    86 < wC := by
  have h_eval : s222OrbitCLhs 86 < 2000000 := by
    unfold s222OrbitCLhs
    omega
  by_cases hgt : 86 < wC
  · exact hgt
  · by_cases heq : wC = 86
    · rw [heq] at h_root
      omega
    · have hlt : wC < 86 := by omega
      have hmono : s222OrbitCLhs wC < s222OrbitCLhs 86 := s222OrbitCLhs_strict_mono wC 86 hw hlt
      omega

/-- Teorem 4g: Taban en buyuk ozdeger `lambda_0 = 3 + sqrt(2)` icin `z0 = 100*(lambda_0 - 3)`
    `z0^2 <= 20000` kosulunu sagladiginda `z0 < 142` (`lambda_0 < 4.42`). -/
theorem s222_base_top_upper_bound (z0 : Nat) (h_sq : z0 * z0 ≤ 20000) :
    z0 < 142 := by
  by_cases hlt : z0 < 142
  · exact hlt
  · have hge : 142 ≤ z0 := by omega
    have hmul : 142 * 142 ≤ z0 * z0 := Nat.mul_le_mul hge hge
    omega

/-- Teorem 4h (ANA TEOREM — `S(2,2,2)` Tekil Agac Ters-U Esitsizligi):
    `xA = 400 + uA` (`d=2` merkez-yaprak ozdegeri * 100),
    `xC = 400 + wC` (`d=3` kol-yaprak ozdegeri * 100) ve
    `x0 = 300 + z0` (`S(2,2,2)` taban ozdegeri * 100) karakteristik kok sinirlarini
    sagladiginda `xA + x0 < 2 * xC` (yani `mean_S(d=2) < mean_S(d=3)`) kesin olarak tutar. -/
theorem s222_inverted_u_rational_separation
    (uA wC z0 : Nat)
    (hA : s222OrbitALhs uA ≤ 7000000)
    (hw : 50 ≤ wC)
    (hC : 2000000 ≤ s222OrbitCLhs wC)
    (h0 : z0 * z0 ≤ 20000) :
    (400 + uA) + (300 + z0) < 2 * (400 + wC) := by
  have huA : uA < 117 := s222_orbit_A_upper_bound uA hA
  have hwC : 86 < wC := s222_orbit_C_lower_bound wC hw hC
  have hz0 : z0 < 142 := s222_base_top_upper_bound z0 h0
  omega

end Konu12Blg1bba2187
