import OneWaveRegularMean
import OneWaveRegularMixedSeries

/-! # Interior analyticity and the Helmholtz equation in the completed space -/

open Set Metric Topology Filter InnerProductSpace
open scoped ComplexConjugate NNReal ENNReal Classical
noncomputable section

namespace OneWave.Regular

open RegularBessel MixedSeries

/-- Angular order is the difference between the two exponents. The radial
Taylor order is the smaller exponent. -/
private def exponents : (ℤ × ℕ) ≃ (ℕ × ℕ) where
  toFun mk := (mk.1.toNat+mk.2,(-mk.1).toNat+mk.2)
  invFun pq := ((pq.1:ℤ)-pq.2,min pq.1 pq.2)
  left_inv := by rintro ⟨m,k⟩; apply Prod.ext <;> dsimp <;> omega
  right_inv := by rintro ⟨p,q⟩; apply Prod.ext <;> dsimp <;> omega

private def coeffs (b : ℤ → ℂ) (pq : ℕ × ℕ) :=
  let mk := exponents.symm pq
  b mk.1*(coeff mk.1.natAbs mk.2:ℂ)

private theorem split_term (b : ℤ → ℂ) (m : ℤ) (k : ℕ) (z : ℂ) :
    term (coeffs b) z (exponents (m,k)) =
      (b m*z^m.toNat*(conj z)^(-m).toNat)*((coeff m.natAbs k:ℂ)*((‖z‖:ℂ)^2)^k) := by
  simp only [term,coeffs,Equiv.symm_apply_apply]
  dsimp [exponents]
  rw [← Complex.mul_conj' z,mul_pow,pow_add,pow_add]
  ring

private theorem split_phase (m : ℤ) {z : ℂ} (hz : z≠0) :
    (‖z‖:ℂ)^m.natAbs*(z/(‖z‖:ℂ))^m = z^m.toNat*(conj z)^(-m).toNat := by
  have hn : (‖z‖:ℂ)≠0 := by exact_mod_cast norm_ne_zero_iff.mpr hz
  cases m with
  | ofNat n =>
    change (‖z‖:ℂ)^n*(z/(‖z‖:ℂ))^(n:ℤ) = z^n*(conj z)^(- (n:ℤ)).toNat
    simp only [zpow_natCast,Int.toNat_neg_natCast,pow_zero,mul_one,div_pow]
    field_simp
  | negSucc n =>
    have h : (‖z‖:ℂ)*(z/(‖z‖:ℂ))⁻¹=conj z := by
      field_simp [hz,hn]
      linear_combination -(Complex.conj_mul' z)
    simp only [Int.natAbs_negSucc,Int.toNat_negSucc,pow_zero,one_mul,Int.neg_negSucc,Int.toNat_natCast,
      zpow_negSucc,← inv_pow,← mul_pow,h]

private theorem coeffs_bound {b : ℤ → ℂ} {M s : ℝ} (hs : 0<s) (h₁ : s≤1)
    (hb : ∀ m : ℤ, ‖b m‖≤M/s^m.natAbs) (p q : ℕ) :
    ‖coeffs b (p,q)‖≤M/s^(p+q) := by
  let m := (p:ℤ)-q
  let k := min p q
  change ‖b m*(coeff m.natAbs k:ℂ)‖ ≤ _
  have hc : ‖(coeff m.natAbs k:ℂ)‖ ≤ 1 := by
    rw [Complex.norm_real,Real.norm_eq_abs]
    apply (coeff_bound _ _).trans
    exact (div_le_self (by positivity) (by exact_mod_cast Nat.factorial_pos k)).trans (pow_le_one₀ (by norm_num) (by norm_num))
  have hm : m.natAbs ≤ p+q := by dsimp [m]; omega
  have hM : 0≤M := by have h := (norm_nonneg (b 0)).trans (hb 0); simpa using h
  rw [norm_mul]
  exact ((mul_le_of_le_one_right (norm_nonneg _) hc).trans (hb m)).trans
    (div_le_div_of_nonneg_left hM (pow_pos hs _) (pow_le_pow_of_le_one hs.le h₁ hm))

private theorem mixed_repr {f : ℂ → ℂ} {c : ℂ} {s M : ℝ} {b : ℤ → ℂ} (hs : 0<s) (h₁ : s≤1)
    (hb : ∀ m : ℤ, ‖b m‖≤M/s^m.natAbs) (hzero : b 0=f c)
    (hrep : ∀ z : ℂ, z≠0 → ‖z‖<s → HasSum (fun m : ℤ ↦
      b m*z^m.toNat*(conj z)^(-m).toNat*profile m.natAbs ((‖z‖:ℂ)^2)) (f (c+z))) :
    HasFPowerSeriesOnBall f (series (coeffs b)) c (ENNReal.ofReal (s/2)) := by
  have hM : 0≤M := by have h := (norm_nonneg (b 0)).trans (hb 0); simpa using h
  apply hasSeries hM hs (coeffs_bound hs h₁ hb)
  intro z hz
  have hz' := hz.trans (half_lt_self hs)
  have H := summable_term hs (coeffs_bound hs h₁ hb) hz'
  rw [H.hasSum_iff]
  by_cases h : z=0
  · subst z
    rw [tsum_eq_single (0,0)]
    · simp [term,coeffs,exponents,hzero]
    · rintro ⟨p,q⟩ hpq
      by_cases hp : p=0
      · have hq : q≠0 := fun hq ↦ hpq (by simp [hp,hq])
        simp [term,hq]
      · simp [term,hp]
  have he := hrep z h hz'
  rw [← exponents.tsum_eq (term (coeffs b) z)]
  have hH := exponents.summable_iff.mpr H
  change (∑' i, (term (coeffs b) z ∘ exponents) i) = _
  rw [hH.tsum_prod,← he.tsum_eq]
  apply tsum_congr
  intro m
  simp only [Function.comp_apply,split_term]
  exact ((hasSum_profile m.natAbs ((‖z‖:ℂ)^2)).mul_left _).tsum_eq

/-- Every interior point in the completed sup-norm space has a genuine
real analytic expansion and solves the same classical Helmholtz equation. -/
theorem interior_equation {L : ℝ} (F : Regular L) {c : ℂ} (hc : c ∈ ball 0 L) :
    AnalyticAt ℝ (value F) c ∧ laplacian (value F) c = -value F c := by
  let T := L-‖c‖
  have hT : 0<T := sub_pos.mpr (mem_ball_zero_iff.mp hc)
  have sub : ball c T ⊆ closedBall 0 L := by
    intro z hz
    apply mem_closedBall_zero_iff.mpr
    have h := norm_le_norm_sub_add z c
    have h' := mem_ball.mp hz
    rw [dist_eq_norm] at h'
    dsimp [T] at h'
    linarith
  let s := min (T/2) (1/2)
  have hs : 0<s := lt_min (half_pos hT) (by norm_num)
  have h₁ : s≤1 := (min_le_right ..).trans (by norm_num)
  have hsT : s∈Ioo 0 T := ⟨hs,(min_le_left ..).trans_lt (half_lt_self hT)⟩
  let b (m : ℤ) := moment (value F) c m s/((s:ℂ)^m.natAbs*profile m.natAbs ((s:ℂ)^2))
  have hn (n : ℕ) : Jc n s≠0 := Jc_ne_small n hs h₁
  have hlow (n : ℕ) : 1/2≤‖profile n ((s:ℂ)^2)‖ := profile_lower n (by
    simpa [Real.norm_eq_abs,abs_of_pos hs] using (pow_le_one₀ hs.le h₁ : s^2≤1))
  have hb (m : ℤ) : ‖b m‖ ≤ (2*‖F‖)/s^m.natAbs := by
    dsimp only [b]
    rw [norm_div,norm_mul,norm_pow,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hs]
    rw [div_le_div_iff₀ (mul_pos (pow_pos hs _) (by linarith [hlow m.natAbs])) (pow_pos hs _)]
    have h := moment_norm_le m (fun θ ↦ norm_value_le F (c+s • unitRay θ))
    calc
      _ ≤ ‖F‖*s^m.natAbs := mul_le_mul_of_nonneg_right h (pow_nonneg hs.le _)
      _ ≤ _ := by nlinarith [mul_le_mul_of_nonneg_left (hlow m.natAbs) (by positivity : 0≤2*‖F‖*s^m.natAbs)]
  have b0 : b 0=value F c := by
    have h := mean F c sub hsT
    dsimp [Jc] at h
    simp only [Nat.cast_one,pow_zero,div_one,one_mul] at h
    change moment (value F) c 0 s / ((s:ℂ)^0*profile 0 ((s:ℂ)^2)) = _
    rw [h,pow_zero,one_mul,mul_div_cancel_left₀ _ (norm_pos_iff.mp (lt_of_lt_of_le (by norm_num) (hlow 0)))]
  have hrep (z : ℂ) (hz : z≠0) (hr : ‖z‖<s) := hasSum_centered F c sub hsT hn hz hr
  have he : HasFPowerSeriesOnBall (value F) (series (coeffs b)) c (ENNReal.ofReal (s/2)) := by
    apply mixed_repr hs h₁ hb b0
    intro z hz hr
    apply (hrep z hz hr).congr_fun
    intro m
    rw [mul_assoc (b m) (z^m.toNat),← split_phase m hz]
    dsimp [b,Jc]
    have hfac : (m.natAbs.factorial:ℂ)≠0 := by exact_mod_cast Nat.factorial_ne_zero m.natAbs
    have hs' : (s:ℂ)≠0 := by exact_mod_cast hs.ne'
    have hn' : profile m.natAbs ((s:ℂ)^2)≠0 := norm_pos_iff.mp (lt_of_lt_of_le (by norm_num) (hlow _))
    rw [div_pow,div_pow]
    field_simp
  refine ⟨⟨_,he.hasFPowerSeriesAt⟩,(MixedSeries.laplacian he).trans ?_⟩
  change 4*(b 0*(coeff 0 1:ℂ)) = -value F c
  rw [b0]
  norm_num [coeff]
  ring

end OneWave.Regular
