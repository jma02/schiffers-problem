import OneWaveContinuationRadial

/-! # Uniform high-order bounds for the two annular continuations -/

noncomputable section
open Filter Set Metric Topology
open scoped NNReal
namespace OneWave.Angular
open Wiener Derivative

/-- Cancellation between the radial exponential and either signed angular power. -/
theorem angular_cost (r : Radii) {T L q : ℝ} (hT : 0 < T) (hL : 0 < L)
    (hlo : r.inner*r.outer ≤ T^2) (hq₁ : r.outer/L ≤ q)
    (hq₂ : T^2/(r.inner*L) ≤ q) (m : ℤ) :
    (r.inner/T)^m.natAbs * (T^(-m) * weight r m) ≤ 1 ∧
    (T/L)^m.natAbs * (T^(-m) * weight r m) ≤ q^m.natAbs := by
  have ho := r.positive.trans r.lt_outer
  cases m with
  | ofNat n =>
    change (_)^n * (T^(-(n:ℤ)) * weight r (n:ℤ)) ≤ _ ∧ _^n * (T^(-(n:ℤ)) * weight r (n:ℤ)) ≤ _
    rw [weight_nat,zpow_neg,zpow_natCast,← inv_pow,← mul_pow,← mul_pow,← mul_pow]
    have hin : r.inner/T * (T⁻¹*r.outer) = r.inner*r.outer/T^2 := by ring
    have hout : T/L * (T⁻¹*r.outer) = r.outer/L := by field_simp
    rw [hin,hout]
    exact ⟨pow_le_one₀ (div_nonneg (mul_nonneg r.positive.le ho.le) (sq_nonneg _)) ((div_le_one (sq_pos_of_pos hT)).mpr hlo),
      pow_le_pow_left₀ (div_nonneg ho.le hL.le) hq₁ _⟩
  | negSucc n =>
    change (_ )^(n+1) * (T^(-(-(↑(n+1):ℤ))) * weight r (-(↑(n+1):ℤ))) ≤ _ ∧
      _^(n+1) * (T^(-(-(↑(n+1):ℤ))) * weight r (-(↑(n+1):ℤ))) ≤ _
    rw [weight_negSucc,neg_neg,zpow_natCast,← inv_pow,← mul_pow,← mul_pow,← mul_pow]
    have hin : r.inner/T * (T*r.inner⁻¹) = 1 := by field_simp [r.positive.ne']
    have hout : T/L * (T*r.inner⁻¹) = T^2/(r.inner*L) := by ring
    rw [hin,hout,one_pow]
    exact ⟨le_rfl,pow_le_pow_left₀ (div_nonneg (sq_nonneg _) (mul_nonneg r.positive.le hL.le)) hq₂ _⟩

private theorem weighted_radial {r : Radii} {m e : ℤ} (he : e.natAbs = m.natAbs)
    {T L q K x y b : ℝ} (hT : 0 < T) (hL : 0 < L)
    (hlo : r.inner*r.outer ≤ T^2) (hq₁ : r.outer/L ≤ q)
    (hq₂ : T^2/(r.inner*L) ≤ q) (hK : 0 ≤ K) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hb : b ≤ K*x*(r.inner/T)^m.natAbs + K*y*(T/L)^m.natAbs) :
    b * (T^(-e) * weight r e) ≤ K*x + K*y*q^m.natAbs := by
  obtain ⟨hc,hd⟩ := angular_cost r hT hL hlo hq₁ hq₂ e
  rw [he] at hc hd
  have hf : 0 ≤ T^(-e) * weight r e := mul_nonneg (zpow_pos hT _).le (weight_pos r _).le
  calc
    _ ≤ _ := mul_le_mul_of_nonneg_right hb hf
    _ = K*x*((r.inner/T)^m.natAbs*(T^(-e)*weight r e)) +
        K*y*((T/L)^m.natAbs*(T^(-e)*weight r e)) := by ring
    _ ≤ _ := add_le_add (mul_le_of_le_one_right (mul_nonneg hK hx) hc)
      (mul_le_mul_of_nonneg_left hd (mul_nonneg hK hy))

/-- The radial conditions have geometric slack for regular waves. Outgoing
waves need only a summable signed sequence at the inner radius. -/
structure Bounds (r : Radii) (δ : ℝ≥0) (R : ℂ → ℂ) where
  L : ℝ
  q : ℝ
  positive : 0 < L
  ratio : q < 1
  outer : r.outer / L ≤ q
  nonzero : ∀ s ∈ closedBall 0 (δ:ℝ), 0 < ‖R s‖
  lower : ∀ s ∈ closedBall 0 (δ:ℝ), r.inner*r.outer ≤ ‖R s‖^2
  upper : ∀ s ∈ closedBall 0 (δ:ℝ), ‖R s‖^2 / (r.inner * L) ≤ q

variable {P : Type} [NormedAddCommGroup P] [NormedSpace ℝ P]
local notation "V" => Derivative.Coefficients × P

/-- The unshifted outgoing and regular radial estimates of order |m|. -/
def RadialBound (r : Radii) (δ : ℝ≥0) (R : ℂ → ℂ) (L K : ℝ)
    (B : ℤ → ℂ → V →L[ℝ] ℂ) : Prop :=
  ∀ v m s, s ∈ closedBall 0 (δ:ℝ) → ‖B m s v‖ ≤
    K*‖v.1 m‖*(r.inner/‖R s‖)^m.natAbs + K*‖v.2‖*(‖R s‖/L)^m.natAbs

private theorem majorant {r : Radii} {δ : ℝ≥0} {e : ℤ → ℤ} {a : ℤ → ℂ → V →L[ℝ] ℂ}
    {q K : ℝ} (hq : 0 ≤ q) (hq' : q < 1) (hK : 0 ≤ K)
    (h : ∀ v m s, s ∈ closedBall 0 (δ:ℝ) → ‖a m s v‖*weight r (e m) ≤
        (K*‖v.1 m‖ + K*‖v.2‖*q^m.natAbs)*r.inner⁻¹) : Majorized r e a δ := by
  let g (m : ℤ) := q^m.natAbs
  have hg : Summable g := by
    apply summable_int_iff_summable_nat_and_neg.mpr
    simpa [g] using (show Summable (fun n : ℕ => q^n) ∧ Summable (fun n : ℕ => q^n) from
      ⟨summable_geometric_of_lt_one hq hq',summable_geometric_of_lt_one hq hq'⟩)
  have hs (C : Coefficients) : HasSum (fun m => ‖C m‖) ‖C‖ := by
    simpa using lp.hasSum_norm (by norm_num : 0 < (1:ENNReal).toReal) C
  have hp : 0 ≤ ∑' m, g m := tsum_nonneg fun _ => pow_nonneg hq _
  refine ⟨⟨(K + K*(∑' m, g m))*r.inner⁻¹, mul_nonneg (by positivity) (inv_nonneg.mpr r.positive.le),
    _,fun v => (((hs v.1).summable.mul_left K).add (hg.mul_left (K*‖v.2‖))).mul_right _,?_,h⟩⟩
  intro v
  change (∑' m, (K*‖v.1 m‖ + K*‖v.2‖*g m)*r.inner⁻¹) ≤ _
  rw [tsum_mul_right,((hs v.1).summable.mul_left K).tsum_add (hg.mul_left _),tsum_mul_left,
    tsum_mul_left,(hs v.1).tsum_eq]
  have hx := norm_fst_le v
  have hy := norm_snd_le v
  have h₁ := mul_le_mul_of_nonneg_left hx hK
  have h₂ := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hy hK) hp
  exact (mul_le_mul_of_nonneg_right (add_le_add h₁ h₂) (inv_nonneg.mpr r.positive.le)).trans_eq (by ring)

theorem Bounds.direct {r : Radii} {δ : ℝ≥0} {R : ℂ → ℂ} (b : Bounds r δ R) {K : ℝ}
    (hK : 0 ≤ K) {B : ℤ → ℂ → V →L[ℝ] ℂ} (hb : RadialBound r δ R b.L K B) :
    Majorized r (fun m => m-1) (directAmp R B) δ := by
  apply majorant ((div_nonneg (r.positive.trans r.lt_outer).le b.positive.le).trans b.outer) b.ratio hK
  intro v m s hs
  have hw : weight r (m-1) ≤ weight r m * r.inner⁻¹ := by
    simpa [sub_eq_add_neg,weight,inv_le_inv₀ (r.positive.trans r.lt_outer) r.positive,r.lt_outer.le]
      using weight_add_le r m (-1)
  have h := weighted_radial (r := r) (e := m) rfl (b.nonzero s hs) b.positive
    (b.lower s hs) b.outer (b.upper s hs) hK (norm_nonneg (v.1 m)) (norm_nonneg v.2) (hb v m s hs)
  change ‖R s ^ (-m) * B m s v‖ * weight r (m-1) ≤ _
  rw [norm_mul,norm_zpow]
  exact (mul_le_mul_of_nonneg_left hw (mul_nonneg (zpow_pos (b.nonzero s hs) _).le (norm_nonneg _))).trans
    ((show _ = (‖B m s v‖ * (‖R s‖^(-m)*weight r m))*r.inner⁻¹ by ring).le.trans
      (mul_le_mul_of_nonneg_right h (inv_nonneg.mpr r.positive.le)))

theorem Bounds.sharp {r : Radii} {δ : ℝ≥0} {R : ℂ → ℂ} (b : Bounds r δ R) {K : ℝ}
    (hK : 0 ≤ K) {S : ℤ → ℂ → V →L[ℝ] ℂ} (hb : RadialBound r δ R b.L K S) :
    Majorized r (fun m => 1-m) (sharpAmp R S) δ := by
  apply majorant ((div_nonneg (r.positive.trans r.lt_outer).le b.positive.le).trans b.outer) b.ratio hK
  intro v m s hs
  have ht := b.nonzero s hs
  have hw : weight r (1-m) ≤ weight r (-m) * r.outer := by
    simpa [weight,r.lt_outer.le,sub_eq_add_neg,add_comm] using weight_add_le r (-m) 1
  have h := weighted_radial (r := r) (e := -m) (Int.natAbs_neg m) ht b.positive
    (b.lower s hs) b.outer (b.upper s hs) hK (norm_nonneg (v.1 m)) (norm_nonneg v.2) (hb v m s hs)
  rw [neg_neg] at h
  change ‖R s ^ (m-2) * S m s v‖ * weight r (1-m) ≤ _
  rw [norm_mul,norm_zpow,zpow_sub₀ ht.ne',zpow_ofNat]
  have hk : r.outer / ‖R s‖^2 ≤ r.inner⁻¹ := by
    rw [le_inv_comm₀ (div_pos (r.positive.trans r.lt_outer) (sq_pos_of_pos ht)) r.positive]
    rw [inv_div]
    exact (le_div_iff₀ (r.positive.trans r.lt_outer)).mpr (b.lower s hs)
  have hc : 0 ≤ ‖S m s v‖ * (‖R s‖^m * weight r (-m)) :=
    mul_nonneg (norm_nonneg _) (mul_nonneg (zpow_pos ht _).le (weight_pos r _).le)
  calc
    _ ≤ _ := mul_le_mul_of_nonneg_left hw (mul_nonneg (div_nonneg (zpow_pos ht _).le (sq_nonneg _)) (norm_nonneg _))
    _ = (‖S m s v‖ * (‖R s‖^m * weight r (-m))) * (r.outer / ‖R s‖^2) := by ring
    _ ≤ _ := (mul_le_mul_of_nonneg_left hk hc).trans (mul_le_mul_of_nonneg_right h (inv_nonneg.mpr r.positive.le))

end OneWave.Angular
