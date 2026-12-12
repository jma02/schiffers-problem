import OneWaveWienerEvaluation

/-! # The negative Laurent modes on the inner boundary -/

noncomputable section
open scoped BigOperators Topology
namespace OneWave.Wiener
variable (r : Radii)

theorem weight_negSucc (n : ℕ) : weight r (-(n+1 : ℕ) : ℤ) = (r.inner ^ (n+1))⁻¹ := by
  simp only [weight,zpow_neg,zpow_natCast]
  apply max_eq_left
  exact (inv_le_inv₀ (pow_pos (r.positive.trans r.lt_outer) _) (pow_pos r.positive _)).mpr
    (pow_le_pow_left₀ r.positive.le r.lt_outer.le _)

theorem weight_nat (n : ℕ) : weight r n = r.outer^n := by
  simp only [weight,zpow_natCast]
  exact max_eq_right (pow_le_pow_left₀ r.positive.le r.lt_outer.le _)

private def negIndex (n : ℕ) : ℤ := -(n+1 : ℕ)

private theorem negIndex_injective : Function.Injective negIndex := by
  intro n m h
  dsimp [negIndex] at h
  omega

private theorem seq_norm_sum (g : Sequences) : HasSum (fun m => ‖g m‖) ‖g‖ := by
  simpa using lp.hasSum_norm (by norm_num : 0 < (1:ENNReal).toReal) g

private def negSequence (g : Sequences) : OneWave.Derivative.Orders :=
  ⟨fun n => g (negIndex n), memℓp_gen (by simpa using (seq_norm_sum g).summable.comp_injective negIndex_injective)⟩

private theorem negSequence_norm (g : Sequences) : ‖negSequence g‖ ≤ 1 * ‖g‖ := by
  have h : HasSum (fun n => ‖g (negIndex n)‖) ‖negSequence g‖ := by
    simpa only [ENNReal.toReal_one,Real.rpow_one] using
      lp.hasSum_norm (by norm_num : 0 < (1:ENNReal).toReal) (negSequence g)
  rw [one_mul]
  rw [← h.tsum_eq, ← (seq_norm_sum g).tsum_eq]
  exact tsum_comp_le_tsum_of_inj (seq_norm_sum g).summable (fun _ => norm_nonneg _) negIndex_injective

private def negSequenceL : Sequences →L[ℂ] OneWave.Derivative.Orders :=
  LinearMap.mkContinuous (f := {
    toFun := negSequence
    map_add' := fun _ _ => rfl
    map_smul' := fun _ _ => rfl }) 1 negSequence_norm

/-- Negative powers are read on the inner boundary, starting with order −1. -/
def negativeProjection : A r →L[ℂ] OneWave.Derivative.Orders := negSequenceL.comp (encode r)

theorem negativeProjection_apply (f : A r) (n : ℕ) :
    negativeProjection r f n = ((r.inner : ℂ)^(n+1))⁻¹ * coeff r f (-(n+1 : ℕ)) := by
  change encode r f (-(n+1 : ℕ)) = _
  rw [← weight_mul_coeff, weight_negSucc, Complex.ofReal_inv,Complex.ofReal_pow]

theorem norm_negativeProjection_le : ‖negativeProjection r‖ ≤ 1 := by
  refine (negativeProjection r).opNorm_le_bound zero_le_one fun f => ?_
  simpa only [norm_encode] using negSequence_norm (encode r f)

/-- Extraction of a single unweighted mode as a bounded complex functional. -/
def coeffL (m : ℤ) : A r →L[ℂ] ℂ := by
  refine LinearMap.mkContinuous (f := {
    toFun := fun f => coeff r f m
    map_add' := fun f g => ?_
    map_smul' := fun c f => ?_ }) (weight r m)⁻¹ ?_
  · change (encode r (f+g) m) / _ = _ / _ + _ / _
    rw [map_add, lp.coeFn_add, Pi.add_apply,add_div]
  · change (encode r (c • f) m) / _ = c * (_ / _)
    rw [map_smul]
    change (c * _) / _ = c * (_ / _)
    ring
  · intro f
    change ‖encode r f m / (weight r m : ℂ)‖ ≤ _
    rw [norm_div,Complex.norm_real,Real.norm_of_nonneg (weight_pos r m).le,div_eq_inv_mul]
    exact mul_le_mul_of_nonneg_left ((lp.norm_apply_le_norm one_ne_zero _ _).trans_eq (norm_encode r f))
      (inv_nonneg.mpr (weight_pos r m).le)

@[simp] theorem coeffL_apply (m : ℤ) (f : A r) : coeffL r m f = coeff r f m := rfl

theorem summable_positive (f : A r) : Summable fun n : ℕ => ‖coeff r f n‖ * r.outer^n := by
  simpa [Function.comp_def,weight_nat] using (hasSum_norm_coeff r f).summable.comp_injective
    (Int.ofNat_injective : Function.Injective ((↑) : ℕ → ℤ))

theorem negativeProjection_eq_zero_iff (f : A r) :
    negativeProjection r f = 0 ↔ ∀ n : ℕ, (r.inner : ℂ)^(Int.negSucc n) * coeff r f (.negSucc n) = 0 := by
  have h (n : ℕ) : negativeProjection r f n = (r.inner : ℂ)^(Int.negSucc n) * coeff r f (.negSucc n) := by
    rw [negativeProjection_apply,zpow_negSucc]
    rfl
  constructor
  · intro hz n
    rw [← h,hz]
    rfl
  · intro hz
    apply Subtype.ext
    funext n
    exact (h n).trans (hz n)

end OneWave.Wiener
