import ProjectiveOperator

/-! # Comparing the square-root quadratic forms of two Gram operators -/

open scoped InnerProductSpace
noncomputable section

namespace Schiffer.Projective

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]

/-- The quadratic form of the positive square root of the left Gram operator. -/
def modulusForm (A : H →L[ℂ] H) (x : H) : ℝ :=
  (⟪x, CFC.sqrt (A * star A) x⟫_ℂ).re

theorem modulusForm_nonneg (A : H →L[ℂ] H) (x : H) : 0 ≤ modulusForm A x :=
  ((ContinuousLinearMap.nonneg_iff_isPositive (CFC.sqrt (A * star A))).mp
    (CFC.sqrt_nonneg (A * star A))).re_inner_nonneg_right x

private theorem gram_form (A : H →L[ℂ] H) (x : H) :
    (⟪(A * star A) x, x⟫_ℂ).re = ‖(star A) x‖ ^ 2 := by
  simpa only [ContinuousLinearMap.star_eq_adjoint, ContinuousLinearMap.adjoint_adjoint] using
    ((star A).apply_norm_sq_eq_inner_adjoint_left x).symm

/-- An adjoint-norm comparison with squared constant `c` gives a modulus-form
comparison with constant `√c`. -/
theorem modulus_compare_sqrt {A B : H →L[ℂ] H} {c : ℝ} (hc : 0 ≤ c)
    (h : ∀ x, ‖(star A) x‖ ^ 2 ≤ c * ‖(star B) x‖ ^ 2) (x : H) :
    modulusForm A x ≤ Real.sqrt c * modulusForm B x := by
  have gram : A * star A ≤ c • (B * star B) := by
    apply (ContinuousLinearMap.le_def _ _).mpr
    refine ⟨(IsSelfAdjoint.of_nonneg (smul_nonneg hc (mul_star_self_nonneg B))).sub
      (IsSelfAdjoint.of_nonneg (mul_star_self_nonneg A)), ?_⟩
    intro y
    change 0 ≤ (⟪(c • (B * star B) - A * star A) y, y⟫_ℂ).re
    simpa only [ContinuousLinearMap.sub_apply, ContinuousLinearMap.smul_apply, inner_sub_left,
      inner_smul_left_eq_smul, Complex.sub_re, Complex.real_smul, Complex.re_ofReal_mul,
      gram_form, sub_nonneg] using h y
  have scale : CFC.sqrt (c • (B * star B)) = Real.sqrt c • CFC.sqrt (B * star B) := by
    apply CFC.sqrt_unique _ (smul_nonneg (Real.sqrt_nonneg c) (CFC.sqrt_nonneg _))
    rw [smul_mul_assoc, mul_smul_comm, smul_smul, Real.mul_self_sqrt hc,
      CFC.sqrt_mul_sqrt_self (B * star B) (mul_star_self_nonneg B)]
  have order := (CFC.monotone_sqrt gram).trans_eq scale
  have eval := ((ContinuousLinearMap.le_def _ _).mp order).re_inner_nonneg_right x
  simpa only [modulusForm, ContinuousLinearMap.sub_apply, ContinuousLinearMap.smul_apply,
    inner_sub_right, inner_smul_right_eq_smul, RCLike.re_to_complex, Complex.sub_re,
    Complex.real_smul, Complex.re_ofReal_mul, sub_nonneg] using eval

theorem modulus_compare {A B : H →L[ℂ] H} {c : ℝ} (hc : 0 < c)
    (h : ∀ x, ‖(star A) x‖ ^ 2 ≤ c * ‖(star B) x‖ ^ 2) :
    ∃ C : ℝ, 0 < C ∧ ∀ x, modulusForm A x ≤ C * modulusForm B x :=
  ⟨Real.sqrt c, Real.sqrt_pos.mpr hc, modulus_compare_sqrt hc.le h⟩

end Schiffer.Projective
