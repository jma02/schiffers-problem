import WaveRellich

/-!
# Free-space uniqueness for a regular outgoing angular moment

For a regular solution the imaginary flux, multiplied by the area factor,
has derivative zero and vanishes at the origin. Consequently the outgoing
residual controls both weighted position and velocity separately. The
exterior energy argument then applies with no prescribed far-field value.
-/

open Set Filter Topology InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer.Wave

/-- Regularity at the center precludes nonzero outgoing flux. -/
theorem moment_flux_zero {k a eig : ℝ} (ha : 0 < a) {M V : ℝ → ℂ}
    (hM : ContinuousAt M 0) (hV : ContinuousAt V 0)
    (dM : ∀ r > 0, HasDerivAt M (V r) r)
    (dV : ∀ r > 0, HasDerivAt V ((eig / r^2 - k^2) • M r - (2*a/r) • V r) r) :
    ∀ r > 0, (M r).re * (V r).im - (M r).im * (V r).re = 0 := by
  let W (t : ℝ) := t ^ (2*a) * ((M t).re * (V t).im - (M t).im * (V t).re)
  have dw (r : ℝ) (hr : 0 < r) : HasDerivAt W 0 r := by
    have rM := Complex.reCLM.hasFDerivAt.comp_hasDerivAt r (dM r hr)
    have iM := Complex.imCLM.hasFDerivAt.comp_hasDerivAt r (dM r hr)
    have rV := Complex.reCLM.hasFDerivAt.comp_hasDerivAt r (dV r hr)
    have iV := Complex.imCLM.hasFDerivAt.comp_hasDerivAt r (dV r hr)
    have ht := Real.hasDerivAt_rpow_const (p := 2*a) (Or.inl hr.ne')
    convert ht.mul ((rM.mul iV).sub (iM.mul rV)) using 1
    simp only [Pi.sub_apply, Pi.mul_apply, Function.comp_apply, Complex.reCLM_apply, Complex.imCLM_apply,
      Complex.sub_re, Complex.sub_im, Complex.smul_re, Complex.smul_im, smul_eq_mul,
      Real.rpow_sub_one hr.ne']
    field_simp
    ring
  have hc : ContinuousAt W 0 := by
    have hp : ContinuousAt (fun r : ℝ => r^(2*a)) 0 :=
      continuousAt_id.rpow_const (Or.inr (by positivity))
    exact hp.mul (((Complex.continuous_re.continuousAt.comp hM).mul
      (Complex.continuous_im.continuousAt.comp hV)).sub
      ((Complex.continuous_im.continuousAt.comp hM).mul
      (Complex.continuous_re.continuousAt.comp hV)))
  intro r hr
  have he : W =ᶠ[𝓝[>] (0:ℝ)] fun _ => W r := by
    filter_upwards [self_mem_nhdsWithin] with t ht
    apply (convex_Ioi (0:ℝ)).is_const_of_fderivWithin_eq_zero
      (fun x hx => (dw x hx).differentiableAt.differentiableWithinAt) _ ht hr
    intro x hx
    rw [fderivWithin_of_isOpen isOpen_Ioi hx, (dw x hx).hasFDerivAt.fderiv]
    ext
    simp
  have hz : W 0 = W r :=
    tendsto_nhds_unique_of_eventuallyEq hc.continuousWithinAt.tendsto tendsto_const_nhds he
  have h0 : W 0 = 0 := by simp [W,Real.zero_rpow (show 2*a ≠ 0 by positivity)]
  exact (mul_eq_zero.mp (hz.symm.trans h0)).resolve_left (Real.rpow_pos_of_pos hr _).ne'

private theorem norm_residual {z v : ℂ} (k b : ℝ) (h : z.re*v.im - z.im*v.re = 0) :
    ‖b • (v - Complex.I * (k:ℂ) * z)‖ ^ 2 =
      ‖b • v‖ ^ 2 + (‖b • z‖ * k)^2 := by
  rw [mul_pow,Complex.sq_norm,Complex.sq_norm,Complex.sq_norm]
  simp only [Complex.normSq_apply, Complex.smul_re, Complex.smul_im, smul_eq_mul,
    Complex.sub_re, Complex.sub_im, Complex.mul_re, Complex.mul_im,
    Complex.ofReal_re,Complex.ofReal_im,Complex.I_re,Complex.I_im]
  linear_combination -2*b^2*k * h

/-- An entire regular moment cannot be outgoing unless it vanishes. -/
theorem regular_outgoing_moment_zero {k a eig : ℝ} (hk : 0 < k) (ha : 0 < a)
    {M V : ℝ → ℂ} (hM : ContinuousAt M 0) (hV : ContinuousAt V 0)
    (dM : ∀ r > 0, HasDerivAt M (V r) r)
    (dV : ∀ r > 0, HasDerivAt V ((eig / r^2 - k^2) • M r - (2*a/r) • V r) r)
    (hs : Tendsto (fun r => r^a • (V r - Complex.I * (k:ℂ) * M r)) atTop (𝓝 0)) :
    ∀ r > 0, M r = 0 := by
  have hw := moment_flux_zero ha hM hV dM dV
  have h := tendsto_zero_iff_norm_tendsto_zero.mp hs
  refine complex_radial_moment_zero hk (le_refl 0) dM dV ?_ ?_
  · apply tendsto_zero_iff_norm_tendsto_zero.mpr
    have h' := h.div_const k
    rw [zero_div] at h'
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds h'
      (Eventually.of_forall fun _ => norm_nonneg _) ?_
    filter_upwards [eventually_gt_atTop (0:ℝ)] with r hr
    apply (le_div_iff₀ hk).mpr
    apply (sq_le_sq₀ (mul_nonneg (norm_nonneg _) hk.le) (norm_nonneg _)).mp
    rw [norm_residual k _ (hw r hr)]
    exact le_add_of_nonneg_left (sq_nonneg _)
  · apply tendsto_zero_iff_norm_tendsto_zero.mpr
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds h
      (Eventually.of_forall fun _ => norm_nonneg _) ?_
    filter_upwards [eventually_gt_atTop (0:ℝ)] with r hr
    apply (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
    rw [norm_residual k _ (hw r hr)]
    exact le_add_of_nonneg_right (sq_nonneg _)

end Schiffer.Wave
