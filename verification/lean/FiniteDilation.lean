import FiniteChamberCost
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.Calculus.UniformLimitsDeriv
import Mathlib.MeasureTheory.Measure.Haar.NormedSpace
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.MeasureTheory.Integral.Bochner.Set
/-!
# Differentiating a weighted dilation

Changing variables puts all parameter dependence on a compactly supported
smooth weight. This works even for the square of a weak gradient. In the
reverse direction a smooth field can be paired with an integrable weight.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

namespace Dilation
variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

omit [FiniteDimensional ℝ E] [μ.IsAddHaarMeasure] in
set_option maxHeartbeats 550000 in
/-- The derivative of an integral over a compact set with a smooth dilated
factor. The other factor is only assumed integrable there. -/
theorem smooth_pair {K : Set E} {g f : E → ℝ} (hK : IsCompact K)
    (hg : IntegrableOn g K μ) (hf : ContDiff ℝ 1 f) (t : ℝ) :
    HasDerivAt (fun s : ℝ => ∫ x in K, g x * f (Real.exp s • x) ∂μ)
      (∫ x in K, g x * fderiv ℝ f (Real.exp t • x) (Real.exp t • x) ∂μ) t := by
  let D (s : ℝ) (x : E) := fderiv ℝ f (Real.exp s • x) (Real.exp s • x)
  have hc : Continuous (Function.uncurry D) := by
    have hx : Continuous (fun y : ℝ × E => Real.exp y.1 • y.2) :=
      continuous_fst.rexp.smul continuous_snd
    exact ((hf.continuous_fderiv le_rfl).comp hx).clm_apply hx
  obtain ⟨B,hB⟩ := ((isCompact_closedBall t 1).prod hK).exists_bound_of_continuousOn hc.continuousOn
  have hg' (s : ℝ) := hg.mul_continuousOn
    (hf.continuous.comp (continuous_const (y := Real.exp s) |>.smul continuous_id)).continuousOn hK
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := μ.restrict K)
    (F := fun s x => g x * f (Real.exp s • x)) (F' := fun s x => g x * D s x)
    (bound := fun x => ‖g x‖ * B) zero_lt_one
    (Eventually.of_forall fun s => (hg' s).aestronglyMeasurable) (hg' t) ?_ ?_
    (hg.norm.mul_const _) ?_).2
  · have hct : Continuous (D t) :=
      ((hf.continuous_fderiv le_rfl).comp
        ((continuous_const (y := Real.exp t)).smul continuous_id)).clm_apply
        ((continuous_const (y := Real.exp t)).smul continuous_id)
    exact (hg.mul_continuousOn hct.continuousOn hK).aestronglyMeasurable
  · filter_upwards [ae_restrict_mem hK.measurableSet] with x hx
    intro s hs
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_left (hB (s,x) ⟨ball_subset_closedBall hs,hx⟩) (norm_nonneg _)
  · filter_upwards with x
    intro s _
    exact (((hf.differentiable le_rfl _).hasFDerivAt.comp_hasDerivAt s
      ((Real.hasDerivAt_exp s).smul_const x))).const_mul (g x)

/-- Moving the dilation to the smooth factor avoids a regularity
requirement on f, in particular on an energy density. -/
theorem differentiable_weight {g f : E → ℝ} (hg : ContDiff ℝ 1 g)
    (hs : ∀ x : E, 1 < ‖x‖ → g x = 0) (hf : LocallyIntegrable f μ) :
    Differentiable ℝ (fun t : ℝ => ∫ x, g x * f (Real.exp t • x) ∂μ) := by
  intro t
  let K := closedBall (0:E) (Real.exp (t+1))
  have hK : IsCompact K := isCompact_closedBall _ _
  let J (s : ℝ) := ∫ y in K, f y * g (Real.exp s • y) ∂μ
  have dJ : DifferentiableAt ℝ J (-t) :=
    (smooth_pair μ hK (hf.integrableOn_isCompact hK) hg (-t)).differentiableAt
  have hd : DifferentiableAt ℝ
      (fun s : ℝ => (Real.exp s ^ Module.finrank ℝ E)⁻¹ * J (-s)) t := by
    exact ((Real.differentiableAt_exp.pow (Module.finrank ℝ E)).inv (pow_ne_zero _ (Real.exp_pos t).ne')).mul
      (dJ.comp t differentiableAt_id.neg)
  apply hd.congr_of_eventuallyEq
  filter_upwards [gt_mem_nhds (show t < t+1 by linarith)] with s hs'
  let F := fun y : E => f y * g (Real.exp (-s) • y)
  have eq : (fun x : E => g x * f (Real.exp s • x)) = fun x => F (Real.exp s • x) := by
    funext x
    simp [F,Real.exp_neg,smul_smul, mul_comm]
  have supp : ∀ y ∉ K, F y = 0 := by
    intro y hy
    have hgt : Real.exp (t+1) < ‖y‖ := by simpa [K,mem_closedBall] using hy
    have hy' : 1 < ‖Real.exp (-s) • y‖ := by
      rw [norm_smul, Real.norm_of_nonneg (Real.exp_pos _).le, Real.exp_neg,
        lt_inv_mul_iff₀ (Real.exp_pos _), mul_one]
      exact (Real.exp_lt_exp.mpr hs').trans hgt
    simp only [F,hs _ hy',mul_zero]
  rw [eq, μ.integral_comp_smul_of_nonneg _ _ (hR := (Real.exp_pos s).le),
    smul_eq_mul, ← setIntegral_eq_integral_of_forall_compl_eq_zero supp]

/-- Integrability after rescaling, restricted to a compact set. -/
theorem scale_integrableOn {g : E → ℝ} {K : Set E} (hK : IsCompact K)
    (r : ℝ) (hr : r ≠ 0) {L : Set E} (hL : IsCompact L) (hsub : ∀ x ∈ K, r • x ∈ L)
    (hg : IntegrableOn g L μ) :
    IntegrableOn (fun x => g (r • x)) K μ := by
  apply ((hg.integrable_indicator hL.measurableSet).comp_smul hr).integrableOn.congr_fun _ hK.measurableSet
  exact fun x hx => indicator_of_mem (hsub x hx) g

end Dilation
end Schiffer
