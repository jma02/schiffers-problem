import FiniteFieldScale
import Mathlib.Analysis.InnerProductSpace.Calculus

/-! # Vanishing imaginary Green flux for two Dirichlet quadratures -/

open Set Filter Topology Metric MeasureTheory InnerProductSpace
open scoped RealInnerProductSpace
noncomputable section

namespace Schiffer.Forward

/-- Continuous radial density supported in the squared-radius interval [1,4]. -/
def bump (s : ℝ) := max 0 (min (s-1) (4-s))

theorem bump_continuous : Continuous bump := by unfold bump; fun_prop

theorem bump_nonneg (s : ℝ) : 0≤bump s := le_max_left ..

theorem bump_pos {s : ℝ} (hs : 1<s) (ht : s<4) : 0<bump s :=
  lt_of_lt_of_le (lt_min (by linarith) (by linarith)) (le_max_right ..)

theorem bump_eq_zero {s : ℝ} (h : s≤1 ∨ 4≤s) : bump s=0 := by
  apply max_eq_left
  rcases h with h|h
  · exact (min_le_left ..).trans (sub_nonpos.mpr h)
  · exact (min_le_right ..).trans (sub_nonpos.mpr h)

private def primitive (s : ℝ) := ∫ t in (4:ℝ)..s, bump t

private theorem primitive_deriv (s : ℝ) : HasDerivAt primitive (bump s) s :=
  (bump_continuous.integral_hasStrictDerivAt 4 s).hasDerivAt

private theorem primitive_smooth : ContDiff ℝ 1 primitive := by
  apply contDiff_one_iff_deriv.mpr
  exact ⟨fun x ↦ (primitive_deriv x).differentiableAt,
    bump_continuous.congr (fun x ↦ (primitive_deriv x).deriv.symm)⟩

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

def weight (x : E) := primitive (‖x‖^2)

omit [FiniteDimensional ℝ E] in
theorem weight_smooth : ContDiff ℝ 1 (weight (E:=E)) :=
  primitive_smooth.comp (contDiff_norm_sq ℝ)

theorem weight_compact : HasCompactSupport (weight (E:=E)) := by
  apply HasCompactSupport.intro (isCompact_closedBall (0:E) 2)
  intro x hx
  have hx' : 2<‖x‖ := by simpa [mem_closedBall] using hx
  have h : (4:ℝ) ≤ ‖x‖^2 := by nlinarith
  change (∫ t in (4:ℝ)..‖x‖^2, bump t) = 0
  rw [intervalIntegral.integral_congr (g:=fun _ ↦ (0:ℝ)) (fun t ht ↦ bump_eq_zero (Or.inr
    (show 4≤t from (uIcc_of_le h ▸ ht).1)))]
  simp

omit [FiniteDimensional ℝ E] in
theorem fderiv_weight (x e : E) : fderiv ℝ weight x e=2*bump (‖x‖^2)*⟪x,e⟫_ℝ := by
  have h := (primitive_deriv (‖x‖^2)).comp_hasFDerivAt x (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  rw [show fderiv ℝ weight x=_ from h.fderiv]
  simp
  ring

open Schiffer.WeakEnergy
variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

private theorem integrable_test {k : ℝ} {U : Set E} {u v : E → ℝ}
    (hu : Field k U u) (hv : Continuous v) :
    Integrable (fun x ↦ v x*fderiv ℝ weight x (grad u x)) μ := by
  have hi := locallyIntegrable_norm_sq μ hu
  have hgn : LocallyIntegrable (fun x ↦ ‖grad u x‖) μ := by
    apply ((locallyIntegrable_const (μ:=μ) (1:ℝ)).add hi).mono (measurable_grad hu.continuous).norm.aestronglyMeasurable
    apply ae_of_all
    intro x
    change ‖‖grad u x‖‖ ≤ ‖1+‖grad u x‖^2‖
    rw [Real.norm_of_nonneg (norm_nonneg _),Real.norm_of_nonneg (by positivity)]
    nlinarith [sq_nonneg (‖grad u x‖-1)]
  have hw := (weight_smooth (E:=E)).continuous_fderiv le_rfl
  have hm := (continuous_fst.clm_apply continuous_snd).measurable.comp
    (hw.measurable.prodMk (measurable_grad hu.continuous))
  have H := hgn.integrable_smul_left_of_hasCompactSupport (hv.abs.mul hw.norm)
    (weight_compact.fderiv ℝ).norm.mul_left
  apply H.mono' (hv.measurable.mul hm).aestronglyMeasurable
  filter_upwards with x
  rw [norm_mul,Real.norm_eq_abs]
  change |v x| * ‖fderiv ℝ weight x (grad u x)‖ ≤ |v x| * ‖fderiv ℝ weight x‖ * ‖grad u x‖
  rw [mul_assoc]
  gcongr
  exact (fderiv ℝ weight x).le_opNorm _

/-- Mixed Green identities cancel for any two real zero-extension fields
with the same equation and the same open fluid domain. -/
theorem green {k : ℝ} {U : Set E} {u v : E → ℝ} (hu : Field k U u) (hv : Field k U v) :
    (∫ x, 2*bump (‖x‖^2) * (u x*⟪x,grad v x⟫_ℝ-v x*⟪x,grad u x⟫_ℝ) ∂μ)=0 := by
  have mixed {f g : E → ℝ} (hf : Field k U f) (hg : Field k U g) := by
    have hs : {x | g x≠0} ⊆ U := fun x hx ↦ not_not.mp (fun h ↦ hx (hg.exterior x h))
    exact mixed_energy μ hf hg.continuous ((hg.regular.of_le (by decide)).mono hs)
      (locallyIntegrable_norm_sq μ hg) weight_smooth weight_compact (inter_subset_right.trans hs)
  have h₁ := mixed hu hv
  have h₂ := mixed hv hu
  have hh : (∫ x, weight x*⟪grad u x,grad v x⟫_ℝ ∂μ) = (∫ x, weight x*⟪grad v x,grad u x⟫_ℝ ∂μ) := by
    congr 1
    funext x
    rw [real_inner_comm]

  have eq := h₁.symm.trans (hh.trans h₂)
  have hi : Integrable (fun x ↦ k^2*weight x*u x*v x) μ := by
    exact (((continuous_const.mul weight_smooth.continuous).mul hu.continuous).mul hv.continuous).integrable_of_hasCompactSupport
      weight_compact.mul_left.mul_right.mul_right
  simp_rw [show ∀ x, k^2*weight x*v x*u x=k^2*weight x*u x*v x from fun _ ↦ by ring] at eq
  rw [integral_sub hi (integrable_test μ hu hv.continuous),integral_sub hi (integrable_test μ hv hu.continuous)] at eq
  calc
    _ = ∫ x, u x*fderiv ℝ weight x (grad v x)-v x*fderiv ℝ weight x (grad u x) ∂μ := by
      apply integral_congr_ae
      filter_upwards with x
      simp only [fderiv_weight]
      ring
    _ = _ := by rw [integral_sub (integrable_test μ hv hu.continuous) (integrable_test μ hu hv.continuous)]; linarith

end Schiffer.Forward
