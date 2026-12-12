import Mathlib.Analysis.Complex.AbsMax
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.Tactic.Linarith

/-!
# Real boundary values and the remaining outer-wall flux

The negative Laurent projection gives a holomorphic extension to the disk.
Real boundary values force its value throughout the enclosed domain and its
boundary to equal the zeroth coefficient. The inner mean equation and the
outer-wall Green flux determine the two constants.
-/

namespace OneWave.Projection

open Set Complex MeasureTheory
open scoped ComplexConjugate NNReal ENNReal

noncomputable section

private theorem nonneg_im_of_real_boundary {U : Set ℂ} {F : ℂ → ℂ}
    (hU : Bornology.IsBounded U) (hF : DiffContOnCl ℂ F U)
    (hreal : ∀ z ∈ frontier U, (F z).im = 0) {z : ℂ} (hz : z ∈ closure U) :
    0 ≤ (F z).im := by
  let G := fun w => Complex.exp (I * F w)
  have hG : DiffContOnCl ℂ G U :=
    Complex.differentiable_exp.comp_diffContOnCl (hF.const_smul I)
  have hle : ‖G z‖ ≤ 1 := Complex.norm_le_of_forall_mem_frontier_norm_le hU hG
    (fun w hw => by simp [G, Complex.norm_exp, hreal w hw]) hz
  simpa [G, Complex.norm_exp, I_mul_re, Real.exp_le_one_iff] using hle

/-- On a bounded domain, a holomorphic function continuous up to the boundary
with real boundary values is real on the whole closure. -/
theorem im_eq_zero_on_closure {U : Set ℂ} {F : ℂ → ℂ}
    (hU : Bornology.IsBounded U) (hF : DiffContOnCl ℂ F U)
    (hreal : ∀ z ∈ frontier U, (F z).im = 0) {z : ℂ} (hz : z ∈ closure U) :
    (F z).im = 0 := by
  have hp := nonneg_im_of_real_boundary hU hF hreal hz
  have hn := nonneg_im_of_real_boundary hU hF.neg
    (fun w hw => by simp [hreal w hw]) hz
  simpa using le_antisymm (neg_nonneg.mp hn) hp

/-- A holomorphic extension with real boundary values equals a real constant
on the closure of the connected open set, including the physical wall. -/
theorem exists_real_constant_on_closure {U : Set ℂ} {F : ℂ → ℂ}
    (hU : Bornology.IsBounded U) (ho : IsOpen U) (hc : IsConnected U)
    (hF : DiffContOnCl ℂ F U) (hreal : ∀ z ∈ frontier U, (F z).im = 0) :
    ∃ c : ℝ, ∀ z ∈ closure U, F z = (c : ℂ) := by
  obtain ⟨a, ha⟩ := hc.nonempty
  have him := fun z (hz : z ∈ closure U) => im_eq_zero_on_closure hU hF hreal hz
  let G := fun z => Complex.exp (-((F z - F a) ^ 2))
  have hG : DiffContOnCl ℂ G U :=
    ⟨((hF.differentiableOn.sub_const (F a)).pow 2).neg.cexp,
     ((hF.continuousOn.sub continuousOn_const).pow 2).neg.cexp⟩
  have hGa : G a = 1 := by simp [G]
  have hnorm (z : ℂ) (hz : z ∈ closure U) :
      ‖G z‖ = Real.exp (-((F z).re - (F a).re) ^ 2) := by
    simp [G, Complex.norm_exp, pow_two, Complex.mul_re, him z hz, him a (subset_closure ha)]
  have hmax : IsMaxOn (norm ∘ G) U a := by
    apply isMaxOn_iff.mpr
    intro z hz
    simpa only [Function.comp_apply, hGa, norm_one, hnorm z (subset_closure hz),
      Real.exp_le_one_iff, neg_nonpos] using sq_nonneg ((F z).re - (F a).re)
  have heq := Complex.eqOn_closure_of_isPreconnected_of_isMaxOn_norm
    hc.isPreconnected ho hG ha hmax
  refine ⟨(F a).re, fun z hz => Complex.ext ?_ ?_⟩
  · have hg : G z = 1 := (heq hz).trans hGa
    have hsq := hnorm z hz
    rw [hg, norm_one, eq_comm, Real.exp_eq_one_iff] at hsq
    change (F z).re = (F a).re
    nlinarith [sq_nonneg ((F z).re - (F a).re)]
  · simpa using him z hz

/-- Evaluation of a Laurent coefficient sequence. -/
def laurentValue (a : ℤ → ℂ) (z : ℂ) : ℂ := ∑' m : ℤ, a m * z ^ m

private theorem laurent_eq_power_series {a : ℤ → ℂ}
    (hneg : ∀ n : ℕ, a (.negSucc n) = 0) :
    laurentValue a = FormalMultilinearSeries.ofScalarsSum (fun n : ℕ => a n) := by
  funext z
  have hs : Function.support (fun m : ℤ => a m * z ^ m) ⊆ range Int.ofNat := by
    intro m hm
    cases m with
    | ofNat n => exact ⟨n, rfl⟩
    | negSucc n => simp [Function.mem_support, hneg] at hm
  have h := Int.ofNat_injective.tsum_eq hs
  simpa [laurentValue, FormalMultilinearSeries.ofScalars_sum_eq, smul_eq_mul] using h.symm

/-- Eliminating the negative coefficients gives an analytic function throughout
the outer disk. The remaining summability condition is the positive-power
part of the annular Laurent norm. -/
theorem analytic_laurent_of_no_negative_modes {a : ℤ → ℂ} {R : ℝ≥0}
    (hneg : ∀ n : ℕ, a (.negSucc n) = 0)
    (hsum : Summable fun n : ℕ => ‖a n‖ * (R : ℝ) ^ n) :
    AnalyticOnNhd ℂ (laurentValue a) (Metric.ball 0 (R : ℝ)) := by
  rw [laurent_eq_power_series hneg]
  let p := FormalMultilinearSeries.ofScalars ℂ (fun n : ℕ => a n)
  have hR : (R : ℝ≥0∞) ≤ p.radius := p.le_radius_of_summable_norm (by
    simpa only [p, FormalMultilinearSeries.ofScalars_norm] using hsum)
  intro z hz
  rw [← Metric.emetric_ball_nnreal] at hz
  have hz' : z ∈ EMetric.ball (0 : ℂ) p.radius := EMetric.ball_subset_ball hR hz
  exact (p.hasFPowerSeriesOnBall ((zero_le _).trans_lt hz')).analyticAt_of_mem hz'

/-- For a wall enclosing the origin, the real constant forced by a vanishing
negative Laurent projection is the zeroth Laurent coefficient. -/
theorem projected_laurent_eq_constant_coefficient {a : ℤ → ℂ} {U : Set ℂ}
    {R : ℝ≥0} (ho : IsOpen U) (hc : IsConnected U) (hzero : 0 ∈ closure U)
    (hU : closure U ⊆ Metric.ball 0 (R : ℝ))
    (hneg : ∀ n : ℕ, a (.negSucc n) = 0)
    (hsum : Summable fun n : ℕ => ‖a n‖ * (R : ℝ) ^ n)
    (hreal : ∀ z ∈ frontier U, (laurentValue a z).im = 0) :
    (a 0).im = 0 ∧ ∀ z ∈ closure U, laurentValue a z = a 0 := by
  have hF := ((analytic_laurent_of_no_negative_modes hneg hsum).differentiableOn.mono
    hU).diffContOnCl
  obtain ⟨c, hconst⟩ := exists_real_constant_on_closure
    (Metric.isBounded_ball.subset (subset_closure.trans hU)) ho hc hF hreal
  have hval : laurentValue a 0 = a 0 := by
    rw [laurent_eq_power_series hneg, FormalMultilinearSeries.ofScalarsSum_zero]
    simp
  have hac : a 0 = (c : ℂ) := hval.symm.trans (hconst _ hzero)
  exact ⟨by simp [hac], fun z hz => (hconst z hz).trans hac.symm⟩

/-- The inner projection equations in the annular Laurent norm force the
whole trace to vanish, including on the wall itself. -/
theorem inner_projection_forces_zero {a : ℤ → ℂ} {U : Set ℂ}
    {r R : ℝ≥0} (hr : 0 < r) (ho : IsOpen U) (hc : IsConnected U)
    (hzero : 0 ∈ closure U) (hU : closure U ⊆ Metric.ball 0 (R : ℝ))
    (hsum : Summable fun m : ℤ => ‖a m‖ * max ((r : ℝ) ^ m) ((R : ℝ) ^ m))
    (hproj : ∀ n : ℕ, (r : ℂ) ^ (Int.negSucc n) * a (.negSucc n) = 0)
    (hmean : (a 0).re = 0)
    (hreal : ∀ z ∈ frontier U, (laurentValue a z).im = 0) :
    ∀ z ∈ closure U, laurentValue a z = 0 := by
  have hr' : (r : ℂ) ≠ 0 := by exact_mod_cast hr.ne'
  have hneg (n : ℕ) : a (.negSucc n) = 0 :=
    (mul_eq_zero.mp (hproj n)).resolve_left (zpow_ne_zero _ hr')
  have hs := hsum.comp_injective Int.ofNat_injective
  have hs' : Summable fun n : ℕ => ‖a n‖ * (R : ℝ) ^ n := by
    apply Summable.of_nonneg_of_le (fun n => by positivity) _ hs
    intro n
    simp only [Function.comp_apply, Int.ofNat_eq_natCast, zpow_natCast]
    exact mul_le_mul_of_nonneg_left (le_max_right _ _) (norm_nonneg _)
  obtain ⟨him, hconst⟩ := projected_laurent_eq_constant_coefficient ho hc hzero hU hneg hs' hreal
  exact fun z hz => (hconst z hz).trans (Complex.ext hmean him)

/-- On a measured outer wall with trace `u = i c z`, zero imaginary Green
flux and nonzero real coordinate flux force `c = 0`. Here `dn` denotes the
normal derivative of the field. -/
theorem outer_flux_forces_zero {Γ : Type*} [MeasurableSpace Γ] (μ : Measure Γ)
    (z u dn : Γ → ℂ) (c : ℝ)
    (htrace : ∀ᵐ t ∂μ, u t = I * (c : ℂ) * z t)
    (hgreen : (∫ t, conj (u t) * dn t ∂μ).im = 0)
    (hflux : (∫ t, conj (z t) * dn t ∂μ).re ≠ 0) : c = 0 := by
  have hfactor : (∫ t, conj (u t) * dn t ∂μ) =
      (-I * (c : ℂ)) * ∫ t, conj (z t) * dn t ∂μ := by
    rw [← integral_const_mul]
    apply integral_congr_ae
    filter_upwards [htrace] with t ht
    simp [ht, mul_assoc]
  rw [hfactor] at hgreen
  have hzero : -(c * (∫ t, conj (z t) * dn t ∂μ).re) = 0 := by
    simpa [Complex.mul_im, Complex.mul_re] using hgreen
  exact (mul_eq_zero.mp (neg_eq_zero.mp hzero)).resolve_right hflux


end
end OneWave.Projection
