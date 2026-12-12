import FiniteWeakEnergy
import Mathlib.MeasureTheory.Integral.Prod

/-! # Translation control for Dirichlet fields with bounded support -/

noncomputable section
open Set Metric Filter MeasureTheory InnerProductSpace
open scoped Topology RealInnerProductSpace

namespace Schiffer.Rank

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]
open WeakEnergy

/-- The classical Dirichlet identity holds for compactly supported fields on
arbitrary open sets, including sets with singular boundaries. -/
theorem global_energy {k : ℝ} {U : Set E} {u : E → ℝ} (hu : Field k U u)
    (hc : HasCompactSupport u) : Integrable (fun x => ‖grad u x‖^2) μ ∧
    (∫ x, ‖grad u x‖^2 ∂μ) = k^2 * ∫ x, u x^2 ∂μ := by
  obtain ⟨R,hR⟩ := (isBounded_iff_subset_closedBall (0:E)).mp hc.isBounded
  let η : ContDiffBump (0:E) := ⟨|R|+1,|R|+2,by positivity,by linarith⟩
  have hη {x : E} (hx : u x ≠ 0) : (η : E → ℝ) =ᶠ[𝓝 x] 1 :=
    η.eventuallyEq_one_of_mem_ball ((hR (subset_closure hx)).trans_lt (by
      change R < |R|+1
      linarith [le_abs_self R]))
  have he (x : E) : η x * ‖grad u x‖^2 = ‖grad u x‖^2 := by
    by_cases hx : u x = 0
    · simp [grad,hx]
    · simp [(hη hx).self_of_nhds]
  have hii (x : E) : η x^2 * ‖grad u x‖^2 = ‖grad u x‖^2 := by
    by_cases hx : u x = 0
    · simp [grad,hx]
    · simp [(hη hx).self_of_nhds]
  have hr (x : E) : k^2*η x*u x^2 - u x*fderiv ℝ (η : E → ℝ) x (grad u x) = k^2*u x^2 := by
    by_cases hx : u x = 0
    · simp [hx]
    · simp [(hη hx).self_of_nhds,(hη hx).fderiv_eq]
  constructor
  · simpa only [hii] using (caccioppoli μ hu η.contDiff η.hasCompactSupport).1
  · simpa only [he,hr,integral_const_mul] using weighted_energy μ hu η.contDiff η.hasCompactSupport

private theorem unit_jensen {f : ℝ → ℝ} (hf : Continuous f) :
    (∫ t in (0:ℝ)..1, f t)^2 ≤ ∫ t in (0:ℝ)..1, (f t)^2 := by
  let m := ∫ t in (0:ℝ)..1, f t
  have H := intervalIntegral.integral_mono_on (μ := volume) (a := (0:ℝ)) (b := 1) (by norm_num)
    ((hf.intervalIntegrable 0 1).const_mul (2*m))
    (((hf.pow 2).intervalIntegrable 0 1).add (intervalIntegrable_const (c := m^2)))
    (fun t _ => show 2*m*f t ≤ f t^2+m^2 by nlinarith only [sq_nonneg (f t-m)])
  rw [intervalIntegral.integral_add (f := fun t => f t^2) ((hf.pow 2).intervalIntegrable 0 1) intervalIntegrable_const,
    intervalIntegral.integral_const_mul,intervalIntegral.integral_const] at H
  change _ ≤ _ + (1-0)*m^2 at H
  change m^2 ≤ _
  change 2*m*m ≤ _ at H
  linarith

private theorem smooth_translation {f : E → ℝ} (hf : ContDiff ℝ 1 f) (hc : HasCompactSupport f)
    (z : E) : (∫ x, (f (x+z)-f x)^2 ∂μ) ≤ ‖z‖^2 * ∫ x, ‖fderiv ℝ f x‖^2 ∂μ := by
  let G := fun x => ‖fderiv ℝ f x‖^2
  have hGc : Continuous G := (hf.continuous_fderiv le_rfl).norm.pow 2
  have hG : Integrable G μ := hGc.integrable_of_hasCompactSupport (by
    simpa only [G,sq] using (hc.fderiv ℝ).norm.mul_right (f' := fun x => ‖fderiv ℝ f x‖))
  let H := fun t : ℝ => fun x : E => G (x+t • z)
  let ν : Measure ℝ := volume.restrict (uIoc 0 1)
  have hfinite : IsFiniteMeasure ν := by
    dsimp [ν]
    rw [uIoc_of_le (by norm_num : (0:ℝ) ≤ 1)]
    infer_instance
  letI := hfinite
  have hH : Integrable (Function.uncurry H) (ν.prod μ) := by
    apply (integrable_prod_iff (hGc.comp (continuous_snd.add (continuous_fst.smul continuous_const))).aestronglyMeasurable).mpr
    constructor
    · exact ae_of_all _ fun t => ((measurePreserving_add_right μ (t • z)).integrable_comp hG.aestronglyMeasurable).mpr hG
    · change Integrable (fun t : ℝ => ∫ x, ‖G (x+t • z)‖ ∂μ) ν
      simp_rw [integral_add_right_eq_self (fun x => ‖G x‖)]
      exact integrable_const _
  have hp (x : E) : (f (x+z)-f x)^2 ≤ ‖z‖^2 * ∫ t in (0:ℝ)..1, H t x := by
    let d := fun t : ℝ => fderiv ℝ f (x+t • z) z
    have hd : Continuous d := ((hf.continuous_fderiv le_rfl).comp (continuous_const.add (continuous_id.smul continuous_const))).clm_apply continuous_const
    have hs : ∫ t in (0:ℝ)..1, d t = f (x+z)-f x := by
      have path t : HasDerivAt (fun t : ℝ => x + t • z) z t := by
        simpa using ((hasDerivAt_id' t).smul_const z).const_add x
      simpa only [Function.comp_apply,one_smul,zero_smul,add_zero] using
        intervalIntegral.integral_eq_sub_of_hasDerivAt (a:=0) (b:=1)
          (fun t _ => (hf.differentiable le_rfl _).hasFDerivAt.comp_hasDerivAt t (path t)) (hd.intervalIntegrable 0 1)
    rw [← hs, ← intervalIntegral.integral_const_mul]
    apply (unit_jensen hd).trans
    apply intervalIntegral.integral_mono_on (by norm_num) ((hd.pow 2).intervalIntegrable 0 1)
      ((continuous_const.mul (hGc.comp (continuous_const.add (continuous_id.smul continuous_const)))).intervalIntegrable 0 1)
    intro t _
    have ht := (fderiv ℝ f (x+t • z)).le_opNorm z
    rw [Real.norm_eq_abs] at ht
    simpa only [d,H,G,mul_pow,sq_abs,mul_comm] using pow_le_pow_left₀ (abs_nonneg _) ht 2
  have hI : Integrable (fun x => ∫ t in (0:ℝ)..1, H t x) μ := by
    simpa only [ν,uIoc_of_le (by norm_num : (0:ℝ) ≤ 1), intervalIntegral.integral_of_le (by norm_num : (0:ℝ) ≤ 1)] using
      (show Integrable (fun x => ∫ t, H t x ∂ν) μ from hH.integral_prod_right)
  have hi := integral_mono_of_nonneg (ae_of_all μ (fun x => sq_nonneg (f (x+z)-f x))) (hI.const_mul _) (ae_of_all _ hp)
  rw [integral_const_mul, ← intervalIntegral_integral_swap hH] at hi
  simp only [H,integral_add_right_eq_self,intervalIntegral.integral_const, sub_zero,one_smul] at hi
  exact hi

/-- Moving a zero-extended Dirichlet field by z costs at most |k|‖z‖ in
relative L² norm. This estimate is uniform in the supporting open set. -/
theorem translation {k : ℝ} {U : Set E} {u : E → ℝ} (hu : Field k U u)
    (hc : HasCompactSupport u) (z : E) :
    (∫ x, (u (x+z)-u x)^2 ∂μ) ≤ ‖z‖^2 * (k^2 * ∫ x, u x^2 ∂μ) := by
  have hs : {x |u x ≠ 0} ⊆ U := fun x hx => by by_contra h; exact hx (hu.exterior x h)
  have hi := (global_energy μ hu hc).1
  have hI : Integrable (fun x => u x^2) μ := by
    simpa only [sq] using (hu.continuous.mul hu.continuous).integrable_of_hasCompactSupport (hc.mul_right (f' := u))
  let F := fun n x => cut (level n) (u x)
  have hfc n : ContDiff ℝ 1 (F n) := (cut_comp hu.continuous ((hu.regular.of_le (by decide)).mono hs) (level_pos n)).1
  have hcs n : HasCompactSupport (F n) := HasCompactSupport.of_support_subset_isCompact hc (fun x hx =>
    subset_closure (fun h => hx (by dsimp [F]; rw [h]; exact (cut_off (level_pos n) (by simpa using level_pos n)).1)))
  have hF n x : |F n x| ≤ |u x| :=
    (cut_bounds (level_pos n) _).2.2.1.trans (mul_le_of_le_one_left (abs_nonneg _) (cut_bounds (level_pos n) _).2.1)
  have hj n : ∫ x, ‖fderiv ℝ (F n) x‖^2 ∂μ ≤ ∫ x, ‖grad u x‖^2 ∂μ := by
    apply integral_mono_of_nonneg (ae_of_all _ fun _ => sq_nonneg _) hi
    apply ae_of_all
    intro x
    change ‖fderiv ℝ (cut (level n) ∘ u) x‖^2 ≤ ‖grad u x‖^2
    rw [(cut_comp hu.continuous ((hu.regular.of_le (by decide)).mono hs) (level_pos n)).2 x]
    apply pow_le_pow_left₀ (norm_nonneg _)
    rw [norm_smul,Real.norm_of_nonneg (cut_bounds (level_pos n) _).1]
    simpa only [LinearIsometryEquiv.norm_map] using mul_le_of_le_one_left (norm_nonneg (grad u x)) (cut_bounds (level_pos n) (u x)).2.1
  have H n := (smooth_translation μ (hfc n) (hcs n) z).trans (mul_le_mul_of_nonneg_left (hj n) (sq_nonneg _))
  rw [← (global_energy μ hu hc).2]
  suffices L : Tendsto (fun n => ∫ x, (F n (x+z)-F n x)^2 ∂μ) atTop (𝓝 (∫ x, (u (x+z)-u x)^2 ∂μ)) from
    le_of_tendsto L (Eventually.of_forall H)
  apply tendsto_integral_of_dominated_convergence (fun x => 2*((u (x+z))^2+(u x)^2))
  · exact fun n => ((((hfc n).continuous.comp (continuous_id.add continuous_const)).sub (hfc n).continuous).pow 2).aestronglyMeasurable
  · exact ((((measurePreserving_add_right μ z).integrable_comp hI.aestronglyMeasurable).mpr hI).add hI).const_mul 2
  · intro n
    apply ae_of_all
    intro x
    rw [Real.norm_of_nonneg (sq_nonneg _)]
    have hj₁ := (sq_le_sq₀ (abs_nonneg _) (abs_nonneg _)).mpr (hF n (x+z))
    have hj₂ := (sq_le_sq₀ (abs_nonneg _) (abs_nonneg _)).mpr (hF n x)
    simp only [sq_abs] at hj₁ hj₂
    nlinarith only [hj₁,hj₂,sq_nonneg (F n (x+z)+F n x)]
  · exact ae_of_all _ fun x => ((tendsto_cut _).sub (tendsto_cut _)).pow 2

end Schiffer.Rank
