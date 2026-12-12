import FiniteStar
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# Quadratic width and vertical energy in a separating strip

Uniform Taylor bounds control the gap between graph walls at limits of
open coincidence patches. On each vertical interval, a field vanishing
at its lower endpoint satisfies a Poincaré inequality with its actual width.
-/

open Set Filter Topology Metric MeasureTheory
open scoped NNReal Interval Real

noncomputable section

namespace Schiffer.FiniteList

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- All nearby coincidence-patch limits can serve as centers of the same
quadratic bound for the width of the strip separating the graphs. -/
theorem quadratic_graph_gap {Ω : Set E} (ho : IsOpen Ω) {f g : E → ℝ}
    (hf : ContDiffOn ℝ 2 f Ω) (hg : ContDiffOn ℝ 2 g Ω) {q : E} (hq : q ∈ Ω) :
    ∃ ρ > 0, ∃ C > 0, ball q ρ ⊆ Ω ∧
      ∀ p ∈ ball q ρ ∩ closure (interior {y | f y = g y}), ∀ y ∈ ball q ρ,
        |f y - g y| ≤ C * ‖y-p‖^2 := by
  let d := fun y ↦ f y - g y
  let S := interior {y | f y = g y}
  have hd : ContDiffOn ℝ 2 d Ω := hf.sub hg
  have hdq := (hd q hq).contDiffAt (ho.mem_nhds hq)
  have hd₁ := hdq.fderiv_right (by decide : (1 : WithTop ℕ∞)+1 ≤ 2)
  obtain ⟨M,V,hV,hM⟩ := hd₁.exists_lipschitzOnWith
  obtain ⟨ρ,hρ,hU⟩ := Metric.mem_nhds_iff.mp (inter_mem hV (ho.mem_nhds hq))
  have hΩ : ball q ρ ⊆ Ω := fun x hx ↦ (hU hx).2
  refine ⟨ρ,hρ,(M:ℝ)+1,by positivity,hΩ,?_⟩
  rintro p ⟨hp,hpS⟩ y hy
  haveI : (𝓝[S] p).NeBot := mem_closure_iff_clusterPt.mp hpS
  have he (x : E) (hx : x ∈ S) : d =ᶠ[𝓝 x] (fun _ ↦ 0) := by
    filter_upwards [mem_interior_iff_mem_nhds.mp hx] with z hz
    exact sub_eq_zero.mpr hz
  have hdp : d p = 0 := tendsto_nhds_unique_of_eventuallyEq
    ((hd p (hΩ hp)).continuousWithinAt.continuousAt (ho.mem_nhds (hΩ hp))).continuousWithinAt
    tendsto_const_nhds (by filter_upwards [self_mem_nhdsWithin] with x hx using (he x hx).eq_of_nhds)
  have hD : fderiv ℝ d p = 0 := tendsto_nhds_unique_of_eventuallyEq
    ((hd.continuousOn_fderiv_of_isOpen ho (by decide)).continuousAt
      (ho.mem_nhds (hΩ hp))).continuousWithinAt tendsto_const_nhds (by
        filter_upwards [self_mem_nhdsWithin] with x hx
        simpa using (he x hx).fderiv_eq (𝕜 := ℝ))
  have ht := quadratic_taylor (convex_ball q ρ)
    (fun x hx ↦ ((hd x (hΩ hx)).contDiffAt (ho.mem_nhds (hΩ hx))).differentiableAt (by decide))
    (hM.mono (fun _ hx ↦ (hU hx).1)) hp hy
  rw [hdp,hD] at ht
  simp only [ContinuousLinearMap.zero_apply,sub_zero] at ht
  exact ht.trans (mul_le_mul_of_nonneg_right (by linarith) (sq_nonneg _))

/-- The Dirichlet Poincaré estimate along one vertical slice requires
differentiability only in its interior. -/
theorem vertical_strip_poincare {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    [CompleteSpace F] {a b : ℝ} (hab : a ≤ b) {u v : ℝ → F}
    (hc : ContinuousOn u (Icc a b)) (hu : u a = 0)
    (hd : ∀ t ∈ Ioo a b, HasDerivAt u (v t) t)
    (hv : IntervalIntegrable v volume a b)
    (hv₂ : IntervalIntegrable (fun t ↦ ‖v t‖^2) volume a b) :
    (∫ t in a..b, ‖u t‖^2) ≤ (b-a)^2 * ∫ t in a..b, ‖v t‖^2 := by
  rcases hab.eq_or_lt with rfl | hab'
  · simp
  let L := b-a
  have hL : 0 < L := sub_pos.mpr hab'
  let I := ∫ t in a..b, ‖v t‖
  let J := ∫ t in a..b, ‖v t‖^2
  have hpoint (t : ℝ) (ht : t ∈ Icc a b) : ‖u t‖ ≤ I := by
    have hsub : Icc a t ⊆ Icc a b := Icc_subset_Icc_right ht.2
    have hvt : IntervalIntegrable v volume a t := hv.mono_set (by
      simpa only [uIcc_of_le ht.1,uIcc_of_le hab] using hsub)
    have he := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le ht.1 (hc.mono hsub)
      (fun x hx ↦ hd _ ⟨hx.1,hx.2.trans_le ht.2⟩) hvt
    rw [hu,sub_zero] at he
    rw [← he]
    exact (intervalIntegral.norm_integral_le_integral_norm ht.1).trans
      (intervalIntegral.integral_mono_interval le_rfl ht.1 ht.2
        (Eventually.of_forall fun x ↦ norm_nonneg (v x)) hv.norm)
  have hsq : I^2 ≤ L*J := by
    have h := intervalIntegral.integral_mono_on hab
      (hv.norm.const_mul (2*I*L)) ((hv₂.const_mul (L^2)).add (intervalIntegrable_const (c := I^2)))
      (fun t _ ↦ show 2*I*L*‖v t‖ ≤ L^2*‖v t‖^2 + I^2 by nlinarith only [sq_nonneg (L*‖v t‖-I)])
    rw [intervalIntegral.integral_add (hv₂.const_mul (L^2)) intervalIntegrable_const,
      intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const,smul_eq_mul] at h
    change 2 * I * L * I ≤ L^2*J + L*I^2 at h
    apply (mul_le_mul_iff_right₀ hL).mp
    nlinarith only [h]
  have hc₂ : ContinuousOn (fun t ↦ ‖u t‖^2) (uIcc a b) := by
    rw [uIcc_of_le hab]
    exact hc.norm.pow 2
  have h := intervalIntegral.integral_mono_on hab
    (hc₂.intervalIntegrable (μ := volume))
    (intervalIntegrable_const (c := I^2)) (fun t ht ↦ pow_le_pow_left₀ (norm_nonneg _) (hpoint t ht) 2)
  rw [intervalIntegral.integral_const,smul_eq_mul] at h
  calc
    _ ≤ L * I^2 := h
    _ ≤ L * (L*J) := mul_le_mul_of_nonneg_left hsq hL.le
    _ = _ := by change L*(L*J) = L^2*J; ring

end Schiffer.FiniteList
