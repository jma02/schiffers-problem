import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.FDeriv.Add
import Mathlib.Analysis.Calculus.FDeriv.Prod
import Mathlib.Analysis.Normed.Module.FiniteDimension
import Mathlib.Analysis.Normed.Operator.Banach
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

open Set Filter
open scoped Topology

namespace Schiffer.Receiver

/-- Two curves whose only intersection has independent tangents separate at least linearly
in the larger of their parameter distances to that intersection. -/
theorem cross_bound {f g : ℝ → ℝ × ℝ × ℝ} {u v : ℝ × ℝ × ℝ}
    (hf : Continuous f) (hg : Continuous g) (base : f 0 = g 0)
    (separate : ∀ t ∈ Icc (-Real.pi) Real.pi, ∀ s ∈ Icc (-Real.pi) Real.pi,
      f t = g s → t = 0 ∧ s = 0)
    (df : HasDerivAt f u 0) (dg : HasDerivAt g v 0)
    (indep : ∀ a b : ℝ, a • u = b • v → a = 0 ∧ b = 0) :
    ∃ c : ℝ, 0 < c ∧ ∀ t ∈ Icc (-Real.pi) Real.pi, ∀ s ∈ Icc (-Real.pi) Real.pi,
      c * max |t| |s| ≤ ‖f t - g s‖ := by
  let H (p : ℝ × ℝ) := f p.1 - g p.2
  let D := (ContinuousLinearMap.fst ℝ ℝ ℝ).smulRight u -
    (ContinuousLinearMap.snd ℝ ℝ ℝ).smulRight v
  have ft : HasFDerivAt (fun p : ℝ × ℝ => f p.1)
      ((ContinuousLinearMap.fst ℝ ℝ ℝ).smulRight u) 0 :=
    df.hasFDerivAt.comp (f := @Prod.fst ℝ ℝ) (0 : ℝ × ℝ) (hasFDerivAt_fst (p := (0 : ℝ × ℝ)))
  have gs : HasFDerivAt (fun p : ℝ × ℝ => g p.2)
      ((ContinuousLinearMap.snd ℝ ℝ ℝ).smulRight v) 0 :=
    dg.hasFDerivAt.comp (f := @Prod.snd ℝ ℝ) (0 : ℝ × ℝ) (hasFDerivAt_snd (p := (0 : ℝ × ℝ)))
  have hD : HasFDerivAt H D 0 := ft.sub gs
  have inj : Function.Injective D := by
    apply (LinearMap.ker_eq_bot (f := D.toLinearMap)).mp
    apply LinearMap.ker_eq_bot'.mpr
    intro p hp
    change p.1 • u - p.2 • v = 0 at hp
    obtain ⟨ht, hs⟩ := indep _ _ (sub_eq_zero.mp hp)
    exact Prod.ext ht hs
  obtain ⟨K, hK⟩ := D.antilipschitz_of_injective_of_isClosed_range inj
    (LinearMap.range D.toLinearMap).closed_of_finiteDimensional
  obtain ⟨A, hA, bound⟩ := (hD.isBigO_sub_rev hK).exists_pos
  have hzero : H 0 = 0 := sub_eq_zero.mpr base
  have near : ∀ᶠ p in 𝓝 (0 : ℝ × ℝ), ‖p‖ ≤ A * ‖H p‖ := by
    simpa only [sub_zero, hzero] using bound.bound
  obtain ⟨δ, hδ, hball⟩ := Metric.mem_nhds_iff.mp near
  let I := Icc (-Real.pi) Real.pi
  let S := I ×ˢ I \ Metric.ball (0 : ℝ × ℝ) δ
  have comp : IsCompact S := (isCompact_Icc.prod isCompact_Icc).diff Metric.isOpen_ball
  have cont : Continuous (fun p => ‖H p‖) :=
    ((hf.comp continuous_fst).sub (hg.comp continuous_snd)).norm
  have pos : ∀ p ∈ S, 0 < ‖H p‖ := by
    intro p hp
    apply norm_pos_iff.mpr
    intro hzero'
    obtain ⟨ht, hs⟩ := separate _ hp.1.1 _ hp.1.2 (sub_eq_zero.mp hzero')
    exact hp.2 ((Prod.ext ht hs : p = 0) ▸ Metric.mem_ball_self hδ)
  obtain ⟨m, hm, hmin⟩ := comp.exists_forall_le' cont.continuousOn pos
  refine ⟨min A⁻¹ (m / Real.pi), lt_min (inv_pos.mpr hA) (div_pos hm Real.pi_pos), ?_⟩
  intro t ht s hs
  change min A⁻¹ (m / Real.pi) * ‖(t, s)‖ ≤ ‖H (t, s)‖
  by_cases h : (t, s) ∈ Metric.ball (0 : ℝ × ℝ) δ
  · exact (mul_le_mul_of_nonneg_right (min_le_left _ _) (norm_nonneg _)).trans
      ((inv_mul_le_iff₀ hA).mpr (hball h))
  · have hπ : ‖(t, s)‖ ≤ Real.pi := max_le (abs_le.mpr ht) (abs_le.mpr hs)
    calc
      min A⁻¹ (m / Real.pi) * ‖(t, s)‖ ≤ (m / Real.pi) * Real.pi :=
        mul_le_mul (min_le_right _ _) hπ (norm_nonneg _) (div_nonneg hm.le Real.pi_pos.le)
      _ = m := div_mul_cancel₀ _ Real.pi_ne_zero
      _ ≤ ‖H (t, s)‖ := hmin _ ⟨⟨ht, hs⟩, h⟩

end Schiffer.Receiver
