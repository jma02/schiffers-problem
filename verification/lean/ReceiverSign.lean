import Mathlib.Analysis.Calculus.BumpFunction.InnerProduct
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

/-! # Localizing a signed integral at a unique zero -/

open Set Metric Filter MeasureTheory
open scoped Topology
noncomputable section

namespace Schiffer.Receiver

local notation "I" => Icc (-Real.pi) Real.pi

/-- Product tests localized near zero in the range of `H` detect a nonzero
sign of `D` if the origin is the unique preimage of zero in the square. -/
theorem zero_of_test_integrals (H : ℝ × ℝ → ℝ × ℝ) (D : ℝ × ℝ → ℝ)
    (hc : Continuous H) (dc : Continuous D) (h0 : H 0 = 0)
    (unique : ∀ z ∈ I ×ˢ I, H z = 0 → z = 0)
    (tests : ∀ ρ₁ ρ₂ : ℝ → ℝ, ContDiff ℝ 1 ρ₁ → ContDiff ℝ 1 ρ₂ →
      (∫ t in I, ∫ s in I, ρ₁ (H (t,s)).1 * ρ₂ (H (t,s)).2 * D (t,s)) = 0) : D 0 = 0 := by
  by_contra hn
  have positive : 0 < D 0 * D 0 := mul_self_pos.mpr hn
  let bad := (I ×ˢ I) ∩ {z : ℝ × ℝ | D 0 * D z ≤ 0}
  have compact : IsCompact bad := (isCompact_Icc.prod isCompact_Icc).inter_right
    (isClosed_le (continuous_const.mul dc) continuous_const)
  have absent : (0 : ℝ × ℝ) ∉ H '' bad := by
    rintro ⟨z,hz,eq⟩
    exact positive.not_ge (unique z hz.1 eq ▸ hz.2)
  obtain ⟨r,hr,avoid⟩ := Metric.mem_nhds_iff.mp
    ((compact.image hc).isClosed.isOpen_compl.mem_nhds absent)
  let b : ContDiffBump (0 : ℝ) := ⟨r/2,r,half_pos hr,half_lt_self hr⟩
  let ρ (a : ℝ) := D 0 * b a
  let F (z : ℝ × ℝ) := ρ (H z).1 * b (H z).2 * D z
  have rho : ContDiff ℝ 1 ρ := contDiff_const.mul b.contDiff
  have fc : Continuous F :=
    ((rho.continuous.comp hc.fst).mul (b.continuous.comp hc.snd)).mul dc
  have atZero : F 0 ≠ 0 := by
    have one : b 0 = 1 := b.one_of_mem_closedBall (mem_closedBall_self b.rIn_pos.le)
    simpa only [F,ρ,h0,Prod.fst_zero,Prod.snd_zero,one,mul_one] using positive.ne'
  have nonneg (z : ℝ × ℝ) (hz : z ∈ I ×ˢ I) : 0 ≤ F z := by
    by_cases hx : b (H z).1 = 0
    · simp [F,ρ,hx]
    by_cases hy : b (H z).2 = 0
    · simp [F,ρ,hy]
    have inBall (a : ℝ) (h : b a ≠ 0) : a ∈ ball 0 r := b.support_eq ▸ h
    have near : H z ∈ ball ((0,0) : ℝ × ℝ) r := by
      rw [← ball_prod_same]
      exact ⟨inBall _ hx,inBall _ hy⟩
    have outside := avoid near
    have sign : 0 ≤ D 0 * D z := le_of_not_gt fun h => outside ⟨z,⟨hz,h.le⟩,rfl⟩
    dsimp [F,ρ]
    exact (by nlinarith only [mul_nonneg (mul_nonneg (b.nonneg' (H z).1) (b.nonneg' (H z).2)) sign])
  letI : (volume : Measure (ℝ × ℝ)).IsAddHaarMeasure := Measure.prod.instIsAddHaarMeasure _ _
  have fi : IntegrableOn F (I ×ˢ I) volume :=
    fc.continuousOn.integrableOn_compact (isCompact_Icc.prod isCompact_Icc)
  have point : I ∈ 𝓝 (0 : ℝ) := Icc_mem_nhds (neg_lt_zero.mpr Real.pi_pos) Real.pi_pos
  have pos : 0 < ∫ z in I ×ˢ I, F z := by
    apply (setIntegral_pos_iff_support_of_nonneg_ae
      ((ae_restrict_iff' (measurableSet_Icc.prod measurableSet_Icc)).mpr (ae_of_all _ nonneg)) fi).2
    apply Measure.measure_pos_of_mem_nhds volume (x := (0 : ℝ × ℝ))
    exact inter_mem (fc.isOpen_support.mem_nhds atZero) (prod_mem_nhds point point)
  have vanish := tests ρ b rho b.contDiff
  exact pos.ne' ((setIntegral_prod F fi).trans vanish)

end Schiffer.Receiver
