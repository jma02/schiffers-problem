import Mathlib.Analysis.InnerProductSpace.LinearMap
import Mathlib.Analysis.Normed.Module.RCLike.Basic
import Mathlib.Analysis.Normed.Operator.Compact

open Set Metric
open scoped InnerProductSpace

namespace Schiffer.Projective

/-- A compact error in a quadratic lower bound can be absorbed after imposing finitely
many complex-linear constraints on the incident data. -/
theorem absorb_compact_loss {H A Y : Type*}
    [NormedAddCommGroup H] [NormedSpace ℂ H] [NormedAddCommGroup A] [NormedSpace ℂ A]
    [NormedAddCommGroup Y] [InnerProductSpace ℂ Y]
    (R : H →L[ℂ] A) (K : A →L[ℂ] Y) (hK : IsCompactOperator K)
    (q : H → ℝ) {C : ℝ} (hC : 0 < C)
    (hq : ∀ g, ‖R g‖ ^ 2 - C * ‖K (R g)‖ ^ 2 ≤ q g) :
    ∃ (m : ℕ) (L : H →ₗ[ℂ] (Fin m → ℂ)), ∀ g, L g = 0 → ‖R g‖ ^ 2 ≤ 2 * q g := by
  classical
  let ε := Real.sqrt (2 * C)⁻¹
  have hε : 0 < ε := Real.sqrt_pos.mpr (by positivity)
  have hscale : (2 * C) * ε ^ 2 = 1 := by
    rw [Real.sq_sqrt (by positivity : 0 ≤ (2 * C)⁻¹), mul_inv_cancel₀ (by positivity)]
  obtain ⟨D, hD, hunit⟩ := hK.image_closedBall_subset_compact (f := K.toLinearMap) 1
  obtain ⟨net, _, hfin, hcover⟩ := hD.finite_cover_balls hε
  letI := hfin.fintype
  let e := Fintype.equivFin net
  let L : H →ₗ[ℂ] (Fin (Fintype.card net) → ℂ) := LinearMap.pi fun j =>
    (innerSL ℂ (e.symm j : Y)).toLinearMap.comp (K.comp R).toLinearMap
  refine ⟨_, L, fun g hg => ?_⟩
  have hsmall : ‖K (R g)‖ ≤ ε * ‖R g‖ := by
    by_cases hzero : R g = 0
    · simp [hzero]
    let u := (‖R g‖⁻¹ : ℂ) • R g
    have hu : u ∈ closedBall 0 1 := mem_closedBall_zero_iff.mpr (norm_smul_inv_norm hzero).le
    obtain ⟨y, hy, hnear⟩ := mem_iUnion₂.mp (hcover (hunit ⟨u, hu, rfl⟩))
    have hortho : ⟪y, K (R g)⟫_ℂ = 0 := by
      have hz := congrFun hg (e ⟨y, hy⟩)
      change ⟪(e.symm (e ⟨y, hy⟩) : Y), K (R g)⟫_ℂ = 0 at hz
      simpa using hz
    have huortho : ⟪y, K u⟫_ℂ = 0 := by simp [u, inner_smul_right, hortho]
    have hsq := norm_sub_sq (𝕜 := ℂ) y (K u)
    simp only [huortho, map_zero, mul_zero, sub_zero] at hsq
    have hdist : ‖y - K u‖ < ε := by
      simpa [Metric.mem_ball, dist_comm (K u) y, dist_eq_norm] using hnear
    have hnorm : ‖K u‖ ≤ ‖y - K u‖ := by
      apply (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
      linarith [sq_nonneg ‖y‖]
    apply (div_le_iff₀ (norm_pos_iff.mpr hzero)).mp
    simpa [u, norm_smul, div_eq_inv_mul] using hnorm.trans hdist.le
  have hscaled := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) hsmall 2)
    (show 0 ≤ 2 * C by positivity)
  rw [mul_pow, ← mul_assoc, hscale, one_mul] at hscaled
  linarith [hq g]

end Schiffer.Projective
