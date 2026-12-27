import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.Normed.Operator.Compact

/-! # Normality from the flux identity of a compact operator -/

open scoped InnerProductSpace
open Set

namespace Schiffer.Projective

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]

/-- A linear isometry with compact displacement is surjective. The orbit of each
displacement is relatively compact, so two iterates can be made arbitrarily close.
Cancelling the earlier iterate approximates the displacement by a point in the range. -/
private theorem surjective_of_compact_displacement (S : H →ₗᵢ[ℂ] H) (D : H →L[ℂ] H)
    (hd : ∀ x, D x = x - S x) (compact : IsCompactOperator D) : Function.Surjective S := by
  intro x
  have closed : IsClosed (range S) := S.isometry.isClosedEmbedding.isClosed_range
  have dx : D x ∈ range S := by
    rw [← closed.closure_eq, Metric.mem_closure_iff]
    obtain ⟨K, hK, hDK⟩ := compact.image_closedBall_subset_compact (f := D.toLinearMap) ‖x‖
    let u (n : ℕ) := (S ^ n) (D x)
    have mem (n : ℕ) : u n ∈ K := by
      apply hDK
      refine ⟨(S ^ n) x, by simp, ?_⟩
      change D ((S ^ n) x) = (S ^ n) (D x)
      rw [hd, hd, map_sub]
      exact congrArg (fun t ↦ (S ^ n) x - t)
        (DFunLike.congr_fun (Commute.self_pow S n).eq x)
    obtain ⟨_, _, φ, mono, lim⟩ := hK.tendsto_subseq mem
    intro ε hε
    obtain ⟨j, close⟩ := Metric.cauchySeq_iff.mp lim.cauchySeq ε hε
    have near := close j le_rfl (j+1) (Nat.le_succ j)
    have lt := mono (Nat.lt_succ_self j)
    obtain ⟨k, hk⟩ := Nat.exists_eq_add_of_lt lt
    refine ⟨S ((S ^ k) (D x)), ⟨_, rfl⟩, ?_⟩
    change dist ((S ^ φ j) (D x)) ((S ^ φ (j+1)) (D x)) < ε at near
    rw [hk, show φ j + k + 1 = φ j + (1 + k) by omega, pow_add, pow_add, pow_one] at near
    exact ((S ^ φ j).dist_map _ _).symm.trans_lt near
  obtain ⟨y, hy⟩ := dx
  refine ⟨x + y, ?_⟩
  rw [map_add, hy, hd, add_sub_cancel]

/-- A compact operator obeying the flux identity is normal. -/
theorem isStarNormal_of_flux (A : H →L[ℂ] H) {γ : ℝ} (hγ : 0 < γ)
    (compact : IsCompactOperator A) (flux : ∀ x, (⟪x, A x⟫_ℂ).im = -γ * ‖A x‖ ^ 2) :
    IsStarNormal A := by
  let c : ℂ := (2 * γ : ℝ) * Complex.I
  let S : H →L[ℂ] H := 1 - c • A
  have iso (x : H) : ‖S x‖ = ‖x‖ := by
    apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
    change ‖x - c • A x‖ ^ 2 = ‖x‖ ^ 2
    rw [norm_sub_sq (𝕜 := ℂ), inner_smul_right, norm_smul]
    simp [c, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hγ.le, flux x]
    ring
  let I : H →ₗᵢ[ℂ] H := ⟨S.toLinearMap, iso⟩
  have surj := surjective_of_compact_displacement I (c • A)
    (fun x ↦ by change c • A x = x - (x - c • A x); abel) (compact.smul c)
  let U := LinearIsometryEquiv.ofSurjective I surj
  have normal : IsStarNormal (U : H →L[ℂ] H) :=
    ContinuousLinearMap.isStarNormal_iff_norm_eq_adjoint.mpr fun x ↦ by
      rw [U.adjoint_eq_symm]
      exact (U.norm_map x).trans (U.symm.norm_map x).symm
  haveI : IsStarNormal S := normal
  have hc : c ≠ 0 := by simp [c, hγ.ne']
  have eq : c⁻¹ • (1 - S) = A := by simp [S, smul_smul, hc]
  exact eq ▸ (inferInstance : IsStarNormal (c⁻¹ • (1 - S)))

end Schiffer.Projective
