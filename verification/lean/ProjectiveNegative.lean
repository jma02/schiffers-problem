import Mathlib.Analysis.InnerProductSpace.StarOrder
import Mathlib.Analysis.SpecialFunctions.ContinuousFunctionalCalculus.Rpow.Basic

/-! # Finite linear constraints for the modulus of a self-adjoint operator -/

open scoped InnerProductSpace

namespace Schiffer.Projective

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]

/-- The modulus of a self-adjoint operator is the sum of its positive and negative parts. -/
theorem sqrt_gram_eq_posPart_add_negPart {R : H →L[ℂ] H} (hR : IsSelfAdjoint R) :
    CFC.sqrt (R * star R) = R⁺ + R⁻ := by
  let P := R⁺
  let N := R⁻
  have split : P - N = R := CFC.posPart_sub_negPart R hR
  have pn : P * N = 0 := CFC.posPart_mul_negPart R
  have np : N * P = 0 := CFC.negPart_mul_posPart R
  apply CFC.sqrt_unique _ (add_nonneg (CFC.posPart_nonneg R) (CFC.negPart_nonneg R))
  change (P + N) * (P + N) = R * star R
  rw [hR.star_eq, ← split]
  simp [add_mul, mul_add, sub_mul, mul_sub, pn, np]

/-- Composing the original constraints with the negative part gives constraints of the same
number on whose common kernel the modulus agrees with the original operator. -/
theorem exists_constraints_sqrt_gram_eq {R : H →L[ℂ] H} (hR : IsSelfAdjoint R)
    {m : ℕ} (L : H →ₗ[ℂ] (Fin m → ℂ))
    (nonneg : ∀ x, L x = 0 → 0 ≤ (⟪x, R x⟫_ℂ).re) :
    ∃ K : H →ₗ[ℂ] (Fin m → ℂ), ∀ x, K x = 0 → CFC.sqrt (R * star R) x = R x := by
  let P := R⁺
  let N := R⁻
  let S := CFC.sqrt N
  have npos : 0 ≤ N := CFC.negPart_nonneg R
  have nsa : IsSelfAdjoint N := npos.isSelfAdjoint
  have ssa : IsSelfAdjoint S := (CFC.sqrt_nonneg N).isSelfAdjoint
  have sq : S * S = N := CFC.sqrt_mul_sqrt_self N npos
  have pn : P * N = 0 := CFC.posPart_mul_negPart R
  have split : P - N = R := CFC.posPart_sub_negPart R hR
  refine ⟨L.comp N.toLinearMap, ?_⟩
  intro x hx
  let y := N x
  have hy : 0 ≤ (⟪y, R y⟫_ℂ).re := nonneg y hx
  have py : P y = 0 := DFunLike.congr_fun pn x
  have ry : R y = -(N y) := by
    rw [← split, ContinuousLinearMap.sub_apply, py, zero_sub]
  have energy : ‖S y‖ ^ 2 = (⟪y, N y⟫_ℂ).re := by
    have h := S.apply_norm_sq_eq_inner_adjoint_right y
    rw [ssa.adjoint_eq] at h
    exact h.trans (by rw [← sq]; rfl)
  rw [ry, inner_neg_right, Complex.neg_re, ← energy] at hy
  have sy : S y = 0 := norm_eq_zero.mp (by nlinarith [norm_nonneg (S y)])
  have ny : N y = 0 := by
    rw [← sq, ContinuousLinearMap.mul_apply, sy, map_zero]
  have yy : ⟪y, y⟫_ℂ = 0 := calc
    ⟪y, y⟫_ℂ = ⟪x, N y⟫_ℂ := (ContinuousLinearMap.isSelfAdjoint_iff_isSymmetric.mp nsa) x y
    _ = 0 := by rw [ny, inner_zero_right]
  have nx : N x = 0 := inner_self_eq_zero.mp yy
  rw [sqrt_gram_eq_posPart_add_negPart hR]
  change (P + N) x = R x
  rw [← split, ContinuousLinearMap.add_apply, ContinuousLinearMap.sub_apply, nx, add_zero, sub_zero]

/-- Finite-codimensional nonnegativity gives equality of the two quadratic forms
on a finite-codimensional subspace. -/
theorem exists_constraints_modulus_form_eq {R : H →L[ℂ] H} (hR : IsSelfAdjoint R)
    (h : ∃ (m : ℕ) (L : H →ₗ[ℂ] (Fin m → ℂ)),
      ∀ x, L x = 0 → 0 ≤ (⟪x, R x⟫_ℂ).re) :
    ∃ (m : ℕ) (K : H →ₗ[ℂ] (Fin m → ℂ)), ∀ x, K x = 0 →
      (⟪x, CFC.sqrt (R * star R) x⟫_ℂ).re = (⟪x, R x⟫_ℂ).re := by
  obtain ⟨m, L, nonneg⟩ := h
  obtain ⟨K, hK⟩ := exists_constraints_sqrt_gram_eq hR L nonneg
  exact ⟨m, K, fun x hx ↦ by rw [hK x hx]⟩

end Schiffer.Projective
