import Mathlib.Analysis.InnerProductSpace.StarOrder
import Mathlib.Analysis.SpecialFunctions.ContinuousFunctionalCalculus.Rpow.IntegralRepresentation

/-! # Square-root order and quadratic forms from operator factorization -/

open scoped InnerProductSpace

namespace Schiffer.Projective

section Algebra

variable {T : Type*} [NonUnitalCStarAlgebra T] [PartialOrder T] [StarOrderedRing T] {A B U : T}

/-- A right factor bounds the positive square root of the left Gram operator by its norm. -/
theorem sqrt_mul_star_le_of_factorization (h : A = B * U) :
    CFC.sqrt (A * star A) ≤ ‖U‖ • CFC.sqrt (B * star B) := by
  have gram : A * star A ≤ ‖U‖ ^ 2 • (B * star B) := by
    rw [h, star_mul]
    simpa only [mul_assoc, CStarRing.norm_self_mul_star, pow_two] using
      (CStarAlgebra.conjugate_le_norm_smul' (a := B) (b := U * star U))
  calc
    CFC.sqrt (A * star A) ≤ CFC.sqrt (‖U‖ ^ 2 • (B * star B)) := CFC.monotone_sqrt gram
    _ = ‖U‖ • CFC.sqrt (B * star B) := by
      apply CFC.sqrt_unique _ (smul_nonneg (norm_nonneg _) (CFC.sqrt_nonneg _))
      rw [smul_mul_assoc, mul_smul_comm, smul_smul, CFC.sqrt_mul_sqrt_self (B * star B) (mul_star_self_nonneg B), pow_two]

/-- A contractive right factor gives an unscaled square-root comparison. -/
theorem sqrt_mul_star_le_of_contraction (h : A = B * U) (hU : ‖U‖ ≤ 1) :
    CFC.sqrt (A * star A) ≤ CFC.sqrt (B * star B) := by
  simpa only [one_smul] using (sqrt_mul_star_le_of_factorization h).trans
    (smul_le_smul_of_nonneg_right hU (CFC.sqrt_nonneg _))

theorem exists_pos_sqrt_mul_star_le (h : A = B * U) :
    ∃ c : ℝ, 0 < c ∧ CFC.sqrt (A * star A) ≤ c • CFC.sqrt (B * star B) :=
  ⟨max 1 ‖U‖, lt_of_lt_of_le zero_lt_one (le_max_left _ _),
    (sqrt_mul_star_le_of_factorization h).trans
      (smul_le_smul_of_nonneg_right (le_max_right _ _) (CFC.sqrt_nonneg _))⟩

end Algebra

/-- The square-root order bound evaluated on a single Hilbert-space test vector. -/
theorem re_inner_sqrt_mul_star_le_of_factorization {H : Type*}
    [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H] {A B U : H →L[ℂ] H}
    (h : A = B * U) (x : H) :
    (⟪x, CFC.sqrt (A * star A) x⟫_ℂ).re ≤
      ‖U‖ * (⟪x, CFC.sqrt (B * star B) x⟫_ℂ).re := by
  have pos := (ContinuousLinearMap.le_def _ _).mp (sqrt_mul_star_le_of_factorization h)
  have eval := pos.re_inner_nonneg_right x
  simpa only [ContinuousLinearMap.sub_apply, ContinuousLinearMap.smul_apply, inner_sub_right,
    inner_smul_right_eq_smul, RCLike.re_to_complex, Complex.sub_re, Complex.real_smul, Complex.re_ofReal_mul,
    sub_nonneg] using eval

end Schiffer.Projective
