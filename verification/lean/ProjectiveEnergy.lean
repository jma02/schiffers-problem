import ProjectiveInclusion
import ProjectiveForm
import ProjectiveNegative
import ProjectiveCompactLoss

/-! # Absorbing the compact defect and negative spectrum

We may lose finitely many linear constraints when passing from the
real part to the modulus. No inverse estimate is used on the nullspace
of a resonant far-field operator.
-/

open scoped InnerProductSpace
noncomputable section

namespace Schiffer.Projective

variable {H Y Z : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    [NormedAddCommGroup Y] [NormedSpace ℂ Y]
    [NormedAddCommGroup Z] [InnerProductSpace ℂ Z]

/-- A real-part energy comparison with a compact error suffices.
In the application R is the self-adjoint real part of the normalized
far-field operator A. -/
theorem energy_comparison (V : H →L[ℂ] Y) (K : Y →L[ℂ] Z)
    (compact : IsCompactOperator K) {R A : H →L[ℂ] H} (sa : IsSelfAdjoint R)
    (loss : H → ℝ) {c d : ℝ} (pc : 0 < c) (pd : 0 < d)
    (lower : ∀ g, ‖V g‖^2 - c * ‖K (V g)‖^2 ≤ (⟪g,R g⟫_ℂ).re)
    (upper : ∀ g, (⟪g,R g⟫_ℂ).re + loss g ≤ d * ‖V g‖^2)
    (lo : ∀ g, (⟪g,R g⟫_ℂ).re ≤ modulusForm A g)
    (hi : ∀ g, modulusForm A g ≤ modulusForm R g + loss g) :
    Below (fun g => ‖V g‖^2) (modulusForm A) ∧
    Below (modulusForm A) (fun g => ‖V g‖^2) := by
  obtain ⟨m,L,pos⟩ := absorb_compact_loss V K compact (fun g => (⟪g,R g⟫_ℂ).re) pc lower
  have nonneg (g : H) (z : L g = 0) : 0 ≤ (⟪g,R g⟫_ℂ).re := by
    linarith [sq_nonneg ‖V g‖,pos g z]
  obtain ⟨n,M,agree⟩ := exists_constraints_modulus_form_eq sa ⟨m,L,nonneg⟩
  constructor
  · exact ⟨m,L,2,by norm_num,fun g hg =>
      (pos g hg).trans (mul_le_mul_of_nonneg_left (lo g) zero_le_two)⟩
  · refine ⟨n,M,d,pd,?_⟩
    intro g hg
    have eq : modulusForm R g = (⟪g,R g⟫_ℂ).re := agree g hg
    exact (hi g).trans (by rw [eq]; exact upper g)

end Schiffer.Projective
