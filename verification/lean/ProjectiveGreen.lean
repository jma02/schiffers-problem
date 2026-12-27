import ProjectiveEnergy
import ProjectiveSpectral
import ProjectiveFlux

/-! # The single-obstacle flux and energy hypotheses

Only the real part has a compact defect. The imaginary part is set by
the flux of the scattered field. These imply the modulus estimates on
subspaces of finite codimension, even when the operator has a kernel.
-/

open scoped InnerProductSpace ComplexStarModule
noncomputable section

namespace Schiffer.Projective

variable {H Y Z : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    [NormedAddCommGroup Y] [NormedSpace ℂ Y] [NormedAddCommGroup Z] [InnerProductSpace ℂ Z]
    {A : H →L[ℂ] H} {V : H →L[ℂ] Y} {K : Y →L[ℂ] Z} {γ : ℝ}

structure Green (A : H →L[ℂ] H) (V : H →L[ℂ] Y) (K : Y →L[ℂ] Z) (γ : ℝ) : Prop where
  positive : 0 < γ
  compact : IsCompactOperator A
  flux : ∀ x, (⟪x,A x⟫_ℂ).im = -γ * ‖A x‖^2
  defect : IsCompactOperator K
  lower : ∃ c : ℝ, 0 < c ∧ ∀ g, ‖V g‖^2 - c * ‖K (V g)‖^2 ≤ (⟪g,A g⟫_ℂ).re
  upper : ∃ d : ℝ, 0 < d ∧ ∀ g, (⟪g,A g⟫_ℂ).re + γ * ‖A g‖^2 ≤ d * ‖V g‖^2

theorem Green.comparison (h : Green A V K γ) :
    Below (fun g => ‖V g‖^2) (modulusForm A) ∧
    Below (modulusForm A) (fun g => ‖V g‖^2) := by
  haveI := isStarNormal_of_flux A h.positive h.compact h.flux
  obtain ⟨c,pc,low⟩ := h.lower
  obtain ⟨d,pd,high⟩ := h.upper
  refine energy_comparison V K h.defect (ℜ A).property (fun x => γ * ‖A x‖^2) pc pd
    (fun x => (low x).trans_eq (inner_realPart_imaginaryPart A x).1)
    ?_ ?_ (modulusForm_le_realPart_add_energy h.positive.le h.flux)
  · intro x
    rw [← (inner_realPart_imaginaryPart A x).1]
    exact high x
  · intro x
    rw [← (inner_realPart_imaginaryPart A x).1]
    exact re_inner_le_modulusForm A x

end Schiffer.Projective
