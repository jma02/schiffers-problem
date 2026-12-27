import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.MeasureTheory.Function.Jacobian

/-! # A two-parameter family has null image in three real sensor parameters -/

open Set MeasureTheory
namespace Schiffer.Receiver

/-- The image of a planar parameter set under a differentiable map into
three real coordinates has Lebesgue measure zero. -/
theorem image_null_of_differentiableOn {U : Set (ℝ × ℝ)} {f : ℝ × ℝ → ℝ × ℝ × ℝ}
    (hf : DifferentiableOn ℝ f U) : volume (f '' U) = 0 := by
  letI : (volume : Measure (ℝ × ℝ)).IsAddHaarMeasure := Measure.prod.instIsAddHaarMeasure _ _
  letI : (volume : Measure (ℝ × ℝ × ℝ)).IsAddHaarMeasure := Measure.prod.instIsAddHaarMeasure _ _
  let S := ({0} : Set ℝ) ×ˢ U
  have null : volume S = 0 := by simp [S,Measure.volume_eq_prod]
  have hd : DifferentiableOn ℝ (f ∘ Prod.snd) S :=
    hf.comp differentiable_snd.differentiableOn (fun _ h => h.2)
  apply measure_mono_null _ (addHaar_image_eq_zero_of_differentiableOn_of_addHaar_eq_zero volume hd null)
  rintro _ ⟨x,hx,rfl⟩
  exact ⟨(0,x),⟨rfl,hx⟩,rfl⟩

/-- In particular an open two-parameter C¹ chart has null image. -/
theorem image_null {U : Set (ℝ × ℝ)} {f : ℝ × ℝ → ℝ × ℝ × ℝ}
    (_openU : IsOpen U) (smooth : ∀ x ∈ U, ContDiffAt ℝ 1 f x) :
    volume (f '' U) = 0 :=
  image_null_of_differentiableOn fun x hx => ((smooth x hx).differentiableAt le_rfl).differentiableWithinAt

end Schiffer.Receiver
