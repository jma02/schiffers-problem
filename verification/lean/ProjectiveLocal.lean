import Mathlib.Analysis.Calculus.FDeriv.Analytic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.Deriv
import Mathlib.Analysis.NormedSpace.HahnBanach.SeparatingDual

open Filter Topology

namespace Schiffer.Projective

/-- An analytic curve with nonzero velocity has an analytic local parameter
defined on the ambient space near the point of the curve. -/
theorem local_graph {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
    {g : ℝ → E} {s : ℝ} (an : AnalyticAt ℝ g s) (reg : deriv g s ≠ 0) :
    ∃ h : E → ℝ, AnalyticAt ℝ h (g s) ∧ ∀ᶠ u in 𝓝 s, h (g u) = u := by
  obtain ⟨L, hL⟩ := SeparatingDual.exists_ne_zero (R := ℝ) reg
  let f : ℝ → ℝ := L ∘ g
  have af : AnalyticAt ℝ f s := (L.analyticAt _).comp an
  have df : HasStrictDerivAt f (L (deriv g s)) s :=
    L.hasStrictFDerivAt.comp_hasStrictDerivAt s an.hasStrictFDerivAt.hasStrictDerivAt
  have invertible := df.hasStrictFDerivAt_equiv hL
  let e := invertible.toOpenPartialHomeomorph f
  have ae : AnalyticAt ℝ e.symm (f s) :=
    e.analyticAt_symm' invertible.mem_toOpenPartialHomeomorph_source af
      invertible.hasFDerivAt.fderiv
  exact ⟨e.symm ∘ L, ae.comp (f := L) (L.analyticAt (g s)), invertible.eventually_left_inverse⟩

end Schiffer.Projective
