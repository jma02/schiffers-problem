import ProjectiveFinite
import Mathlib.Analysis.Calculus.MeanValue

/-! # Lipschitz coordinates on an immersed analytic curve -/

open Filter Set Topology
open scoped NNReal
noncomputable section

namespace Schiffer.Projective
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
  {f : ℝ → E}

/-- Only the compact interval of parameter representatives is needed. -/
theorem curve_lipschitz (an : ∀ t, AnalyticAt ℝ f t) {a b : ℝ} (le : a ≤ b) :
    ∃ C : ℝ≥0, LipschitzOnWith C f (Icc a b) := by
  have diff : ContDiff ℝ 1 f := contDiff_iff_contDiffAt.mpr fun x => (an x).contDiffAt
  obtain ⟨x,_,bound⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr le)
    (diff.continuous_deriv le_rfl).nnnorm.continuousOn
  exact ⟨‖deriv f x‖₊, (convex_Icc a b).lipschitzOnWith_of_nnnorm_deriv_le
    (fun y _ => (an y).differentiableAt) (fun _ h => bound h)⟩

theorem curve_inverse (an : ∀ t, AnalyticAt ℝ f t) (reg : ∀ t, deriv f t ≠ 0) (t : ℝ) :
    ∃ V ∈ 𝓝 t, ∃ (h : E → ℝ) (L : ℝ≥0), LipschitzOnWith L h (f '' V) ∧
      ∀ a ∈ V, h (f a) = a := by
  obtain ⟨h,ah,inv⟩ := local_graph (an t) (reg t)
  obtain ⟨L,S,hs,lip⟩ := ah.hasStrictFDerivAt.exists_lipschitzOnWith
  let V := {a : ℝ | h (f a) = a} ∩ f ⁻¹' S
  refine ⟨V,inter_mem inv ((an t).continuousAt.preimage_mem_nhds hs),h,L,lip.mono ?_,
    fun _ ha => ha.1⟩
  rintro _ ⟨a,ha,rfl⟩
  exact ha.2

end Schiffer.Projective
