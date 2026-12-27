import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Normed.Module.FiniteDimension
import Mathlib.LinearAlgebra.Isomorphisms

open Set

namespace Schiffer.Projective

/-- An infinite-dimensional family of limiting observations `(z, 0)` rules out a uniform
observation bound on the common kernel of finitely many linear constraints. -/
theorem finite_constraint_localization {H A B W : Type*}
    [NormedAddCommGroup H] [NormedSpace ℂ H] [NormedAddCommGroup A] [NormedSpace ℂ A]
    [NormedAddCommGroup B] [NormedSpace ℂ B] [AddCommGroup W] [Module ℂ W]
    [FiniteDimensional ℂ W] (T : H →L[ℂ] A) (S : H →L[ℂ] B) (L : H →ₗ[ℂ] W)
    (Z : Submodule ℂ A) (hZ : ¬ FiniteDimensional ℂ Z)
    (happrox : ∀ z ∈ Z, (z, (0 : B)) ∈ closure (Set.range fun g => (T g, S g)))
    (C : ℝ) : ∃ g, L g = 0 ∧ C * ‖S g‖ < ‖T g‖ := by
  classical
  by_contra! hbound
  let P := T.toLinearMap.prod S.toLinearMap
  let V := (LinearMap.ker L).map P
  let N := V.topologicalClosure
  letI : IsClosed (N : Set (A × B)) := V.isClosed_topologicalClosure
  have hN : ∀ x ∈ N, ‖x.1‖ ≤ C * ‖x.2‖ := by
    apply closure_minimal (t := {x : A × B | ‖x.1‖ ≤ C * ‖x.2‖})
    · rintro x ⟨g, hg, rfl⟩
      exact hbound g hg
    · exact isClosed_le continuous_fst.norm (continuous_const.mul continuous_snd.norm)
  -- In the quotient by the closed constrained observations, all observations factor through L.
  let F := N.mkQ.comp P
  have hker : LinearMap.ker L ≤ LinearMap.ker F := by
    intro g hg
    exact (Submodule.Quotient.mk_eq_zero N).mpr (V.le_topologicalClosure ⟨g, hg, rfl⟩)
  let D := (LinearMap.ker L).liftQ F hker
  letI : FiniteDimensional ℂ (H ⧸ LinearMap.ker L) :=
    FiniteDimensional.of_injective L.quotKerEquivRange.toLinearMap L.quotKerEquivRange.injective
  let R := LinearMap.range D
  have hclosed := R.closed_of_finiteDimensional.preimage N.isOpenQuotientMap_mkQ.continuous
  have hobs : closure (Set.range fun g => (T g, S g)) ⊆ N.mkQ ⁻¹' (R : Set _) := by
    apply closure_minimal _ hclosed
    rintro _ ⟨g, rfl⟩
    exact ⟨(LinearMap.ker L).mkQ g, rfl⟩
  let J := N.mkQ.comp ((LinearMap.inl ℂ A B).comp Z.subtype)
  let j : Z →ₗ[ℂ] R := J.codRestrict R fun z => hobs (happrox z z.property)
  apply hZ (FiniteDimensional.of_injective j ?_)
  apply (injective_iff_map_eq_zero j).mpr
  intro z hz
  have hmem : ((z : A), (0 : B)) ∈ N :=
    (Submodule.Quotient.mk_eq_zero N).mp (congrArg Subtype.val hz)
  have hz0 := hN _ hmem
  exact Subtype.ext (norm_eq_zero.mp (le_antisymm (by simpa using hz0) (norm_nonneg _)))

end Schiffer.Projective
