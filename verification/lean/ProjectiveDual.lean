import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Normed.Group.Quotient
import Mathlib.Analysis.NormedSpace.HahnBanach.SeparatingDual
import Mathlib.Topology.Algebra.Module.LinearMapPiProd

open Set

namespace Schiffer.Projective

/-- Trivial intersection of the two dual ranges lets each first observation be
approximated while the second observation tends to zero on the same inputs. -/
theorem closure_pair_of_dual_ranges {H Y : Type*}
    [NormedAddCommGroup H] [NormedSpace ℂ H] [NormedAddCommGroup Y] [NormedSpace ℂ Y]
    (T S : H →L[ℂ] Y)
    (hyp : ∀ L M : Y →L[ℂ] ℂ, L.comp T = M.comp S → L.comp T = 0) :
    ∀ z ∈ LinearMap.range T.toLinearMap, (z, (0 : Y)) ∈ closure (Set.range fun g => (T g, S g)) := by
  rintro _ ⟨x, rfl⟩
  let V := LinearMap.range (T.toLinearMap.prod S.toLinearMap)
  let N := V.topologicalClosure
  letI : IsClosed (N : Set (Y × Y)) := V.isClosed_topologicalClosure
  let Q : (Y × Y) →L[ℂ] ((Y × Y) ⧸ N) := ⟨N.mkQ, N.isOpenQuotientMap_mkQ.continuous⟩
  change (T x, (0 : Y)) ∈ N
  by_contra hnot
  have hne : Q (T x, 0) ≠ 0 := fun hz => hnot ((Submodule.Quotient.mk_eq_zero N).mp hz)
  obtain ⟨φ, hφ⟩ := SeparatingDual.exists_ne_zero (R := ℂ) hne
  let F := φ.comp Q
  have hzero (g : H) : F (T g, S g) = 0 := by
    have hz : Q (T g, S g) = 0 :=
      (Submodule.Quotient.mk_eq_zero N).mpr (V.le_topologicalClosure ⟨g, rfl⟩)
    exact (congrArg φ hz).trans (map_zero φ)
  let L := F.comp (ContinuousLinearMap.inl ℂ Y Y)
  let M := -(F.comp (ContinuousLinearMap.inr ℂ Y Y))
  have hagree : L.comp T = M.comp S := by
    ext g
    change F (T g, 0) = -F (0, S g)
    apply eq_neg_of_add_eq_zero_left
    rw [← map_add]
    simpa using hzero g
  exact hφ (congrArg (fun ℓ : H →L[ℂ] ℂ => ℓ x) (hyp L M hagree))

end Schiffer.Projective
