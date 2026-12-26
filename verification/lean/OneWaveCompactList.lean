import OneWaveNodalRival
import Mathlib.LinearAlgebra.Complex.FiniteDimensional

/-! # What the open material determines about a compact rival

The special patterns determine a finite list of interiors and corresponding
zero-extended fields. Any additional material must lie on the exterior zero
set, and this condition is sufficient.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.Wave

/-- All compact sets with connected complement admitting a continuous
sound-soft classical solution with the specified far-field expansion.
This includes sets with thin parts and does not require a smooth wall. -/
def compactList (p : Wave ℂ) : Set (Set ℂ) :=
  {J | IsCompact J ∧ IsPreconnected Jᶜ ∧ ∃ v, p.ClassicalField J v}

/-- Requiring that the material be the closure of its interior discards
thin additions. No differentiability of the wall is assumed. -/
def regularCompactList (p : Wave ℂ) : Set (Set ℂ) :=
  {J ∈ p.compactList | J = closure (interior J)}

variable {q : ℕ} {p : Wave ℂ} {U : Set (Fin q) ↪o Set ℂ} {u : ℂ → ℂ}

/-- A classification of interiors and fields for compact competitors.
It suffices here to require an o(1) demodulated error in the far field. -/
def ClassifiesCompact (p : Wave ℂ) (U : Set (Fin q) ↪o Set ℂ) (u : ℂ → ℂ) : Prop :=
  ∀ J v, IsCompact J → IsPreconnected Jᶜ → p.Solves J v →
    ∃ t, interior J = U t ∧ v = (closure (U t))ᶜ.indicator u

theorem ClassifiesCompact.compact_iff (classify : p.ClassifiesCompact U u)
    (obs : ∀ t, OpenObstacle (U t)) (fields : ∀ t, p.ClassicalField (closure (U t)) u)
    (J : Set ℂ) :
    J ∈ p.compactList ↔ IsCompact J ∧ IsPreconnected Jᶜ ∧
      ∃! t, closure (U t) ⊆ J ∧ ∀ x ∈ J \ closure (U t), u x = 0 := by
  have dim : 2 ≤ Module.finrank ℝ ℂ := by rw [Complex.finrank_real_complex]
  have zeros (t) (h : ∀ x ∈ J \ closure (U t), u x = 0) :
      ∀ x ∈ J, (closure (U t))ᶜ.indicator u x = 0 := by
    intro x hx
    by_cases hm : x ∈ closure (U t)
    · exact indicator_of_notMem (notMem_compl_iff.mpr hm) u
    · exact (indicator_of_mem (show x ∈ (closure (U t))ᶜ from hm) u).trans (h x ⟨hx,hm⟩)
  constructor
  · rintro ⟨compact,conn,v,hv⟩
    have sol := (hv.extend dim compact).1
    obtain ⟨t,mat,eq⟩ := classify _ _ compact conn sol
    refine ⟨compact,conn,t,⟨?_,?_⟩,?_⟩
    · rw [←mat]
      exact closure_minimal interior_subset compact.isClosed
    · rintro x ⟨hx,out⟩
      have he := sol.zero x hx
      rw [eq,indicator_of_mem (show x ∈ (closure (U t))ᶜ from out)] at he
      exact he
    · rintro s ⟨sub,h⟩
      exact U.injective (((fields s).interior_nodal_enlargement dim (obs s) sub
        (zeros s h)).symm.trans mat)
  · rintro ⟨compact,conn,t,⟨sub,h⟩,_⟩
    exact ⟨compact,conn,u,((fields t).nodal_enlargement dim (obs t) compact sub (zeros t h)).2⟩

/-- The full regular compact list and the measured list of Dini solids
both consist of the closures of the displayed classical obstacles. -/
theorem ClassifiesCompact.lists (classify : p.ClassifiesCompact U u)
    (obs : ∀ t, OpenObstacle (U t)) (fields : ∀ t, p.ClassicalField (closure (U t)) u) :
    p.regularCompactList = closure '' range U ∧ p.measured = closure '' range U ∧
    p.regularCompactList.Finite ∧ p.regularCompactList.ncard = 2^q := by
  have dim : 2 ≤ Module.finrank ℝ ℂ := by rw [Complex.finrank_real_complex]
  have upper : p.regularCompactList ⊆ closure '' range U := by
    rintro J ⟨⟨compact,conn,v,field⟩,reg⟩
    obtain ⟨t,mat,_⟩ := classify _ _ compact conn (field.extend dim compact).1
    exact ⟨interior J,⟨t,mat.symm⟩,reg.symm⟩
  have lower : closure '' range U ⊆ p.measured := by
    rintro J ⟨_,⟨t,rfl⟩,rfl⟩
    exact closure_mem_measured dim ⟨obs t,u,fields t⟩
  have chain : p.measured ⊆ p.regularCompactList := by
    rintro J ⟨_,solid,v,sol,far⟩
    exact ⟨⟨solid.compact,solid.exterior,v,sol.classicalField solid.compact.isClosed far⟩,
      Subset.antisymm solid.regular (closure_minimal interior_subset solid.compact.isClosed)⟩
  have list := Subset.antisymm upper (lower.trans chain)
  refine ⟨list,Subset.antisymm (chain.trans upper) lower,?_,?_⟩
  · rw [list]
    exact (finite_range U).image _
  · have inj : InjOn closure (range U) := by
      rintro _ ⟨s,rfl⟩ _ ⟨t,rfl⟩ h
      exact (obs s).eq_of_closure_eq (obs t) h
    rw [list,ncard_image_of_injOn inj,ncard_range_of_injective U.injective,
      Nat.card_eq_fintype_card,Fintype.card_set,Fintype.card_fin]

/-- Even with arbitrary compact additions, exactly the displayed open
obstacles occur as interiors. -/
theorem ClassifiesCompact.interiors (classify : p.ClassifiesCompact U u)
    (obs : ∀ t, OpenObstacle (U t)) (fields : ∀ t, p.ClassicalField (closure (U t)) u) :
    interior '' p.compactList = range U := by
  have dim : 2 ≤ Module.finrank ℝ ℂ := by rw [Complex.finrank_real_complex]
  ext D
  constructor
  · rintro ⟨J,⟨hJ,conn,v,hv⟩,rfl⟩
    obtain ⟨t,mat,_⟩ := classify _ _ hJ conn (hv.extend dim hJ).1
    exact ⟨t,mat.symm⟩
  · rintro ⟨t,rfl⟩
    exact ⟨closure (U t),⟨(obs t).solid.compact,(obs t).exterior.2,u,fields t⟩,(obs t).regular⟩

end Schiffer.Wave
