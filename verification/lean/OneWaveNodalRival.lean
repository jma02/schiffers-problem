import WaveNestedPair

/-! # Compact enlargements by nodal material

A zero-extended total field still solves the same scattering problem after
adding any subset of its zero set to the material. For a compact enlargement,
the same exterior data satisfy the classical problem, including its full
far-field expansion. The original open material is recovered as the interior
of the enlarged set.
-/

open Set Filter Topology
noncomputable section

namespace Schiffer.Wave

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {p : Wave E} {D J : Set E} {u : E → ℂ}

/-- Enlarging the material within a solution's zero set preserves that
same global solution. The enlarged material may be arbitrary. -/
theorem Solves.nodal_enlargement (field : p.Solves D u) (sub : D ⊆ J)
    (zero : ∀ x ∈ J, u x = 0) : p.Solves J u :=
  ⟨field.continuous,zero,field.analytic.mono (compl_subset_compl.mpr sub),
   fun x hx ↦ field.pde x ((compl_subset_compl.mpr sub) hx),field.far⟩

/-- For the canonical zero extension, nodal containment is both necessary
and sufficient once the rival contains the original material. -/
theorem ClassicalField.solves_nodal_enlargement_iff (hn : 2 ≤ Module.finrank ℝ E)
    (obs : OpenObstacle D) (field : p.ClassicalField (closure D) u) (sub : closure D ⊆ J) :
    p.Solves J ((closure D)ᶜ.indicator u) ↔ ∀ x ∈ J, (closure D)ᶜ.indicator u x = 0 :=
  ⟨fun solved ↦ solved.zero,
   fun zero ↦ (field.extend hn obs.solid.compact).1.nodal_enlargement sub zero⟩

/-- New interior would contain an open patch where the reference exterior
field vanishes, contradicting analyticity and the incident wave at infinity. -/
theorem ClassicalField.interior_nodal_enlargement (hn : 2 ≤ Module.finrank ℝ E)
    (obs : OpenObstacle D) (field : p.ClassicalField (closure D) u) (sub : closure D ⊆ J)
    (zero : ∀ x ∈ J, (closure D)ᶜ.indicator u x = 0) : interior J = D := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  let v := (closure D)ᶜ.indicator u
  have sol : p.Solves (closure D) v := (field.extend hn obs.solid.compact).1
  have old : interior J ⊆ closure D := by
    intro x hx
    by_contra outside
    have localZero : v =ᶠ[𝓝 x] fun _ ↦ 0 :=
      mem_of_superset (isOpen_interior.mem_nhds hx) (fun y hy ↦ zero y (interior_subset hy))
    have allZero := sol.analytic.eqOn_of_preconnected_of_eventuallyEq analyticOnNhd_const
      obs.exterior.2 (show x ∈ (closure D)ᶜ from outside) localZero
    obtain ⟨y,hy⟩ := sol.far.nonzero.exists
    exact hy (allZero (show y ∈ (closure D)ᶜ from fun h ↦ hy (sol.zero y h)))
  exact Subset.antisymm (obs.regular ▸ interior_maximal old isOpen_interior)
    (interior_maximal (subset_closure.trans sub) obs.isOpen)

/-- On a compact nodal enlargement both the canonical zero extension and
the original representative satisfy the classical problem with the original
far-field pattern. -/
theorem ClassicalField.nodal_enlargement (hn : 2 ≤ Module.finrank ℝ E)
    (obs : OpenObstacle D) (field : p.ClassicalField (closure D) u) (compact : IsCompact J)
    (sub : closure D ⊆ J) (zero : ∀ x ∈ J, (closure D)ᶜ.indicator u x = 0) :
    p.ClassicalField J ((closure D)ᶜ.indicator u) ∧ p.ClassicalField J u := by
  have ext := field.extend hn obs.solid.compact
  have out := compl_subset_compl.mpr sub
  refine ⟨(ext.1.nodal_enlargement sub zero).classicalField compact.isClosed ext.2,
    field.continuous.mono (closure_mono out),field.regular.mono out,?_,
    fun x hx ↦ field.helmholtz x (out hx),field.outgoing,field.expansion⟩
  intro x hx
  by_cases hD : x ∈ closure D
  · exact field.zero x ⟨subset_closure hD,fun h ↦ hx.2 (interior_mono sub h)⟩
  · simpa only [indicator_of_mem (show x ∈ (closure D)ᶜ from hD)] using
      zero x (compact.isClosed.frontier_subset hx)

/-- Among compact supersets of the material, those on which the zero
extension vanishes are exactly the classical enlargements for the same
field with the same open interior. -/
theorem ClassicalField.nodal_enlargement_iff (hn : 2 ≤ Module.finrank ℝ E)
    (obs : OpenObstacle D) (field : p.ClassicalField (closure D) u) (compact : IsCompact J)
    (sub : closure D ⊆ J) :
    (∀ x ∈ J, (closure D)ᶜ.indicator u x = 0) ↔ interior J = D ∧ p.ClassicalField J u := by
  refine ⟨fun zero ↦ ⟨field.interior_nodal_enlargement hn obs sub zero,
    (field.nodal_enlargement hn obs compact sub zero).2⟩,?_⟩
  rintro ⟨inner,hJ⟩ x hx
  by_cases hD : x ∈ closure D
  · exact indicator_of_notMem (notMem_compl_iff.mpr hD) u
  · rw [indicator_of_mem (show x ∈ (closure D)ᶜ from hD)]
    exact hJ.zero x ⟨subset_closure hx,fun hi ↦ hD (subset_closure (inner ▸ hi))⟩

end Schiffer.Wave
