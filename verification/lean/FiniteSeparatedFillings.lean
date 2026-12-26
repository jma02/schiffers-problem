import FiniteComponentCodes

/-!
# Independent fillings of the components of a matching upper solid

Every component may use a different contained match as its donor. The exterior
of the assembled material stays connected: a newly opened point can escape
even with every other upper component filled. This also identifies the point
at which a minimum loses a label when a component admits the empty filling.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

/-- Inside each component of D retain exactly the material of its donor. -/
def assemble {X : Type*} [TopologicalSpace X] (D : Set X) (donor : Set X → Set X) : Set X :=
  {x | x ∈ D ∧ x ∈ donor (connectedComponentIn D x)}

namespace Data

variable {Y : Type*} [NormedAddCommGroup Y] [NormedSpace ℝ Y]
  {r : Data Y} {D M J P : Set Y}

/-- The donors may be chosen independently on every whole component. -/
theorem assemble_fillings (hd : D ∈ r.fiber) (shape : Shape D) (donor : Set Y → Set Y)
    (valid : ∀ P ∈ materialPieces D, donor P ∈ r.fiber ∧ donor P ⊆ D) :
    assemble D donor ∈ r.fiber := by
  let K := assemble D donor
  let component (x : Y) := connectedComponentIn D x
  have localDonor (x : Y) (hx : x ∈ D) := valid (component x) ⟨x,hx,rfl⟩
  have sub : K ⊆ D := fun _ h => h.1
  have d := field_spec hd
  have exterior : IsPreconnected Kᶜ := by
    apply isPreconnected_of_forall r.anchor
    intro y hy
    by_cases hyD : y ∈ D
    · let C := component y
      have hyC : y ∈ C := mem_connectedComponentIn hyD
      have m := field_spec (localDonor y hyD).1
      have bound : K ⊆ replace C (donor C) D := by
        intro z hz
        by_cases hzC : z ∈ C
        · have same : connectedComponentIn D z = C := (connectedComponentIn_eq hzC).symm
          exact Or.inr ⟨same ▸ (show z ∈ donor (connectedComponentIn D z) from hz.2),hzC⟩
        · exact Or.inl ⟨hz.1,hzC⟩
      exact ⟨(replace C (donor C) D)ᶜ,compl_subset_compl.mpr bound,
        fun h => d.outside (replace_sub (connectedComponentIn_subset _ _) h),
        replace_free hyC (fun hm => hy ⟨hyD,hm⟩),
        replace_connected shape m.exterior m.closed d.outside m.outside hyD rfl⟩
    · exact ⟨Dᶜ,compl_subset_compl.mpr sub,d.outside,hyD,d.exterior⟩
  let u (x : Y) := if x ∈ D then r.field (donor (component x)) x else r.field D x
  refine ⟨u,match_of_local (sub.trans d.confined) exterior ?_⟩
  intro x
  by_cases hx : x ∈ D
  · let j := field_spec (localDonor x hx).1
    have inside := (localDonor x hx).2
    have agree := d.agree j d.exterior d.outside Subset.rfl (compl_subset_compl.mpr inside)
    refine ⟨donor (component x),_,j,?_⟩
    filter_upwards [shape.pieceOpen x hx] with y hy
    by_cases hyD : y ∈ D
    · have eq : component y = component x := (connectedComponentIn_eq (hy hyD)).symm
      change (y ∈ D ∧ y ∈ donor (component y) ↔ y ∈ donor (component x)) ∧ _
      simp [hyD,eq,u]
    · have hyJ : y ∉ donor (component x) := fun h => hyD (inside h)
      exact ⟨⟨fun h => (hyD h.1).elim,fun h => (hyJ h).elim⟩,
        by simpa [u,hyD] using agree (subset_closure hyD)⟩
  · refine ⟨D,_,d,?_⟩
    filter_upwards [d.closed.isOpen_compl.mem_nhds hx] with y hy
    have hyD : y ∉ D := hy
    exact ⟨⟨fun h => sub h,fun h => (hyD h).elim⟩,by simp [u,hyD]⟩

/-- Exchange the fillings on any selected subcollection of components of D. -/
theorem exchange_pieces (hd : D ∈ r.fiber) (shape : Shape D)
    (hm : M ∈ r.fiber) (hj : J ∈ r.fiber) (hmD : M ⊆ D) (hjD : J ⊆ D)
    (parts : Set (Set Y)) (whole : parts ⊆ materialPieces D) :
    replace (⋃₀ parts) J M ∈ r.fiber := by
  let donor (C : Set Y) := if C ∈ parts then J else M
  have valid (C : Set Y) (_ : C ∈ materialPieces D) : donor C ∈ r.fiber ∧ donor C ⊆ D := by
    by_cases hc : C ∈ parts
    · simpa [donor,hc] using And.intro hj hjD
    · simpa [donor,hc] using And.intro hm hmD
  have exchange := assemble_fillings hd shape donor valid
  have eq : assemble D donor = replace (⋃₀ parts) J M := by
    ext x
    by_cases hx : x ∈ D
    · have which : x ∈ ⋃₀ parts ↔ connectedComponentIn D x ∈ parts := by
        constructor
        · rintro ⟨B,hB,hxB⟩
          obtain ⟨y,_,eq⟩ := whole hB
          have same : connectedComponentIn D x = B := (connectedComponentIn_eq (eq.symm ▸ hxB)).symm.trans eq
          rwa [same]
        · intro hC
          exact ⟨_,hC,mem_connectedComponentIn hx⟩
      by_cases hC : connectedComponentIn D x ∈ parts <;> simp [assemble,donor,replace,hx,which,hC]
    · have hm' : x ∉ M := fun h => hx (hmD h)
      have hj' : x ∉ J := fun h => hx (hjD h)
      simp [assemble,replace,hx,hm',hj']
  rwa [eq] at exchange

/-- In particular, exchange the filling on one component while fixing M elsewhere. -/
theorem exchange_piece (hd : D ∈ r.fiber) (shape : Shape D)
    (hm : M ∈ r.fiber) (hj : J ∈ r.fiber) (hmD : M ⊆ D) (hjD : J ⊆ D)
    (hP : P ∈ materialPieces D) : replace P J M ∈ r.fiber := by
  simpa only [sUnion_singleton] using exchange_pieces hd shape hm hj hmD hjD {P}
    (singleton_subset_iff.mpr hP)

/-- If a contained donor misses this component altogether, an inclusion-minimal
match contained in D must miss it too. -/
theorem minimal_misses_optional (hd : D ∈ r.fiber) (shape : Shape D)
    (hm : Minimal (· ∈ r.fiber) M) (hmD : M ⊆ D) (hj : J ∈ r.fiber) (hjD : J ⊆ D)
    (hP : P ∈ materialPieces D) (miss : Disjoint J P) : Disjoint M P := by
  have test := exchange_piece hd shape hm.1 hj hmD hjD hP
  have eq : replace P J M = M \ P := by simp [replace,Set.disjoint_iff_inter_eq_empty.mp miss]
  rw [eq] at test
  have sub : M ⊆ M \ P := hm.2 test diff_subset
  exact Set.disjoint_left.mpr fun _ hx => (sub hx).2

/-- Some upper component is met by every contained match. Otherwise choosing
one donor missing each component produces empty material. -/
theorem exists_mandatory_piece (hd : D ∈ r.fiber) (shape : Shape D)
    (nonempty : ∀ K ∈ r.fiber, K.Nonempty) :
    ∃ P ∈ materialPieces D, ∀ J ∈ r.fiber, J ⊆ D → (J ∩ P).Nonempty := by
  by_contra! never
  let donor (P : Set Y) := if h : P ∈ materialPieces D then (never P h).choose else D
  have spec (P : Set Y) (hP : P ∈ materialPieces D) :
      donor P ∈ r.fiber ∧ donor P ⊆ D ∧ ¬ (donor P ∩ P).Nonempty := by
    rw [not_nonempty_iff_eq_empty]
    simpa [donor,hP] using (never P hP).choose_spec
  obtain ⟨x,hx,chosen⟩ := nonempty _ (assemble_fillings hd shape donor
    (fun P hP => ⟨(spec P hP).1,(spec P hP).2.1⟩))
  exact (spec _ ⟨x,hx,rfl⟩).2.2 ⟨x,chosen,mem_connectedComponentIn hx⟩

end Data
end Schiffer.FiniteList

namespace Schiffer.Wave
open FiniteList
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- Independent contained classical matches supply the prescribed filling
of each whole component of the same classical upper match. -/
theorem classical_assemble_fillings (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {D : Set E} (hd : D ∈ p.classicalList) (donor : Set E → Set E)
    (valid : ∀ P ∈ materialPieces D, donor P ∈ p.classicalList ∧ donor P ⊆ D) :
    assemble D donor ∈ p.classicalList := by
  obtain ⟨r,eq,hr,_⟩ := p.classical_comparison_data hn ⟨D,hd⟩
  rw [eq] at hd valid ⊢
  exact Data.assemble_fillings hd (hr.shape D hd) donor valid

/-- The fillings of a classical match can be exchanged along any subcollection
of whole upper components, including a single component. -/
theorem classical_exchange_pieces (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {D M J : Set E} (hd : D ∈ p.classicalList) (hm : M ∈ p.classicalList)
    (hj : J ∈ p.classicalList) (hmD : M ⊆ D) (hjD : J ⊆ D)
    (parts : Set (Set E)) (whole : parts ⊆ materialPieces D) :
    replace (⋃₀ parts) J M ∈ p.classicalList := by
  obtain ⟨r,eq,hr,_⟩ := p.classical_comparison_data hn ⟨D,hd⟩
  rw [eq] at hd hm hj ⊢
  exact Data.exchange_pieces hd (hr.shape D hd) hm hj hmD hjD parts whole

end Schiffer.Wave
