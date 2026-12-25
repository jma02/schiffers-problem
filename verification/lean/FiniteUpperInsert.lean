import FiniteComponentCodes

/-! # Installing one component of a matching upper solid -/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.Data
variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]

/-- If two matches are nested, one whole component of the larger solid can
be installed in the smaller match, including any pieces it encloses. -/
theorem upper_insert {r : Data X} {M D : Set X} (hm : M ∈ r.fiber) (hd : D ∈ r.fiber)
    (hMD : M ⊆ D) (shape : Shape D) {q : X} (hq : q ∈ D) :
    M ∪ connectedComponentIn D q ∈ r.fiber := by
  let B := connectedComponentIn D q
  change M ∪ B ∈ r.fiber
  have hB : B ⊆ D := connectedComponentIn_subset D q
  have closedB : IsClosed B := closed_piece shape.closed hq
  have m := field_spec hm
  have d := field_spec hd
  have agree := d.agree m d.exterior d.outside Subset.rfl (compl_subset_compl.mpr hMD)
  have oldFluid : Dᶜ ⊆ (M ∪ B)ᶜ := compl_subset_compl.mpr (union_subset hMD hB)
  have exterior : IsPreconnected (M ∪ B)ᶜ := by
    apply isPreconnected_of_forall r.anchor
    intro y hy
    by_cases hyD : y ∈ D
    · let C := connectedComponentIn D y
      have hyC : y ∈ C := mem_connectedComponentIn hyD
      have hyB : y ∉ B := fun h => hy (Or.inr h)
      have disj : Disjoint B C := Set.disjoint_left.mpr (by
        intro z hzB hzC
        have same : B = C := (connectedComponentIn_eq hzB).trans (connectedComponentIn_eq hzC).symm
        exact hyB (same ▸ hyC))
      have sub : M ∪ B ⊆ replace C M D := by
        rintro z (hz | hz)
        · by_cases hzC : z ∈ C
          · exact Or.inr ⟨hz,hzC⟩
          · exact Or.inl ⟨hMD hz,hzC⟩
        · exact Or.inl ⟨hB hz,Set.disjoint_left.mp disj hz⟩
      have hC : C ⊆ D := connectedComponentIn_subset D y
      exact ⟨(replace C M D)ᶜ,compl_subset_compl.mpr sub,
        fun h => d.outside (replace_sub hC h),
        replace_free hyC (fun h => hy (Or.inl h)),
        replace_connected shape m.exterior m.closed d.outside m.outside hyD rfl⟩
    · exact ⟨Dᶜ,oldFluid,d.outside,hyD,d.exterior⟩
  refine ⟨B.piecewise (r.field D) (r.field M),
    match_of_local ((union_subset hMD hB).trans d.confined) exterior ?_⟩
  intro x
  by_cases hx : x ∈ B
  · refine ⟨D,_,d,?_⟩
    filter_upwards [piece_near shape hx] with y hy
    by_cases hyB : y ∈ B
    · exact ⟨⟨fun _ => hB hyB,fun _ => Or.inr hyB⟩,by simp [hyB]⟩
    · have hyD : y ∉ D := mt hy hyB
      exact ⟨⟨fun h => h.elim (fun hm' => hMD hm') (fun hb => hB hb),fun h => (hyD h).elim⟩,
        by simpa [hyB] using (agree (subset_closure hyD)).symm⟩
  · refine ⟨M,_,m,?_⟩
    filter_upwards [closedB.isOpen_compl.mem_nhds hx] with y hy
    have hyB : y ∉ B := hy
    exact ⟨⟨fun h => h.resolve_right hyB,Or.inl⟩,by simp [hyB]⟩

end Schiffer.FiniteList.Data

namespace Schiffer.Wave
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- A whole component of any classical upper match can be installed over
any contained classical match for the same incident wave and far field. -/
theorem classical_upper_insert (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) {M D : Set E}
    (hm : M ∈ p.classicalList) (hd : D ∈ p.classicalList) (hMD : M ⊆ D)
    {q : E} (hq : q ∈ D) : M ∪ connectedComponentIn D q ∈ p.classicalList := by
  obtain ⟨r,eq,hr,_⟩ := p.classical_comparison_data hn ⟨M,hm⟩
  rw [eq] at hm hd ⊢
  exact FiniteList.Data.upper_insert hm hd hMD (hr.shape D hd) hq

end Schiffer.Wave
