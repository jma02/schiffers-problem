import FiniteReferenceCover

/-!
# A reference cover inside a matching obstacle

When every candidate lies inside W, the chambers charged by the reference
cover lie inside W. The bounded chambers of W persist in the smaller
reference field outside W, so their number can be reserved in its budget.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList
open ChamberCost

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {M W : Set X} {S C : Finset (Set X)}

/-- The nonzero component of a point outside W is the same for either
field. Continuation gives agreement up to the wall, where both fields vanish. -/
theorem Data.Match.nested_component {u v : X → ℂ} (m : r.Match M u) (w : r.Match W v)
    (sub : M ⊆ W) {x : X} (hx : v x ≠ 0) :
    connectedComponentIn {z | u z ≠ 0} x = connectedComponentIn {z | v z ≠ 0} x := by
  have agree := m.agree w w.exterior w.outside (compl_subset_compl.mpr sub) Subset.rfl
  have outside {z : X} (hz : v z ≠ 0) : z ∈ Wᶜ := fun hw => hz (w.zero z hw)
  have nz {z : X} (hz : v z ≠ 0) : u z ≠ 0 := by
    rwa [agree (subset_closure (outside hz))]
  let B := connectedComponentIn {z | u z ≠ 0} x
  have ext : B ⊆ Wᶜ := by
    apply no_cross isPreconnected_connectedComponentIn w.closed.isOpen_compl
      ⟨x,mem_connectedComponentIn (nz hx),outside hx⟩
    intro z hz hB
    have zero := w.zero z (w.closed.frontier_subset (frontier_compl W ▸ hz))
    exact (connectedComponentIn_subset {y | u y ≠ 0} x hB)
      ((agree (frontier_subset_closure hz)).trans zero)
  apply Subset.antisymm _ (connectedComponentIn_mono x (fun _ hz => nz hz))
  apply isPreconnected_connectedComponentIn.subset_connectedComponentIn
    (mem_connectedComponentIn (nz hx))
  intro z hz
  change v z ≠ 0
  rw [← agree (subset_closure (ext hz))]
  exact connectedComponentIn_subset {y | u y ≠ 0} x hz

theorem nested_chambers_subset (hm : M ∈ r.fiber) (hw : W ∈ r.fiber) (sub : M ⊆ W) :
    chambers (r.field W) ⊆ chambers (r.field M) := by
  have m := Data.field_spec hm
  have w := Data.field_spec hw
  rintro B ⟨⟨x,hx,rfl⟩,hc⟩
  have outside : x ∈ Wᶜ := fun h => hx (w.zero x h)
  have agree := m.agree w w.exterior w.outside (compl_subset_compl.mpr sub) Subset.rfl
  exact ⟨⟨x,by rwa [agree (subset_closure outside)],m.nested_component w sub hx⟩,hc⟩

/-- Every charged chamber is disjoint from the larger obstacle's exterior.
Its own exterior chambers are additional chambers of the reference field. -/
theorem Witness.card_add_chambers_le (w : Witness r S M C) (hs : ∀ D ∈ S, D ∈ r.fiber)
    (hw : W ∈ r.fiber) (sub : ∀ D ∈ S, D ⊆ W) (hk : IsCompact r.region)
    (hc : (chambers (r.field M)).Finite) :
    C.card + (chambers (r.field W)).ncard ≤ (chambers (r.field M)).ncard := by
  obtain ⟨D,hd,hmd⟩ := w.below
  have incl := nested_chambers_subset w.valid hw (hmd.trans (sub D hd))
  have fw := hc.subset incl
  have big := Data.field_spec hw
  have sea_ext : Wᶜ ⊆ sea r.anchor S :=
    big.exterior.subset_connectedComponentIn big.outside (fun _ hx D hd h => hx (sub D hd h))
  have dis : Disjoint C fw.toFinset := by
    apply Finset.disjoint_left.mpr
    intro B hb hB
    obtain ⟨⟨x,hx,rfl⟩,_⟩ := fw.mem_toFinset.mp hB
    exact (w.trapped _ hb).2 (mem_connectedComponentIn hx)
      (sea_ext (fun h => hx (big.zero x h)))
  rw [Set.ncard_eq_toFinset_card _ fw,← Finset.card_union_of_disjoint dis,
    Set.ncard_eq_toFinset_card _ hc]
  apply Finset.card_le_card
  intro B hb
  apply hc.mem_toFinset.mpr
  rcases Finset.mem_union.mp hb with h | h
  · obtain ⟨hB,hsub⟩ := w.compact_region hs B h
    exact ⟨hB,hk.of_isClosed_subset isClosed_closure hsub⟩
  exact incl (fw.mem_toFinset.mp h)

/-- A finite family inside W pays for its reference cover from the chamber
count of M after reserving all the bounded chambers of W. -/
theorem local_reference_cover (hr : Regular r) (hk : IsCompact r.region)
    {A : Set (Set X)} (fa : A.Finite) (hs : A ⊆ r.fiber) (hm : M ∈ A)
    (hw : W ∈ r.fiber) (sub : ∀ D ∈ A, D ⊆ W) (hc : (chambers (r.field M)).Finite) :
    ∃ G, G.card + (chambers (r.field W)).ncard ≤ (chambers (r.field M)).ncard ∧
      (∀ B ∈ G, ¬ B ⊆ M ∧ ∃ D ∈ A, B ∈ materialPieces D) ∧
      ComponentCover {D ∈ A | ¬ D ⊆ M} G := by
  have valid : ∀ D ∈ fa.toFinset, D ∈ r.fiber := fun _ hd => hs (fa.mem_toFinset.mp hd)
  obtain ⟨C,G,w,le,marks,cov⟩ := reference_cover_witness hr valid (fa.mem_toFinset.mpr hm)
  have count := w.card_add_chambers_le valid hw (fun _ hd => sub _ (fa.mem_toFinset.mp hd)) hk hc
  refine ⟨G,(Nat.add_le_add_right le _).trans count,?_,?_⟩
  · intro B hb
    obtain ⟨hn,D,hd,hB⟩ := marks B hb
    exact ⟨hn,D,fa.mem_toFinset.mp hd,hB⟩
  exact fun D hd => cov D ⟨fa.mem_toFinset.mpr hd.1,hd.2⟩

end Schiffer.FiniteList

namespace Schiffer.Wave
open Schiffer.FiniteList

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- The chamber set of a classical match is independent of the choice of
exterior field and of its assigned values inside the material. -/
theorem ClassicalField.boundedChambers_congr {p : Wave E} {D : Set E} {u v : E → ℂ}
    (hu : p.ClassicalField D u) (hv : p.ClassicalField D v) (hn : 2 ≤ Module.finrank ℝ E)
    (hD : D ∈ p.classicalList) : boundedChambers D u = boundedChambers D v := by
  rw [p.classicalList_eq hn] at hD
  have eq := (hu.unique hn hD.2.1 hv rfl rfl).1
  unfold boundedChambers
  congr 1
  funext x
  by_cases hx : x ∈ Dᶜ
  · simpa only [indicator_of_mem hx] using eq hx
  simp only [indicator_of_notMem hx]

/-- For a classical subfamily inside a matching W, the cover marks and the
bounded chambers of W together fit within the chamber count of M. -/
theorem classical_local_reference_cover_on (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {A : Set (Set E)} (hA : A ⊆ p.classicalList) {M W : Set E} (hm : M ∈ A)
    (hw : W ∈ p.classicalList) (sub : ∀ D ∈ A, D ⊆ W) :
    ∃ u v, ∃ G : Finset (Set E), p.ClassicalField M u ∧ p.ClassicalField W v ∧
      (boundedChambers M u).Finite ∧ (boundedChambers W v).Finite ∧
      G.card + (boundedChambers W v).ncard ≤ (boundedChambers M u).ncard ∧
      (∀ B ∈ G, ¬ B ⊆ M ∧ ∃ D ∈ A, B ∈ materialPieces D) ∧
      ComponentCover {D ∈ A | ¬ D ⊆ M} G := by
  obtain ⟨r,eq,hr,hk,hf,_,hc,fields⟩ := p.classical_comparison_data hn ⟨W,hw⟩
  rw [eq] at hA hw
  obtain ⟨G,le,marks,cov⟩ := local_reference_cover hr hk (hf.subset hA) hA hm hw sub (hc M (hA hm))
  obtain ⟨hu,he⟩ := fields M (hA hm)
  obtain ⟨hv,he'⟩ := fields W hw
  refine ⟨r.field M,r.field W,G,hu,hv,?_⟩
  rw [he,he']
  exact ⟨hc M (hA hm),hc W hw,le,marks,cov⟩

/-- The bound can be used with fields fixed in advance across several
subfamilies. -/
theorem classical_local_reference_cover_fields (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {A : Set (Set E)} (hA : A ⊆ p.classicalList) {M W : Set E} (hm : M ∈ A)
    (hw : W ∈ p.classicalList) (sub : ∀ D ∈ A, D ⊆ W) {u v : E → ℂ}
    (hu : p.ClassicalField M u) (hv : p.ClassicalField W v) :
    (boundedChambers M u).Finite ∧ (boundedChambers W v).Finite ∧
      ∃ G : Finset (Set E), G.card + (boundedChambers W v).ncard ≤ (boundedChambers M u).ncard ∧
        (∀ B ∈ G, ¬ B ⊆ M ∧ ∃ D ∈ A, B ∈ materialPieces D) ∧
        ComponentCover {D ∈ A | ¬ D ⊆ M} G := by
  obtain ⟨u',v',G,hu',hv',hmf,hwf,le,marks,cov⟩ := p.classical_local_reference_cover_on hn hA hm hw sub
  rw [hu.boundedChambers_congr hu' hn (hA hm),hv.boundedChambers_congr hv' hn hw]
  exact ⟨hmf,hwf,G,le,marks,cov⟩

/-- For open C² obstacles the marks are whole open components of members
of the subfamily. Both chamber counts use the exterior fields. -/
theorem open_local_reference_cover_on (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {A : Set (Set E)} (hA : A ⊆ p.openList) {M W : Set E} (hm : M ∈ A)
    (hw : W ∈ p.openList) (sub : ∀ D ∈ A, D ⊆ W) :
    ∃ u v, ∃ G : Finset (Set E), p.ClassicalField (closure M) u ∧
      p.ClassicalField (closure W) v ∧ (boundedChambers (closure M) u).Finite ∧
      (boundedChambers (closure W) v).Finite ∧
      G.card + (boundedChambers (closure W) v).ncard ≤ (boundedChambers (closure M) u).ncard ∧
      (∀ B ∈ G, ¬ B ⊆ M ∧ ∃ D ∈ A, B ∈ materialPieces D) ∧
      ComponentCover {D ∈ A | ¬ D ⊆ M} G := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  have fam := (image_mono (f := closure) hA).trans (p.closure_open_classical hn)
  have upper : ∀ K ∈ closure '' A, K ⊆ closure W := by
    rintro _ ⟨D,hd,rfl⟩
    exact closure_mono (sub D hd)
  obtain ⟨u,v,G,hu,hv,hf,hf',le,marks,cov⟩ := p.classical_local_reference_cover_on hn fam
    ⟨M,hm,rfl⟩ (p.closure_open_classical hn ⟨W,hw,rfl⟩) upper
  refine ⟨u,v,G.image interior,hu,hv,hf,hf',
    (Nat.add_le_add_right Finset.card_image_le _).trans le,?_,?_⟩
  · intro P hp
    obtain ⟨B,hb,rfl⟩ := Finset.mem_image.mp hp
    obtain ⟨hnB,_,⟨D,hd,rfl⟩,hB⟩ := marks B hb
    have obj := (hA hd).1
    rw [obj.pieces_closure] at hB
    obtain ⟨C,hpiece,hCB⟩ := hB
    rw [← hCB,obj.interior_closure_piece hpiece]
    exact ⟨fun h => hnB (hCB ▸ closure_mono h),D,hd,hpiece⟩
  · rintro D ⟨hd,hnD⟩
    have obj := (hA hd).1
    have hn' : ¬ closure D ⊆ closure M := fun h => hnD (by
      simpa only [obj.regular,(hA hm).1.regular] using interior_mono h)
    obtain ⟨B,hb,hB⟩ := cov (closure D) ⟨⟨D,hd,rfl⟩,hn'⟩
    rw [obj.pieces_closure] at hB
    obtain ⟨C,hC,rfl⟩ := hB
    exact ⟨C,Finset.mem_image.mpr ⟨_,hb,obj.interior_closure_piece hC⟩,hC⟩

end Schiffer.Wave
