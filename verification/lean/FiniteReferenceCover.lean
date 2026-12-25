import FiniteComponentCover
import FiniteComponentOpen

/-!
# Component covers relative to a prescribed matching obstacle

A frontier point outside the reference obstacle keeps that obstacle on the
free branch. Its own field therefore pays for each component in the cover.
The branch terminates when every surviving obstacle lies in the reference.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {M : Set X} {S : Finset (Set X)}

/-- As long as some material extends beyond M, there is an exposed split
whose free branch retains M. -/
theorem split_outside_reference (hr : Regular r) (hs : ∀ D ∈ S, D ∈ r.fiber)
    (hm : M ∈ S) (hout : ∃ D ∈ S, ¬ D ⊆ M) :
    ∃ q, q ∉ M ∧ Split r S q := by
  have hc := Data.closed_family hs
  have ho := sea_open r.anchor hc
  have ha := Data.far_fluid hs r.remote
  have start : ∃ x ∈ frontier (sea r.anchor S), x ∉ M := by
    by_contra none
    have sub : Mᶜ ⊆ sea r.anchor S := no_cross (hr.shape M (hs M hm)).exterior ho
      ⟨r.anchor,ha M hm,sea_anchor ha⟩ (fun x hx hn => none ⟨x,hx,hn⟩)
    obtain ⟨D,hd,hD⟩ := hout
    obtain ⟨x,hx,hxm⟩ := Set.not_subset.mp hD
    exact sea_sub (sub hxm) D hd hx
  obtain ⟨x,hx,hxm⟩ := start
  have existsCount : ∃ n : ℕ, ∃ y ∈ frontier (sea r.anchor S), y ∉ M ∧
      (owners S y).card = n := ⟨_,x,hx,hxm,rfl⟩
  obtain ⟨q,hq,hqm,hmin⟩ := Nat.find_spec existsCount
  have keep := mem_free.mpr ⟨hm,hqm⟩
  have near : ∀ᶠ y in 𝓝 q, y ∈ fluid (free S q) :=
    (fluid_open (fun D hd => hc D (mem_free.mp hd).1)).mem_nhds
      (fun D hd => (mem_free.mp hd).2)
  have stable : ∀ᶠ y in 𝓝 q, y ∈ frontier (sea r.anchor S) → owners S y = owners S q := by
    filter_upwards [near] with y hy hyf
    apply Finset.eq_of_subset_of_card_le _ (hmin.le.trans
      (Nat.find_min' existsCount ⟨y,hyf,hy M keep,rfl⟩))
    intro D hd
    obtain ⟨hdS,hyD⟩ := mem_owners.mp hd
    exact mem_owners.mpr ⟨hdS,by_contra fun hn => hy D (mem_free.mpr ⟨hdS,hn⟩) hyD⟩
  obtain ⟨K,hK,hqK⟩ := occupied_frontier hc hq
  refine ⟨q,hqm,hs,hq,⟨K,mem_owners.mpr ⟨hK,hqK⟩⟩,⟨M,keep⟩,?_⟩
  intro D hd
  obtain ⟨hdS,hqD⟩ := mem_owners.mp hd
  have hcl := frontier_subset_closure hq
  have hw := wall_of_owner hdS (hc D hdS) hcl hqD
  obtain ⟨W,hwq,hW,hconn⟩ := (hr.shape D (hs D hdS)).localFluid q hw _ stable
  obtain ⟨y,hyw,hys⟩ := mem_closure_iff_nhds.mp hcl W hwq
  have inside : W ∩ Dᶜ ⊆ sea r.anchor S := by
    apply no_cross hconn ho ⟨y,⟨hyw,sea_sub hys D hdS⟩,hys⟩
    rintro z hz ⟨hzw,hzD⟩
    exact hzD (mem_owners.mp ((hW hzw hz).symm ▸ hd : D ∈ owners S z)).2
  filter_upwards [hwq] with z hz
  exact ⟨fun hn => inside ⟨hz,hn⟩,fun hy => sea_sub hy D hdS⟩

/-- Follow the free branch with M fixed. Each chosen component extends
beyond M and occurs in a member of the original finite family. -/
theorem reference_cover_witness (hr : Regular r) (hs : ∀ D ∈ S, D ∈ r.fiber) (hm : M ∈ S) :
    ∃ C G, Witness r S M C ∧ G.card ≤ C.card ∧
      (∀ B ∈ G, ¬ B ⊆ M ∧ ∃ D ∈ S, B ∈ materialPieces D) ∧
      ComponentCover {D ∈ S | ¬ D ⊆ M} G := by
  induction i : S.card using Nat.strong_induction_on generalizing S with
  | h i ih =>
    by_cases hout : ∃ D ∈ S, ¬ D ⊆ M
    · obtain ⟨q,hqm,a⟩ := split_outside_reference hr hs hm hout
      obtain ⟨D,hd⟩ := a.wall
      have sf := free_step hs a.front
      have count := count_split S q
      have pos := Finset.card_pos.mpr a.wall
      obtain ⟨C,G,w,le,marks,cov⟩ := ih (free S q).card (by omega) sf.valid
        (mem_free.mpr ⟨hm,hqm⟩) rfl
      obtain ⟨C',w',he⟩ := w.add_step hr hs sf
      refine ⟨C',insert (connectedComponentIn D q) G,w',
        (Finset.card_insert_le _ _).trans (by omega),?_,?_⟩
      · intro B hb
        rcases Finset.mem_insert.mp hb with rfl | h
        · obtain ⟨ds,qd⟩ := mem_owners.mp hd
          exact ⟨fun sub => hqm (sub (mem_connectedComponentIn qd)),D,ds,q,qd,rfl⟩
        obtain ⟨hn,K,hk,hB⟩ := marks B h
        exact ⟨hn,K,(mem_free.mp hk).1,hB⟩
      · rintro K ⟨hk,hn⟩
        by_cases hq : q ∈ K
        · exact ⟨_,Finset.mem_insert_self _ _,q,hq,a.piece hr (mem_owners.mpr ⟨hk,hq⟩) hd⟩
        obtain ⟨B,hB,hK⟩ := cov K ⟨mem_free.mpr ⟨hk,hq⟩,hn⟩
        exact ⟨B,Finset.mem_insert_of_mem hB,hK⟩
    · refine ⟨∅,∅,⟨hs M hm,⟨M,hm,Subset.rfl⟩,by simp⟩,le_rfl,by simp,?_⟩
      exact fun D hd => (hout ⟨D,hd.1,hd.2⟩).elim

/-- A finite subfamily containing the reference has a cover paid for by
its bounded chambers. The covering components are drawn from that subfamily. -/
theorem reference_cover (hr : Regular r) (hk : IsCompact r.region)
    {A : Set (Set X)} (fa : A.Finite) (hs : A ⊆ r.fiber) (hm : M ∈ A)
    (hc : (chambers (r.field M)).Finite) :
    ∃ G, G.card ≤ (chambers (r.field M)).ncard ∧
      (∀ B ∈ G, ¬ B ⊆ M ∧ ∃ D ∈ A, B ∈ materialPieces D) ∧
      ComponentCover {D ∈ A | ¬ D ⊆ M} G := by
  have valid : ∀ D ∈ fa.toFinset, D ∈ r.fiber := fun _ hd => hs (fa.mem_toFinset.mp hd)
  obtain ⟨C,G,w,le,marks,cov⟩ := reference_cover_witness hr valid (fa.mem_toFinset.mpr hm)
  refine ⟨G,le.trans (w.card_le valid hk hc),?_,?_⟩
  · intro B hb
    obtain ⟨hn,D,hd,hB⟩ := marks B hb
    exact ⟨hn,D,fa.mem_toFinset.mp hd,hB⟩
  exact fun D hd => cov D ⟨fa.mem_toFinset.mpr hd.1,hd.2⟩

end Schiffer.FiniteList

namespace Schiffer.Wave
open Schiffer.FiniteList
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- A subfamily may choose all its marks from its own members. -/
theorem classical_reference_cover_on (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {A : Set (Set E)} (hA : A ⊆ p.classicalList) {M : Set E} (hm : M ∈ A) :
    ∃ u, ∃ G : Finset (Set E), p.ClassicalField M u ∧ (boundedChambers M u).Finite ∧
      G.card ≤ (boundedChambers M u).ncard ∧
      (∀ B ∈ G, ¬ B ⊆ M ∧ ∃ D ∈ A, B ∈ materialPieces D) ∧ ComponentCover {D ∈ A | ¬ D ⊆ M} G := by
  obtain ⟨r,eq,hr,hk,hf,_,hc,fields⟩ := p.classical_comparison_data hn ⟨M,hA hm⟩
  rw [eq] at hA
  obtain ⟨G,le,marks,cov⟩ := reference_cover hr hk (hf.subset hA) hA hm (hc M (hA hm))
  obtain ⟨hu,he⟩ := fields M (hA hm)
  refine ⟨r.field M,G,hu,?_⟩
  rw [he]
  exact ⟨hc M (hA hm),le,marks,cov⟩

/-- The bounded chambers of any prescribed classical match pay for a cover
of all classical matches that extend outside it. -/
theorem classical_reference_cover (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {M : Set E} (hm : M ∈ p.classicalList) :
    ∃ u, ∃ G : Finset (Set E), p.ClassicalField M u ∧ (boundedChambers M u).Finite ∧
      G.card ≤ (boundedChambers M u).ncard ∧ (∀ B ∈ G, ¬ B ⊆ M) ∧
      ComponentCover {D ∈ p.classicalList | ¬ D ⊆ M} G := by
  obtain ⟨u,G,hu,hf,le,marks,cov⟩ := p.classical_reference_cover_on hn Subset.rfl hm
  exact ⟨u,G,hu,hf,le,fun B hb => (marks B hb).1,cov⟩

/-- In an open C² subfamily the marks are whole open components, each
extending outside the reference. Their closures are the classical marks. -/
theorem open_reference_cover_on (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {A : Set (Set E)} (hA : A ⊆ p.openList) {M : Set E} (hm : M ∈ A) :
    ∃ u, ∃ G : Finset (Set E), p.ClassicalField (closure M) u ∧
      (boundedChambers (closure M) u).Finite ∧ G.card ≤ (boundedChambers (closure M) u).ncard ∧
      (∀ B ∈ G, ¬ B ⊆ M ∧ ∃ D ∈ A, B ∈ materialPieces D) ∧ ComponentCover {D ∈ A | ¬ D ⊆ M} G := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  have sub := (image_mono (f := closure) hA).trans (p.closure_open_classical hn)
  obtain ⟨u,G,hu,hf,le,marks,cov⟩ := p.classical_reference_cover_on hn sub ⟨M,hm,rfl⟩
  refine ⟨u,G.image interior,hu,hf,Finset.card_image_le.trans le,?_,?_⟩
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
    have hn' : ¬ closure D ⊆ closure M := by
      intro he
      exact hnD (by simpa only [obj.regular,(hA hm).1.regular] using interior_mono he)
    obtain ⟨B,hb,hB⟩ := cov (closure D) ⟨⟨D,hd,rfl⟩,hn'⟩
    rw [obj.pieces_closure] at hB
    obtain ⟨C,hC,rfl⟩ := hB
    exact ⟨C,Finset.mem_image.mpr ⟨_,hb,obj.interior_closure_piece hC⟩,hC⟩

/-- The field of a given open C² match bounds the number of whole open
components needed to cover every open C² match extending outside it. -/
theorem open_reference_cover (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {M : Set E} (hm : M ∈ p.openList) :
    ∃ u, ∃ G : Finset (Set E), p.ClassicalField (closure M) u ∧
      (boundedChambers (closure M) u).Finite ∧ G.card ≤ (boundedChambers (closure M) u).ncard ∧
      (∀ B ∈ G, ¬ B ⊆ M) ∧ ComponentCover {D ∈ p.openList | ¬ D ⊆ M} G := by
  obtain ⟨u,G,hu,hf,le,marks,cov⟩ := p.open_reference_cover_on hn Subset.rfl hm
  exact ⟨u,G,hu,hf,le,fun B hb => (marks B hb).1,cov⟩

end Schiffer.Wave
