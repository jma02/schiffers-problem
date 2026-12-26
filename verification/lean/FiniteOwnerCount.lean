import FiniteHullBudget

/-!
# Counting candidates at one component of a crossing

On fixing a material component, at most one component can distinguish
members of its owner group. If a free member survives in the same
enclosure, taking the owner branch first charges a further chamber.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph

section Pieces

variable {X : Type*} [TopologicalSpace X] {S : Finset (Set X)} {q : X} {P D : Set X}

def ownerPieces (S : Finset (Set X)) (q : X) : Finset (Set X) :=
  (owners S q).image (fun D => connectedComponentIn D q)

def ownerGroup (S : Finset (Set X)) (q : X) (P : Set X) : Finset (Set X) :=
  (owners S q).filter (fun D => connectedComponentIn D q = P)

theorem mem_ownerGroup : D ∈ ownerGroup S q P ↔
    D ∈ owners S q ∧ connectedComponentIn D q = P := Finset.mem_filter

theorem ownerGroup_sub : ownerGroup S q P ⊆ S :=
  (Finset.filter_subset _ _).trans (Finset.filter_subset _ _)

/-- Every candidate removed from the free branch contains one of the
owner components, as a whole material component. -/
theorem ownerPieces_hit (hd : D ∈ S) (hn : D ∉ free S q) :
    ∃ P ∈ ownerPieces S q, P ∈ materialPieces D := by
  have hq : q ∈ D := by_contra fun h => hn (mem_free.mpr ⟨hd,h⟩)
  exact ⟨_,Finset.mem_image_of_mem _ (mem_owners.mpr ⟨hd,hq⟩),q,hq,rfl⟩

theorem owner_group_piece_budget (small : ∀ D ∈ S, Small D) :
    PieceBudget (ownerGroup S q P) 1 := by
  intro D hd V hv
  have md := mem_ownerGroup.mp hd
  have sub (K : Set X) (hk : K ∈ ownerGroup S q P) : P ⊆ K :=
    (mem_ownerGroup.mp hk).2 ▸ connectedComponentIn_subset K q
  have pieces : (↑(insert P V) : Set (Set X)) ⊆ materialPieces D := by
    intro B hB
    rcases Finset.mem_insert.mp hB with rfl | hB
    · exact ⟨q,(mem_owners.mp md.1).2,md.2⟩
    obtain ⟨x,hx,he,_,_,_⟩ := hv B hB
    exact ⟨x,hx,he⟩
  have le := (Set.encard_mono pieces).trans (small D (mem_owners.mp md.1).1).2
  have count : (insert P V).card ≤ 2 := by
    apply ENat.coe_le_coe.mp
    rwa [← Set.encard_coe_eq_coe_finsetCard]
  have fresh : P ∉ V := by
    intro hp
    obtain ⟨x,hx,he,K,hk,hxK⟩ := hv P hp
    exact hxK (sub K hk (he ▸ mem_connectedComponentIn hx))
  rw [Finset.card_insert_of_notMem fresh] at count
  omega

private theorem single_owner_eq (small : Small D) (one : Single D)
    (hq : q ∈ D) : connectedComponentIn D q = D := by
  have piece : connectedComponentIn D q ∈ materialPieces D := ⟨q,hq,rfl⟩
  rw [single_pieces small one] at piece
  exact Set.mem_singleton_iff.mp piece

theorem owner_group_singles (small : ∀ D ∈ S, Small D) :
    (singles (ownerGroup S q P)).card ≤ 1 := by
  apply Finset.card_le_one.mpr
  intro D hd K hk
  have eq (J : Set X) (hJ : J ∈ singles (ownerGroup S q P)) : P = J := by
    obtain ⟨hg,one⟩ := Finset.mem_filter.mp hJ
    obtain ⟨ho,he⟩ := mem_ownerGroup.mp hg
    obtain ⟨hs,hq⟩ := mem_owners.mp ho
    exact he.symm.trans (single_owner_eq (small J hs) one hq)
  exact (eq D hd).symm.trans (eq K hk)

/-- Sum the group counts and count each connected owner by its own component. -/
theorem owner_counts_of_group_bound {k : ℕ} (small : ∀ D ∈ S, Small D)
    (bound : ∀ P ∈ ownerPieces S q, (ownerGroup S q P).card ≤ k) :
    (singles S).card ≤ (singles (free S q)).card + (ownerPieces S q).card ∧
    S.card ≤ (free S q).card + (ownerPieces S q).card * k := by
  have singleSub : owners (singles S) q ⊆ ownerPieces S q := by
    intro D hd
    obtain ⟨hS,hq⟩ := mem_owners.mp hd
    obtain ⟨hD,one⟩ := Finset.mem_filter.mp hS
    exact Finset.mem_image.mpr ⟨D,mem_owners.mpr ⟨hD,hq⟩,single_owner_eq (small D hD) one hq⟩
  have freeSingle : free (singles S) q = singles (free S q) := by
    ext D
    simp only [free,singles,Finset.mem_filter]
    tauto
  have hsingle := count_split (singles S) q
  rw [freeSingle] at hsingle
  have le := Finset.card_le_card singleSub
  have count := Finset.card_le_mul_card_image (f := fun D => connectedComponentIn D q)
    (owners S q) k bound
  change (owners S q).card ≤ k * (ownerPieces S q).card at count
  rw [Nat.mul_comm] at count
  have split := count_split S q
  omega

end Pieces

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S T : Finset (Set X)} {q : X} {P : Set X} {k : ℕ}

/-- The one-active-piece code gives one more member than the chamber
budget, including the candidate consisting of just the fixed piece. -/
theorem owner_group_count (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (small : ∀ D ∈ S, Small D)
    (cap : HullBudget r (ownerGroup S q P) k) :
    (ownerGroup S q P).card ≤ k + 1 := by
  rcases (ownerGroup S q P).eq_empty_or_nonempty with h | h
  · simp [h]
  have v : ∀ D ∈ ownerGroup S q P, D ∈ r.fiber := fun D hd => valid D (ownerGroup_sub hd)
  obtain ⟨M,C,w,hm,le⟩ := component_witness hr hf v h (owner_group_piece_budget small)
  have cost := cap.witness hk hc v M C w hm
  simpa [binomBound, Finset.sum_range_succ, add_comm] using
    le.trans (binomBound_mono cost 1)

/-- A frontier point with one common owner component exposes the fluid
side of every owner. Free members miss a neighborhood of the point. -/
private theorem split_of_common_piece (hr : Regular r) (valid : ∀ D ∈ T, D ∈ r.fiber)
    (here : q ∈ closure (sea r.anchor T)) (wall : (owners T q).Nonempty)
    (gap : (free T q).Nonempty) (same : ∀ D ∈ owners T q, connectedComponentIn D q = P) :
    Split r T q := by
  obtain ⟨J,hJ⟩ := wall
  have front : q ∈ frontier (sea r.anchor T) := by
    rw [(sea_open _ (Data.closed_family valid)).frontier_eq]
    exact ⟨here,fun h => sea_sub h J (mem_owners.mp hJ).1 (mem_owners.mp hJ).2⟩
  refine ⟨valid,front,⟨J,hJ⟩,gap,?_⟩
  intro D hd
  obtain ⟨hD,hqD⟩ := mem_owners.mp hd
  have shape := hr.shape D (valid D hD)
  have near : ∀ᶠ y in 𝓝 q, ∀ K ∈ T, y ∈ K → y ∈ D := by
    apply (eventually_all_finset T).mpr
    intro K hK
    have sk := hr.shape K (valid K hK)
    by_cases hqK : q ∈ K
    · filter_upwards [sk.pieceOpen q hqK] with y hy hyK
      have piece := hy hyK
      rw [(same K (mem_owners.mpr ⟨hK,hqK⟩)).trans (same D hd).symm] at piece
      exact connectedComponentIn_subset D q piece
    filter_upwards [sk.closed.isOpen_compl.mem_nhds hqK] with y hy hyK
    exact (hy hyK).elim
  obtain ⟨W,hw,sub,conn⟩ := shape.localFluid q (wall_of_owner hD shape.closed here hqD) _ near
  obtain ⟨z,hzW,hz⟩ := mem_closure_iff_nhds.mp here _ hw
  have inside : W ∩ Dᶜ ⊆ sea r.anchor T := by
    unfold sea
    rw [connectedComponentIn_eq hz]
    apply conn.subset_connectedComponentIn ⟨hzW,sea_sub hz D hD⟩
    exact fun y hy K hK hyK => hy.2 (sub hy.1 K hK hyK)
  filter_upwards [hw] with y hy
  exact ⟨fun h => inside ⟨hy,h⟩,fun h => sea_sub h D hD⟩

/-- Taking the last owner branch uses one chamber before running the
one-active-piece code. Replacement accommodates a shared singleton owner. -/
theorem owner_group_count_with_free (hr : Regular r) (hk : IsCompact r.region)
    (hf : r.fiber.Finite) (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (small : ∀ D ∈ S, Small D)
    (hq : q ∈ frontier (sea r.anchor S)) (gap : (free S q).Nonempty)
    (cap : HullBudget r (ownerGroup S q P ∪ free S q) k) :
    (ownerGroup S q P).card ≤ k := by
  rcases (ownerGroup S q P).eq_empty_or_nonempty with h | h
  · simp [h]
  let L := ownerGroup S q P ∪ free S q
  have sub : L ⊆ S := Finset.union_subset ownerGroup_sub (Finset.filter_subset _ _)
  have validL : ∀ D ∈ L, D ∈ r.fiber := fun D hd => valid D (sub hd)
  have ownersL : owners L q = ownerGroup S q P := by
    ext D
    constructor
    · intro hD
      obtain ⟨hL,hqD⟩ := mem_owners.mp hD
      exact (Finset.mem_union.mp hL).resolve_right fun hf => (mem_free.mp hf).2 hqD
    · intro hD
      exact mem_owners.mpr ⟨Finset.mem_union_left _ hD,(mem_owners.mp (mem_ownerGroup.mp hD).1).2⟩
  have split : Split r L q := by
    apply split_of_common_piece (P := P) hr validL
      (closure_mono (sea_anti r.anchor sub) (frontier_subset_closure hq)) (ownersL.symm ▸ h)
    · obtain ⟨D,hd⟩ := gap
      exact ⟨D,mem_free.mpr ⟨Finset.mem_union_right _ hd,(mem_free.mp hd).2⟩⟩
    · intro D hd
      exact (mem_ownerGroup.mp (ownersL ▸ hd)).2
  have pb : PieceBudget L (1+1) := PieceBudget.of_encard fun D hd => (small D (sub hd)).2
  obtain ⟨T,st,card,pieces⟩ := split.owner_budget hr pb
  rw [ownersL] at card
  have hT := Finset.card_pos.mp (card.symm ▸ h.card_pos)
  obtain ⟨M,C,w,hm,le⟩ := component_witness hr hf st.valid hT pieces
  obtain ⟨C',w',eq⟩ := w.add_step hr validL st
  have cost := cap.witness hk hc validL M C' w' hm
  simp [binomBound,Finset.sum_range_succ,add_comm] at le
  omega

end Schiffer.FiniteList.MaterialGraph
