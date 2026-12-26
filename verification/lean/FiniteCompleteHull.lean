import FiniteCrossingAccess
import FiniteUpperInsert

/-!
# Complete sublists for the connected-count refinement

Whenever a comparison keeps every match inside its own filled union,
single-component insertions and deletions that stay inside are also
present in the sublist. The free branch preserves this property.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S T : Finset (Set X)} {D P : Set X} {q : X} {h : ℕ}

/-- Every match in the current enclosure is listed. -/
def Full (r : Data X) (S : Finset (Set X)) : Prop :=
  ∀ D ∈ r.fiber, D ⊆ (sea r.anchor S)ᶜ → D ∈ S

theorem Full.free_group (full : Full r S) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) : Full r (free S q) := by
  intro K hk sub
  refine mem_free.mpr ⟨full K hk (sub.trans (compl_subset_compl.mpr
    (sea_anti _ (Finset.filter_subset _ _)))),?_⟩
  exact fun h => sub h (mem_of_mem_nhds (crossing_free_sea_nhds valid hq))

omit [NormedSpace ℝ X] in
theorem Single.component (hs : Single D) (hd : q ∈ D) : connectedComponentIn D q = D := by
  have small : Small D := ⟨⟨q,hd⟩,hs.trans (by decide)⟩
  have mem : connectedComponentIn D q ∈ materialPieces D := ⟨q,hd,rfl⟩
  rwa [single_pieces small hs,Set.mem_singleton_iff] at mem

omit [NormedSpace ℝ X] in
theorem Single.preconnected (hs : Single D) : IsPreconnected D := by
  rcases D.eq_empty_or_nonempty with e | ⟨x,hx⟩
  · exact e.symm ▸ isPreconnected_empty
  exact hs.component hx ▸ isPreconnected_connectedComponentIn

omit [NormedSpace ℝ X] in
theorem Single.of_preconnected (hc : IsPreconnected D) : Single D := by
  apply Set.encard_le_one_iff.mpr
  rintro _ _ ⟨x,hx,rfl⟩ ⟨y,hy,rfl⟩
  exact (hc.connectedComponentIn hx).trans (hc.connectedComponentIn hy).symm

omit [NormedSpace ℝ X] in
theorem Single.of_piece (hp : P ∈ materialPieces D) : Single P := by
  obtain ⟨x,_,rfl⟩ := hp
  exact Single.of_preconnected isPreconnected_connectedComponentIn

theorem Full.closed_down (full : Full r S) (hd : D ∈ S) (hp : P ∈ r.fiber) (le : P ⊆ D) :
    P ∈ S := full P hp (le.trans (enclosed_member hd))

theorem inside_binary (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (cap : HullBudget r S h) :
    S.card ≤ 2^h := by
  rcases S.eq_empty_or_nonempty with e | ne
  · simp [e]
  obtain ⟨M,C,w,hm,count⟩ := binary_witness hr (Minimal (· ∈ r.fiber))
    (fun _ hd => minimal_below hf hd) valid ne
  exact count.trans (Nat.pow_le_pow_right (by decide) (cap.witness hk hc valid M C w hm))

theorem inside_connected (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (cap : HullBudget r S h) :
    (singles S).card ≤ h+1 := by
  let L := singles S
  have sub : L ⊆ S := Finset.filter_subset _ _
  rcases L.eq_empty_or_nonempty with e | ne
  · change L.card ≤ _
    simp [e]
  have v : ∀ D ∈ L, D ∈ r.fiber := fun D hd => valid D (sub hd)
  have pb : PieceBudget L 1 := PieceBudget.of_encard (fun D hd => (Finset.mem_filter.mp hd).2)
  obtain ⟨M,C,w,hm,count⟩ := component_witness hr hf v ne pb
  have bh : HullBudget r L h := cap.restrict hc (compl_subset_compl.mpr (sea_anti _ sub))
  have cost := bh.witness hk hc v M C w hm
  simpa [binomBound,Finset.sum_range_succ,add_comm] using count.trans (binomBound_mono cost 1)

end Schiffer.FiniteList.MaterialGraph
