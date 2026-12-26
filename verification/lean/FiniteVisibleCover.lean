import FiniteInteriorCover
import FiniteLocalCover
import FiniteMaterialCover

/-!
# Charging the two sides of a distinguished candidate

The external reference cover uses chambers of D. Every such chamber
persists in the field of M ⊆ D. Proper fillings of a whole piece P of D
are covered using only chambers of M contained in P. The charges are
disjoint and all lie outside the initial common sea.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList
open ChamberCost

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S C : Finset (Set X)} {D J M P Q : Set X}

def insideChambers (r : Data X) (S : Finset (Set X)) (M : Set X) :=
  {A ∈ chambers (r.field M) | A ⊆ (sea r.anchor S)ᶜ}

def inPiece (r : Data X) (M P : Set X) :=
  {A ∈ chambers (r.field M) | A ⊆ P}

theorem Witness.split_charges (w : Witness r S D C) (hs : ∀ J ∈ S, J ∈ r.fiber)
    (hd : D ∈ S) (hk : IsCompact r.region) (hc : (chambers (r.field M)).Finite)
    (hm : M ∈ r.fiber) (md : M ⊆ D) (pq : P ∪ Q ⊆ D) (dis : Disjoint P Q) :
    C.card + ((inPiece r M P).ncard + (inPiece r M Q).ncard)
      ≤ (insideChambers r S M).ncard := by
  have fp : (inPiece r M P).Finite := hc.subset (fun _ h => h.1)
  have fq : (inPiece r M Q).Finite := hc.subset (fun _ h => h.1)
  have fd : (insideChambers r S M).Finite := hc.subset (fun _ h => h.1)
  have local_dis : Disjoint (inPiece r M P) (inPiece r M Q) := by
    apply Set.disjoint_left.mpr
    intro B hp hq
    obtain ⟨x,hx⟩ := hp.1.1.nonempty
    exact Set.disjoint_left.mp dis (hp.2 hx) (hq.2 hx)
  have local_sub : ∀ B ∈ inPiece r M P ∪ inPiece r M Q, B ⊆ D := by
    intro B hb
    rcases hb with h | h
    · exact h.2.trans (subset_union_left.trans pq)
    · exact h.2.trans (subset_union_right.trans pq)
  have outer_dis : Disjoint (C : Set (Set X)) (inPiece r M P ∪ inPiece r M Q) := by
    apply Set.disjoint_left.mpr
    intro B hb hlocal
    obtain ⟨x,hx,eq⟩ := (w.trapped B hb).1
    exact hx ((Data.field_spec w.valid).zero x (local_sub B hlocal (eq ▸ mem_connectedComponentIn hx)))
  rw [← Set.ncard_union_eq local_dis fp fq,← Set.ncard_coe_finset C,
    ← Set.ncard_union_eq outer_dis (Finset.finite_toSet C) (fp.union fq)]
  apply Set.ncard_le_ncard _ fd
  rintro B (hB|hB)
  · obtain ⟨ch,sub⟩ := w.compact_region hs B hB
    exact ⟨nested_chambers_subset hm w.valid md
      ⟨ch,hk.of_isClosed_subset isClosed_closure sub⟩,(w.trapped B hB).2⟩
  · have sub := local_sub B hB
    exact ⟨hB.elim (fun h => h.1) (fun h => h.1),
      fun _ hx hsea => sea_sub hsea D hd (sub hx)⟩

theorem inPiece_empty (r : Data X) (M : Set X) : inPiece r M ∅ = ∅ := by
  apply Set.eq_empty_of_forall_notMem
  exact fun _ h => h.1.1.nonempty.not_subset_empty h.2

namespace MaterialGraph

omit [NormedSpace ℝ X] in

theorem part_le (hp : P ∈ materialPieces D) : P ⊆ D := by
  obtain ⟨x,_,rfl⟩ := hp
  exact connectedComponentIn_subset _ _

omit [NormedSpace ℝ X] in
theorem proper_avoids {B : Set X} (hp : P ∈ materialPieces D)
    (le : B ⊆ P) (ne : B ≠ P) : B ∉ materialPieces D := by
  intro hb
  obtain ⟨x,hx,rfl⟩ := hb
  obtain ⟨y,_,rfl⟩ := hp
  exact ne (connectedComponentIn_eq (le (mem_connectedComponentIn hx))).symm

omit [NormedSpace ℝ X] in
theorem whole_single (hp : P ∈ materialPieces J) (sub : J ⊆ P) : Single J := by
  have eq := Set.Subset.antisymm (part_le hp) sub
  rw [eq] at hp
  obtain ⟨x,hx,hxJ⟩ := hp
  have all : ∀ B ∈ materialPieces J, B = J := by
    rintro _ ⟨y,hy,rfl⟩
    exact (connectedComponentIn_eq (hxJ.symm ▸ hy)).symm.trans hxJ
  exact Set.encard_le_one_iff.mpr fun _ _ hb hc => (all _ hb).trans (all _ hc).symm

/-- Local cost of one edge. The same chosen minimum pays for the marks
outside D and the marks inside each piece of D. -/
theorem label_cover (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : (chambers (r.field M)).Finite) (hs : ∀ J ∈ S, J ∈ r.fiber)
    (small : ∀ J ∈ S, Small J) (hd : D ∈ S) (hm : Minimal (· ∈ r.fiber) M)
    (md : M ⊆ D) {h : ℕ} (cap : (insideChambers r S M).ncard ≤ h) :
    ∃ G, LabelCover S D h G := by
  have valid := hs D hd
  have shape := hr.shape D valid
  obtain ⟨K,G,w,gsize,mark,hit⟩ := reference_cover_witness hr hs hd
  have avoid : ∀ B ∈ G, B ∉ materialPieces D := fun B hb hp => (mark B hb).1 (part_le hp)
  by_cases single : Single D
  · have piece : D ∈ materialPieces D := by rw [single_pieces (small D hd) single]; simp
    obtain ⟨U,labels,cover,cost⟩ := interior_piece_cover hr hk hf hc valid hm md piece
    have spent := (w.split_charges hs hd hk hc hm.1 md (P:=D) (Q:=∅)
      (by simp) (by simp)).trans cap
    rw [inPiece_empty,Set.ncard_empty] at spent
    refine ⟨G ∪ U,⟨?_,?_,?_⟩⟩
    · apply (Finset.card_union_le _ _).trans
      unfold inPiece at spent
      omega
    · intro B hb
      rcases Finset.mem_union.mp hb with hg | hu
      · exact avoid B hg
      exact proper_avoids piece (labels B hu).1 (labels B hu).2
    intro J hj ne
    left
    by_cases sub : J ⊆ D
    · have meets := (small J hj).1
      have nonempty : (J ∩ D).Nonempty := by rwa [Set.inter_eq_left.mpr sub]
      obtain ⟨B,hb,p⟩ := cover J (hs J hj) sub nonempty
        (fun hD => ne (Set.Subset.antisymm sub (part_le hD)))
      exact ⟨B,Finset.mem_union_right _ hb,p⟩
    obtain ⟨B,hb,p⟩ := hit J ⟨hj,sub⟩
    exact ⟨B,Finset.mem_union_left _ hb,p⟩
  obtain ⟨P,Q,ne,eq,pq⟩ := two_pieces (small D hd) single
  have hp : P ∈ materialPieces D := by rw [eq]; simp
  have hq : Q ∈ materialPieces D := by rw [eq]; simp
  have pair : MaterialPair r.fiber P Q := by
    refine ⟨ne,?_,?_,?_⟩ <;> rw [pq] <;> assumption
  obtain ⟨U,lP,cP,bP⟩ := interior_piece_cover hr hk hf hc valid hm md hp
  obtain ⟨V,lQ,cQ,bQ⟩ := interior_piece_cover hr hk hf hc valid hm md hq
  have spent := (w.split_charges hs hd hk hc hm.1 md pq.subset pair.disjoint).trans cap
  let L := G ∪ (U ∪ V)
  have room : L.card + (if Disjoint M P then 1 else 0) +
      (if Disjoint M Q then 1 else 0) ≤ h := by
    have a := Finset.card_union_le G (U ∪ V)
    have b := Finset.card_union_le U V
    unfold inPiece at spent
    dsimp only [L]
    omega
  refine ⟨L,⟨by omega,?_,?_⟩⟩
  · intro B hb
    rcases Finset.mem_union.mp hb with hg | hu
    · exact avoid B hg
    rcases Finset.mem_union.mp hu with u | v
    · exact proper_avoids hp (lP B u).1 (lP B u).2
    exact proper_avoids hq (lQ B v).1 (lQ B v).2
  intro J hj diff
  by_cases sub : J ⊆ D
  · have jsub : J ⊆ P ∪ Q := pq.symm ▸ sub
    have vj := hs J hj
    have pHit : (J ∩ P).Nonempty → P ∉ materialPieces J →
        ∃ B ∈ L, B ∈ materialPieces J := by
      intro meet miss
      obtain ⟨B,hb,mb⟩ := cP J vj sub meet miss
      exact ⟨B,Finset.mem_union_right _ (Finset.mem_union_left _ hb),mb⟩
    have qHit : (J ∩ Q).Nonempty → Q ∉ materialPieces J →
        ∃ B ∈ L, B ∈ materialPieces J := by
      intro meet miss
      obtain ⟨B,hb,mb⟩ := cQ J vj sub meet miss
      exact ⟨B,Finset.mem_union_right _ (Finset.mem_union_right _ hb),mb⟩
    by_cases p : (J ∩ P).Nonempty
    · by_cases full : P ∈ materialPieces J
      · by_cases q : (J ∩ Q).Nonempty
        · exact Or.inl (qHit q fun qfull => diff (Set.Subset.antisymm sub
            (pq ▸ Set.union_subset (part_le full) (part_le qfull))))
        have miss : Disjoint J Q := Set.disjoint_left.mpr fun x hx hy => q ⟨x,hx,hy⟩
        have save := Data.minimal_misses_optional valid shape hm md vj sub hq miss
        have subP : J ⊆ P := fun x hx =>
          (jsub hx).resolve_right (Set.disjoint_left.mp miss hx)
        exact Or.inr ⟨single,whole_single full subP,by rw [if_pos save] at room; omega⟩
      exact Or.inl (pHit p full)
    have miss : Disjoint J P := Set.disjoint_left.mpr fun x hx hy => p ⟨x,hx,hy⟩
    have subQ : J ⊆ Q := fun x hx =>
      (jsub hx).resolve_left (Set.disjoint_left.mp miss hx)
    by_cases full : Q ∈ materialPieces J
    · have save := Data.minimal_misses_optional valid shape hm md vj sub hp miss
      exact Or.inr ⟨single,whole_single full subQ,by rw [if_pos save] at room; omega⟩
    exact Or.inl (qHit (by rw [Set.inter_eq_left.mpr subQ]; exact (small J hj).1) full)
  obtain ⟨B,hb,p⟩ := hit J ⟨hj,sub⟩
  exact Or.inl ⟨B,Finset.mem_union_left _ hb,p⟩

/-- A witness only needs to minimize the full fiber below the chosen
edge. Different edges may use different minima. -/
theorem labels (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (hs : ∀ J ∈ S, J ∈ r.fiber) (small : ∀ J ∈ S, Small J)
    {h : ℕ} (cap : ∀ M, Minimal (· ∈ r.fiber) M → (∃ D ∈ S, M ⊆ D) →
      (insideChambers r S M).ncard ≤ h) : Labels S h := by
  intro D hd
  obtain ⟨M,hm,sub,minimal⟩ := minimal_below hf (hs D hd)
  exact label_cover hr hk hf (hc M hm) hs small hd minimal sub
    (cap M minimal ⟨D,hd,sub⟩)

end MaterialGraph
end Schiffer.FiniteList
