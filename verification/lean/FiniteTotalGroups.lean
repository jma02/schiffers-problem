import FiniteTotalHidden
import FiniteTotalAttachments

/-!
# Matching and nonmatching owners at a crossing

A matching owner is itself a connected member of the list. The other
owners must either pay separately for every free connected rival or
permit deletion of their common piece. These alternatives give a total
count without restricting the number of pieces of the candidates.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph

section Counts

variable {X : Type*} [NormedAddCommGroup X]
  {S : Finset (Set X)} {P : Set X} {q : X} {a b : ℕ}

theorem singleton_owners_sub : owners (singles S) q ⊆ ownerPieces S q := by
  intro D hd
  obtain ⟨he,hq⟩ := mem_owners.mp hd
  obtain ⟨hS,hs⟩ := Finset.mem_filter.mp he
  exact Finset.mem_image.mpr ⟨D,mem_owners.mpr ⟨hS,hq⟩,Single.component hs hq⟩

theorem singleton_owners_eq (S : Finset (Set X)) (q : X) :
    (singles S).card = (owners (singles S) q).card + (singles (free S q)).card := by
  have same : free (singles S) q = singles (free S q) := by
    ext x
    simp only [free,singles,Finset.mem_filter]
    tauto
  rw [← same,count_split]

theorem singleton_owners_at (hp : P ∈ ownerPieces S q) (hs : P ∈ singles S) :
    P ∈ owners (singles S) q := by
  obtain ⟨D,hd,eq⟩ := Finset.mem_image.mp hp
  exact mem_owners.mpr ⟨hs,eq ▸ mem_connectedComponentIn (mem_owners.mp hd).2⟩

theorem group_count_all (bound : ∀ P ∈ ownerPieces S q, (ownerGroup S q P).card ≤ a) :
    S.card ≤ (free S q).card + (ownerPieces S q).card * a := by
  have c := Finset.card_le_mul_card_image (owners S q) (f := fun D => connectedComponentIn D q)
    a bound
  change (owners S q).card ≤ a * (ownerPieces S q).card at c
  rw [Nat.mul_comm] at c
  have sum := count_split S q
  omega

theorem group_count_two (left : ∀ P ∈ singles S, (ownerGroup S q P).card ≤ a)
    (right : ∀ P ∈ ownerPieces S q, P ∉ singles S → (ownerGroup S q P).card ≤ b) :
    let m := (owners (singles S) q).card
    let t := (ownerPieces S q).card
    S.card ≤ (free S q).card + m*a + (t-m)*b := by
  let A := owners (singles S) q
  let B := ownerPieces S q \ A
  let H := ownerGroup S q
  have x := Finset.card_biUnion_le_card_mul A H a
    (fun P hp => left P (mem_owners.mp hp).1)
  have y := Finset.card_biUnion_le_card_mul B H b (by
    intro P hp
    obtain ⟨hi,hn⟩ := Finset.mem_sdiff.mp hp
    exact right P hi (fun hs => hn (singleton_owners_at hi hs)))
  have cov : owners S q ⊆ A.biUnion H ∪ B.biUnion H := by
    intro D hd
    let P := connectedComponentIn D q
    have pin : P ∈ ownerPieces S q := Finset.mem_image_of_mem _ hd
    have dp : D ∈ H P := mem_ownerGroup.mpr ⟨hd,rfl⟩
    by_cases h : P ∈ A
    · exact Finset.mem_union_left _ (Finset.mem_biUnion.mpr ⟨P,h,dp⟩)
    exact Finset.mem_union_right _
      (Finset.mem_biUnion.mpr ⟨P,Finset.mem_sdiff.mpr ⟨pin,h⟩,dp⟩)
  have size : B.card = (ownerPieces S q).card - A.card :=
    Finset.card_sdiff_of_subset singleton_owners_sub
  rw [size] at y
  have lim := (Finset.card_le_card cov).trans (Finset.card_union_le _ _)
  have sum := count_split S q
  change S.card ≤ (free S q).card + A.card*a + ((ownerPieces S q).card-A.card)*b
  omega

end Counts

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] {r : Data X}
  {S : Finset (Set X)} {q : X} {P : Set X} {h k : ℕ}

open private split_of_common_piece from FiniteOwnerCount

/-- The last owner comparison in an enclosure with a free member
charges one more chamber even when an exchange is needed. -/
theorem total_owner_with_free (hr : Regular r) (hk : IsCompact r.region)
    (hf : r.fiber.Finite) (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (hq : q ∈ frontier (sea r.anchor S))
    (gap : (free S q).Nonempty) (cap : HullBudget r (retain S q P) k) :
    (ownerGroup S q P).card ≤ 2^(k-1) := by
  rcases (ownerGroup S q P).eq_empty_or_nonempty with e | ne
  · simp [e]
  let L := retain S q P
  have val : ∀ D ∈ L, D ∈ r.fiber := fun D hd => valid D (retain_sub hd)
  have ownersL : owners L q = ownerGroup S q P := by
    ext D
    constructor
    · intro hD
      obtain ⟨hL,hqD⟩ := mem_owners.mp hD
      exact (Finset.mem_union.mp hL).resolve_right fun f => (mem_free.mp f).2 hqD
    · intro hD
      exact mem_owners.mpr ⟨Finset.mem_union_left _ hD,(mem_owners.mp (mem_ownerGroup.mp hD).1).2⟩
  have split : Split r L q := by
    apply split_of_common_piece (P := P) hr val
      (closure_mono (sea_anti r.anchor retain_sub) (frontier_subset_closure hq)) (ownersL.symm ▸ ne)
    · obtain ⟨D,hd⟩ := gap
      exact ⟨D,mem_free.mpr ⟨Finset.mem_union_right _ hd,(mem_free.mp hd).2⟩⟩
    · intro D hd
      exact (mem_ownerGroup.mp (ownersL ▸ hd)).2
  obtain ⟨T,st,card⟩ := split.owner_step hr
  rw [ownersL] at card
  have next : HullBudget r T (k-1) := by
    intro M hm sub
    have charge := st.strict_budget hr hk hc val hm.1 sub
    exact Nat.le_sub_of_add_le (charge.trans (cap M hm
      (sub.trans (compl_subset_compl.mpr st.extends_sea))))
  rw [← card]
  exact inside_binary hr hk hf hc st.valid next

end Schiffer.FiniteList.MaterialGraph
