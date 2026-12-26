import FiniteCompleteHull

/-!
# Attachments to a connected match

In a full sublist, every other component of a candidate containing the
connected match as a whole component gives a two-component match by itself
with that match. The material graph bounds their total number, and a subset
of these attachments records each member of the owner group.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S : Finset (Set X)} {D K P Q : Set X} {h : ℕ}

omit [NormedSpace ℝ X] in
private theorem piece_restrict (hp : P ∈ materialPieces D) (pk : P ⊆ K) (kd : K ⊆ D) :
    P ∈ materialPieces K := by
  obtain ⟨x,hx,rfl⟩ := hp
  exact ⟨x,pk (mem_connectedComponentIn hx),Set.Subset.antisymm
    (connectedComponentIn_mono x kd)
    (isPreconnected_connectedComponentIn.subset_connectedComponentIn
      (mem_connectedComponentIn hx) pk)⟩

omit [NormedSpace ℝ X] in
private theorem pair_encard {F : Set (Set X)} (pair : MaterialPair F P Q) :
    (materialPieces (P ∪ Q)).encard ≤ 2 := by
  rw [← Set.encard_pair pair.distinct]
  apply Set.encard_mono
  rintro _ ⟨x,hx,rfl⟩
  rcases hx with hx | hx
  · exact Or.inl (pair.component_at hx)
  exact Or.inr (by simpa [union_comm Q P] using pair.symm.component_at hx)

/-- All the remainders over a connected match are unions from a common
finite set of partners. Each connected match uses one place in the budget. -/
theorem attachment_roster (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h) (hp : P ∈ singles S) :
    ∃ R : Finset (Set X), R.card + (singles S).card ≤ h+1 ∧
      (∀ Q ∈ R, MaterialPair r.fiber P Q ∧ Q ⊆ (sea r.anchor S)ᶜ) ∧
      ∀ D ∈ S, P ∈ materialPieces D →
        ∀ B ∈ materialPieces D, P ≠ B → B ∈ R := by
  let A := S.filter fun J => (materialPieces J).encard ≤ 2
  have sub : A ⊆ S := Finset.filter_subset _ _
  have small : ∀ J ∈ A, J ∈ membersAtMost r.fiber 2 :=
    fun J hj => ⟨valid J (sub hj),(Finset.mem_filter.mp hj).2⟩
  have singles_eq : singles A = singles S := by
    ext J
    constructor
    · intro hj
      obtain ⟨a,s⟩ := Finset.mem_filter.mp hj
      exact Finset.mem_filter.mpr ⟨sub a,s⟩
    intro hj
    obtain ⟨a,s⟩ := Finset.mem_filter.mp hj
    exact Finset.mem_filter.mpr ⟨Finset.mem_filter.mpr ⟨a,s.trans (by decide)⟩,s⟩
  have localCap : HullBudget r A h := cap.restrict hc (compl_subset_compl.mpr (sea_anti _ sub))
  have cert := (localCap.witness hk hc (fun J hj => valid J (sub hj))).graph
    hr hk hf nonempty hc small
  let R := (A.image (· \ P)).filter fun B => MaterialPair (A : Set (Set X)) P B
  have partner : ∀ B ∈ R, MaterialPair (A : Set (Set X)) P B :=
    fun B hb => (Finset.mem_filter.mp hb).2
  have count := (cert.partners (singles_eq.symm ▸ hp) partner).1
  rw [singles_eq] at count
  refine ⟨R,count,?_,?_⟩
  · intro B hb
    have e := partner B hb
    exact ⟨e.mono (fun J hj => valid J (sub hj)),
      subset_union_right.trans (enclosed_member (sub e.valid))⟩
  intro D hd pd
  have pD := part_le pd
  have addPiece (B : Set X) (bd : B ∈ materialPieces D) (ne : P ≠ B) : B ∈ R := by
    have le : P ∪ B ⊆ D := union_subset pD (part_le bd)
    have member : P ∪ B ∈ r.fiber := by
      obtain ⟨x,hx,rfl⟩ := bd
      exact Data.upper_insert (valid _ (Finset.mem_filter.mp hp).1) (valid D hd) pD
        (hr.shape D (valid D hd)) hx
    have e : MaterialPair r.fiber P B := ⟨ne,member,piece_restrict pd subset_union_left le,
      piece_restrict bd subset_union_right le⟩
    have listed : P ∪ B ∈ A := Finset.mem_filter.mpr
      ⟨full.closed_down hd member le,pair_encard e⟩
    have recover : (P ∪ B) \ P = B := Set.union_diff_cancel_left (Set.disjoint_iff_inter_eq_empty.mp e.disjoint).le
    exact Finset.mem_filter.mpr ⟨Finset.mem_image.mpr ⟨_,listed,recover⟩,
      ⟨ne,listed,e.leftPiece,e.rightPiece⟩⟩
  exact addPiece

/-- The roster gives an injective subset code for the remainder. -/
theorem attachment_bound (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h) (hp : P ∈ singles S) :
    ∃ R : Finset (Set X), R.card + (singles S).card ≤ h+1 ∧
      (∀ Q ∈ R, MaterialPair r.fiber P Q ∧ Q ⊆ (sea r.anchor S)ᶜ) ∧
      ∀ D ∈ S, P ∈ materialPieces D →
        D \ P ∈ R.powerset.image (fun L : Finset (Set X) => ⋃₀ (L : Set (Set X))) := by
  obtain ⟨R,lim,pairs,roster⟩ := attachment_roster hr hk hf hc nonempty valid full cap hp
  refine ⟨R,lim,pairs,?_⟩
  intro D hd pd
  have addPiece := roster D hd pd
  let L := R.filter fun B => B ∈ materialPieces D
  refine Finset.mem_image.mpr ⟨L,Finset.mem_powerset.mpr (Finset.filter_subset _ _),?_⟩
  ext x
  constructor
  · intro hx
    obtain ⟨B,hB,hxB⟩ := Set.mem_sUnion.mp hx
    obtain ⟨b,bd⟩ := Finset.mem_filter.mp (show B ∈ L from hB)
    exact ⟨part_le bd hxB,Set.disjoint_left.mp (pairs B b).1.disjoint.symm hxB⟩
  intro hx
  obtain ⟨xd,xp⟩ := hx
  have bx := mem_connectedComponentIn xd
  have bd : connectedComponentIn D x ∈ materialPieces D := ⟨x,xd,rfl⟩
  have b := addPiece _ bd (fun eq => xp (eq.symm ▸ bx))
  exact Set.mem_sUnion.mpr ⟨_,(show connectedComponentIn D x ∈ L from
    Finset.mem_filter.mpr ⟨b,bd⟩),bx⟩

/-- Keeping the component at a fixed point determines an owner from its
remaining attachments. -/
theorem owner_bound_at_singleton (hr : Regular r) (hk : IsCompact r.region)
    (hf : r.fiber.Finite) (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h) (hp : P ∈ singles S) (q : X) :
    (ownerGroup S q P).card ≤ 2^(h+1-(singles S).card) := by
  obtain ⟨R,lim,_,code⟩ := attachment_bound hr hk hf hc nonempty valid full cap hp
  have piece {D : Set X} (hd : D ∈ ownerGroup S q P) : P ∈ materialPieces D :=
    ⟨q,(mem_owners.mp (mem_ownerGroup.mp hd).1).2,(mem_ownerGroup.mp hd).2⟩
  have inj : Set.InjOn (· \ P) (↑(ownerGroup S q P) : Set (Set X)) := by
    intro D hd J hj eq
    exact (Set.union_diff_cancel (part_le (piece hd))).symm.trans
      ((congrArg (P ∪ ·) eq).trans (Set.union_diff_cancel (part_le (piece hj))))
  calc
    (ownerGroup S q P).card ≤ (R.powerset.image (fun L : Finset (Set X) => ⋃₀ (L : Set (Set X)))).card :=
      Finset.card_le_card_of_injOn (· \ P) (fun D hd => code D (ownerGroup_sub hd) (piece hd)) inj
    _ ≤ R.powerset.card := Finset.card_image_le
    _ = 2^R.card := Finset.card_powerset R
    _ ≤ _ := Nat.pow_le_pow_right (by decide) (by omega)

end Schiffer.FiniteList.MaterialGraph
