import FiniteTotalAttachments

/-!
# Joint realization of disjoint attachments

The singleton and its selected two-component matches form a family whose
owners agree at every shared point. The filled union is therefore a match,
and its components are exactly the singleton and the selected attachments.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S R : Finset (Set X)} {P : Set X}

/-- Any pairwise disjoint selection of attachments to a connected match is
realized by a member of the full list, including the empty selection. -/
theorem realize_attachments (hr : Regular r) (nonempty : ∀ D ∈ r.fiber, D.Nonempty)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (full : Full r S) (hp : P ∈ singles S)
    (partners : ∀ Q ∈ R, MaterialPair r.fiber P Q ∧ Q ⊆ (sea r.anchor S)ᶜ)
    (disj : (R : Set (Set X)).Pairwise Disjoint) :
    ∃ D ∈ S, materialPieces D = (↑(insert P R) : Set (Set X)) := by
  obtain ⟨pS,pSingle⟩ := Finset.mem_filter.mp hp
  let T := insert P (R.image (P ∪ ·))
  have pT : P ∈ T := Finset.mem_insert_self _ _
  have pairT {Q : Set X} (hq : Q ∈ R) : P ∪ Q ∈ T :=
    Finset.mem_insert_of_mem (Finset.mem_image_of_mem _ hq)
  have sub : T ⊆ S := by
    intro D hd
    rcases Finset.mem_insert.mp hd with rfl | h
    · exact pS
    obtain ⟨Q,hq,rfl⟩ := Finset.mem_image.mp h
    exact full _ (partners Q hq).1.valid (union_subset (enclosed_member pS) (partners Q hq).2)
  have vT (D : Set X) (hd : D ∈ T) := valid D (sub hd)
  have shapes (D : Set X) (hd : D ∈ T) := hr.shape D (vT D hd)
  have unique {A B : Set X} {x : X} (ha : A ∈ insert P R) (hb : B ∈ insert P R)
      (xa : x ∈ A) (xb : x ∈ B) : A = B := by
    by_contra ne
    apply Set.disjoint_left.mp (show Disjoint A B from ?_) xa xb
    rcases Finset.mem_insert.mp ha with rfl | ar
    · exact (partners _ ((Finset.mem_insert.mp hb).resolve_left (Ne.symm ne))).1.disjoint
    rcases Finset.mem_insert.mp hb with rfl | br
    · exact (partners _ ar).1.disjoint.symm
    · exact disj ar br ne
  have label {D : Set X} {x : X} (hd : D ∈ T) (hx : x ∈ D) :
      connectedComponentIn D x ∈ insert P R := by
    rcases Finset.mem_insert.mp hd with rfl | h
    · rw [pSingle.component hx]
      exact Finset.mem_insert_self _ _
    obtain ⟨Q,hq,rfl⟩ := Finset.mem_image.mp h
    rcases hx with hx | hx
    · rw [(partners _ hq).1.component_at hx]
      exact Finset.mem_insert_self _ _
    rw [union_comm P Q,(partners _ hq).1.symm.component_at hx]
    exact Finset.mem_insert_of_mem hq
  have same : WholeOwners r.anchor T := by
    intro x _ A ha B hb
    obtain ⟨ha,xa⟩ := mem_owners.mp ha
    obtain ⟨hb,xb⟩ := mem_owners.mp hb
    exact unique (label ha xa) (label hb xb) (mem_connectedComponentIn xa)
      (mem_connectedComponentIn xb)
  let D := (sea r.anchor T)ᶜ
  have matched : D ∈ r.fiber := Data.whole_owner_hull vT shapes ⟨P,pT⟩ same
  have component {x : X} (hx : x ∈ D) : connectedComponentIn D x ∈ insert P R := by
    obtain ⟨q,_,J,hj,eq,_⟩ := whole_owner_carrier shapes same (Data.far_fluid vT r.remote) hx
    rw [eq]
    exact label (mem_owners.mp hj).1 (mem_owners.mp hj).2
  refine ⟨D,full D matched (compl_subset_compl.mpr (sea_anti _ sub)),?_⟩
  ext B
  constructor
  · rintro ⟨x,hx,rfl⟩
    exact component hx
  intro hb
  have point : ∃ x ∈ B, x ∈ D := by
    rcases Finset.mem_insert.mp hb with rfl | h
    · obtain ⟨x,hx⟩ := nonempty _ (valid _ pS)
      exact ⟨x,hx,enclosed_member pT hx⟩
    obtain ⟨x,hx,eq⟩ := (partners _ h).1.rightPiece
    exact ⟨x,eq ▸ mem_connectedComponentIn hx,enclosed_member (pairT h) hx⟩
  obtain ⟨x,xb,xd⟩ := point
  exact ⟨x,xd,unique (component xd) hb (mem_connectedComponentIn xd) xb⟩

end Schiffer.FiniteList.MaterialGraph
