import FiniteBooleanRank
import FiniteIndependentGap
import FiniteRosterRealization

/-! # Counting extensions of connected matches -/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph

/-- Members of the list that contain the given material component. -/
def extensions {X : Type*} [TopologicalSpace X] (S : Finset (Set X)) (P : Set X) :=
  S.filter fun D => P ∈ materialPieces D

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S R : Finset (Set X)} {P : Set X} {h : ℕ}

/-- Two distinct matching components would permit an empty match. -/
theorem unique_extension_piece (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h)
    (hp : P ∈ singles S) {Q D : Set X} (hq : Q ∈ S) (hd : D ∈ S)
    (pd : P ∈ materialPieces D) (qd : Q ∈ materialPieces D) : Q = P := by
  by_contra ne
  obtain ⟨R,_,pairs,all⟩ := attachment_roster hr hk hf hc nonempty valid full cap hp
  exact no_singleton_triangle nonempty (pairs Q (all D hd pd Q qd (Ne.symm ne))).1
    (valid P (Finset.mem_filter.mp hp).1) (valid Q hq)

/-- Each member of an anchored list extends exactly one connected match. -/
theorem anchored_sum (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h) (anchor : Anchored S) :
    S.card = ∑ P ∈ singles S, (extensions S P).card := by
  have cover : (singles S).biUnion (extensions S) = S := by
    ext D
    constructor
    · intro hd
      obtain ⟨P,_,hp⟩ := Finset.mem_biUnion.mp hd
      exact (Finset.mem_filter.mp hp).1
    intro hd
    obtain ⟨P,hp,pd⟩ := anchor D hd
    exact Finset.mem_biUnion.mpr ⟨P,hp,Finset.mem_filter.mpr ⟨hd,pd⟩⟩
  calc
    S.card = ((singles S).biUnion (extensions S)).card := congrArg Finset.card cover.symm
    _ = _ := by
      apply Finset.card_biUnion
      intro P hp Q hq ne
      apply Finset.disjoint_left.mpr
      intro D hP hQ
      obtain ⟨hd,pd⟩ := Finset.mem_filter.mp hP
      obtain ⟨_,qd⟩ := Finset.mem_filter.mp hQ
      exact ne (unique_extension_piece hr hk hf hc nonempty valid full cap hp
        (Finset.mem_filter.mp hq).1 hd pd qd).symm

private theorem card_extensions_of_roster (hr : Regular r) (nonempty : ∀ D ∈ r.fiber, D.Nonempty)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (full : Full r S) (hp : P ∈ singles S)
    (pairs : ∀ Q ∈ R, MaterialPair r.fiber P Q ∧ Q ⊆ (sea r.anchor S)ᶜ)
    (all : ∀ D ∈ S, P ∈ materialPieces D → ∀ B ∈ materialPieces D, P ≠ B → B ∈ R) :
    (extensions S P).card =
      (R.powerset.filter fun A : Finset (Set X) => (A : Set (Set X)).Pairwise Disjoint).card := by
  let rest (D : Set X) := R.filter fun B => B ∈ materialPieces D
  have recover {D} (hd : D ∈ extensions S P) :
      materialPieces D = (↑(insert P (rest D)) : Set (Set X)) := by
    obtain ⟨hD,pd⟩ := Finset.mem_filter.mp hd
    ext B
    constructor
    · intro bd
      by_cases eq : B = P
      · exact Finset.mem_insert.mpr (Or.inl eq)
      exact Finset.mem_insert_of_mem (Finset.mem_filter.mpr ⟨all D hD pd B bd (Ne.symm eq),bd⟩)
    intro hb
    rcases Finset.mem_insert.mp hb with rfl | br
    · exact pd
    exact (Finset.mem_filter.mp br).2
  apply Finset.card_nbij rest
  · intro D _
    refine Finset.mem_filter.mpr ⟨Finset.mem_powerset.mpr (Finset.filter_subset _ _),?_⟩
    intro B hb C hc ne
    obtain ⟨x,_,rfl⟩ := (Finset.mem_filter.mp hb).2
    obtain ⟨y,_,rfl⟩ := (Finset.mem_filter.mp hc).2
    exact Set.disjoint_left.mpr fun z hz hz' =>
      ne ((connectedComponentIn_eq hz).trans (connectedComponentIn_eq hz').symm)
  · intro D hd J hj eq
    rw [← union_pieces D,← union_pieces J,recover hd,recover hj,eq]
  intro A ha
  obtain ⟨ar,dis⟩ := Finset.mem_filter.mp ha
  have sub := Finset.mem_powerset.mp ar
  obtain ⟨D,hd,pieces⟩ := realize_attachments hr nonempty valid full hp
    (fun Q hQ => pairs Q (sub hQ)) dis
  refine ⟨D,Finset.mem_filter.mpr ⟨hd,pieces ▸ Finset.mem_insert_self _ _⟩,?_⟩
  ext B
  simp only [rest,Finset.mem_filter,pieces,Finset.mem_coe,Finset.mem_insert]
  constructor
  · rintro ⟨br,rfl | ba⟩
    · exact ((pairs _ br).1.distinct rfl).elim
    exact ba
  intro ba
  exact ⟨sub ba,Or.inr ba⟩

/-- Above half of the budget's powerset, the exact number of extensions is
half of that powerset plus a power of two. -/
theorem extension_gap (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h) (hp : P ∈ singles S) :
    let k := h+1-(singles S).card
    (extensions S P).card ≤ 2^k ∧ (1 ≤ k → 2^k < 2*(extensions S P).card →
      ∃ j : ℕ, j < k ∧ (extensions S P).card = 2^(k-1)+2^j) := by
  let k := h+1-(singles S).card
  obtain ⟨R,lim,pairs,all⟩ := attachment_roster hr hk hf hc nonempty valid full cap hp
  have room : R.card ≤ k := by dsimp [k]; omega
  rw [card_extensions_of_roster hr nonempty valid full hp pairs all]
  let n := (R.powerset.filter fun A : Finset (Set X) => (A : Set (Set X)).Pairwise Disjoint).card
  change n ≤ 2^k ∧ (1 ≤ k → 2^k < 2*n → ∃ j : ℕ, j < k ∧ n = 2^(k-1)+2^j)
  have bound : n ≤ 2^R.card := (Finset.card_filter_le ..).trans_eq (Finset.card_powerset R)
  refine ⟨bound.trans (Nat.pow_le_pow_right (by decide) room),fun pos above => ?_⟩
  have eq : R.card = k := by
    by_contra ne
    have gap : R.card + 1 ≤ k := by omega
    have le : 2^(R.card+1) ≤ 2^k := Nat.pow_le_pow_right (by decide) gap
    rw [pow_succ] at le
    omega
  rw [← eq] at pos above ⊢
  have gap := independent_card_gap R Disjoint Disjoint.symm pos
  rw [Finset.filter_congr_decidable R.powerset
    (fun A : Finset (Set X) => (A : Set (Set X)).Pairwise Disjoint) _] at gap
  exact gap above

end Schiffer.FiniteList.MaterialGraph
