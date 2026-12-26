import Mathlib.Data.Finset.Powerset
import Mathlib.Algebra.Order.Ring.Nat

/-! # A gap in the number of pairwise compatible subsets -/

open Finset
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph

variable {α : Type*} {p : α → α → Prop}

private noncomputable def compatibleSets (p : α → α → Prop) (R : Finset α) :=
  R.powerset.filter fun A : Finset α => (A : Set α).Pairwise p

private abbrev count (p : α → α → Prop) (R : Finset α) := (compatibleSets p R).card

private lemma mem_compatibleSets {R A : Finset α} :
    A ∈ compatibleSets p R ↔ A ⊆ R ∧ (A : Set α).Pairwise p := by
  simp [compatibleSets]

private lemma count_le (R : Finset α) : count p R ≤ 2 ^ R.card := by
  simpa [count, compatibleSets] using
    (Finset.card_filter_le R.powerset (fun A : Finset α => (A : Set α).Pairwise p))

private lemma count_mono {R S : Finset α} (h : R ⊆ S) : count p R ≤ count p S := by
  apply Finset.card_le_card
  intro A hA
  obtain ⟨hR, hp⟩ := mem_compatibleSets.mp hA
  exact mem_compatibleSets.mpr ⟨hR.trans h, hp⟩

private lemma count_of_pairwise {R : Finset α} (h : (R : Set α).Pairwise p) :
    count p R = 2 ^ R.card := by
  unfold count compatibleSets
  rw [Finset.filter_eq_self.mpr, Finset.card_powerset]
  exact fun A hA => h.mono (Finset.mem_powerset.mp hA)

private lemma count_insert (hs : Symmetric p) {x : α} {R : Finset α} (hx : x ∉ R) :
    count p (insert x R) = count p R + count p (R.filter (p x)) := by
  let C := compatibleSets p (R.filter (p x))
  have hC {A : Finset α} (h : A ∈ C) : x ∉ A := by
    intro hxa
    exact hx (Finset.mem_filter.mp ((mem_compatibleSets.mp h).1 hxa)).1
  have hsplit : compatibleSets p (insert x R) = compatibleSets p R ∪ C.image (insert x) := by
    unfold compatibleSets
    rw [Finset.powerset_insert, Finset.filter_union, Finset.filter_image]
    congr 2
    ext A
    simp only [Finset.mem_filter, Finset.mem_powerset, Finset.coe_insert, C, mem_compatibleSets]
    by_cases hA : A ⊆ R
    · rw [Set.pairwise_insert_of_symmetric_of_notMem hs (show x ∉ (A : Set α) from fun h => hx (hA h))]
      have hsub : A ⊆ R.filter (p x) ↔ ∀ b ∈ A, p x b :=
        ⟨fun h b hb => (Finset.mem_filter.mp (h hb)).2,
         fun h b hb => Finset.mem_filter.mpr ⟨hA hb, h b hb⟩⟩
      simp [hA, hsub, and_comm]
    · have hsub : ¬ A ⊆ R.filter (p x) := fun h => hA (h.trans (filter_subset _ _))
      simp [hA, hsub]
  have hd : Disjoint (compatibleSets p R) (C.image (insert x)) := by
    apply Finset.disjoint_left.mpr
    intro B hB hi
    obtain ⟨A, _, rfl⟩ := Finset.mem_image.mp hi
    exact hx ((mem_compatibleSets.mp hB).1 (Finset.mem_insert_self _ _))
  change (compatibleSets p (insert x R)).card = _ + C.card
  rw [hsplit, Finset.card_union_of_disjoint hd, Finset.card_image_of_injOn]
  exact fun A hA B hB he => by
    simpa [Finset.erase_insert (hC hA), Finset.erase_insert (hC hB)] using
      congrArg (fun (S : Finset α) => S.erase x) he

/-- The three cases select neither endpoint of an incompatible pair, its first
endpoint, or its second endpoint. -/
private lemma split_incompatible (hs : Symmetric p) {R : Finset α}
    (hR : ¬ (R : Set α).Pairwise p) :
    ∃ T U V : Finset α, R.card = T.card + 2 ∧ U ⊆ T ∧ V ⊆ T ∧
      count p R = count p T + count p U + count p V := by
  rw [Set.Pairwise] at hR
  push_neg at hR
  obtain ⟨a, ha, b, hb, hab, hp⟩ := hR
  let T := (R.erase a).erase b
  have hb' : b ∈ R.erase a := Finset.mem_erase.mpr ⟨Ne.symm hab, hb⟩
  have hbT : b ∉ T := Finset.notMem_erase _ _
  have hin : insert b T = R.erase a := Finset.insert_erase hb'
  have haT : a ∉ insert b T := hin ▸ Finset.notMem_erase _ _
  have hrepr : insert a (insert b T) = R := by rw [hin, Finset.insert_erase ha]
  refine ⟨T, T.filter (p b), T.filter (p a), ?_, filter_subset _ _, filter_subset _ _, ?_⟩
  · rw [← hrepr, Finset.card_insert_of_notMem haT, Finset.card_insert_of_notMem hbT]
  · rw [← hrepr, count_insert hs haT, count_insert hs hbT, Finset.filter_insert]
    simp [hp]

private lemma subset_eq_or_half {U T : Finset α} (h : U ⊆ T) :
    U = T ∨ 2 * count p U ≤ 2 ^ T.card := by
  by_cases he : U = T
  · exact Or.inl he
  right
  have hlt : U.card < T.card :=
    Finset.card_lt_card ((Finset.ssubset_iff_subset_ne).mpr ⟨h, he⟩)
  calc
    2 * count p U ≤ 2 * 2 ^ U.card := Nat.mul_le_mul_left _ (count_le U)
    _ = 2 ^ (U.card + 1) := by rw [pow_succ, Nat.mul_comm]
    _ ≤ 2 ^ T.card := Nat.pow_le_pow_right (by decide) hlt

private lemma nonpairwise_bound (hs : Symmetric p) {R : Finset α}
    (hR : ¬ (R : Set α).Pairwise p) : 4 * count p R ≤ 3 * 2 ^ R.card := by
  obtain ⟨T, U, V, hcard, hU, hV, hsplit⟩ := split_incompatible hs hR
  have ht := count_le (p := p) T
  have hu := count_mono (p := p) hU
  have hv := count_mono (p := p) hV
  rw [hcard, pow_add, hsplit]
  omega

/-- Above two thirds, the only nontrivial restriction is one forbidden pair. -/
private lemma above_two_thirds (hs : Symmetric p) {R : Finset α}
    (hR : ¬ (R : Set α).Pairwise p) (hd : 2 * 2 ^ R.card < 3 * count p R) :
    ∃ m, R.card = m + 2 ∧ count p R = 3 * 2 ^ m := by
  obtain ⟨T, U, V, hcard, hU, hV, hsplit⟩ := split_incompatible hs hR
  have ht := count_le (p := p) T
  have hu := count_mono (p := p) hU
  have hv := count_mono (p := p) hV
  rw [hcard, pow_add, hsplit] at hd
  have hT : (T : Set α).Pairwise p := by
    by_contra h
    have := nonpairwise_bound hs h
    omega
  rcases subset_eq_or_half (p := p) hU with rfl | hh
  · rcases subset_eq_or_half (p := p) hV with rfl | hh
    · exact ⟨_, hcard, by rw [hsplit, count_of_pairwise hT]; omega⟩
    · omega
  · omega

/-- If more than half of all subsets are pairwise compatible, their number is
half the full powerset plus a power of two. -/
theorem independent_card_gap (R : Finset α) (p : α → α → Prop) (hs : Symmetric p)
    (hn : 1 ≤ R.card)
    (hd : 2 ^ R.card < 2 * (R.powerset.filter fun A : Finset α => (A : Set α).Pairwise p).card) :
    ∃ j : ℕ, j < R.card ∧
      (R.powerset.filter fun A : Finset α => (A : Set α).Pairwise p).card =
        2 ^ (R.card - 1) + 2 ^ j := by
  change 2 ^ R.card < 2 * count p R at hd
  change ∃ j : ℕ, j < R.card ∧ count p R = 2 ^ (R.card - 1) + 2 ^ j
  by_cases hR : (R : Set α).Pairwise p
  · refine ⟨R.card - 1, by omega, ?_⟩
    rw [count_of_pairwise hR]
    conv_lhs => rw [show R.card = (R.card - 1) + 1 by omega, pow_succ]
    omega
  obtain ⟨T, U, V, hcard, hU, hV, hsplit⟩ := split_incompatible hs hR
  have ht := count_le (p := p) T
  have hu := count_mono (p := p) hU
  have hv := count_mono (p := p) hV
  rw [hcard, pow_add, hsplit] at hd
  have hbase : 2 ^ (R.card - 1) = 2 * 2 ^ T.card := by rw [hcard]; simp [pow_succ, Nat.mul_comm]
  by_cases hT : (T : Set α).Pairwise p
  · have cT := count_of_pairwise hT
    have cU := count_of_pairwise (hT.mono (show (U : Set α) ⊆ T from hU))
    have cV := count_of_pairwise (hT.mono (show (V : Set α) ⊆ T from hV))
    rcases subset_eq_or_half (p := p) hU with rfl | hu'
    · exact ⟨V.card, by have := Finset.card_le_card hV; omega, by omega⟩
    rcases subset_eq_or_half (p := p) hV with rfl | hv'
    · exact ⟨U.card, by have := Finset.card_le_card hU; omega, by omega⟩
    · omega
  · have quarter := nonpairwise_bound hs hT
    rcases subset_eq_or_half (p := p) hU with rfl | hu'
    · rcases subset_eq_or_half (p := p) hV with rfl | hv'
      · obtain ⟨m, hm, hc⟩ := above_two_thirds hs hT (by omega)
        refine ⟨m, by omega, ?_⟩
        rw [hm, pow_add] at hbase
        omega
      · omega
    · omega

end Schiffer.FiniteList.MaterialGraph
