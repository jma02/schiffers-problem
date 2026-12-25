import FiniteComponentCodes

/-!
# Component covers and a correction to the binomial count

A cover is a finite collection of solids. Each candidate has at least
one of them as a whole component. Such a cover always exists with at
most one more entry than the number of bounded chambers of a member
of the family. A small cover saves part of the top binomial coefficient.
-/

open Set Filter Topology MeasureTheory
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

section Pieces
variable {X : Type*} [TopologicalSpace X] {S T G : Finset (Set X)} {s : ℕ}

def ComponentCover (A : Set (Set X)) (G : Finset (Set X)) : Prop :=
  ∀ D ∈ A, ∃ B ∈ G, B ∈ materialPieces D

/-- Reserve one component from the cover in addition to tracking all
active components. The reserved component may itself be active. -/
def CoveredBudget (S G : Finset (Set X)) (s : ℕ) : Prop :=
  ∀ D ∈ S, ∃ B ∈ G, B ∈ materialPieces D ∧
    ∀ V : Finset (Set X), (∀ C ∈ V, ActivePiece S D C ∨ C = B) → V.card ≤ s

theorem ComponentCover.budget {A : Set (Set X)} (h : ComponentCover A G)
    (hs : ∀ D ∈ S, D ∈ membersAtMost A s) : CoveredBudget S G s := by
  intro D hd
  obtain ⟨B,hb,hD⟩ := h D (hs D hd).1
  refine ⟨B,hb,hD,?_⟩
  intro V hv
  have sub : (V : Set (Set X)) ⊆ materialPieces D := by
    intro C hc
    rcases hv C hc with ⟨x,hx,he,_⟩ | rfl
    · exact ⟨x,hx,he⟩
    · exact hD
  exact ENat.coe_le_coe.mp ((Set.encard_coe_eq_coe_finsetCard V).ge.trans
    ((Set.encard_mono sub).trans (hs D hd).2))

theorem CoveredBudget.forget (h : CoveredBudget S G s) : PieceBudget S s := by
  intro D hd V hv
  obtain ⟨_,_,_,hcount⟩ := h D hd
  exact hcount V fun C hc => Or.inl (hv C hc)

theorem CoveredBudget.pos (h : CoveredBudget S G s) (hne : S.Nonempty) :
    0 < G.card ∧ 0 < s := by
  obtain ⟨D,hd⟩ := hne
  obtain ⟨B,hb,_,hcount⟩ := h D hd
  have h1 := hcount {B} (fun _ hc => Or.inr (Finset.mem_singleton.mp hc))
  exact ⟨Finset.card_pos.mpr ⟨B,hb⟩,by simpa using h1⟩

theorem CoveredBudget.free_of_point (h : CoveredBudget S G s) {q : X} {B : Set X}
    (hq : q ∈ B) : CoveredBudget (free S q) (G.erase B) s := by
  intro D hd
  obtain ⟨hd',hqd⟩ := mem_free.mp hd
  obtain ⟨C,hc,hD,hcount⟩ := h D hd'
  have hne : C ≠ B := by
    rintro rfl
    obtain ⟨x,_,he⟩ := hD
    exact hqd (connectedComponentIn_subset D x (he.symm ▸ hq))
  refine ⟨C,Finset.mem_erase.mpr ⟨hne,hc⟩,hD,?_⟩
  intro V hv
  apply hcount V
  intro L hl
  rcases hv L hl with ⟨x,hx,he,K,hk,hxk⟩ | he
  · exact Or.inl ⟨x,hx,he,K,(mem_free.mp hk).1,hxk⟩
  · exact Or.inr he

end Pieces

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {D K B : Set X} {S T G : Finset (Set X)} {q : X} {s n : ℕ}

/-- If we fix a component outside the cover, the reserved component
survives the replacement and still has to be counted in the child. -/
theorem Split.covered_image (a : Split r S q) (hr : Regular r) (hd : D ∈ owners S q)
    (h : CoveredBudget S G (s+1)) (hB : connectedComponentIn D q ∉ G) (J : Set X) :
    CoveredBudget ((owners S q).image (replace (connectedComponentIn D q) J)) G s := by
  let B := connectedComponentIn D q
  intro L hl
  obtain ⟨K,hk,rfl⟩ := Finset.mem_image.mp hl
  obtain ⟨C,hc,⟨x,hx,he⟩,hcount⟩ := h K (mem_owners.mp hk).1
  have hK : connectedComponentIn K q = B := a.piece hr hk hd
  have neq : C ≠ B := fun eq => hB (show B ∈ G from eq ▸ hc)
  have hxB : x ∉ B := by
    intro hxb
    have eq := connectedComponentIn_eq (show x ∈ connectedComponentIn K q from hK.symm ▸ hxb)
    exact neq (he.symm.trans (eq.symm.trans hK))
  refine ⟨C,hc,⟨x,Or.inl ⟨hx,hxB⟩,(component_replace hK hx hxB).trans he⟩,?_⟩
  intro V hv
  have prev (P : Set X) (hp : P ∈ V) : (ActivePiece S K P ∨ P = C) ∧ P ≠ B := by
    rcases hv P hp with hv' | rfl
    · obtain ⟨hact,hne⟩ := a.image_prev hr hd hk hv'
      exact ⟨Or.inl hact,hne⟩
    · exact ⟨Or.inr rfl,neq⟩
  have fresh : B ∉ V := fun hb => (prev _ hb).2 rfl
  have ht := hcount (insert B V) (by
    intro P hp
    rcases Finset.mem_insert.mp hp with rfl | hp
    · exact Or.inl (hK ▸ a.active hk)
    · exact (prev P hp).1)
  rw [Finset.card_insert_of_notMem fresh] at ht
  exact Nat.le_of_succ_le_succ ht

theorem WitnessBound.step (cap : WitnessBound r S (n+1)) (hr : Regular r)
    (hs : ∀ D ∈ S, D ∈ r.fiber) (st : Step r S T) : WitnessBound r T n := by
  intro H C w hm
  obtain ⟨C',w',hc⟩ := w.add_step hr hs st
  have h := cap H C' w' hm
  omega

theorem WitnessBound.positive (cap : WitnessBound r S n) (hr : Regular r)
    (hf : r.fiber.Finite) (a : Split r S q) : 0 < n := by
  obtain ⟨D,hd⟩ := a.gap
  obtain ⟨H,hh,sub,hm⟩ := minimal_below hf (a.valid D (mem_free.mp hd).1)
  have w : Witness r (free S q) H ∅ := ⟨hh,⟨D,hd,sub⟩,by simp⟩
  obtain ⟨C,w',hc⟩ := w.add_step hr a.valid (free_step a.valid a.front)
  have h := cap H C w' hm
  omega

lemma binomBound_last (n s : ℕ) : binomBound n (s+1) = binomBound n s + n.choose (s+1) := by
  unfold binomBound
  rw [Finset.sum_range_succ]

/-- The cover excludes top-weight words that miss all its tested entries.
The subtraction in the upper index of choose is truncated at zero. -/
theorem covered_count (hr : Regular r) (hf : r.fiber.Finite)
    (hs : ∀ D ∈ S, D ∈ r.fiber) (hne : S.Nonempty) (cap : WitnessBound r S n)
    (hb : CoveredBudget S G s) :
    S.card + (n+1-G.card).choose s ≤ binomBound n s := by
  induction i : S.card using Nat.strong_induction_on generalizing S G n s with
  | h i ih =>
    have ⟨gpos,spos⟩ := hb.pos hne
    cases s with
    | zero => omega
    | succ s =>
      by_cases small : S.card ≤ 1
      · rw [binomBound_last]
        have hle := Nat.choose_le_choose (s+1) (show n+1-G.card ≤ n by omega)
        have hpos := binomBound_pos n s
        omega
      obtain ⟨q,a⟩ := split_exists hr hs (lt_of_not_ge small)
      have npos := cap.positive hr hf a
      cases n with
      | zero => omega
      | succ n =>
        obtain ⟨D,hd⟩ := a.wall
        let B := connectedComponentIn D q
        have hq : q ∈ B := mem_connectedComponentIn (mem_owners.mp hd).2
        obtain ⟨J,st,he⟩ := a.owner_replacement hr hd
        have sf := free_step hs a.front
        have hw := Finset.card_pos.mpr a.wall
        have hg := Finset.card_pos.mpr a.gap
        have count := count_split S q
        have nt := Finset.card_pos.mp (by rw [he]; exact hw)
        have ca := cap.step hr hs st
        have cf := cap.step hr hs sf
        have hc := ih (free S q).card (by omega) sf.valid a.gap cf
          (hb.free_of_point hq) rfl
        rw [binomBound_step]
        by_cases covered : B ∈ G
        · rw [Finset.card_erase_of_mem covered,
            show n+1-(G.card-1) = n+1+1-G.card by omega] at hc
          obtain ⟨H,C,w,hm,hc'⟩ := component_witness hr hf st.valid nt
            (a.budget_image hr hb.forget hd J)
          have hp := hc'.trans (binomBound_mono (ca H C w hm) s)
          omega
        · rw [Finset.erase_eq_of_notMem covered] at hc
          have hp := ih _ (by omega) st.valid nt ca (a.covered_image hr hd hb covered J) rfl
          have hle := Nat.choose_le_choose (s+1)
            (show n+1+1-G.card ≤ (n+1-G.card)+1 by omega)
          rw [Nat.choose_succ_succ] at hle
          rw [← Nat.add_one s] at hle
          omega

/-- Keep taking the free branch. Each other branch contributes a
component and every step contributes a distinct chamber of the last
candidate. No replacement occurs on this branch. -/
theorem cover_witness (hr : Regular r) (hs : ∀ D ∈ S, D ∈ r.fiber)
    (hne : S.Nonempty) (hsolid : ∀ D ∈ S, D.Nonempty) :
    ∃ H C G, H ∈ S ∧ Witness r S H C ∧ ComponentCover (S : Set (Set X)) G ∧
      G.card ≤ C.card + 1 := by
  induction i : S.card using Nat.strong_induction_on generalizing S with
  | h i ih =>
    by_cases small : S.card ≤ 1
    · obtain ⟨H,hh⟩ := hne
      obtain ⟨x,hx⟩ := hsolid H hh
      refine ⟨H,∅,{connectedComponentIn H x},hh,
        ⟨hs H hh,⟨H,hh,Subset.rfl⟩,by simp⟩,?_,by simp⟩
      intro K hk
      have eq : K = H := Finset.card_le_one.mp small K hk H hh
      exact ⟨_,Finset.mem_singleton_self _,eq.symm ▸ (show connectedComponentIn H x ∈
        materialPieces H from ⟨x,hx,rfl⟩)⟩
    obtain ⟨q,a⟩ := split_exists hr hs (lt_of_not_ge small)
    obtain ⟨D,hd⟩ := a.wall
    have sf := free_step hs a.front
    have count := count_split S q
    have pos := Finset.card_pos.mpr a.wall
    obtain ⟨H,C,G,hH,w,cov,hc⟩ := ih (free S q).card (by omega) sf.valid a.gap
      (fun K hk => hsolid K (mem_free.mp hk).1) rfl
    obtain ⟨C',w',he⟩ := w.add_step hr hs sf
    refine ⟨H,C',insert (connectedComponentIn D q) G,(mem_free.mp hH).1,w',?_,?_⟩
    · intro K hk
      by_cases hq : q ∈ K
      · exact ⟨_,Finset.mem_insert_self _ _,q,hq,a.piece hr (mem_owners.mpr ⟨hk,hq⟩) hd⟩
      · obtain ⟨B,hb,hk'⟩ := cov K (mem_free.mpr ⟨hk,hq⟩)
        exact ⟨B,Finset.mem_insert_of_mem hb,hk'⟩
    · exact (Finset.card_insert_le _ _).trans (by omega)

/-- This form applies to both the full classical fiber and the one
obtained by imposing the C² wall condition. -/
theorem covered_members (hr : Regular r) (hf : r.fiber.Finite)
    {A : Set (Set X)} (hA : A ⊆ r.fiber)
    (bound : ∀ T : Finset (Set X), (∀ K ∈ T, K ∈ A) → WitnessBound r T n) :
    ∀ s G, ComponentCover (membersAtMost A s) G →
      (membersAtMost A s).ncard + (n+1-G.card).choose s ≤ binomBound n s := by
  intro s G cov
  have fs : (membersAtMost A s).Finite := (hf.subset hA).subset fun _ h => h.1
  rw [Set.ncard_eq_toFinset_card _ fs]
  rcases fs.toFinset.eq_empty_or_nonempty with empty | hne
  · rw [empty,Finset.card_empty,zero_add]
    apply (Nat.choose_le_choose s (Nat.sub_le (n+1) G.card)).trans
    cases s with
    | zero => simpa using binomBound_pos n 0
    | succ s =>
      rw [Nat.choose_succ_succ,binomBound_last]
      exact Nat.add_le_add_right (Finset.single_le_sum (f := fun i => n.choose i)
        (fun _ _ => Nat.zero_le _) (Finset.mem_range.mpr (Nat.lt_succ_self s))) _
  have ht : ∀ D ∈ fs.toFinset, D ∈ A := fun _ hd => (fs.mem_toFinset.mp hd).1
  exact covered_count hr hf (fun D hd => hA (ht D hd)) hne (bound _ ht)
    (cov.budget fun _ hd => ⟨fs.mem_toFinset.mp hd,(fs.mem_toFinset.mp hd).2⟩)

end Schiffer.FiniteList

namespace Schiffer.Wave
open Schiffer.FiniteList
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- A finite collection of whole components meets the subfamily. One
member of that same subfamily pays for the cover with its chambers. -/
theorem classical_component_cover (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {A : Set (Set E)} (hA : A ⊆ p.classicalList) (ha : A.Nonempty) :
    ∃ K ∈ A, ∃ u G, p.ClassicalField K u ∧ (boundedChambers K u).Finite ∧
      ComponentCover A G ∧ G.card ≤ (boundedChambers K u).ncard + 1 := by
  obtain ⟨r,eq,hr,hk,hf,hsolid,hc,fields⟩ := p.classical_comparison_data hn (ha.mono hA)
  rw [eq] at hA
  have fa := hf.subset hA
  have hs : ∀ D ∈ fa.toFinset, D ∈ r.fiber := fun _ hd => hA (fa.mem_toFinset.mp hd)
  obtain ⟨K,C,G,hK,w,cov,le⟩ := cover_witness hr hs (fa.toFinset_nonempty.mpr ha)
    (fun D hd => hsolid D (hs D hd))
  obtain ⟨hu,he⟩ := fields K w.valid
  refine ⟨K,fa.mem_toFinset.mp hK,r.field K,G,hu,?_⟩
  rw [he]
  exact ⟨hc K w.valid,fun D hd => cov D (fa.mem_toFinset.mpr hd),
    le.trans (Nat.add_le_add_right (w.card_le hs hk (hc K w.valid)) 1)⟩

/-- The same field works for every cutoff and every cover. Even a cover
of just the sublist being counted suffices. -/
theorem classical_covered_counts (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {A : Set (Set E)} (hA : A ⊆ p.classicalList) (ha : A.Nonempty) :
    ∃ H u, Minimal (· ∈ p.classicalList) H ∧ (∃ D ∈ A, H ⊆ D) ∧
      p.ClassicalField H u ∧ (boundedChambers H u).Finite ∧
      ∀ s G, ComponentCover (membersAtMost A s) G →
        (membersAtMost A s).ncard + ((boundedChambers H u).ncard + 1 - G.card).choose s ≤
          binomBound (boundedChambers H u).ncard s := by
  obtain ⟨r,eq,hr,hk,hf,_,hc,fields⟩ := p.classical_comparison_data hn (ha.mono hA)
  rw [eq] at hA ⊢
  obtain ⟨H,hmin,sub,bound⟩ := local_witness_bound hk hf hc hA ha
  obtain ⟨hu,he⟩ := fields H hmin.1
  refine ⟨H,r.field H,hmin,sub,hu,?_⟩
  rw [he]
  refine ⟨hc H hmin.1,?_⟩
  exact covered_members hr hf hA bound

end Schiffer.Wave
