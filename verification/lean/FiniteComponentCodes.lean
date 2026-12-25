import FiniteClassical
import Mathlib.Data.Nat.Choose.Sum

/-!
# How the number of material components limits the one-wave list

A wall decision uses up a component that could vary in the current family.
A replacement can give a solid more components, but the new pieces are
common to the entire child. None of them can be used for another split.
Only the components where a solid can differ from a competitor are counted.

The bound is witnessed by the field of an inclusion-minimal match below
a member of the subfamily. Maximizing over minimal matches gives one
field that works simultaneously for all component cutoffs.
-/

open Set Filter Topology MeasureTheory
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

/-- Number of binary words of length n having at most s ones. -/
def binomBound (n s : ℕ) : ℕ := ∑ i ∈ Finset.range (s + 1), n.choose i

lemma binomBound_pos (n s : ℕ) : 1 ≤ binomBound n s := by
  have h := Finset.single_le_sum (f := fun k => n.choose k) (s := Finset.range (s + 1))
    (fun _ _ => Nat.zero_le _) (Finset.mem_range.mpr (Nat.succ_pos s))
  simpa [binomBound] using h

lemma binomBound_mono {a b : ℕ} (h : a ≤ b) (s : ℕ) :
    binomBound a s ≤ binomBound b s :=
  Finset.sum_le_sum fun k _ => Nat.choose_le_choose k h

lemma binomBound_step (n s : ℕ) :
    binomBound (n + 1) (s + 1) = binomBound n s + binomBound n (s + 1) := by
  unfold binomBound
  rw [Finset.sum_range_succ' (Nat.choose (n+1)), Finset.sum_range_succ' (Nat.choose n) (s+1)]
  simp only [Nat.choose_succ_succ, Nat.choose_zero_right, Finset.sum_add_distrib, add_assoc]

section Pieces
variable {X : Type*} [TopologicalSpace X] {S T : Finset (Set X)} {s : ℕ}

def materialPieces (D : Set X) : Set (Set X) :=
  {B | ∃ x ∈ D, connectedComponentIn D x = B}

/-- The extended cardinal avoids counting an infinite set as zero. -/
def membersAtMost (F : Set (Set X)) (s : ℕ) :=
  {D ∈ F | (materialPieces D).encard ≤ s}

/-- Some point of the component lies in the fluid of a competitor. -/
def ActivePiece (S : Finset (Set X)) (D B : Set X) : Prop :=
  ∃ x ∈ D, connectedComponentIn D x = B ∧ ∃ K ∈ S, x ∉ K

def PieceBudget (S : Finset (Set X)) (s : ℕ) : Prop :=
  ∀ D ∈ S, ∀ V : Finset (Set X), (∀ B ∈ V, ActivePiece S D B) → V.card ≤ s

theorem PieceBudget.of_encard (h : ∀ D ∈ S, (materialPieces D).encard ≤ s) :
    PieceBudget S s := by
  intro D hd V hv
  have sub : (V : Set (Set X)) ⊆ materialPieces D := by
    intro B hb
    obtain ⟨x,hx,he,_⟩ := hv B hb
    exact ⟨x,hx,he⟩
  exact ENat.coe_le_coe.mp ((Set.encard_coe_eq_coe_finsetCard V).ge.trans
    ((Set.encard_mono sub).trans (h D hd)))

theorem PieceBudget.mono (h : PieceBudget S s) (ht : T ⊆ S) : PieceBudget T s := by
  intro D hd V hv
  apply h D (ht hd) V
  intro B hb
  obtain ⟨x,hx,he,K,hk,hn⟩ := hv B hb
  exact ⟨x,hx,he,K,ht hk,hn⟩

end Pieces

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] {r : Data X}
  {q : X} {D K J B : Set X} {S T : Finset (Set X)} {s : ℕ}

omit [NormedSpace ℝ X] in
/-- Outside the shared component, the entire old component survives. -/
theorem component_replace (hb : connectedComponentIn K q = B) {x : X}
    (hx : x ∈ K) (hxB : x ∉ B) :
    connectedComponentIn (replace B J K) x = connectedComponentIn K x := by
  have hsub : B ⊆ K := hb ▸ connectedComponentIn_subset _ _
  refine Subset.antisymm (connectedComponentIn_mono x (replace_sub hsub)) ?_
  apply isPreconnected_connectedComponentIn.subset_connectedComponentIn
    (mem_connectedComponentIn hx)
  intro y hy
  refine Or.inl ⟨connectedComponentIn_subset K x hy,?_⟩
  intro hyB
  have same : connectedComponentIn K x = B :=
    (connectedComponentIn_eq hy).trans
      ((connectedComponentIn_eq (show y ∈ connectedComponentIn K q from hb.symm ▸ hyB)).symm.trans hb)
  exact hxB (same ▸ mem_connectedComponentIn hx)

theorem Split.active (a : Split r S q) (hk : K ∈ owners S q) :
    ActivePiece S K (connectedComponentIn K q) := by
  obtain ⟨J,hj⟩ := a.gap
  exact ⟨q,(mem_owners.mp hk).2,rfl,J,mem_free.mp hj⟩

theorem Split.budget_pos (a : Split r S q) (h : PieceBudget S s) : 0 < s := by
  obtain ⟨K,hk⟩ := a.wall
  have ht := h K (mem_owners.mp hk).1 {connectedComponentIn K q}
    (fun _ hb => (Finset.mem_singleton.mp hb).symm ▸ a.active hk)
  simpa using ht

/-- All active components in an owner image existed before replacement,
and the component at the split is no longer active. -/
theorem Split.image_prev (a : Split r S q) (hr : Regular r)
    (hd : D ∈ owners S q) (hk : K ∈ owners S q) {C : Set X}
    (hv : ActivePiece ((owners S q).image (replace (connectedComponentIn D q) J))
      (replace (connectedComponentIn D q) J K) C) :
    ActivePiece S K C ∧ C ≠ connectedComponentIn D q := by
  let B := connectedComponentIn D q
  have hK : connectedComponentIn K q = B := a.piece hr hk hd
  obtain ⟨x,hx,he,M,hm,hn⟩ := hv
  obtain ⟨P,hp,rfl⟩ := Finset.mem_image.mp hm
  have hx' : x ∈ K \ B := by
    rcases hx with hx | hx
    · exact hx
    · exact False.elim (hn (Or.inr hx))
  have hP : x ∉ P := fun hxp => hn (Or.inl ⟨hxp,hx'.2⟩)
  have eq : connectedComponentIn K x = C :=
    (component_replace (J := J) hK hx'.1 hx'.2).symm.trans he
  exact ⟨⟨x,hx'.1,eq,P,(mem_owners.mp hp).1,hP⟩,
    fun hcb => hx'.2 ((show connectedComponentIn K x = B from eq.trans hcb) ▸
      mem_connectedComponentIn hx'.1)⟩

/-- The discarded component uses one place, even if its replacement
has several pieces. The same replacement is performed in every owner. -/
theorem Split.budget_image (a : Split r S q) (hr : Regular r)
    (h : PieceBudget S (s+1)) (hd : D ∈ owners S q) (J : Set X) :
    PieceBudget ((owners S q).image (replace (connectedComponentIn D q) J)) s := by
  let B := connectedComponentIn D q
  intro L hl V hv
  obtain ⟨K,hk,rfl⟩ := Finset.mem_image.mp hl
  have hK : connectedComponentIn K q = B := a.piece hr hk hd
  have prev (C : Set X) (hc : C ∈ V) : ActivePiece S K C ∧ C ≠ B :=
    a.image_prev hr hd hk (hv C hc)
  have fresh : B ∉ V := fun hb => (prev _ hb).2 rfl
  have ht := h K (mem_owners.mp hk).1 (insert B V) (by
    intro C hc
    rcases Finset.mem_insert.mp hc with rfl | hc
    · exact hK ▸ a.active hk
    · exact (prev C hc).1)
  rw [Finset.card_insert_of_notMem fresh] at ht
  exact Nat.le_of_succ_le_succ ht

theorem Split.owner_budget (a : Split r S q) (hr : Regular r)
    (h : PieceBudget S (s+1)) :
    ∃ T, Step r S T ∧ T.card = (owners S q).card ∧ PieceBudget T s := by
  obtain ⟨D,hd⟩ := a.wall
  obtain ⟨J,ht,he⟩ := a.owner_replacement hr hd
  exact ⟨_,ht,he,a.budget_image hr h hd J⟩

/-- Use the deeper of the two child witnesses. The owner child has one
fewer available component, giving Pascal's recurrence. -/
theorem component_witness (hr : Regular r) (hf : r.fiber.Finite)
    (hs : ∀ D ∈ S, D ∈ r.fiber) (hn : S.Nonempty) (hb : PieceBudget S s) :
    ∃ H C, Witness r S H C ∧ Minimal (· ∈ r.fiber) H ∧ S.card ≤ binomBound C.card s := by
  induction i : S.card using Nat.strong_induction_on generalizing S s with
  | h i ih =>
    by_cases small : S.card ≤ 1
    · obtain ⟨D,hd⟩ := hn
      obtain ⟨H,hh,sub,hmin⟩ := minimal_below hf (hs D hd)
      exact ⟨H,∅,⟨hh,⟨D,hd,sub⟩,by simp⟩,hmin,by
        rw [← i]
        exact small.trans (binomBound_pos _ _)⟩
    obtain ⟨q,a⟩ := split_exists hr hs (lt_of_not_ge small)
    cases s with
    | zero => exact absurd (a.budget_pos hb) (lt_irrefl _)
    | succ s =>
      obtain ⟨T,st,he,ht⟩ := a.owner_budget hr hb
      have sf := free_step hs a.front
      have hw := Finset.card_pos.mpr a.wall
      have hg := Finset.card_pos.mpr a.gap
      have count := count_split S q
      have hfree := hb.mono (show free S q ⊆ S from Finset.filter_subset _ _)
      obtain ⟨H,A,w,hm,hA⟩ := ih T.card (by omega) st.valid
        (Finset.card_pos.mp (by omega)) ht rfl
      obtain ⟨K,B,v,km,hB⟩ := ih (free S q).card (by omega) sf.valid a.gap hfree rfl
      rcases le_total A.card B.card with hab | hba
      · obtain ⟨C,w',hc⟩ := v.add_step hr hs sf
        refine ⟨K,C,w',km,?_⟩
        rw [hc,binomBound_step,← i,← count,← he]
        exact Nat.add_le_add (hA.trans (binomBound_mono hab _)) hB
      · obtain ⟨C,w',hc⟩ := w.add_step hr hs st
        refine ⟨H,C,w',hm,?_⟩
        rw [hc,binomBound_step,← i,← count,← he]
        exact Nat.add_le_add hA (hB.trans (binomBound_mono hba _))

/-- A bound on all chamber witnesses using a minimal candidate. -/
def WitnessBound (r : Data X) (S : Finset (Set X)) (n : ℕ) : Prop :=
  ∀ H C, Witness r S H C → Minimal (· ∈ r.fiber) H → C.card ≤ n

/-- One field suffices for all subfamilies of A and all component
budgets. The witness is minimal in the full fiber and is contained in
a member of A. It need not belong to A. -/
theorem local_witness_bound (hk : IsCompact r.region)
    (hf : r.fiber.Finite) (hc : ∀ H ∈ r.fiber, (chambers (r.field H)).Finite)
    {A : Set (Set X)} (ha : A ⊆ r.fiber) (hn : A.Nonempty) :
    ∃ H, Minimal (· ∈ r.fiber) H ∧ (∃ D ∈ A, H ⊆ D) ∧
      ∀ (T : Finset (Set X)), (∀ K ∈ T, K ∈ A) → WitnessBound r T (chambers (r.field H)).ncard := by
  let W := {H | Minimal (· ∈ r.fiber) H ∧ ∃ D ∈ A, H ⊆ D}
  have fw : W.Finite := hf.subset fun _ h => h.1.1
  have nw : W.Nonempty := by
    obtain ⟨D,hd⟩ := hn
    obtain ⟨H,_,sub,hm⟩ := minimal_below hf (ha hd)
    exact ⟨H,hm,D,hd,sub⟩
  obtain ⟨H,⟨hm,sub⟩,maximal⟩ :=
    Set.exists_max_image W (fun K => (chambers (r.field K)).ncard) fw nw
  refine ⟨H,hm,sub,?_⟩
  intro T ht K C w km
  have hs : ∀ K ∈ T, K ∈ r.fiber := fun K h => ha (ht K h)
  obtain ⟨D,hd,hkd⟩ := w.below
  have hle := maximal K ⟨km,D,ht D hd,hkd⟩
  exact (w.card_le hs hk (hc K w.valid)).trans hle

end Schiffer.FiniteList

namespace Schiffer.Wave
open Schiffer.FiniteList
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- Bind the abstract comparison family and its fields to the full
classical list once for all subsequent counting arguments. -/
theorem classical_comparison_data (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (ha : p.classicalList.Nonempty) :
    ∃ r : Data E, p.classicalList = r.fiber ∧ Regular r ∧ IsCompact r.region ∧
      r.fiber.Finite ∧ (∀ D ∈ r.fiber, D.Nonempty) ∧
      (∀ H ∈ r.fiber, (chambers (r.field H)).Finite) ∧
      (∀ H ∈ r.fiber, p.ClassicalField H (r.field H) ∧
        boundedChambers H (r.field H) = chambers (r.field H)) := by
  rw [p.classicalList_eq hn] at ha ⊢
  have eq0 := measured_eq_graph hn ha
  rw [p.graphCandidates_eq] at eq0
  obtain ⟨r,eq,hk,hfar,hr,h⟩ := physical_reduction hn p.wallContact (ha.mono p.measured_subset)
  letI : MeasurableSpace E := borel E
  letI : BorelSpace E := ⟨rfl⟩
  have list := physical_finite_list Measure.addHaar hr hn hk hfar h
  refine ⟨r,eq0.trans eq.symm,hr,hk,list.finite,fun D hd => (h D hd).1,
    fun H hH => (list.capacity H hH).1,?_⟩
  intro H hH
  obtain ⟨_,hd,hu⟩ := h H hH
  exact ⟨hu.classicalField hd.compact.isClosed (expansion_of_measured hn ha hd hu),
    boundedChambers_eq hu⟩

/-- The subfamily may impose any other restrictions. Count only those
components with some point missing in another member of the subfamily. -/
theorem classical_component_subfamilies (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {A : Set (Set E)} (hA : A ⊆ p.classicalList) (ha : A.Nonempty) :
    ∃ H u, Minimal (· ∈ p.classicalList) H ∧ (∃ D ∈ A, H ⊆ D) ∧
      p.ClassicalField H u ∧ (boundedChambers H u).Finite ∧
      ∀ T : Finset (Set E), (∀ K ∈ T, K ∈ A) → ∀ s, PieceBudget T s →
        T.card ≤ binomBound (boundedChambers H u).ncard s := by
  obtain ⟨r,eq,hr,hk,hf,_,hc,fields⟩ := p.classical_comparison_data hn (ha.mono hA)
  rw [eq] at hA ⊢
  obtain ⟨H,hmin,sub,bound⟩ := local_witness_bound hk hf hc hA ha
  obtain ⟨hu,he⟩ := fields H hmin.1
  refine ⟨H,r.field H,hmin,sub,hu,?_⟩
  rw [he]
  refine ⟨hc H hmin.1,?_⟩
  intro T ht s hb
  rcases T.eq_empty_or_nonempty with rfl | hne
  · exact Nat.zero_le _
  have hs : ∀ D ∈ T, D ∈ r.fiber := fun D h => hA (ht D h)
  obtain ⟨K,C,w,km,hcount⟩ := component_witness hr hf hs hne hb
  exact hcount.trans (binomBound_mono (bound T ht K C w km) s)

/-- For every attainable first pattern a single inclusion-minimal
candidate witnesses all the bounds, with no prescribed enclosure. -/
theorem classical_component_list (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (ha : p.classicalList.Nonempty) :
    ∃ H u, Minimal (· ∈ p.classicalList) H ∧ p.ClassicalField H u ∧
      (boundedChambers H u).Finite ∧ ∀ s,
        (membersAtMost p.classicalList s).ncard ≤ binomBound (boundedChambers H u).ncard s := by
  obtain ⟨H,u,hm,_,hu,hf,hcount⟩ := p.classical_component_subfamilies hn Subset.rfl ha
  refine ⟨H,u,hm,hu,hf,?_⟩
  intro s
  have fin : (membersAtMost p.classicalList s).Finite :=
    (p.classical_list hn).1.subset fun _ h => h.1
  rw [Set.ncard_eq_toFinset_card _ fin]
  exact hcount _ (fun _ h => (fin.mem_toFinset.mp h).1) s
    (PieceBudget.of_encard fun _ h => (fin.mem_toFinset.mp h).2)

end Schiffer.Wave
