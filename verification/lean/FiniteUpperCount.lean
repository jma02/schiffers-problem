import FiniteComponentCover
import FiniteComponentOpen
import FiniteUpperInsert

/-!
# Supersets of one matching obstacle

The catalogue consists of all whole components, in all supersets of M,
that have at least one point outside M. Each such component can be tested
on its own by adjoining it to M. Successive fluid choices eliminate one
test at a time, with a different bounded chamber of M paying for each.
This argument uses neither a common largest member nor a noncrossing
hypothesis on the new walls.
-/

open Set Filter Topology MeasureTheory
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

section Catalogue
variable {X : Type*} [TopologicalSpace X] {M B D : Set X} {F : Set (Set X)}

/-- The matching obstacles containing M. -/
def upperFamily (F : Set (Set X)) (M : Set X) : Set (Set X) := {D ∈ F | M ⊆ D}

/-- A component of a superset that adds material to M. -/
def upperPieces (F : Set (Set X)) (M : Set X) : Set (Set X) :=
  {B | ∃ D ∈ upperFamily F M, ∃ x ∈ D, x ∉ M ∧ connectedComponentIn D x = B}

theorem upper_piece_point (hb : B ∈ upperPieces F M) :
    ∃ x ∈ B, x ∉ M := by
  obtain ⟨D,hd,x,hx,hxm,rfl⟩ := hb
  exact ⟨x,mem_connectedComponentIn hx,hxm⟩

/-- In the individual test a point of the new piece identifies the
whole piece, even if it contains several old components. -/
theorem test_component (hb : B ∈ upperPieces F M) {q : X} (hq : q ∈ B) :
    connectedComponentIn (M ∪ B) q = B := by
  obtain ⟨D,⟨_,hmd⟩,x,hx,_,rfl⟩ := hb
  refine Subset.antisymm ?_ ?_
  · have sub := connectedComponentIn_mono q
      (union_subset hmd (connectedComponentIn_subset D x))
    rwa [← connectedComponentIn_eq hq] at sub
  · exact isPreconnected_connectedComponentIn.subset_connectedComponentIn hq
      subset_union_right

theorem test_injective (F : Set (Set X)) (M : Set X) :
    Set.InjOn (fun B => M ∪ B) (upperPieces F M) := by
  intro B hb C hc he
  change M ∪ B = M ∪ C at he
  obtain ⟨q,hq,hn⟩ := upper_piece_point hb
  have hqc : q ∈ M ∪ C := he ▸ (show q ∈ M ∪ B from Or.inr hq)
  rw [← test_component hb hq, ← test_component hc (hqc.resolve_left hn), he]

end Catalogue

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {M : Set X} {S : Finset (Set X)}

/-- Every candidate in S is M or is recovered by adjoining its whole
component through any chosen new point. An exposed owner is unique. -/
theorem individual_tests (hr : Regular r) (hs : ∀ D ∈ S, D ∈ r.fiber) (hm : M ∈ S)
    (hsub : ∀ D ∈ S, M ⊆ D)
    (ht : ∀ D ∈ S, ∀ q ∈ D, q ∉ M → D = M ∪ connectedComponentIn D q) :
    ∃ C, Witness r S M C ∧ S.card ≤ C.card + 1 := by
  induction i : S.card using Nat.strong_induction_on generalizing S with
  | h i ih =>
    by_cases h : S.card ≤ 1
    · exact ⟨∅,⟨hs M hm,⟨M,hm,Subset.rfl⟩,by simp⟩,by simpa [← i] using h⟩
    obtain ⟨q,a⟩ := split_exists hr hs (lt_of_not_ge h)
    obtain ⟨J,hj⟩ := a.gap
    have nq : q ∉ M := fun x => (mem_free.mp hj).2 (hsub J (mem_free.mp hj).1 x)
    have one : (owners S q).card ≤ 1 := by
      apply Finset.card_le_one.mpr
      intro D hd K hk
      obtain ⟨ds,qd⟩ := mem_owners.mp hd
      obtain ⟨ks,qk⟩ := mem_owners.mp hk
      exact (ht D ds q qd nq).trans
        ((congrArg (M ∪ ·) (a.piece hr hd hk)).trans (ht K ks q qk nq).symm)
    have count := count_split S q
    have pos := Finset.card_pos.mpr a.wall
    have sf := free_step hs a.front
    obtain ⟨C,w,le⟩ := ih (free S q).card (by omega) sf.valid
      (mem_free.mpr ⟨hm,nq⟩) (fun K hk => hsub K (mem_free.mp hk).1)
      (fun K hk => ht K (mem_free.mp hk).1) rfl
    obtain ⟨C',w',he⟩ := w.add_step hr hs sf
    exact ⟨C',w',by omega⟩

/-- Each distinct new component costs one bounded chamber of M. -/
theorem catalogue_bound (hr : Regular r) (hk : IsCompact r.region)
    (hf : r.fiber.Finite) (hm : M ∈ r.fiber) (hc : (chambers (r.field M)).Finite)
    (test : ∀ B ∈ upperPieces r.fiber M, M ∪ B ∈ r.fiber) :
    (upperPieces r.fiber M).Finite ∧
    (upperPieces r.fiber M).ncard ≤ (chambers (r.field M)).ncard := by
  have inj := test_injective r.fiber M
  have fin := Set.Finite.of_injOn (f := fun B => M ∪ B) (fun _ hb => test _ hb) inj hf
  let G := fin.toFinset
  let A := G.image (fun B => M ∪ B)
  let S := insert M A
  have split : ∀ D ∈ S, D = M ∨ ∃ B ∈ upperPieces r.fiber M, M ∪ B = D := by
    intro D hd
    rcases Finset.mem_insert.mp hd with he | hi
    · exact Or.inl he
    obtain ⟨B,hb,he⟩ := Finset.mem_image.mp hi
    exact Or.inr ⟨B,fin.mem_toFinset.mp hb,he⟩
  have valid : ∀ D ∈ S, D ∈ r.fiber := by
    intro D hd
    rcases split D hd with rfl | ⟨B,hb,rfl⟩
    · exact hm
    · exact test B hb
  have sub : ∀ D ∈ S, M ⊆ D := by
    intro D hd
    rcases split D hd with rfl | ⟨B,hb,rfl⟩
    · exact Subset.rfl
    · exact subset_union_left
  have recov : ∀ D ∈ S, ∀ q ∈ D, q ∉ M → D = M ∪ connectedComponentIn D q := by
    intro D hd q hq hn
    rcases split D hd with rfl | ⟨B,hb,rfl⟩
    · exact False.elim (hn hq)
    · rw [test_component hb (hq.resolve_left hn)]
  obtain ⟨C,w,le⟩ := individual_tests hr valid (Finset.mem_insert_self _ _) sub recov
  have fresh : M ∉ A := by
    intro ha
    obtain ⟨B,hb,he⟩ := Finset.mem_image.mp ha
    obtain ⟨x,hx,hn⟩ := upper_piece_point (fin.mem_toFinset.mp hb)
    exact hn (he ▸ (show x ∈ M ∪ B from Or.inr hx))
  have eq : A.card = G.card :=
    Finset.card_image_of_injOn fun _ hb _ hd => inj (fin.mem_toFinset.mp hb) (fin.mem_toFinset.mp hd)
  change (insert M A).card ≤ C.card + 1 at le
  rw [Finset.card_insert_of_notMem fresh,eq] at le
  refine ⟨fin,?_⟩
  rw [Set.ncard_eq_toFinset_card _ fin]
  exact (Nat.le_of_succ_le_succ le).trans (w.card_le valid hk hc)

section Coding

variable {Y : Type*} [TopologicalSpace Y] {F : Set (Set Y)} {M : Set Y}

/-- Mark the component at x. All other new components avoid x.
The two numbers a,b are simultaneous for every component cutoff. -/
theorem upper_codes (hf : F.Finite) (fin : (upperPieces F M).Finite)
    {x : Y} (hx : x ∈ M) :
    ∃ a b : ℕ, a+b = (upperPieces F M).ncard ∧
      ∀ s : ℕ, (membersAtMost (upperFamily F M) (s+1)).ncard ≤ (a+1)*binomBound b s := by
  let G := fin.toFinset
  let A := G.filter fun B => x ∈ B
  let R := G.filter fun B => x ∉ B
  let X₀ := insert (connectedComponentIn M x) A
  let other := fun D => R.filter fun B => B ∈ materialPieces D
  let code := fun D => (connectedComponentIn D x, other D)
  have all : ∀ D ∈ upperFamily F M, ∀ q ∈ D, q ∉ M → connectedComponentIn D q ∈ G :=
    fun D hD q hq hn => fin.mem_toFinset.mpr ⟨D,hD,q,hq,hn,rfl⟩
  have mark : ∀ D ∈ upperFamily F M, connectedComponentIn D x ∈ X₀ := by
    intro D hd
    have hxd := hd.2 hx
    apply Finset.mem_insert.mpr
    by_cases sub : connectedComponentIn D x ⊆ M
    · exact Or.inl (Subset.antisymm
        (isPreconnected_connectedComponentIn.subset_connectedComponentIn
          (mem_connectedComponentIn hxd) sub)
        (connectedComponentIn_mono x hd.2))
    obtain ⟨q,hq,hn⟩ := Set.not_subset.mp sub
    have mem := all D hd q (connectedComponentIn_subset D x hq) hn
    rw [← connectedComponentIn_eq hq] at mem
    exact Or.inr (Finset.mem_filter.mpr ⟨mem,mem_connectedComponentIn hxd⟩)
  have recover : ∀ D ∈ upperFamily F M, ∀ K ∈ upperFamily F M, code D = code K → D ⊆ K := by
    intro D hd K hk eq q hq
    by_cases hqm : q ∈ M
    · exact hk.2 hqm
    by_cases hn : x ∈ connectedComponentIn D q
    · have he : connectedComponentIn D x = connectedComponentIn K x :=
        congrArg Prod.fst eq
      have h := mem_connectedComponentIn hq
      rw [connectedComponentIn_eq hn,he] at h
      exact connectedComponentIn_subset K x h
    have hm : connectedComponentIn D q ∈ other D := Finset.mem_filter.mpr
      ⟨Finset.mem_filter.mpr ⟨all D hd q hq hqm,hn⟩,q,hq,rfl⟩
    have he : other D = other K := congrArg Prod.snd eq
    rw [he] at hm
    obtain ⟨y,hy,e⟩ := (Finset.mem_filter.mp hm).2
    have hs := connectedComponentIn_subset K y
    rw [e] at hs
    exact hs (mem_connectedComponentIn hq)
  refine ⟨A.card,R.card,?_,?_⟩
  · rw [Set.ncard_eq_toFinset_card _ fin]
    exact Finset.filter_card_add_filter_neg_card_eq_card (fun B => x ∈ B)
  intro s
  let family := membersAtMost (upperFamily F M) (s+1)
  have fs : family.Finite := hf.subset fun _ hd => hd.1.1
  let choices := (Finset.range (s+1)).biUnion fun i => R.powersetCard i
  have bound : choices.card ≤ binomBound R.card s := by
    apply Finset.card_biUnion_le.trans
    simp [binomBound]
  have map : MapsTo code (↑fs.toFinset) (↑(X₀ ×ˢ choices)) := by
    intro D hd
    obtain ⟨hD,hc⟩ := fs.mem_toFinset.mp hd
    have xd := hD.2 hx
    have new : connectedComponentIn D x ∉ other D := by
      intro h
      exact (Finset.mem_filter.mp (Finset.mem_filter.mp h).1).2
        (mem_connectedComponentIn xd)
    let V := insert (connectedComponentIn D x) (other D)
    have sub : (V : Set (Set Y)) ⊆ materialPieces D := by
      intro B hb
      rcases Finset.mem_insert.mp hb with rfl | h
      · exact ⟨x,xd,rfl⟩
      · exact (Finset.mem_filter.mp h).2
    have le : V.card ≤ s+1 := ENat.coe_le_coe.mp
      ((Set.encard_coe_eq_coe_finsetCard V).ge.trans ((Set.encard_mono sub).trans hc))
    change (insert (connectedComponentIn D x) (other D)).card ≤ s+1 at le
    rw [Finset.card_insert_of_notMem new] at le
    exact Finset.mem_product.mpr ⟨mark D hD,
      Finset.mem_biUnion.mpr ⟨(other D).card,Finset.mem_range.mpr (by omega),
        Finset.mem_powersetCard.mpr ⟨Finset.filter_subset _ _,rfl⟩⟩⟩
  have inj : Set.InjOn code (↑fs.toFinset) := by
    intro D hd K hk he
    have d := (fs.mem_toFinset.mp hd).1
    have k := (fs.mem_toFinset.mp hk).1
    exact Subset.antisymm (recover D d K k he) (recover K k D d he.symm)
  rw [Set.ncard_eq_toFinset_card _ fs]
  apply (Finset.card_le_card_of_injOn code map inj).trans
  rw [Finset.card_product]
  exact Nat.mul_le_mul (Finset.card_insert_le _ _) bound

end Coding

end Schiffer.FiniteList

namespace Schiffer.Wave
open Schiffer.FiniteList
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- Fix any classical match M. Its own field controls the whole
catalogue and every component cutoff on its upper family. -/
theorem classical_upper_counts (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {M : Set E} (hm : M ∈ p.classicalList) :
    ∃ u, p.ClassicalField M u ∧ (boundedChambers M u).Finite ∧
      (upperPieces p.classicalList M).Finite ∧
      ∃ a b : ℕ, a+b = (upperPieces p.classicalList M).ncard ∧
        a+b ≤ (boundedChambers M u).ncard ∧
        ∀ s : ℕ, (membersAtMost (upperFamily p.classicalList M) (s+1)).ncard ≤
          (a+1)*binomBound b s := by
  obtain ⟨r,eq,hr,hk,hf,solid,hc,fields⟩ := p.classical_comparison_data hn ⟨M,hm⟩
  rw [eq] at hm ⊢
  have install : ∀ B ∈ upperPieces r.fiber M, M ∪ B ∈ r.fiber := by
    rintro B ⟨D,⟨hd,sub⟩,x,hx,_,rfl⟩
    exact Data.upper_insert hm hd sub (hr.shape D hd) hx
  obtain ⟨fin,lim⟩ := catalogue_bound hr hk hf hm (hc M hm) install
  obtain ⟨x,hx⟩ := solid M hm
  obtain ⟨a,b,he,le⟩ := upper_codes hf fin hx
  obtain ⟨hu,hu'⟩ := fields M hm
  refine ⟨r.field M,hu,?_⟩
  rw [hu']
  exact ⟨hc M hm,fin,a,b,he,he.le.trans lim,le⟩

/-- A two-component bound without any choice of a marked point in
the statement. M need not be minimal or itself have few components. -/
theorem classical_upper_two (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {M : Set E} (hm : M ∈ p.classicalList) :
    ∃ u, p.ClassicalField M u ∧ (boundedChambers M u).Finite ∧
      (membersAtMost (upperFamily p.classicalList M) 2).ncard ≤
        ((boundedChambers M u).ncard + 2)^2 / 4 := by
  obtain ⟨u,hu,fin,_,a,b,_,hle,counts⟩ := p.classical_upper_counts hn hm
  refine ⟨u,hu,fin,(counts 1).trans ?_⟩
  have hb : binomBound b 1 = b+1 := by simp [binomBound,Finset.sum_range_succ,add_comm]
  rw [hb]
  apply (Nat.le_div_iff_mul_le (by decide : 0 < 4)).mpr
  apply le_trans _ (Nat.pow_le_pow_left (Nat.add_le_add_right hle 2) 2)
  zify
  nlinarith [sq_nonneg ((a:ℤ)-b)]

private theorem open_upper_le (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (M : Set E) (s : ℕ) :
    (membersAtMost (upperFamily p.openList M) s).ncard ≤
      (membersAtMost (upperFamily p.classicalList (closure M)) s).ncard := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  refine Set.ncard_le_ncard_of_injOn closure ?_ ?_ ?_
  · rintro D ⟨⟨hd,sub⟩,hs⟩
    exact ⟨⟨p.closure_open_classical hn ⟨D,hd,rfl⟩,closure_mono sub⟩,
      by rwa [hd.1.pieces_encard]⟩
  · exact fun _ hD _ hJ => hD.1.1.1.eq_of_closure_eq hJ.1.1.1
  · exact (p.classical_list hn).1.subset fun _ h => h.1.1

/-- The same numbers bound all component cutoffs for open C² matches
containing one given open C² match. -/
theorem open_upper_counts (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {M : Set E} (hm : M ∈ p.openList) :
    ∃ u, p.ClassicalField (closure M) u ∧ (boundedChambers (closure M) u).Finite ∧
      ∃ a b : ℕ, a+b ≤ (boundedChambers (closure M) u).ncard ∧
        ∀ s : ℕ, (membersAtMost (upperFamily p.openList M) (s+1)).ncard ≤
          (a+1)*binomBound b s := by
  obtain ⟨u,hu,fin,_,a,b,_,hle,c⟩ :=
    p.classical_upper_counts hn (p.closure_open_classical hn ⟨M,hm,rfl⟩)
  exact ⟨u,hu,fin,a,b,hle,fun s => (p.open_upper_le hn M _).trans (c s)⟩

theorem open_upper_two (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {M : Set E} (hm : M ∈ p.openList) :
    ∃ u, p.ClassicalField (closure M) u ∧ (boundedChambers (closure M) u).Finite ∧
      (membersAtMost (upperFamily p.openList M) 2).ncard ≤
        ((boundedChambers (closure M) u).ncard + 2)^2 / 4 := by
  obtain ⟨u,hu,fin,c⟩ :=
    p.classical_upper_two hn (p.closure_open_classical hn ⟨M,hm,rfl⟩)
  exact ⟨u,hu,fin,(p.open_upper_le hn M _).trans c⟩

end Schiffer.Wave
