import FiniteCrossingAccess
import FiniteCrossingOwners

/-!
# Physical chamber costs at an arbitrary crossing

Use a generic two-plane for the finite collection of normal forms.
It cuts out two sectors per wall. Exactly half the sectors lie outside
a given retained owner. Omitting the possible all-fluid sector costs
one place in either count.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph
open ChamberCost

section Counting

variable {X ι : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S T : Finset (Set X)} {q : X} {h n : ℕ}

theorem budget_of_gain (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (cap : HullBudget r S h)
    (sub : T ⊆ S) (ne : T.Nonempty)
    (gain : ∀ M ∈ r.fiber, sea r.anchor T ⊆ Mᶜ →
      ∃ C : Finset (Set X), n ≤ C.card + 1 ∧ ∀ B ∈ C, IsChamber (r.field M) B ∧
        B ⊆ interior (sea r.anchor S)ᶜ ∩ sea r.anchor T) :
    n ≤ h+1 ∧ HullBudget r T (h+1-n) := by
  have room : ∀ M, Minimal (· ∈ r.fiber) M → M ⊆ (sea r.anchor T)ᶜ →
      (inPiece r M (sea r.anchor T)ᶜ).ncard + n ≤ h+1 := by
    intro M hm le
    obtain ⟨C,ct,pay⟩ := gain M hm.1 (enclosed_iff.mp le)
    have mono : (sea r.anchor T)ᶜ ⊆ (sea r.anchor S)ᶜ := compl_subset_compl.mpr (sea_anti _ sub)
    have bound := (charge_gain hk (hc M hm.1) (hull_confined valid) mono (C:=C) (by
      intro B hb
      obtain ⟨ch,inside⟩ := pay B hb
      obtain ⟨x,hx⟩ := ch.nonempty
      exact ⟨ch,fun _ hy => interior_subset (inside hy).1,fun h => h hx (inside hx).2⟩)).trans
      (cap M hm (le.trans mono))
    omega
  obtain ⟨D,hd⟩ := ne
  obtain ⟨M,_,le,hm⟩ := minimal_below hf (valid D (sub hd))
  have cost := room M hm (le.trans (enclosed_member hd))
  exact ⟨by omega,fun K hk subK => Nat.le_sub_of_add_le (room K hk subK)⟩

omit [NormedSpace ℝ X] in
theorem discard_empty (L : Finset (Set ι)) :
    L.card ≤ (L.erase ∅).card + 1 ∧ ∀ p ∈ L.erase ∅, p.Nonempty := by
  refine ⟨?_,fun _ hp => Set.nonempty_iff_ne_empty.mpr (Finset.mem_erase.mp hp).1⟩
  by_cases e : ∅ ∈ L
  · rw [Finset.card_erase_add_one e]
  · rw [Finset.erase_eq_of_notMem e]
    omega

/-- The sign count and the pairwise accessibility statements suffice for
both charges. All candidates of arbitrary rank remain available as minima. -/
theorem crossing_costs_from_patterns [Finite ι]
    (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (hq : q ∈ frontier (sea r.anchor S))
    (ht : 2 ≤ (ownerPieces S q).card) (cap : HullBudget r S h)
    (wall : ι → Set X) (ho : ∀ i, wall i ∈ owners S q)
    (rep : ∀ P ∈ ownerPieces S q, ∃ i, connectedComponentIn (wall i) q = P)
    (pairs : ∀ i j, PairFluid q (wall i) (wall j))
    (L : Finset (Set ι)) (total : L.card = 2*(ownerPieces S q).card)
    (side : ∀ i, (L.filter fun p => i ∉ p).card = (ownerPieces S q).card)
    (patterns : ∀ p ∈ L, CrossingPattern q wall p) :
    CrossingCosts r S q h := by
  let t := (ownerPieces S q).card
  have owner : ∀ P ∈ ownerPieces S q,
      t ≤ h+1 ∧ HullBudget r (retain S q P) (h+1-t) := by
    intro P hP
    obtain ⟨i,eq⟩ := rep P hP
    refine budget_of_gain hk hf hc valid cap retain_sub ⟨wall i,retained (ho i) eq⟩ ?_
    intro M hm le
    let F := L.filter fun p => i ∉ p
    obtain ⟨cost,hn⟩ := discard_empty F
    obtain ⟨C,count,pay⟩ := retained_pattern_chambers hr valid hq ho i eq (pairs i) hm le
      (F.erase ∅) hn (fun _ hp => (Finset.mem_filter.mp (Finset.mem_of_mem_erase hp)).2)
      (fun p hp => patterns p (Finset.mem_filter.mp (Finset.mem_of_mem_erase hp)).1)
    exact ⟨C,by rw [count]; exact (side i).ge.trans cost,pay⟩
  obtain ⟨P,hP⟩ := Finset.card_pos.mp (show 0 < (ownerPieces S q).card by omega)
  refine ⟨fun A ha => (owner A ha).2,(owner _ hP).1,?_⟩
  intro gap
  refine budget_of_gain hk hf hc valid cap (Finset.filter_subset _ _) gap ?_
  intro M hm le
  obtain ⟨cost,hn⟩ := discard_empty L
  obtain ⟨C,count,pay⟩ := crossing_pattern_chambers hr valid hq ho hm le (L.erase ∅) hn
    (fun p hp => patterns p (Finset.mem_of_mem_erase hp))
  exact ⟨C,by rw [count]; exact total.ge.trans cost,pay⟩

end Counting

variable {X : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X] [FiniteDimensional ℝ X]

/-- Physical form of both chamber costs for an arbitrary number of owners.
No single vertical direction common to all the walls is required. -/
theorem physical_crossing_costs (p : Wave X) {r : Data X}
    (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (phys : ∀ D ∈ r.fiber, Solid D ∧ p.Solves D (r.field D))
    (S : Finset (Set X)) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (q : X) (hq : q ∈ frontier (sea r.anchor S)) (ht : 2 ≤ (ownerPieces S q).card)
    (h : ℕ) (cap : HullBudget r S h) : CrossingCosts r S q h := by
  let I := ownerPieces S q
  have ne : I.Nonempty := Finset.card_pos.mp (by dsimp [I]; omega)
  letI : Nonempty (↥I) := ne.to_subtype
  have pick (i : ↥I) : ∃ D ∈ owners S q, connectedComponentIn D q = i.val :=
    Finset.mem_image.mp i.property
  choose D ho eq using pick
  have diff : Function.Injective (fun i => connectedComponentIn (D i) q) := by
    intro i j e
    exact Subtype.ext ((eq i).symm.trans (e.trans (eq j)))
  have rep : ∀ P ∈ ownerPieces S q, ∃ i, connectedComponentIn (D i) q = P :=
    fun P hP => ⟨⟨P,hP⟩,eq ⟨P,hP⟩⟩
  obtain ⟨g,hg,proj⟩ := physical_owner_defining_functions p valid
    (fun K hk => phys K (valid K hk)) hq D ho diff
  have front (i : ↥I) : q ∈ frontier (D i) := by
    obtain ⟨hd,qd⟩ := mem_owners.mp (ho i)
    exact wall_of_owner hd (Data.field_spec (valid _ hd)).closed (frontier_subset_closure hq) qd
  have pairs (i j : ↥I) : PairFluid q (D i) (D j) := by
    by_cases same : i = j
    · subst j
      exact pairFluid_self (hr.shape _ (valid _ (mem_owners.mp (ho i)).1)) (front i)
    obtain ⟨sf,zf,nf,df⟩ := hg i
    obtain ⟨sg,zg,_,dg⟩ := hg j
    exact fun _ hv => local_two_wall_fluid sf sg zf zg nf (proj j i (Ne.symm same))
      df dg (front i) (front j) hv
  obtain ⟨v,w,L,total,realize,side⟩ := two_plane_sign_patterns
    (fun i => fderiv ℝ (g i) q) (fun i => (hg i).2.2.1) proj
  have card : Fintype.card (↥I) = (ownerPieces S q).card := Fintype.card_coe _
  rw [card] at total
  refine crossing_costs_from_patterns hr hk hf hc valid hq ht cap D ho rep pairs L total
    (fun i => (side i).trans card) ?_
  intro z hz
  obtain ⟨s,t,signs⟩ := realize z hz
  exact crossingPattern_of_strict_direction (v:=s • v + t • w) (g:=g)
    (fun i => (hg i).1) (fun i => (hg i).2.1) (fun i => (hg i).2.2.2) signs

end Schiffer.FiniteList.MaterialGraph
