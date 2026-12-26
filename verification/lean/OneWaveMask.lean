import OneWaveShellRival
import OneWaveCompactDeletion

/-! # Exhaustion of the matching obstacles contained in the largest filling

Each separated outer piece exposes its own wall on the largest obstacle.
The shell dichotomy identifies the pieces filled by a compact rival.
Inside the corresponding mask, all possible deletions lie in the inner
pieces and the fixed material, where the disk diameter bound applies.
-/

open Set Metric Topology
open scoped Classical
noncomputable section

namespace Schiffer.Wave

/-- A point in an open subset of a finite union of disjoint closed pieces is
interior to the piece containing it. The fixed closed material is allowed
to have more than one component. -/
private theorem mem_piece_interior {q : ℕ} {W : Fin q → Set ℂ} {C T : Set ℂ}
    (closedW : ∀ i, IsClosed (W i)) (closedC : IsClosed C)
    (apartW : Pairwise fun i j => Disjoint (W i) (W j)) (apartC : ∀ i, Disjoint (W i) C)
    (op : IsOpen T) (cover : T ⊆ (⋃ j, W j) ∪ C) {i : Fin q} {x : ℂ}
    (hx : x ∈ T) (hi : x ∈ W i) : x ∈ interior (W i) := by
  let rest := (⋃ j : {j : Fin q // j ≠ i}, W j) ∪ C
  have closed : IsClosed rest :=
    (isClosed_iUnion_of_finite fun j : {j : Fin q // j ≠ i} => closedW j).union closedC
  have outside : x ∉ rest := by
    rintro (hr | hc)
    · obtain ⟨j,hj⟩ := mem_iUnion.mp hr
      exact disjoint_left.mp (apartW j.property.symm) hi hj
    · exact disjoint_left.mp (apartC i) hi hc
  apply mem_interior.mpr ⟨T ∩ restᶜ, ?_, op.inter closed.isOpen_compl, hx, outside⟩
  rintro y ⟨hy,hr⟩
  rcases cover hy with hw | hc
  · obtain ⟨j,hj⟩ := mem_iUnion.mp hw
    by_cases eq : j = i
    · exact eq ▸ hj
    · exact (hr (Or.inl (mem_iUnion.mpr ⟨⟨j,eq⟩,hj⟩))).elim
  · exact (hr (Or.inr hc)).elim

/-- These are all the matches below the top. The open fluid between any
choice and the top is covered by the remaining connected nonzero shells. -/
def Exhausted {q : ℕ} (p : Wave ℂ) (U : Set (Fin q) → Set ℂ) (u : ℂ → ℂ) : Prop :=
  (∀ D ∈ p.openList, D ⊆ U univ → ∃ t, U t = D) ∧
    ∃ H : Fin q → Set ℂ, (∀ i, IsPreconnected (H i)) ∧
      (∀ i x, x ∈ H i → u x ≠ 0) ∧
      (∀ (t : Set (Fin q)) i, i ∉ t → H i ⊆ (closure (U t))ᶜ) ∧
      ∀ t, U univ \ closure (U t) ⊆ ⋃ i ∈ tᶜ, H i

/-- Identify the open material and zero-extended field of any compact rival
once the fields agree on the exterior of the largest choice. A thin closed
addition may still lie on the zero set. -/
def CompactExhausted {q : ℕ} (p : Wave ℂ) (U : Set (Fin q) → Set ℂ) (u : ℂ → ℂ) : Prop :=
  ∀ J v, IsCompact J → IsPreconnected Jᶜ → p.Solves J v → EqOn v u (closure (U univ))ᶜ →
    ∃ t, interior J = U t ∧ v = (closure (U t))ᶜ.indicator u

open private nested_solutions from WaveNestedPair

/-- Recover the original open-obstacle containment statement by extending the
two classical fields by zero and continuing the equality from infinity. -/
theorem CompactExhausted.below {q : ℕ} {p : Wave ℂ} {U : Set (Fin q) → Set ℂ} {u : ℂ → ℂ}
    (h : CompactExhausted p U u) (top : OpenObstacle (U univ))
    (field : p.ClassicalField (closure (U univ)) u) :
    ∀ D ∈ p.openList, D ⊆ U univ → ∃ t, U t = D := by
  rintro D ⟨obs,v,hv⟩ sub
  have dim : 2 ≤ Module.finrank ℝ ℂ := by simp
  have sol := (hv.extend dim obs.solid.compact).1
  have eq := nested_solutions dim obs.solid top.solid (closure_mono sub) sol
    (field.extend dim top.solid.compact).1
  obtain ⟨t,he,_⟩ := h _ _ obs.solid.compact obs.exterior.2 sol
    (fun _ hx => (eq hx).trans (indicator_of_mem hx u))
  exact ⟨t,he.symm.trans obs.regular⟩

/-- The shell argument works for compact rivals agreeing on the top
exterior. For a contained open match, agreement is automatic. -/
theorem openList_exhaust_masks {q : ℕ} {ι : Type*} [Finite ι] {p : Wave ℂ}
    (C : Set ℂ) (A W : Fin q → Set ℂ) (U : Set (Fin q) → Set ℂ)
    (closedC : IsClosed C) (compactW : ∀ i, IsCompact (W i))
    (apartW : Pairwise fun i j => Disjoint (W i) (W j)) (apartC : ∀ i, Disjoint (W i) C)
    (closedA : ∀ i, IsClosed (A i)) (inside : ∀ i, A i ⊆ interior (W i))
    (regular : ∀ i, W i ⊆ closure (interior (W i)))
    (hcl : ∀ t, closure (U t) = (⋃ i, if i ∈ t then W i else A i) ∪ C)
    (hU : ∀ t, U t ∈ p.openList) (u : ℂ → ℂ)
    (fields : ∀ t, p.ClassicalField (closure (U t)) u)
    (conn : ∀ i, IsPreconnected (interior (W i) \ A i))
    (nonzero : ∀ i x, x ∈ interior (W i) \ A i → u x ≠ 0)
    (K : ι → Set ℂ) (compactK : ∀ j, IsCompact (K j))
    (apartK : Pairwise fun j l => Disjoint (K j) (K l))
    (cover : (⋃ i, A i) ∪ C ⊆ ⋃ j, K j) (c : ι → ℂ) {r : ℝ} (pos : 0 < r)
    (disks : ∀ j, K j ⊆ closedBall (c j) r) (narrow : 2*p.k*r < Real.pi) :
    Exhausted p U u ∧ CompactExhausted p U u := by
  classical
  have topCl : closure (U univ) = (⋃ i, W i) ∪ C := by simpa using hcl univ
  have baseCl : closure (U ∅) = (⋃ i, A i) ∪ C := by simpa using hcl ∅
  have topCover : U univ ⊆ (⋃ i, W i) ∪ C := topCl ▸ subset_closure
  have inPiece {i x} (hx : x ∈ U univ) (hi : x ∈ W i) : x ∈ interior (W i) :=
    mem_piece_interior (fun j => (compactW j).isClosed) closedC apartW apartC
      (hU univ).1.isOpen topCover hx hi
  have wall (i) : frontier (W i) ⊆ frontier (U univ) := by
    intro x hx
    have hi := (compactW i).isClosed.frontier_subset hx
    exact ⟨topCl.symm ▸ Or.inl (mem_iUnion.mpr ⟨i,hi⟩),
      fun h => hx.2 (inPiece (interior_subset h) hi)⟩
  have fluid (i) : W i \ A i ⊆ (closure (U ∅))ᶜ := by
    rintro x ⟨hw,ha⟩ hb
    rw [baseCl] at hb
    rcases hb with h | hc
    · obtain ⟨j,hj⟩ := mem_iUnion.mp h
      by_cases eq : j = i
      · exact ha (eq ▸ hj)
      · exact disjoint_left.mp (apartW (Ne.symm eq)) hw (interior_subset (inside j hj))
    · exact disjoint_left.mp (apartC i) hw hc
  have shellCover (t : Set (Fin q)) :
      U univ \ closure (U t) ⊆ ⋃ i ∈ tᶜ, interior (W i) \ A i := by
    rintro x ⟨hx,hout⟩
    rw [hcl] at hout
    rcases topCover hx with hw | hc
    · obtain ⟨i,hi⟩ := mem_iUnion.mp hw
      have miss : i ∉ t := fun hit => hout (Or.inl (mem_iUnion.mpr ⟨i,by rwa [if_pos hit]⟩))
      refine mem_iUnion₂.mpr ⟨i,miss,inPiece hx hi,?_⟩
      exact fun h => hout (Or.inl (mem_iUnion.mpr ⟨i,by rwa [if_neg miss]⟩))
    · exact (hout (Or.inr hc)).elim
  have classify : CompactExhausted p U u := by
    intro J v hJ connJ hv common
    let t := {i | W i ⊆ J}
    have missed (i) (hi : i ∉ t) : EqOn v u (interior (W i) \ A i) :=
      ((fields ∅).shell_rival_compact (by simp) (hU ∅).1 (hU univ).1 hJ connJ hv common
        (compactW i) (regular i) (closedA i) (inside i) (wall i)
        (fun _ hx => fluid i ⟨(compactW i).isClosed.frontier_subset hx,fun h => hx.2 (inside i h)⟩)
        (fun _ hx => fluid i ⟨interior_subset hx.1,hx.2⟩) (conn i) (nonzero i)).resolve_left hi
    have sub : closure (U t) ⊆ closure (U univ) := by
      rw [hcl,topCl]
      apply union_subset_union_left
      apply iUnion_mono
      intro i
      split
      · exact Subset.rfl
      · exact (inside i).trans interior_subset
    have agree : EqOn v u (closure (U t))ᶜ := by
      intro x hx
      by_cases hin : x ∈ U univ
      · obtain ⟨i,hi,hs⟩ := mem_iUnion₂.mp (shellCover t ⟨hin,hx⟩)
        exact missed i hi hs
      let g := (closure (U t))ᶜ.indicator u
      have sol : p.Solves (closure (U t)) g :=
        ((fields t).extend (by simp) (hU t).1.solid.compact).1
      have eq : EqOn v g (closure (U univ))ᶜ := fun _ hy =>
        (common hy).trans (indicator_of_mem (compl_subset_compl.mpr sub hy) u).symm
      have outside := eq.closure hv.continuous sol.continuous
      rw [closure_compl,(hU univ).1.regular] at outside
      exact (outside hin).trans (indicator_of_mem hx u)
    suffices id : v = (closure (U t))ᶜ.indicator u from
      ⟨t,hv.interior_eq_of_eq_indicator hJ connJ (hU t).1 (fields t) id,id⟩
    refine hv.eq_indicator_of_disk_deletion (hU t).1 (fields t) agree K compactK apartK ?_
      c pos disks narrow
    rintro x ⟨hx,hd⟩
    have hm := subset_closure hx
    rw [hcl] at hm
    apply cover
    rcases hm with hw | hc
    · obtain ⟨i,hi⟩ := mem_iUnion.mp hw
      by_cases hit : i ∈ t
      · rw [if_pos hit] at hi
        exact (hd (hit hi)).elim
      · rw [if_neg hit] at hi
        exact Or.inl (mem_iUnion.mpr ⟨i,hi⟩)
    · exact Or.inr hc
  refine ⟨⟨classify.below (hU univ).1 (fields univ),fun i => interior (W i) \ A i,
    conn,nonzero,?_,shellCover⟩,classify⟩
  intro t i hi x hx hx'
  rw [hcl] at hx'
  rcases hx' with hm | hc
  · obtain ⟨j,hj⟩ := mem_iUnion.mp hm
    by_cases he : j = i
    · subst j
      exact hx.2 (by simpa only [if_neg hi] using hj)
    · have hW : x ∈ W j := by
        split at hj
        · exact hj
        · exact interior_subset (inside j hj)
      exact disjoint_left.mp (apartW (Ne.symm he)) (interior_subset hx.1) hW
  · exact disjoint_left.mp (apartC i) (interior_subset hx.1) hc

end Schiffer.Wave
