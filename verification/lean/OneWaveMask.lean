import OneWaveShellRival
import OneWaveSmallDeletion

/-! # Exhaustion of the matching obstacles contained in the largest filling

Each separated outer piece exposes its own wall on the largest obstacle.
The shell dichotomy identifies the pieces filled by a contained rival.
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

/-- Every matching open obstacle contained in the largest filling is a mask
when the connected shells are zero-free and the inner and fixed material
are covered by separated pieces of disk diameter less than π/k. -/
theorem openList_exhaust_masks {q : ℕ} {ι : Type*} [Finite ι] {p : Wave ℂ}
    (C : Set ℂ) (A W : Fin q → Set ℂ) (U : Set (Fin q) → Set ℂ)
    (closedC : IsClosed C) (compactW : ∀ i, IsCompact (W i))
    (apartW : Pairwise fun i j => Disjoint (W i) (W j)) (apartC : ∀ i, Disjoint (W i) C)
    (closedA : ∀ i, IsClosed (A i)) (inside : ∀ i, A i ⊆ interior (W i))
    (regular : ∀ i, W i ⊆ closure (interior (W i)))
    (hcl : ∀ t, closure (U t) = (⋃ i, if i ∈ t then W i else A i) ∪ C)
    (hU : ∀ t, U t ∈ p.openList) (u : ℂ → ℂ)
    (baseField : p.ClassicalField (closure (U ∅)) u)
    (topField : p.ClassicalField (closure (U univ)) u)
    (conn : ∀ i, IsPreconnected (interior (W i) \ A i))
    (nonzero : ∀ i x, x ∈ interior (W i) \ A i → u x ≠ 0)
    (K : ι → Set ℂ) (compactK : ∀ j, IsCompact (K j))
    (apartK : Pairwise fun j l => Disjoint (K j) (K l))
    (cover : (⋃ i, A i) ∪ C ⊆ ⋃ j, K j) (c : ι → ℂ) {r : ℝ} (pos : 0 < r)
    (disks : ∀ j, K j ⊆ closedBall (c j) r) (narrow : 2*p.k*r < Real.pi) :
    Exhausted p U u := by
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
  constructor
  case right =>
    refine ⟨fun i => interior (W i) \ A i,conn,nonzero,?_,?_⟩
    · intro t i hi x hx hx'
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
    · rintro t x ⟨hx,hout⟩
      rw [hcl] at hout
      rcases topCover hx with hw | hc
      · obtain ⟨i,hi⟩ := mem_iUnion.mp hw
        have miss : i ∉ t := fun hit => hout (Or.inl (mem_iUnion.mpr ⟨i,by rwa [if_pos hit]⟩))
        refine mem_iUnion₂.mpr ⟨i,miss,inPiece hx hi,?_⟩
        exact fun h => hout (Or.inl (mem_iUnion.mpr ⟨i,by rwa [if_neg miss]⟩))
      · exact (hout (Or.inr hc)).elim
  intro D hD sub
  let t := {i | W i ⊆ closure D}
  have missed (i) (hi : i ∉ t) : Disjoint (interior (W i) \ A i) (closure D) :=
    (baseField.shell_rival (by simp) (hU ∅).1 (hU univ).1 topField hD sub (compactW i)
      (regular i) (closedA i) (inside i) (wall i)
      (fun _ hx => fluid i ⟨(compactW i).isClosed.frontier_subset hx,fun h => hx.2 (inside i h)⟩)
      (fun _ hx => fluid i ⟨interior_subset hx.1,hx.2⟩) (conn i) (nonzero i)).resolve_left hi
  have inMask : D ⊆ U t := by
    rw [← (hU t).1.regular]
    apply interior_maximal _ hD.1.isOpen
    rw [hcl]
    intro x hx
    rcases topCover (sub hx) with hw | hc
    · obtain ⟨i,hi⟩ := mem_iUnion.mp hw
      refine Or.inl (mem_iUnion.mpr ⟨i,?_⟩)
      by_cases hit : i ∈ t
      · simpa only [if_pos hit] using hi
      · rw [if_neg hit]
        by_contra ha
        exact disjoint_left.mp (missed i hit) ⟨inPiece (sub hx) hi,ha⟩ (subset_closure hx)
    · exact Or.inr hc
  refine ⟨t, (openList_eq_of_disk_diameter hD (hU t) inMask K compactK apartK ?_
    c pos disks narrow).symm⟩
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

end Schiffer.Wave
