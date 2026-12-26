import OneWaveManyGeometry
import OneWaveScale

/-! # Inclusion among the scaled open obstacles of the independent fillings -/

open Set Metric Topology Schiffer
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry

/-- Take the larger material at the sites in `t`, attach the common array of disks,
and take the interior after the physical change of scale. -/
def scaledChoice {q : ℕ} {L : ℝ} (S : Configuration L) (A B : Fin q → Set ℂ)
    (k : ℝ) (hk : 0 < k) (t : Set (Fin q)) : Set ℂ :=
  interior ((Scale.dilation k hk) ⁻¹' material S (⋃ i, if i ∈ t then B i else A i))

/-- Each site has a point in physical coordinates that detects exactly its own choice.
The point lies in the interior of the larger piece and outside the smaller closed piece. -/
theorem scaledChoice_witness {q : ℕ} {L : ℝ} (S : Configuration L)
    (A B : Fin q → Set ℂ) (inner : ∀ i, Piece (A i)) (outer : ∀ i, Piece (B i))
    (strict : ∀ i, A i ⊂ B i) (inside : ∀ i, B i ⊆ closedBall 0 L)
    (sep : Pairwise fun i j => Disjoint (B i) (B j)) (k : ℝ) (hk : 0 < k) (i : Fin q) :
    ∃ x, ∀ t : Set (Fin q), x ∈ scaledChoice S A B k hk t ↔ i ∈ t := by
  classical
  have hn : ¬ interior (B i) ⊆ A i := by
    intro h
    apply (strict i).2
    rw [← (outer i).regular]
    exact closure_minimal h (inner i).compact.isClosed
  obtain ⟨y, hy, ha⟩ := Set.not_subset.mp hn
  let e := (Scale.dilation k hk).toHomeomorph
  obtain ⟨x, rfl⟩ := e.surjective y
  have hb : e x ∈ B i := interior_subset hy
  refine ⟨x, fun t => ⟨?_, ?_⟩⟩
  · intro hx
    by_contra hi
    rcases interior_subset hx with hlocal | hdisk
    · obtain ⟨j, hj⟩ := mem_iUnion.mp hlocal
      by_cases hij : i = j
      · subst j
        exact ha (by simpa [hi] using hj)
      apply disjoint_left.mp (sep hij) hb
      by_cases hjt : j ∈ t
      · simpa [hjt] using hj
      · exact (strict j).1 (by simpa [hjt] using hj)
    · exact disjoint_left.mp (disjoint_center S) (inside i hb) hdisk
  · intro hi
    change x ∈ interior (e ⁻¹' material S _)
    rw [← e.preimage_interior]
    apply interior_mono _ hy
    intro z hz
    exact Or.inl (mem_iUnion.mpr ⟨i, by simpa [hi] using hz⟩)

/-- Inclusion of the open obstacles is exactly inclusion of the selected sites. -/
theorem scaledChoice_subset_iff {q : ℕ} {L : ℝ} (S : Configuration L)
    (A B : Fin q → Set ℂ) (inner : ∀ i, Piece (A i)) (outer : ∀ i, Piece (B i))
    (strict : ∀ i, A i ⊂ B i) (inside : ∀ i, B i ⊆ closedBall 0 L)
    (sep : Pairwise fun i j => Disjoint (B i) (B j)) (k : ℝ) (hk : 0 < k)
    (s t : Set (Fin q)) :
    scaledChoice S A B k hk s ⊆ scaledChoice S A B k hk t ↔ s ⊆ t := by
  classical
  constructor
  · intro h i hi
    obtain ⟨x, readSite⟩ := scaledChoice_witness S A B inner outer strict inside sep k hk i
    exact (readSite t).mp (h ((readSite s).mpr hi))
  · intro h
    apply interior_mono (preimage_mono (union_subset_union _ (Subset.refl _)))
    apply iUnion_mono
    intro i
    by_cases hs : i ∈ s
    · simp [hs, h hs]
    · by_cases ht : i ∈ t <;> simp [hs, ht, (strict i).1]

/-- The physical obstacle sets contain an order-isomorphic copy of the Boolean lattice. -/
def scaledChoiceOrder {q : ℕ} {L : ℝ} (S : Configuration L)
    (A B : Fin q → Set ℂ) (inner : ∀ i, Piece (A i)) (outer : ∀ i, Piece (B i))
    (strict : ∀ i, A i ⊂ B i) (inside : ∀ i, B i ⊆ closedBall 0 L)
    (sep : Pairwise fun i j => Disjoint (B i) (B j)) (k : ℝ) (hk : 0 < k) :
    Set (Fin q) ↪o Set ℂ :=
  OrderEmbedding.ofMapLEIff (scaledChoice S A B k hk)
    (scaledChoice_subset_iff S A B inner outer strict inside sep k hk)

/-- Reindex a Boolean lattice in a list of obstacles by its bit vectors. -/
theorem bool_family_of_order {q : ℕ} {P : Set (Set ℂ)} (U : Set (Fin q) ↪o Set ℂ)
    (mem : ∀ t, U t ∈ P) :
    ∃ V : (Fin q → Bool) → Set ℂ, Function.Injective V ∧ ∀ b, V b ∈ P := by
  refine ⟨fun b => U {i | b i = true}, fun b c h => ?_, fun _ => mem _⟩
  funext i
  exact Bool.eq_iff_iff.mpr (Set.ext_iff.mp (U.injective h) i)

end OneWave.Many
