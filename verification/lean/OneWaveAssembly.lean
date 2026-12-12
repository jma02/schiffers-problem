import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.Analysis.Normed.Operator.Banach
import Mathlib.Data.Fintype.Pi
import Mathlib.Tactic.Linarith

/-!
# Closing the feedback loop and counting the complete list

Lean 4.24.0, mathlib v4.24.0.

The first result works for a product of local incident-field spaces with
its maximum norm. The direct and returned corrections only need to be
defined on the chosen closed ball. The second result counts the candidates
as actual sets, under three geometric consequences proved separately in
the exact-count supplement. Neither result formalizes the Helmholtz PDE.
-/

namespace OneWave.Assembly

open Set Metric
open scoped NNReal

section Feedback

variable {E : Type*} [NormedAddCommGroup E] [CompleteSpace E]

/-- The radius and center are selected before the array is chosen. The
center estimate allows either a zero or a nonzero reference correction. -/
theorem close_feedback (c background : E) (r : ℝ) (hr : 0 < r)
    (direct returned : closedBall c r → E)
    (h₁ : ∀ x y, dist (direct x) (direct y) ≤ dist x y / 4)
    (h₂ : ∀ x y, dist (returned x) (returned y) ≤ dist x y / 4)
    (h₀ : let z : closedBall c r := ⟨c, mem_closedBall_self hr.le⟩
          dist (background + direct z + returned z) c ≤ r / 4) :
    ∃! x : closedBall c r, background + direct x + returned x = x.val := by
  let z : closedBall c r := ⟨c, mem_closedBall_self hr.le⟩
  let g := fun x => background + direct x + returned x
  change dist (g z) c ≤ r / 4 at h₀
  have H (x y : closedBall c r) : dist (g x) (g y) ≤ dist x y / 2 := by
    dsimp [g]
    refine (dist_add_add_le _ _ _ _).trans ?_
    rw [dist_add_left]
    linarith [h₁ x y, h₂ x y]
  have interior (x : closedBall c r) : dist (g x) c < r := by
    have h : dist x z ≤ r := x.property
    linarith [dist_triangle (g x) (g z) c, H x z]
  let F : closedBall c r → closedBall c r :=
    fun x => ⟨g x, mem_closedBall.mpr (interior x).le⟩
  have hc : ContractingWith (1 / 2 : ℝ≥0) F := by
    constructor
    · norm_num
    · apply LipschitzWith.of_dist_le_mul
      intro x y
      change dist (g x) (g y) ≤ (↑(1 / 2 : ℝ≥0) : ℝ) * dist x y
      simp only [NNReal.coe_div, NNReal.coe_one, NNReal.coe_ofNat]
      linarith [H x y]
  letI : Nonempty (closedBall c r) := ⟨z⟩
  letI : IsClosed (closedBall c r) := isClosed_closedBall
  refine ⟨hc.fixedPoint F, congrArg Subtype.val hc.fixedPoint_isFixedPt, ?_⟩
  intro x hx
  exact hc.fixedPoint_unique (Subtype.ext hx)

end Feedback

section Count

variable {X : Type*} {q : ℕ}

/-- The fixed material A and q independent choices between smaller and
larger components. Closed material sets may be used throughout. -/
def choice (A : Set X) (K W : Fin q → Set X) (b : Fin q → Bool) : Set X :=
  A ∪ ⋃ i, if b i then W i else K i

/-- Read each bit by testing a point in the corresponding open shell. -/
theorem choice_injective (A : Set X) (K W : Fin q → Set X)
    (nested : ∀ i, K i ⊆ W i)
    (witness : ∀ i, ∃ x, x ∈ W i ∧ x ∉ K i ∧ x ∉ A ∧ ∀ j, i ≠ j → x ∉ W j) :
    Function.Injective (choice A K W) := by
  intro b b' heq
  funext i
  obtain ⟨x, xW, xK, xA, elsewhere⟩ := witness i
  have readBit (s : Fin q → Bool) : x ∈ choice A K W s ↔ s i = true := by
    constructor
    · rintro (hx | hx)
      · exact (xA hx).elim
      obtain ⟨j, hj⟩ := mem_iUnion.mp hx
      by_cases hij : i = j
      · subst j
        by_contra hn
        exact xK (by simpa [hn] using hj)
      · exact (elsewhere j hij (by split at hj
                                   · exact hj
                                   · exact nested j hj)).elim
    · intro hi
      exact Or.inr (mem_iUnion.mpr ⟨i, by simp [hi, xW]⟩)
  have h : b i = true ↔ b' i = true := by
    rw [← readBit, ← readBit, heq]
  exact Bool.eq_iff_iff.mpr h

/-- If every match is below the largest choice, avoids any partially
occupied open shell, and cannot omit material exclusively in the small
components of another match, the unrestricted fiber has cardinal 2^q.
The last assumption deliberately does not forbid deleting a full shell. -/
theorem full_list_card (A : Set X) (K W : Fin q → Set X) (fiber : Set (Set X))
    (nested : ∀ i, K i ⊆ W i)
    (witness : ∀ i, ∃ x, x ∈ W i ∧ x ∉ K i ∧ x ∉ A ∧ ∀ j, i ≠ j → x ∉ W j)
    (realized : ∀ b, choice A K W b ∈ fiber)
    (outer : ∀ D ∈ fiber, D ⊆ A ∪ ⋃ i, W i)
    (shell : ∀ D ∈ fiber, ∀ i, W i ⊆ D ∨ D ∩ W i ⊆ K i)
    (noSmallDeletion : ∀ D ∈ fiber, ∀ T ∈ fiber, D ⊆ T →
      T \ D ⊆ A ∪ ⋃ i, K i → D = T) :
    Nat.card fiber = 2 ^ q := by
  classical
  let f : (Fin q → Bool) → fiber := fun b => ⟨_, realized b⟩
  have inj : Function.Injective f := by
    intro b b' h
    exact choice_injective A K W nested witness (congrArg Subtype.val h)
  have surj : Function.Surjective f := by
    rintro ⟨D, hD⟩
    let b : Fin q → Bool := fun i => decide (W i ⊆ D)
    have incl : D ⊆ choice A K W b := by
      intro x hx
      rcases outer D hD hx with hA | hW
      · exact Or.inl hA
      obtain ⟨i, hi⟩ := mem_iUnion.mp hW
      refine Or.inr (mem_iUnion.mpr ⟨i, ?_⟩)
      by_cases all : W i ⊆ D
      · simpa [b, all] using hi
      · simpa [b, all] using (shell D hD i).resolve_left all ⟨hx, hi⟩
    have small : choice A K W b \ D ⊆ A ∪ ⋃ i, K i := by
      rintro x ⟨h, hx⟩
      rcases h with hA | hW
      · exact Or.inl hA
      obtain ⟨i, hi⟩ := mem_iUnion.mp hW
      by_cases all : W i ⊆ D
      · exact (hx (all (by simpa [b, all] using hi))).elim
      · exact Or.inr (mem_iUnion.mpr ⟨i, by simpa [b, all] using hi⟩)
    exact ⟨b, Subtype.ext (noSmallDeletion D hD _ (realized b) incl small).symm⟩
  rw [← Nat.card_congr (Equiv.ofBijective f ⟨inj, surj⟩)]
  simp [Nat.card_eq_fintype_card]

end Count

end OneWave.Assembly
