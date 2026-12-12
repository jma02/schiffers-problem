import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Data.Set.Card
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
# Stream values on a monotone arc

The parameter of the arc may be reversed to make the stream strictly increasing.
Arbitrary pairwise disjoint open rooms may meet the arc. Their boundary values
have a common error tolerance but the central values may be different.
-/

namespace OneWave.Stream

open Set
open scoped RealInnerProductSpace

variable {X ι : Type*} [TopologicalSpace X]

/-- A connected set passing from an open room to its exterior meets its frontier. -/
theorem meets_boundary {K G : Set X} (hk : IsPreconnected K) (ho : IsOpen G)
    (hi : (K ∩ G).Nonempty) (he : (K ∩ Gᶜ).Nonempty) :
    (K ∩ frontier G).Nonempty := by
  by_contra h
  have hmem : ∀ z ∈ K, z ∉ G → z ∉ closure G := by
    intro z hz hnot hcl
    apply h
    exact ⟨z, hz, hcl, fun h' => hnot (interior_subset h')⟩
  obtain ⟨z, hzk, hzg⟩ := he
  have hcover : K ⊆ G ∪ (closure G)ᶜ := by
    intro x hx
    by_cases h' : x ∈ G
    · exact Or.inl h'
    exact Or.inr (hmem x hx h')
  obtain ⟨w, _, hw, hwo⟩ := hk G (closure G)ᶜ ho isClosed_closure.isOpen_compl
    hcover hi ⟨z, hzk, hmem z hzk hzg⟩
  exact hwo (subset_closure hw)

/-- Points of a parametrized arc at the offset of the room they are in. -/
def visits (I : Set ℝ) (γ : ℝ → X) (q : ℝ → ℝ) (G : ι → Set X)
    (c : ι → ℝ) (u : ℝ) : Set ℝ :=
  {t | t ∈ I ∧ ∃ i, γ t ∈ G i ∧ q t = c i + u}

/-- For a fixed offset outside the tolerance, at most one crossing is possible.
This bound is independent of the number of rooms or visits. -/
theorem one_crossing {I : Set ℝ} {γ : ℝ → X} {q : ℝ → ℝ}
    {G : ι → Set X} {c : ι → ℝ} {ε u : ℝ}
    (hi : I.OrdConnected) (hγ : ContinuousOn γ I) (hq : StrictMonoOn q I)
    (ho : ∀ i, IsOpen (G i))
    (hd : ∀ i j x, x ∈ G i → x ∈ G j → i = j)
    (hb : ∀ i t, t ∈ I → γ t ∈ frontier (G i) → |q t - c i| ≤ ε)
    (hu : ε < |u|) :
    (visits I γ q G c u).encard ≤ 1 := by
  rw [encard_le_one_iff]
  suffices ho' : ∀ a b, a ∈ visits I γ q G c u → b ∈ visits I γ q G c u → ¬a < b by
    intro a b ha hb'
    exact le_antisymm (not_lt.mp (ho' b a hb' ha)) (not_lt.mp (ho' a b ha hb'))
  rintro a b ⟨ha, i, hai, hqa⟩ ⟨hb', j, hbj, hqb⟩ hab
  have hij : i ≠ j := by
    rintro rfl
    exact (hq ha hb' hab).ne (hqa.trans hqb.symm)
  have hsub := hi.out ha hb'
  have hcon : IsPreconnected (γ '' Icc a b) :=
    isPreconnected_Icc.image γ (hγ.mono hsub)
  have hma : γ a ∈ γ '' Icc a b := mem_image_of_mem γ (left_mem_Icc.mpr hab.le)
  have hmb : γ b ∈ γ '' Icc a b := mem_image_of_mem γ (right_mem_Icc.mpr hab.le)
  obtain ⟨_, ⟨r, hr, rfl⟩, hri⟩ :=
    meets_boundary hcon (ho i) ⟨γ a, hma, hai⟩
      ⟨γ b, hmb, fun hx => hij (hd i j _ hx hbj)⟩
  obtain ⟨_, ⟨s, hs, rfl⟩, hsj⟩ :=
    meets_boundary hcon (ho j) ⟨γ b, hmb, hbj⟩
      ⟨γ a, hma, fun hx => hij (hd i j _ hai hx)⟩
  have hrq := hq.monotoneOn ha (hsub hr) hr.1
  have hsq := hq.monotoneOn (hsub hs) hb' hs.2
  have hri' := (abs_le.mp (hb i r (hsub hr) hri)).2
  have hsj' := (abs_le.mp (hb j s (hsub hs) hsj)).1
  exact hu.not_ge (abs_le.mpr ⟨by linarith, by linarith⟩)

/-- The two displaced levels together give at most two points per arc. -/
theorem two_crossings {I : Set ℝ} {γ : ℝ → X} {q : ℝ → ℝ}
    {G : ι → Set X} {c : ι → ℝ} {ε τ : ℝ}
    (hi : I.OrdConnected) (hγ : ContinuousOn γ I) (hq : StrictMonoOn q I)
    (ho : ∀ i, IsOpen (G i))
    (hd : ∀ i j x, x ∈ G i → x ∈ G j → i = j)
    (hb : ∀ i t, t ∈ I → γ t ∈ frontier (G i) → |q t - c i| ≤ ε)
    (ht : ε < |τ|) :
    (visits I γ q G c τ ∪ visits I γ q G c (-τ)).encard ≤ 2 := by
  have ht' : ε < |-τ| := by simpa using ht
  refine (encard_union_le _ _).trans ?_
  have h₁ := one_crossing hi hγ hq ho hd hb ht
  have h₂ := one_crossing hi hγ hq ho hd hb ht'
  exact (add_le_add h₁ h₂).trans (by norm_num)

section Orientation

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Two sufficiently accurate approximations have positive scalar product
where the tangent vector has length above the error threshold. -/
theorem current_tangent_pos {T J A : E} {ρ : ℝ} (hρ : 0 < ρ) (ht : ρ < ‖T‖)
    (hj : ‖T - J‖ < ρ / 10) (ha : ‖J - A‖ < ρ / 10) :
    0 < ⟪A, T⟫ := by
  have h : ‖T - A‖ < ‖T‖ := by
    have htri := dist_triangle T J A
    simp only [dist_eq_norm] at htri
    linarith
  have h' := (real_inner_le_norm (T - A) T).trans_lt
    (mul_lt_mul_of_pos_right h (hρ.trans ht))
  rw [inner_sub_left, real_inner_self_eq_norm_sq] at h'
  nlinarith

/-- Given the directional phase identity, a backward crossing has enough
argument variation to account for its entire horizontal projection. -/
theorem phase_gain {T J A : E} {ρ p dx dθ : ℝ} (hρ : 0 < ρ) (ht : ρ < ‖T‖)
    (hj : ‖T - J‖ < ρ / 10) (ha : ‖J - A‖ < ρ / 10)
    (hphase : ⟪A, T⟫ = p ^ 2 * (dx + dθ)) (hx : dx < 0) :
    p ≠ 0 ∧ |dx| < dθ := by
  have h := current_tangent_pos hρ ht hj ha
  rw [hphase] at h
  refine ⟨fun hp => ?_, ?_⟩
  · simp [hp] at h
  rw [abs_of_neg hx]
  have : 0 < dx + dθ := pos_of_mul_pos_right h (sq_nonneg p)
  linarith

end Orientation

end OneWave.Stream
