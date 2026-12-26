import OneWaveChamberOrder

/-! # Exact chamber counts for independent fillings

When preconnected sets of nonzero fluid points cover the material still
available to fill, each unfilled site can account for at most one lost
chamber. The interval rank bound gives the reverse inequality.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.Wave

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- The chambers at each Boolean choice consist, in count, of the chambers
at the full obstacle and one additional chamber per unfilled site. -/
theorem boolean_chamber_exact {q : ℕ} {p : Wave E} (hn : 2 ≤ Module.finrank ℝ E)
    (U : Set (Fin q) ↪o Set E) (u : E → ℂ) (obs : ∀ t, OpenObstacle (U t))
    (field : ∀ t, p.ClassicalField (closure (U t)) u) (H : Fin q → Set E)
    (conn : ∀ i, IsPreconnected (H i)) (nz : ∀ i x, x ∈ H i → u x ≠ 0)
    (fluid : ∀ t i, i ∉ t → H i ⊆ (closure (U t))ᶜ)
    (cover : ∀ t, U univ \ closure (U t) ⊆ ⋃ i ∈ tᶜ, H i) (t : Set (Fin q)) :
    (boundedChambers (closure (U t)) u).ncard =
      q - t.ncard + (boundedChambers (closure (U univ)) u).ncard := by
  let C (s : Set (Fin q)) := boundedChambers (closure (U s)) u
  let nonzero := {x | (closure (U t))ᶜ.indicator u x ≠ 0}
  let site (i : Fin q) := connectedComponentIn nonzero (Classical.epsilon (· ∈ H i))
  have sub : U t ⊆ U univ := U.monotone (subset_univ t)
  have lost : C t \ C univ ⊆ site '' tᶜ := by
    intro B hB
    change B ∈ boundedChambers (closure (U t)) u \ boundedChambers (closure (U univ)) u at hB
    rw [(field t).boundedChambers_diff hn (obs t) (obs univ) sub (field univ)] at hB
    obtain ⟨⟨x, hx, rfl⟩, gap⟩ := hB
    obtain ⟨i, hi, hxi⟩ := mem_iUnion₂.mp (cover t (gap (mem_connectedComponentIn hx)))
    have all : H i ⊆ nonzero := by
      intro z hz
      change (closure (U t))ᶜ.indicator u z ≠ 0
      rw [indicator_of_mem (fluid t i hi hz)]
      exact nz i z hz
    have point : Classical.epsilon (· ∈ H i) ∈ H i := Classical.epsilon_spec ⟨x, hxi⟩
    exact ⟨i, hi, (connectedComponentIn_eq ((conn i).subset_connectedComponentIn hxi all point)).symm⟩
  have upper : (C t \ C univ).ncard ≤ tᶜ.ncard :=
    (ncard_le_ncard lost (tᶜ.toFinite.image site)).trans (ncard_image_le tᶜ.toFinite)
  have count := ncard_diff_add_ncard_of_subset
    ((field t).boundedChambers_subset hn (obs t) (obs univ) sub (field univ))
    ((field t).boundedChambers_finite hn (obs t))
  change (C t \ C univ).ncard + (C univ).ncard = (C t).ncard at count
  have sites := ncard_add_ncard_compl t
  have lower := boolean_chamber_rank hn U (fun _ => u) obs field (subset_univ t)
  simp only [ncard_univ, Nat.card_fin] at sites lower
  change q - t.ncard + (C univ).ncard ≤ (C t).ncard at lower
  change (C t).ncard = q - t.ncard + (C univ).ncard
  omega

end Schiffer.Wave
