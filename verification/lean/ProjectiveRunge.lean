import ProjectiveInclusion
import ProjectiveDual
import ProjectiveDetour
import ProjectivePotential

/-!
# Approximation in a ball with small incident field on a second set

For the physical application the restriction R D sends a Herglotz
density to the incident field and its gradient inside D. A functional
on these data applied to the outgoing fundamental solution yields an
exterior potential. Its far field is the angular representative of the
induced functional on the densities, reflected in direction and with
the fundamental solution's normalization.
-/

open Set Metric
noncomputable section
namespace Schiffer.Projective
variable {H Y : Type*} [NormedAddCommGroup H] [NormedSpace ℂ H]
  [NormedAddCommGroup Y] [NormedSpace ℂ Y]

/-- A common representation of the dual observations. The pattern need
only be chosen on smooth dual observations. No continuity of a point
evaluation functional on all of L² is assumed. -/
structure Probes (k : ℝ) (R : Set ℂ → H →L[ℂ] Y)
    (tr : (H →L[ℂ] ℂ) → ℂ → ℂ) : Prop where
  positive : 0 < k
  zero : ∀ p, EqOn (tr p) 0 (sphere (0:ℂ) 1) → p = 0
  disk : ∀ x r, 0 < r → ∀ L : Y →L[ℂ] ℂ, ∃ u,
    Potential k (closedBall x r) u (tr (L.comp (R (ball x r))))
  rank : ∀ x r, 0 < r → ¬ FiniteDimensional ℂ (LinearMap.range (R (ball x r)).toLinearMap)

variable {k : ℝ} {R : Set ℂ → H →L[ℂ] Y} {tr : (H →L[ℂ] ℂ) → ℂ → ℂ} {D : Set ℂ}

structure Restriction (k : ℝ) (R : Set ℂ → H →L[ℂ] Y)
    (tr : (H →L[ℂ] ℂ) → ℂ → ℂ) (D : Set ℂ) : Prop where
  restrict : ∀ V ⊆ D, ∀ g, ‖R V g‖ ≤ ‖R D g‖
  source : ∀ L : Y →L[ℂ] ℂ, ∃ u, Potential k (closure D) u (tr (L.comp (R D)))

/-- Approximation follows from the single-set potential representation,
with no assumption about the range of observations on two sets. -/
theorem Probes.volume (p : Probes k R tr) (d : OpenObstacle D)
    (obs : Restriction k R tr D) : VolumeData R D := by
  refine ⟨obs.restrict,?_⟩
  intro x r hr apart
  refine ⟨_,p.rank x r hr,closure_pair_of_dual_ranges _ _ ?_⟩
  intro L M eq
  obtain ⟨v,hv⟩ := p.disk x r hr L
  obtain ⟨u,hu⟩ := obs.source M
  rw [← eq] at hu
  exact p.zero _ (hu.disjoint_zero hv p.positive d.solid.compact (isCompact_closedBall _ _)
    (remove_disk d.solid.compact d.exterior.2 hr apart) apart)

end Schiffer.Projective
