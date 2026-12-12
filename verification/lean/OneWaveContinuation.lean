import OneWaveGraph
import OneWaveWienerProjection

/-!
# Continuations on the two reference circles

The scalar argument s denotes r²/j² − 1. On an actual point z of a wall
this is a real number. The continuation is allowed to use complex s in
a small disk. The hypotheses below involve only the fixed reference
radius and the angular expansion of the field, before solving for a graph.
-/

open Set Filter Topology Metric
open scoped Classical NNReal
noncomputable section

namespace OneWave.Graph
open Wiener Derivative

variable {P : Type} [NormedAddCommGroup P] [NormedSpace ℝ P]

def displacement (j : ℝ) (z : ℂ) : ℂ := ((‖z‖^2 / j^2 - 1 : ℝ) : ℂ)

structure Continuation (r : Radii) (j : ℝ) (H : ℕ → ℝ → ℂ)
    (u : Coefficients × P → ℂ → ℂ) (v₀ : Coefficients × P) where
  realPart : ℂ → Coefficients × P →L[ℝ] A r
  imagPart : ℂ → Coefficients × P →L[ℝ] A r
  realFamily : ScalarFamily realPart
  imagFamily : ScalarFamily imagPart
  realZero : realPart 0 v₀ = 0
  imagZero : imagPart 0 v₀ = 0
  simple : ∃ c : ℝ, c ≠ 0 ∧ HasDerivAt (fun t : ℝ => realPart t v₀) (c • (1:A r)) 0
  flat : HasDerivAt (fun t : ℝ => imagPart t v₀) 0 0
  physical : ∃ δ > 0, ∀ z : ℂ, ∀ hz : r.inner ≤ ‖z‖ ∧ ‖z‖ ≤ r.outer,
    ‖displacement j z‖ < δ → ∀ v,
      eval r z hz (realPart (displacement j z) v) = ((u v z / z).re : ℂ) ∧
      eval r z hz (imagPart (displacement j z) v) = ((u v z / z).im : ℂ)
  coeff_zero : ∀ (C : Coefficients) (t : ℤ),
    coeff r (imagPart 0 (C,0)) t = traceCoefficient H r.inner j C t

end OneWave.Graph
