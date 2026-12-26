import OneWaveReturn

/-!
# Simultaneous implicit equations with linear feedback

A finite family of copies of a submersive equation admits a common radius for
perturbing its background and introducing an operator that couples the copies.
-/

namespace OneWave.Many

open Set Filter Topology
open ContinuousLinearMap

variable {X P Y : Type*}
  [NormedAddCommGroup X] [NormedSpace ℝ X] [CompleteSpace X]
  [NormedAddCommGroup P] [NormedSpace ℝ P] [CompleteSpace P]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y] [CompleteSpace Y]

/-- Every sufficiently small joint return permits a simultaneous solution whose
coefficient and incident field at each site lie in the prescribed neighborhood. -/
theorem many_feedback (q : ℕ) {F : X × P → Y} {dF : X × P →L[ℝ] Y} {c : X} {p : P}
    (hf : HasStrictFDerivAt F dF (c, p)) (hz : F (c, p) = 0)
    (hs : ∀ y, ∃ x, dF (x, 0) = y) {U : Set (X × P)} (hU : U ∈ 𝓝 (c, p)) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ (b : Fin q → P) (T : (Fin q → X) →L[ℝ] (Fin q → P)),
      ‖b - (fun _ => p)‖ < δ → ‖T‖ < δ → ∃ x : Fin q → X,
        ∀ i, (x i, b i + T x i) ∈ U ∧ F (x i, b i + T x i) = 0 := by
  let r : (Fin q → X) × (Fin q → P) := (fun _ => c, fun _ => p)
  let coord (i : Fin q) : (Fin q → X) × (Fin q → P) →L[ℝ] X × P :=
    ((proj i).comp (fst ℝ _ _)).prod ((proj i).comp (snd ℝ _ _))
  let G (z : (Fin q → X) × (Fin q → P)) := fun i => F (coord i z)
  let L := pi fun i => dF.comp (coord i)
  have hG : HasStrictFDerivAt G L r :=
    hasStrictFDerivAt_pi.mpr fun i => hf.comp r (coord i).hasStrictFDerivAt
  have hzero : G r = 0 := funext fun _ => hz
  have hsurj : ∀ y : Fin q → Y, ∃ x : Fin q → X, L (x, 0) = y := by
    intro y
    choose x hx using fun i => hs (y i)
    exact ⟨x, funext hx⟩
  let W := {z : (Fin q → X) × (Fin q → P) | ∀ i, coord i z ∈ U}
  have hW : W ∈ 𝓝 r := eventually_all.mpr fun i => (coord i).continuous.continuousAt hU
  have h := Return.solve_with_return hG hzero hsurj hW
  obtain ⟨δ, hδ, hball⟩ := Metric.eventually_nhds_iff.mp h
  refine ⟨δ, hδ, fun b T hb hT => ?_⟩
  have hnear : dist (b, T) (r.2, 0) < δ := by
    rw [Prod.dist_eq, max_lt_iff, dist_eq_norm, dist_zero_right]
    exact ⟨hb, hT⟩
  obtain ⟨x, hx, hroot⟩ := hball hnear
  exact ⟨x, fun i => ⟨hx i, congrFun hroot i⟩⟩

end OneWave.Many
