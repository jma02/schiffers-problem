import Mathlib.Analysis.SpecialFunctions.Trigonometric.Sinc
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! # Wall exits and a common outward Taylor expansion

The radial parameter can be rescaled, so directions here need only have
positive first coordinate. The proof works in every positive finite dimension.
-/

open Filter Topology
open scoped BigOperators

namespace Schiffer.Gain

/-- On one outward ray, the wall identity determines the constant and linear
terms and the limit of the offset divided by the exit radius. The coefficient
`q` already includes the Taylor factor one half. -/
theorem exit_coefficients {r δ : ℕ → ℝ} {A L q ω : ℝ}
    (hω : 0 < ω) (hr : ∀ j, 0 < r j)
    (hr0 : Tendsto r atTop (𝓝 0)) (hδ0 : Tendsto δ atTop (𝓝 0))
    (hjet : Tendsto (fun j => (δ j * Real.sin (ω * r j) - A - r j * L) / r j ^ 2)
      atTop (𝓝 q)) :
    A = 0 ∧ L = 0 ∧ Tendsto (fun j => δ j / r j) atTop (𝓝 (q / ω)) := by
  let s (j : ℕ) := ω * Real.sinc (ω * r j)
  have hphase : Tendsto (fun j => ω * r j) atTop (𝓝 0) := by
    simpa using hr0.const_mul ω
  have hs : Tendsto s atTop (𝓝 ω) := by
    simpa [s, Function.comp_def] using
      (Real.continuous_sinc.continuousAt.tendsto.comp hphase).const_mul ω
  have hsin (j : ℕ) : r j * s j = Real.sin (ω * r j) := by
    dsimp [s]
    rw [Real.sinc_of_ne_zero (mul_ne_zero hω.ne' (hr j).ne')]
    field_simp [(hr j).ne', hω.ne']
  let f (j : ℕ) := (δ j * Real.sin (ω * r j) - A - r j * L) / r j ^ 2
  have hf : Tendsto f atTop (𝓝 q) := hjet
  have heq (j : ℕ) : r j ^ 2 * f j = δ j * (r j * s j) - A - r j * L := by
    rw [hsin]
    dsimp [f]
    field_simp [(hr j).ne']
  have hconstant : Tendsto (fun j => δ j * (r j * s j) - r j * L - r j ^ 2 * f j)
      atTop (𝓝 0) := by
    simpa using ((hδ0.mul (hr0.mul hs)).sub (hr0.mul_const L)).sub ((hr0.pow 2).mul hf)
  have hA : A = 0 := tendsto_nhds_unique tendsto_const_nhds
    (hconstant.congr (fun j => by linarith [heq j] : ∀ j, _ = A))
  have hlinear : Tendsto (fun j => δ j * s j - r j * f j) atTop (𝓝 0) := by
    simpa using (hδ0.mul hs).sub (hr0.mul hf)
  have hL : L = 0 := by
    apply tendsto_nhds_unique tendsto_const_nhds (hlinear.congr _)
    intro j
    apply mul_left_cancel₀ (hr j).ne'
    linear_combination -(heq j) + hA
  refine ⟨hA, hL, (hf.div hs hω.ne').congr' ?_⟩
  filter_upwards [hs.eventually_ne hω.ne'] with j hsj
  apply (div_eq_div_iff hsj (hr j).ne').2
  apply mul_left_cancel₀ (hr j).ne'
  linear_combination (heq j) - hA - r j * hL

/-- The `i`-th coordinate unit vector. Coordinate zero is the outward axis. -/
def coordinateRay {n : ℕ} (i : Fin (n + 1)) : Fin (n + 1) → ℝ := Pi.single i 1

/-- A common outward expansion and the Helmholtz trace identity are
incompatible with positive shrinking wall offsets and a positive linear
axial lower bound. Here `Q e` is the second directional derivative and `L e`
is the first. Continuity and the diagonal trace identity are the only
properties of the Hessian needed for this implication. -/
theorem outward_wall_contradiction {n : ℕ} {k A c : ℝ}
    {I L Q : (Fin (n + 1) → ℝ) → ℝ} {δ : ℕ → ℝ}
    {r : (Fin (n + 1) → ℝ) → ℕ → ℝ}
    (hk : 0 < k) (hc : 0 < c) (hQ : Continuous Q)
    (trace : ∑ i, Q (coordinateRay i) = -(k ^ 2) * A)
    (hδ : ∀ᶠ j in atTop, 0 < δ j) (hδ0 : Tendsto δ atTop (𝓝 0))
    (hr : ∀ e, 0 < e 0 → ∀ j, 0 < r e j)
    (hr0 : ∀ e, 0 < e 0 → Tendsto (r e) atTop (𝓝 0))
    (jet : ∀ e, 0 < e 0 → Tendsto
      (fun t : ℝ => (I (t • e) - A - t * L e) / t ^ 2) (𝓝[>] 0) (𝓝 (Q e / 2)))
    (wall : ∀ e, 0 < e 0 → ∀ j,
      I (r e j • e) = δ j * Real.sin (k * e 0 * r e j))
    (lower : ∀ᶠ j in atTop, c * r (coordinateRay 0) j ≤ δ j) : False := by
  let axis : Fin (n + 1) → ℝ := coordinateRay 0
  have ha : axis 0 = 1 := by simp [axis, coordinateRay]
  have ha_pos : 0 < axis 0 := by rw [ha]; exact zero_lt_one
  have coeff (e : Fin (n + 1) → ℝ) (he : 0 < e 0) :
      A = 0 ∧ L e = 0 ∧ Tendsto (fun j => δ j / r e j) atTop (𝓝 (Q e / 2 / (k * e 0))) := by
    apply exit_coefficients (mul_pos hk he) (hr e he) (hr0 e he) hδ0
    have hright : Tendsto (r e) atTop (𝓝[>] 0) :=
      tendsto_nhdsWithin_iff.mpr ⟨hr0 e he, Eventually.of_forall (hr e he)⟩
    simpa only [Function.comp_def, wall e he] using (jet e he).comp hright
  have hpos (e : Fin (n + 1) → ℝ) (he : 0 < e 0) : 0 ≤ Q e := by
    have hlim := (coeff e he).2.2
    have hquot : 0 ≤ Q e / 2 / (k * e 0) := ge_of_tendsto hlim
      (hδ.mono (fun j hj => (div_pos hj (hr e he j)).le))
    have hhalf := (le_div_iff₀ (mul_pos hk he)).mp hquot
    linarith
  have hdiag (i : Fin (n + 1)) : 0 ≤ Q (coordinateRay i) := by
    have hcoord : 0 ≤ (coordinateRay i : Fin (n + 1) → ℝ) 0 := by
      simp only [coordinateRay, Pi.single_apply]
      split <;> norm_num
    let e : Fin (n + 1) → ℝ := coordinateRay i
    have hlim : Tendsto (fun j => e + r axis j • axis) atTop (𝓝 e) := by
      simpa using (tendsto_const_nhds (x := e)).add ((hr0 axis ha_pos).smul_const axis)
    apply ge_of_tendsto' (hQ.continuousAt.tendsto.comp hlim)
    intro j
    apply hpos
    change 0 < coordinateRay i 0 + r axis j * axis 0
    rw [ha, mul_one]
    exact add_pos_of_nonneg_of_pos hcoord (hr axis ha_pos j)
  have hsum : ∑ i, Q (coordinateRay i) = 0 := by
    simpa [(coeff axis ha_pos).1] using trace
  have hz : Q axis = 0 :=
    (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => hdiag i)).mp hsum 0 (by simp)
  have hlim : Tendsto (fun j => δ j / r axis j) atTop (𝓝 0) := by
    simpa [hz] using (coeff axis ha_pos).2.2
  have : c ≤ 0 := ge_of_tendsto hlim (lower.mono fun j hj => (le_div_iff₀ (hr axis ha_pos j)).2 hj)
  exact hc.not_ge this

end Schiffer.Gain
