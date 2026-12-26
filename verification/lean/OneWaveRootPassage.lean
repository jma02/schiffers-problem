import OneWaveConsecutive
import Mathlib.Analysis.Calculus.LocalExtr.Rolle

/-! # Positive limits of the order-one reference zeros

A single zero passes to the limit by continuity in the radius and quadrature
coefficient. Two distinct zeros cannot merge at a positive radius, because
Rolle's theorem would produce a double zero of the limiting profile.
-/

open Set Filter Topology Real
noncomputable section

namespace OneWave.Reference
open Hankel

variable {ι : Type*} {l : Filter ι} {β r : ι → ℝ} {β₀ r₀ : ℝ}

private theorem tendsto_profile {H : ℝ → ℂ} (hc : ContinuousAt H r₀)
    (hβ : Tendsto β l (𝓝 β₀)) (hr : Tendsto r l (𝓝 r₀)) :
    Tendsto (fun i => profile H (β i) (r i)) l (𝓝 (profile H β₀ r₀)) := by
  have h := hc.tendsto.comp hr
  exact ((Complex.continuous_re.tendsto _).comp h).add
    (hβ.mul ((Complex.continuous_im.tendsto _).comp h))

/-- Any positive limit of a sequence or filtered family of zeros is a zero
of the limiting profile, with no assumption on subsequent zeros. -/
theorem profile_zero_of_tendsto [NeBot l] (hβ : Tendsto β l (𝓝 β₀))
    (hr : Tendsto r l (𝓝 r₀)) (pos : 0 < r₀)
    (zeros : ∀ᶠ i in l, profile (realH 1) (β i) (r i) = 0) :
    profile (realH 1) β₀ r₀ = 0 :=
  tendsto_nhds_unique_of_eventuallyEq
    (tendsto_profile (real_analytic 1 pos).continuousAt hβ hr) tendsto_const_nhds zeros

/-- Ordered zeros have strictly ordered finite limits if the first limit is
positive. Both the radii and the quadrature coefficient may vary. -/
theorem profile_roots_of_tendsto [NeBot l] {b c : ι → ℝ} {b₀ c₀ : ℝ}
    (hβ : Tendsto β l (𝓝 β₀)) (hb : Tendsto b l (𝓝 b₀)) (hc : Tendsto c l (𝓝 c₀))
    (pos : 0 < b₀) (ordered : ∀ᶠ i in l, b i < c i)
    (zb : ∀ᶠ i in l, profile (realH 1) (β i) (b i) = 0)
    (zc : ∀ᶠ i in l, profile (realH 1) (β i) (c i) = 0) :
    profile (realH 1) β₀ b₀ = 0 ∧ profile (realH 1) β₀ c₀ = 0 ∧ b₀ < c₀ := by
  have le := le_of_tendsto_of_tendsto hb hc (ordered.mono fun _ hi => hi.le)
  have z := profile_zero_of_tendsto hβ hb pos zb
  refine ⟨z,profile_zero_of_tendsto hβ hc (pos.trans_le le) zc,le.lt_of_ne ?_⟩
  rintro rfl
  let ξ (i : ι) := Classical.epsilon fun t =>
    t ∈ Ioo (b i) (c i) ∧ deriv (profile (realH 1) (β i)) t = 0
  have rolle : ∀ᶠ i in l, ξ i ∈ Ioo (b i) (c i) ∧
      deriv (profile (realH 1) (β i)) (ξ i) = 0 := by
    filter_upwards [hb.eventually_const_lt pos,ordered,zb,zc] with i hpos hbc hzb hzc
    apply Classical.epsilon_spec (p:=fun t => t ∈ Ioo (b i) (c i) ∧
      deriv (profile (realH 1) (β i)) t = 0)
    exact exists_deriv_eq_zero hbc
      (fun x hx => (profile_analytic (real_analytic 1 (hpos.trans_le hx.1)) (β i)).continuousAt.continuousWithinAt)
      (hzb.trans hzc.symm)
  have limit : Tendsto ξ l (𝓝 b₀) := hb.squeeze' hc
    (rolle.mono fun _ hi => hi.1.1.le) (rolle.mono fun _ hi => hi.1.2.le)
  have z' : profile (deriv (realH 1)) β₀ b₀ = 0 := by
    apply tendsto_nhds_unique_of_eventuallyEq
      (tendsto_profile (real_analytic 1 pos).deriv.continuousAt hβ limit) tendsto_const_nhds
    filter_upwards [limit.eventually_const_lt pos,rolle] with i hi hz
    rw [← profile_deriv (fun _ h => real_analytic 1 h) hi]
    exact hz.2
  exact simple_of_wronskian (H:=realH 1) (fun _ h => real_analytic 1 h) pos (order_one_flux _ pos) z
    ((profile_deriv (fun _ h => real_analytic 1 h) pos β₀).trans z')

/-- The quadrature coefficient selected by forcing the inner radius to be a
zero tends to zero as that radius tends to zero through positive values. -/
theorem inner_coefficient_tendsto_zero :
    Tendsto (fun a : ℝ => -(realH 1 a).re / (realH 1 a).im) (𝓝[>] 0) (𝓝 0) := by
  have num : Tendsto (fun t : ℝ => t * (realH 1 t).re) (𝓝[>] 0) (𝓝 0) := by
    simpa [Function.comp_def,realH,H,Complex.div_ofReal_re,Complex.mul_re] using
      ((Complex.continuous_re.tendsto _).comp one_near_limit)
  have quot := num.neg.div order_one_limit (show -(2:ℝ)/π ≠ 0 by positivity)
  rw [neg_zero,zero_div] at quot
  apply quot.congr'
  filter_upwards [self_mem_nhdsWithin] with t (ht : 0 < t)
  change -(t * (realH 1 t).re) / (t * (realH 1 t).im) = _
  rw [neg_mul_eq_mul_neg, mul_div_mul_left _ _ ht.ne']

end OneWave.Reference
