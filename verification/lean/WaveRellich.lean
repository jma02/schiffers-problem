import Scattering
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv

/-!
# The zero-pattern difference and its radial moments

The radial equation after multiplying a spherical moment by the spreading
power is w'' = (c/r² - k²)w. The decaying Cauchy data at infinity force its
solution to vanish even though the coefficient has no fixed sign near the
inner radius.
-/

open Set Filter Topology Metric
open scoped RealInnerProductSpace
noncomputable section

namespace Schiffer.Wave

/-- Uniqueness from terminal data at infinity for one real radial moment.
The integrating factor bounds the inverse-square perturbation without a
growth or sign assumption on the angular constant c. -/
theorem radial_energy_zero {k c R : ℝ} (hk : 0 < k) (hR : 0 ≤ R)
    {w v : ℝ → ℝ} (dw : ∀ r > R, HasDerivAt w (v r) r)
    (dv : ∀ r > R, HasDerivAt v ((c / r^2 - k^2) * w r) r)
    (hw : Tendsto w atTop (𝓝 0)) (hv : Tendsto v atTop (𝓝 0)) :
    ∀ r > R, w r = 0 ∧ v r = 0 := by
  let A := |c| / k
  let energy (r : ℝ) := k^2 * (w r)^2 + (v r)^2
  let weight (r : ℝ) := Real.exp (-A / r)
  let g (r : ℝ) := energy r * weight r
  have derivative {r : ℝ} (hr : R < r) : HasDerivAt g
      ((2*c*w r*v r + A*energy r) / r^2 * weight r) r := by
    have hr' : r ≠ 0 := (hR.trans_lt hr).ne'
    have de := (((dw r hr).pow 2).const_mul (k^2)).add ((dv r hr).pow 2)
    have df := (((hasDerivAt_const r (-A)).div (hasDerivAt_id r) hr').exp)
    convert de.mul df using 1
    dsimp [energy, weight]
    field_simp
    ring
  have numerator (r : ℝ) : 0 ≤ 2*c*w r*v r + A*energy r := by
    dsimp [A, energy]
    rcases le_total 0 c with h | h
    · rw [abs_of_nonneg h, show 2*c*w r*v r + c/k * (k^2*w r^2 + v r^2) =
          (c/k)*(k*w r + v r)^2 by field_simp; ring]
      positivity
    · rw [abs_of_nonpos h, show 2*c*w r*v r + -c/k * (k^2*w r^2 + v r^2) =
          (-c/k)*(k*w r - v r)^2 by field_simp; ring]
      exact mul_nonneg (div_nonneg (neg_nonneg.mpr h) hk.le) (sq_nonneg _)
  have increasing : MonotoneOn g (Ioi R) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ioi R)
    · exact fun r hr => (derivative hr).continuousAt.continuousWithinAt
    · exact fun r hr => (derivative (interior_subset hr)).differentiableAt.differentiableWithinAt
    · intro r hr
      rw [(derivative (interior_subset hr)).deriv]
      exact mul_nonneg (div_nonneg (numerator r) (sq_nonneg _)) (Real.exp_pos _).le
  have ew : Tendsto energy atTop (𝓝 0) := by
    simpa [energy] using ((hw.pow 2).const_mul (k^2)).add (hv.pow 2)
  have wg : Tendsto weight atTop (𝓝 1) := by
    simpa [weight] using (Real.continuous_exp.tendsto (0 : ℝ)).comp
      (tendsto_const_nhds.div_atTop (a := -A) tendsto_id)
  have hg : Tendsto g atTop (𝓝 0) := by simpa [g] using ew.mul wg
  intro r hr
  have le : g r ≤ 0 := ge_of_tendsto hg (by
    filter_upwards [eventually_ge_atTop r] with s hs
    exact increasing hr (hr.trans_le hs) hs)
  have e : energy r ≤ 0 := le_of_not_gt (fun he => (not_lt_of_ge le) (mul_pos he (Real.exp_pos _)))
  have wterm : 0 ≤ k^2 * w r^2 := by positivity
  have z₁ : k^2 * w r^2 = 0 := by dsimp [energy] at e; nlinarith [sq_nonneg (v r)]
  have z₂ : v r^2 = 0 := by dsimp [energy] at e; nlinarith [sq_nonneg (v r)]
  exact ⟨pow_eq_zero_iff (by decide : 2 ≠ 0) |>.1 ((mul_eq_zero.mp z₁).resolve_left (pow_ne_zero _ hk.ne')),
    (pow_eq_zero_iff (by decide : 2 ≠ 0)).1 z₂⟩

/-- Remove the radial divergence term 2a/r by multiplying the angular moment
by r^a. Terminal decay is needed for both the moment and its radial derivative. -/
theorem radial_moment_zero {k a eig R : ℝ} (hk : 0 < k) (hR : 0 ≤ R) {M V : ℝ → ℝ}
    (dM : ∀ r > R, HasDerivAt M (V r) r)
    (dV : ∀ r > R, HasDerivAt V ((eig / r^2 - k^2) * M r - (2*a/r) * V r) r)
    (hM : Tendsto (fun r => r^a * M r) atTop (𝓝 0))
    (hV : Tendsto (fun r => r^a * V r) atTop (𝓝 0)) : ∀ r > R, M r = 0 := by
  let w (r : ℝ) := r^a * M r
  let v (r : ℝ) := (a/r)*w r + r^a * V r
  have power {r : ℝ} (hr : R < r) : HasDerivAt (fun t : ℝ => t^a) (a*r^a / r) r := by
    have h := Real.hasDerivAt_rpow_const (p := a) (Or.inl (hR.trans_lt hr).ne')
    simpa only [Real.rpow_sub_one (hR.trans_lt hr).ne', mul_div_assoc] using h
  have dw (r : ℝ) (hr : R < r) : HasDerivAt w (v r) r := by
    convert (power hr).mul (dM r hr) using 1
    dsimp [w,v]
    ring
  have dv (r : ℝ) (hr : R < r) :
      HasDerivAt v (((eig + a*(a-1))/r^2-k^2)*w r) r := by
    have hr' : r ≠ 0 := (hR.trans_lt hr).ne'
    have h₁ := ((hasDerivAt_const r a).div (hasDerivAt_id r) hr').mul (dw r hr)
    have h₂ := (power hr).mul (dV r hr)
    convert h₁.add h₂ using 1
    dsimp [v,w]
    field_simp
    ring
  have av : Tendsto (fun r : ℝ => a/r) atTop (𝓝 0) := tendsto_const_nhds.div_atTop tendsto_id
  have hv : Tendsto v atTop (𝓝 0) := by simpa [v,w] using (av.mul hM).add hV
  intro r hr
  have h := (radial_energy_zero hk hR dw dv hM hv r hr).1
  exact (mul_eq_zero.mp h).resolve_left (Real.rpow_pos_of_pos (hR.trans_lt hr) a).ne'

/-- The radial uniqueness test for complex fields follows by applying both
real linear coordinate maps, with the same inverse-square coefficient. -/
theorem complex_radial_moment_zero {k a eig R : ℝ} (hk : 0 < k) (hR : 0 ≤ R) {M V : ℝ → ℂ}
    (dM : ∀ r > R, HasDerivAt M (V r) r)
    (dV : ∀ r > R, HasDerivAt V ((eig / r^2 - k^2) • M r - (2*a/r) • V r) r)
    (hM : Tendsto (fun r => r^a • M r) atTop (𝓝 0))
    (hV : Tendsto (fun r => r^a • V r) atTop (𝓝 0)) : ∀ r > R, M r = 0 := by
  have projected (L : ℂ →L[ℝ] ℝ) : ∀ r > R, L (M r) = 0 := by
    apply radial_moment_zero (a := a) (eig := eig) (V := fun r => L (V r)) hk hR
    · exact fun r hr => L.hasFDerivAt.comp_hasDerivAt r (dM r hr)
    · intro r hr
      simpa only [map_sub, map_smul, smul_eq_mul] using
        L.hasFDerivAt.comp_hasDerivAt r (dV r hr)
    · simpa only [Function.comp_def, map_smul, smul_eq_mul, map_zero] using (L.continuous.tendsto 0).comp hM
    · simpa only [Function.comp_def, map_smul, smul_eq_mul, map_zero] using (L.continuous.tendsto 0).comp hV
  intro r hr
  exact Complex.ext (projected Complex.reCLM r hr) (projected Complex.imCLM r hr)

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {p : Wave E} {D J : Set E} {u v : E → ℂ}

omit [FiniteDimensional ℝ E] in
/-- The common far pattern cancels, and the oscillatory radial phase has
unit modulus at every point. -/
theorem AtInfinity.weighted_difference (hu : p.AtInfinity u) (hv : p.AtInfinity v) :
    Tendsto (fun x => spreading x • (u x - v x)) (cocompact E) (𝓝 0) := by
  apply tendsto_zero_iff_norm_tendsto_zero.2
  have h := (hu.pattern.sub hv.pattern).norm
  simp only [sub_zero, norm_zero] at h
  apply h.congr'
  filter_upwards with x
  simp only [farError, sub_sub_sub_cancel_right, ← smul_sub, ← mul_sub, scattered,
    sub_sub_sub_cancel_right, norm_smul, norm_mul]
  rw [show -((p.k * ‖x‖ : ℝ) : ℂ) = ((-(p.k * ‖x‖) : ℝ) : ℂ) by push_cast; rfl,
    Complex.norm_exp_ofReal_mul_I, one_mul]

/-- The outgoing Sommerfeld estimates also give decay of the scaled radial
derivative of the difference. Only differentiability in the far exterior is
needed to subtract these derivatives. -/
theorem weighted_radial_difference_compact (hd : IsCompact D) (hj : IsCompact J)
    (hu : p.Solves D u) (hv : p.Solves J v) :
    Tendsto (fun x => spreading x • fderiv ℝ (u - v) x (direction x)) (cocompact E) (𝓝 0) := by
  have hs := hu.far.outgoing.sub hv.far.outgoing
  have hp := (hu.far.weighted_difference hv.far).const_mul (Complex.I * p.k)
  have limit := hs.add hp
  simp only [sub_zero, mul_zero, add_zero] at limit
  apply limit.congr'
  filter_upwards [hd.compl_mem_cocompact, hj.compl_mem_cocompact] with x hx hy
  have plane_diff : DifferentiableAt ℝ p.plane x := by
    change DifferentiableAt ℝ (fun y => Complex.exp (Complex.ofRealCLM (p.k * inner ℝ y p.d) * Complex.I)) x
    exact Complex.differentiableAt_exp.comp x ((Complex.ofRealCLM.differentiableAt.comp x
      ((differentiableAt_id.inner ℝ (differentiableAt_const p.d)).const_mul p.k)).mul_const _)
  have un := (hu.analytic x hx).differentiableAt
  have vn := (hv.analytic x hy).differentiableAt
  have fu : fderiv ℝ (p.scattered u) x = _ := fderiv_fun_sub un plane_diff
  have fv : fderiv ℝ (p.scattered v) x = _ := fderiv_fun_sub vn plane_diff
  simp only [sommerfeld, fu, fv, fderiv_sub un vn, ContinuousLinearMap.sub_apply, scattered, Complex.real_smul]
  ring

/-- Specialization to solids in the original scattering class. -/
theorem weighted_radial_difference (hd : Solid D) (hj : Solid J)
    (hu : p.Solves D u) (hv : p.Solves J v) :
    Tendsto (fun x => spreading x • fderiv ℝ (u - v) x (direction x)) (cocompact E) (𝓝 0) :=
  weighted_radial_difference_compact hd.compact hj.compact hu hv

end Schiffer.Wave
