import WaveOutgoing
import WavePlane
import WaveRellichIntegrals
import WaveRellichConclusion

/-!
# Free space from the Sommerfeld condition alone

The regularity at zero and the radiation condition at infinity supply the
two ends of each radial equation. Angular moments are taken with their
raw measure, with no normalizing factor at the center.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

namespace Rellich

variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

private def velocity {l : ℕ} (a : Fin l → E) (u : E → ℂ) (r : ℝ) :=
  ∫ ω : sphere (0:E) 1, (∏ j, ⟪a j,(ω:E)⟫_ℝ) •
    fderiv ℝ u (r • (ω:E)) (ω:E) ∂μ.toSphere

/-- Integrate the outgoing residual on each sphere. All directions share
one error estimate, since the limit is taken on the cocompact filter. -/
private theorem outgoing_moment {u : E → ℂ} {k : ℝ} {l : ℕ} (a : Fin l → E)
    (hu : ContDiff ℝ 1 u)
    (hs : Tendsto (fun x => Wave.spreading x • (fderiv ℝ u x (Wave.direction x) -
      Complex.I * k * u x)) (cocompact E) (𝓝 0)) :
    Tendsto (fun r : ℝ => r^(((Module.finrank ℝ E:ℝ)-1)/2) •
      (velocity μ a u r - Complex.I * k * moment μ a u r)) atTop (𝓝 0) := by
  let w (ω : sphere (0:E) 1) := ∏ j, ⟪a j,(ω:E)⟫_ℝ
  have hw : Continuous w := by unfold w; fun_prop
  apply (weighted_angular_limit μ.toSphere w hw hs).congr'
  filter_upwards [eventually_gt_atTop (0:ℝ)] with r hr
  have hx : Continuous (fun ω : sphere (0:E) 1 => r • (ω:E)) :=
    continuous_const.smul continuous_subtype_val
  have hi := (hw.smul (((hu.continuous_fderiv le_rfl).comp hx).clm_apply
    continuous_subtype_val)).integrable_of_hasCompactSupport (μ := μ.toSphere) (.of_compactSpace _)
  have hj := ((hw.smul (hu.continuous.comp hx)).integrable_of_hasCompactSupport
    (μ := μ.toSphere) (.of_compactSpace _)).const_mul (Complex.I * k)
  simp only [w,Function.comp_apply] at hi hj
  unfold velocity moment
  rw [← integral_const_mul, ← integral_sub hi hj]
  congr 1
  apply integral_congr_ae
  filter_upwards with ω
  have e : Wave.direction (r • (ω : E)) = (ω:E) := by
    simp [Wave.direction, norm_smul, Real.norm_eq_abs, abs_of_pos hr,
      mem_sphere_zero_iff_norm.mp ω.property, smul_smul, hr.ne']
  simp only [e, smul_sub, mul_smul_comm, w]

include μ in
/-- Uniqueness for a C³ Helmholtz field on the entire space satisfying
the outgoing condition. No far-field or separate decay estimate is used. -/
theorem outgoing_entire_zero (hn : 2 ≤ Module.finrank ℝ E) {k : ℝ} (hk : 0 < k)
    {u : E → ℂ} (hu : ContDiff ℝ 3 u) (hpde : ∀ x, laplacian u x = -(k^2) • u x)
    (hs : Tendsto (fun x => Wave.spreading x • (fderiv ℝ u x (Wave.direction x) -
      Complex.I * k * u x)) (cocompact E) (𝓝 0)) : u = 0 := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  let d := ((Module.finrank ℝ E : ℝ) - 1) / 2
  have hd : 0 < d := by
    have ht : (2:ℝ) ≤ (Module.finrank ℝ E:ℝ) := by exact_mod_cast hn
    unfold d
    linarith
  have h₁ : ContDiff ℝ 1 u := hu.of_le (by decide)
  have all (l : ℕ) : ∀ a : Fin l → E, ∀ r > 0, moment μ a u r = 0 := by
    induction l using Nat.strong_induction_on with
    | h l ih =>
      intro a
      let M := moment μ a u
      let V := velocity μ a u
      have hreg := moment_contDiffOn_two μ a (le_refl (0:ℝ)) hu.contDiffOn
      have dv (r : ℝ) (hr : 0 < r) : HasDerivAt M (V r) r :=
        moment_derivative μ a (le_refl (0:ℝ)) h₁.contDiffOn hr
      have deq (r : ℝ) (hr : 0 < r) : deriv M =ᶠ[𝓝 r] V := by
        filter_upwards [lt_mem_nhds hr] with t ht using (dv t ht).deriv
      have hc := moment_regular_at_origin μ a h₁
      have hlim := outgoing_moment μ a h₁ hs
      refine Wave.regular_outgoing_moment_zero
        (eig := (l:ℝ)*(l+(Module.finrank ℝ E:ℝ)-2)) hk hd
        hc.1.continuousAt hc.2.continuousAt dv ?_ hlim
      intro r hr
      have hhalf := half_pos hr
      have he := moment_ode μ hn hhalf a hu.continuous hu.contDiffOn
        (fun x _ => hpde x) (fun m hm b t ht => ih m hm b t (hhalf.trans ht))
        r (half_lt_self hr)
      have hv := (momentODE_derivative hreg hr he).congr_of_eventuallyEq (deq r hr).symm
      rw [show deriv (moment μ a u) r = V r from (dv r hr).deriv] at hv
      exact hv
  haveI := toSphere_open_pos μ
  have hz : EqOn u 0 ({0}ᶜ : Set E) := by
    intro x hx
    have hn' := norm_pos_iff.mpr (show x ≠ 0 from hx)
    let ω : sphere (0:E) 1 := ⟨Wave.direction x, mem_sphere_zero_iff_norm.mpr (by
      simp [Wave.direction, norm_smul, hn'.ne'])⟩
    have z := zero_of_moments μ.toSphere (f := fun v : sphere (0:E) 1 => u (‖x‖ • (v:E)))
      (hu.continuous.comp (continuous_const.smul continuous_subtype_val)) (fun l a => all l a _ hn')
    simpa [ω, Wave.direction, smul_smul, hn'.ne'] using congrFun z ω
  funext x
  apply hz.closure hu.continuous continuous_zero
  rw [closure_compl,interior_singleton,compl_empty]
  trivial

end Rellich

namespace Wave
/-- Empty space produces the incident plane wave for every positive wave
number in dimension at least two. -/
theorem freeSpace (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) : p.FreeSpace := by
  letI : MeasurableSpace E := borel E
  letI : BorelSpace E := ⟨rfl⟩
  intro u h
  have hc : ContDiff ℝ 3 (p.scattered u) :=
    contDiff_iff_contDiffAt.mpr fun _ => (h.analytic_scattered (by simp)).contDiffAt
  have hz := Rellich.outgoing_entire_zero Measure.addHaar hn p.positive hc
    (fun _ => h.scattered_pde (by simp)) h.far.outgoing
  exact sub_eq_zero.mp hz

end Wave
end Schiffer
