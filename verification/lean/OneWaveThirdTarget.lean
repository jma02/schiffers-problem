import OneWaveManyTarget
import OneWaveThirdIncident

/-! # Replication and variation of the perturbed reference illumination -/

open Set Filter Topology Metric MeasureTheory Real AddCircle
noncomputable section

namespace OneWave.Many
open DiskGeometry Observation

private theorem mixed_mean (a β t : ℝ) (z : ℂ) :
    herglotzMean a (fun u => Density.modeOne β u + t • Density.modeThree u) z =
      herglotzMean a (Density.modeOne β) z + t • Reference.thirdMode z := by
  rw [← Reference.third_herglotz a]
  have hp : Continuous (fun u => incidentPhase u z) := by unfold incidentPhase; fun_prop
  have h₁ := ((Reference.mode_continuous β).mul hp).integrableOn_Icc (μ:=volume) (a:=a) (b:=a+2*π)
  have h₃ := (Density.modeThree_continuous.mul hp).integrableOn_Icc (μ:=volume) (a:=a) (b:=a+2*π)
  simp only [herglotzMean,add_mul,smul_mul_assoc,setAverage_eq]
  have hscaled : IntegrableOn (fun u => t • (Density.modeThree u * incidentPhase u z))
      (Icc a (a+2*π)) volume := h₃.smul t
  rw [integral_add h₁ hscaled,integral_smul,smul_add,smul_comm]

/-- One density simultaneously replicates the perturbed reference input on
arbitrarily many separated disks, for every real third-mode amplitude. -/
theorem third_target_replicable (q : ℕ) (a β t : ℝ) {L : ℝ} (hL : 0 < L) :
    ∀ sep : ℝ, ∀ ε > 0, ∃ (s : Fin q → ℂ) (B : ℝ) (density : ℝ → ℂ),
      0 < B ∧ (∀ i, ‖s i‖ + L < B) ∧ (∀ i j, i ≠ j → sep < dist (s i) (s j)) ∧
      Continuous density ∧ ∀ i z, z ∈ closedBall (0:ℂ) L →
        ‖Regular.value (⨍ u in Icc a (a+2*π), density u • plane B 0 u) (s i + z) -
          Regular.value (Reference.target (plane L 0) β a + t • thirdIncident L 0 a) z‖ ≤ ε := by
  intro sep ε hε
  apply many_target_of_decay q a hL (fun u => Density.modeOne β u + t • Density.modeThree u)
    ((Reference.mode_continuous β).add (continuous_const.smul Density.modeThree_continuous)) _ _ _ sep hε
  · intro z hz
    rw [mixed_mean]
    let A := (Regular.eval L z).restrictScalars ℝ
    change A (_ + t • _) = _
    rw [map_add,map_smul]
    change Regular.value (Reference.target (plane L 0) β a) z +
      t • Regular.value (thirdIncident L 0 a) z = _
    rw [thirdIncident_value L 0 a hz,zero_add]
    exact congrArg (· + _) (average_value a _ (Reference.mode_continuous β) hz)
  · intro δ hδ
    let d := δ / (1+‖t‖)
    have hp : 0 < 1+‖t‖ := by positivity
    have hd : 0 < d := div_pos hδ hp
    obtain ⟨A,hA⟩ := modeOne_decay β a hd
    obtain ⟨B,hB⟩ := Reference.thirdMode_decay hd
    refine ⟨max A B,fun z hz => ?_⟩
    rw [mixed_mean]
    calc
      _ ≤ ‖herglotzMean a (Density.modeOne β) z‖ + ‖t • Reference.thirdMode z‖ := norm_add_le ..
      _ ≤ d + ‖t‖ * d := by
        rw [norm_smul]
        exact add_le_add (hA z ((le_max_left ..).trans_lt hz))
          (mul_le_mul_of_nonneg_left (hB z ((le_max_right ..).trans_lt hz)) (norm_nonneg _))
      _ = δ := by rw [← one_add_mul]; exact mul_div_cancel₀ _ hp.ne'

end OneWave.Many

namespace OneWave.Observation
open Derivative
attribute [local instance] Regular.period_positive

/-- Along a differentiable coefficient refit, the incident direction is the
third mode and the outgoing direction is the derivative of the fitted coefficients. -/
theorem hasDerivAt_refitted_thirdIncident {L : ℝ} (a : ℝ) (p : Regular L)
    {f : Regular L → Coefficients} (hf : DifferentiableAt ℝ f p) :
    HasDerivAt (fun t : ℝ => (f (p+t • thirdIncident L 0 a), p+t • thirdIncident L 0 a))
      ((fderiv ℝ f p) (thirdIncident L 0 a),thirdIncident L 0 a) 0 := by
  have hp : HasDerivAt (fun t : ℝ => p+t • thirdIncident L 0 a) (thirdIncident L 0 a) 0 := by
    simpa using ((hasDerivAt_id (0:ℝ)).smul_const (thirdIncident L 0 a)).const_add p
  have hd := (show HasFDerivAt f (fderiv ℝ f p) (p+(0:ℝ) • thirdIncident L 0 a) by
    simpa using hf.hasFDerivAt).comp_hasDerivAt 0 hp
  exact hd.prodMk hp

/-- Derivative of the physical quadrature on a reference circle along the refit. -/
theorem hasDerivAt_refitted_third_quadrature {L h r : ℝ} (hh : 0 < h) (hr : h ≤ r)
    (hrL : r ≤ L) (a : ℝ) (p : Regular L) {f : Regular L → Coefficients}
    (hf : DifferentiableAt ℝ f p) (θ : Regular.Angular) :
    let v := fun t : ℝ => p+t • thirdIncident L 0 a
    HasDerivAt (fun t => (fourier (-1) θ * total h L (f (v t),v t) (Regular.polar r θ)).im)
      (thirdTraceQuadrature h r ((fderiv ℝ f p) (thirdIncident L 0 a)) θ) 0 := by
  let A := Complex.imCLM.comp ((ContinuousLinearMap.mul ℂ ℂ (fourier (-1) θ)).restrictScalars ℝ)
  exact A.hasFDerivAt.comp_hasDerivAt 0
    (hasDerivAt_total_thirdIncident hh hr hrL a (hasDerivAt_refitted_thirdIncident a p hf) θ)

/-- The one-sided difference quotient of the rotated physical imaginary trace
at a fixed angle tends to the quadrature appearing in the third-ray theorem. -/
theorem tendsto_refitted_third_quadrature {L h r : ℝ} (hh : 0 < h) (hr : h ≤ r) (hrL : r ≤ L)
    (a : ℝ) (p : Regular L) {f : Regular L → Coefficients} (hf : DifferentiableAt ℝ f p)
    (θ : Regular.Angular) :
    let u := fun v : Regular L => (fourier (-1) θ * total h L (f v,v) (Regular.polar r θ)).im
    Tendsto (fun t : ℝ => t⁻¹ * (u (p+t • thirdIncident L 0 a) - u p)) (𝓝[>] 0)
      (𝓝 (thirdTraceQuadrature h r ((fderiv ℝ f p) (thirdIncident L 0 a)) θ)) := by
  simpa [smul_eq_mul] using (hasDerivAt_refitted_third_quadrature hh hr hrL a p hf θ).tendsto_slope_zero_right

/-- If the fitted physical quadrature has zero derivative on the two reference
walls, its derivative is nonzero somewhere on the third circle. -/
theorem exists_nonzero_refitted_third_deriv {L h a b c β : ℝ} (hh : 0 < h)
    (ha : h ≤ a) (hb : h ≤ b) (hc : h ≤ c) (haL : a ≤ L) (hbL : b ≤ L) (hcL : c ≤ L)
    (za : Reference.profile (Hankel.realH 1) β a = 0)
    (zb : Reference.profile (Hankel.realH 1) β b = 0)
    (zc : Reference.profile (Hankel.realH 1) β c = 0)
    (area : Hankel.thirdArea a b c ≠ 0) (u : ℝ) (p : Regular L)
    {f : Regular L → Coefficients} (hf : DifferentiableAt ℝ f p) :
    let v := fun t : ℝ => p+t • thirdIncident L 0 u
    let Q := fun r (θ : Regular.Angular) (t : ℝ) =>
      (fourier (-1) θ * total h L (f (v t),v t) (Regular.polar r θ)).im
    (∀ θ, deriv (Q a θ) 0 = 0) → (∀ θ, deriv (Q b θ) 0 = 0) →
      ∃ θ, deriv (Q c θ) 0 ≠ 0 := by
  dsimp only
  let C := (fderiv ℝ f p) (thirdIncident L 0 u)
  have read (r : ℝ) (hr : h ≤ r) (hrL : r ≤ L) (θ : Regular.Angular) :=
    (hasDerivAt_refitted_third_quadrature hh hr hrL u p hf θ).deriv
  simpa only [read a ha haL,read b hb hbL,read c hc hcL] using
    (exists_nonzero_thirdTrace hh ha hb hc za zb zc area C)

end OneWave.Observation
