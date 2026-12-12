import OneWavePhysical

/-!
# A conditional route to a pair with the same full pattern

The inputs describe radial functions, local traces, the return from an
isolated disk and its outgoing field. The finite geometry, inversion of
the disk equations, simultaneous illumination and small return, choice of
central coefficients, both wall cancellations and the two solutions are
deduced. Constructing inputs satisfying all those hypotheses is necessary
for an unconditional counterexample.
-/

open Set Filter Topology MeasureTheory Metric Schiffer Real
open scoped Classical NNReal
noncomputable section

namespace OneWave.DiskGeometry
open Derivative OneWaveModes

variable {P U : Type}
  [NormedAddCommGroup P] [NormedSpace ℝ P] [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P]
  [NormedAddCommGroup U] [NormedSpace ℝ U] [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U]

theorem pair_of_mode_data
    (C : Charts Coefficients P U) {amp : ℝ → ℂ} {H : ℕ → ℝ → ℂ} (M : Monopole U amp (H 0))
    (central : Reads C.central C.centralWindow M) (loc : ∀ z, Reads (C.localAt z) (C.localWindow z) M)
    {κ : ℂ} (hκ : κ ≠ 0) (scalar : ScalarExpansion amp) (radial : RadialAsymptotic (H 0) κ)
    (hc : ContinuousOn (H 0) (Ici 2)) {θ : ℝ}
    (inc_val : ∀ y, M.zeroValue (C.incident y) = incidentPhase θ y)
    (fields : DiskFields (C.system M central loc scalar radial hc) θ)
    (planeValue : ∀ z ∈ closedBall (0:ℂ) C.centralWindow.radius,
      fields.centralValue (C.central.kernel θ) z = incidentPhase θ z)
    {mode : ℝ → ℂ} (hmode : Continuous mode)
    {target : P} (targetMode : target = ⨍ t in Icc θ (θ+2*π), mode t • C.central.kernel t)
    {h R : ℝ≥0} {r a b β : ℝ} (hh : 0 < h) (hL : (R:ℝ) ≤ C.centralWindow.radius)
    (hs : Sources fields r) (ha : 0 < a) (hab : a < b)
    (hnz : ∀ m r, 0 < r → H m r ≠ 0)
    (sep : ∀ k, ‖H (k+2) a‖ / ‖H k a‖ ≠ ‖H (k+2) b‖ / ‖H k b‖)
    (lim_a : Tendsto (normalizedRatio H h a) atTop (𝓝 1))
    (lim_b : Tendsto (normalizedRatio H h b) atTop (𝓝 1))
    (root : (H 1 a).re + β * (H 1 a).im = 0)
    {c : Coefficients} {F : Coefficients × P → Residual} {dF : Coefficients × P →L[ℝ] Residual}
    (hf : HasStrictFDerivAt F dF (c,target)) (hz : F (c,target) = 0)
    (form : TraceFormula dF H h a b)
    (localData : ∀ᶠ x in 𝓝 (c,target),
      LocalLevels C.centralWindow.radius r h R (fields.localTotal x) (F x)) :
    Pair C.centralWindow.radius θ := by
  have array := C.responseFamily M central loc hκ scalar radial hc inc_val
    fields planeValue rfl hmode targetMode
  have hpos : 0 < (h:ℝ) := hh
  have surj := partial_surjective_of_mode_inputs (form.partialFormula hpos ha (ha.trans hab))
    hpos ha hab hnz sep lim_a lim_b root
  exact pair_of_local_data hh hL hs array hf hz surj localData

theorem pair_of_radial_and_trace_data
    (C : Charts Coefficients P U) {amp : ℝ → ℂ} {H : ℕ → ℝ → ℂ} (M : Monopole U amp (H 0))
    (central : Reads C.central C.centralWindow M) (loc : ∀ z, Reads (C.localAt z) (C.localWindow z) M)
    {κ : ℂ} (hκ : κ ≠ 0) (scalar : ScalarExpansion amp) (radial : RadialAsymptotic (H 0) κ)
    (hc : ContinuousOn (H 0) (Ici 2)) {θ : ℝ}
    (inc_val : ∀ y, M.zeroValue (C.incident y) = incidentPhase θ y)
    (fields : DiskFields (C.system M central loc scalar radial hc) θ)
    (planeValue : ∀ z ∈ closedBall (0:ℂ) C.centralWindow.radius,
      fields.centralValue (C.central.kernel θ) z = incidentPhase θ z)
    {mode : ℝ → ℂ} (hmode : Continuous mode)
    {target : P} (targetMode : target = ⨍ t in Icc θ (θ+2*π), mode t • C.central.kernel t)
    {h R : ℝ≥0} {r a b β : ℝ} (hh : 0 < h) (hL : (R:ℝ) ≤ C.centralWindow.radius)
    (hs : Sources fields r) (ha : 0 < a) (hab : a < b)
    (nich : ∀ n t, 0 < t → ‖H n t‖^2 = (8 / π^2) *
      ∫ v in Ioi (0 : ℝ), Nicholson.integrand Nicholson.laplaceKernel n t v)
    (lim_a : Tendsto (normalizedRatio H h a) atTop (𝓝 1))
    (lim_b : Tendsto (normalizedRatio H h b) atTop (𝓝 1))
    (root : (H 1 a).re + β * (H 1 a).im = 0)
    {c : Coefficients} {F : Coefficients × P → Residual} {dF : Coefficients × P →L[ℝ] Residual}
    (hf : HasStrictFDerivAt F dF (c,target)) (hz : F (c,target) = 0)
    (form : TraceFormula dF H h a b)
    (localData : ∀ᶠ x in 𝓝 (c,target),
      LocalLevels C.centralWindow.radius r h R (fields.localTotal x) (F x)) :
    Pair C.centralWindow.radius θ := by
  obtain ⟨hnz,sep⟩ := Nicholson.fourier_mode_inputs nich ha hab
  exact pair_of_mode_data C M central loc hκ scalar radial hc inc_val fields planeValue hmode
    targetMode hh hL hs ha hab hnz sep lim_a lim_b root hf hz form localData

end OneWave.DiskGeometry
