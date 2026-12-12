import OneWaveConclusion
import OneWaveMoving
import OneWaveLevelParameter
import OneWaveContinuationRadial

/-!
# From two fixed radial expansions to two physical solids

In this statement the data are on fixed annuli. The unknown moving
levels, their differentiability, the residual, its derivative, and its
relationship to the physical traces are all conclusions of the proof.
-/

open Set Filter Topology MeasureTheory Metric Schiffer Real
open scoped Classical NNReal
noncomputable section

namespace OneWave.DiskGeometry
open Derivative OneWaveModes Graph Wiener OneWaveLevel

variable {P U : Type}
  [NormedAddCommGroup P] [NormedSpace ℝ P] [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P]
  [NormedAddCommGroup U] [NormedSpace ℝ U] [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U]

theorem pair_of_fixed_expansions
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
    {ρ : Radii} {r a b β : ℝ} (hi_a : ρ.inner < a)
    (hr : 0 < r) (hra : r < a) (hab : a < b) (hb : b < ρ.outer)
    (hL : ρ.outer ≤ C.centralWindow.radius) (hs : Sources fields r)
    (hnz : ∀ m t, 0 < t → H m t ≠ 0)
    (sep : ∀ k, ‖H (k+2) a‖ / ‖H k a‖ ≠ ‖H (k+2) b‖ / ‖H k b‖)
    (lim_a : Tendsto (normalizedRatio H ρ.inner a) atTop (𝓝 1))
    (lim_b : Tendsto (normalizedRatio H ρ.inner b) atTop (𝓝 1))
    (root : (H 1 a).re + β * (H 1 a).im = 0)
    {c : Coefficients}
    (m : Angular.RadialData ρ a H fields.localTotal (c,target))
    (n : Angular.RadialData ρ b H fields.localTotal (c,target))
    {Z : ℝ → ℝ} (hZ : ∀ t > 0, AnalyticAt ℝ Z t)
    (hode : ∀ t ∈ Ioo a b, t^2*deriv (deriv Z) t + t*deriv Z t + (t^2-1)*Z t = 0)
    (hZa : Z a = 0) (hZb : Z b = 0) (hda : deriv Z a ≠ 0) (hdb : deriv Z b ≠ 0)
    {G : Set ℂ} (hG : IsOpen G) (hg : Flux.band a b ⊆ G)
    (hu : ∀ v, AnalyticOnNhd ℝ (fields.localTotal v) G)
    (heval : ∀ z ∈ G, ∃ A : Coefficients × P →L[ℝ] ℂ, ∀ v, A v = fields.localTotal v z)
    (ref : EqOn (fields.localTotal (c,target)) (Flux.radialMode (Flux.firstMode Z)) G) :
    Pair C.centralWindow.radius θ := by
  have hS : IsCompact (Flux.band a b) := (isCompact_closedBall (0:ℂ) (b+1)).inter_right
    (isClosed_le continuous_const continuous_norm)
  have hc₂ := c2ZeroOn_of_local_parameter (tendsto_id : Tendsto id (𝓝 (c,target)) (𝓝 (c,target)))
    hG hu heval hS hg
  have hconv : C2ZeroOn (𝓝 (c,target)) (Flux.band a b)
      (fun v z => fields.localTotal v z - Flux.radialMode (Flux.firstMode Z) z) := by
    intro ε he
    filter_upwards [hc₂ ε he] with v hv z hz i hi
    have hEq : (fun x => fields.localTotal v x - fields.localTotal (c,target) x) =ᶠ[𝓝 z]
        (fun x => fields.localTotal v x - Flux.radialMode (Flux.firstMode Z) x) :=
      mem_of_superset (hG.mem_nhds (hg hz)) (fun x hx => by
        change _ - fields.localTotal (c,target) x = _
        rw [ref hx])
    rw [← (hEq.iteratedFDeriv ℝ i).self_of_nhds]
    exact hv z hz i hi
  obtain ⟨F,dF,hf,hz,form,levels⟩ := Graph.from_reference m.continuation n.continuation hi_a
    hr hra hab hb hL hZ hode hZa hZb hda hdb (fun v => (hu v).mono hg) hconv
  exact pair_of_mode_data C M central loc hκ scalar radial hc inc_val fields planeValue hmode
    targetMode (h := Graph.lo ρ) (R := Graph.hi ρ) ρ.positive hL hs (hr.trans hra) hab hnz sep
    lim_a lim_b root hf hz form levels

end OneWave.DiskGeometry
