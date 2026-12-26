import OneWaveRefitVariation
import OneWaveUniformRefit
import OneWaveDiskWindows
import OneWaveHankelPole

/-!
# The response of an existing system coupled to one more disk

The disk sees the already refitted system, while its radiation supplies
the input producing that refit. At first order the direct singular term
depends only on the old total field at the center. The other term is the
response of the old system to the resulting change in its inputs.
-/

open Set Metric Filter Topology Real
noncomputable section

set_option maxHeartbeats 1200000
set_option synthInstance.maxHeartbeats 120000

namespace OneWave.Many
open Observation DiskGeometry Hankel

variable {X C : Type} [NormedAddCommGroup X] [NormedSpace ℝ X] [CompleteSpace X]
  [NormedAddCommGroup C] [NormedSpace ℝ C]

private theorem scaled_small {V : Type} [NormedAddCommGroup V] [NormedSpace ℝ V]
    {S : ℝ → V} {D : V} (hs : Tendsto (fun t => t⁻¹ • S t) (𝓝[>] 0) (𝓝 D)) :
    Tendsto S (𝓝[>] 0) (𝓝 0) := by
  have ht : Tendsto id (𝓝[>] (0:ℝ)) (𝓝 0) := tendsto_id.mono_left nhdsWithin_le_nhds
  have h := ht.smul hs
  rw [zero_smul] at h
  apply h.congr'
  filter_upwards [self_mem_nhdsWithin (s:=Ioi (0:ℝ))] with t hpos
  exact smul_inv_smul₀ (show 0 < t from hpos).ne' _

/-- Solve feedback in the external probe space and recover the actual
incident field on the new unit window. -/
theorem external_refit {Y : Type} [NormedAddCommGroup Y] [NormedSpace ℝ Y]
    {c : X → C} (hc : ContDiffAt ℝ 1 c 0)
    (b : Y) (m : C →L[ℝ] Y) {S : ℝ → Y →L[ℝ] X} {D : Y →L[ℝ] X}
    (hs : Tendsto (fun t => t⁻¹ • S t) (𝓝[>] 0) (𝓝 D)) :
    ∃ z : ℝ → X, Tendsto z (𝓝[>] 0) (𝓝 0) ∧
      (∀ᶠ t in 𝓝[>] 0, z t = S t (b + m (c (z t)))) ∧
      Tendsto (fun t => b + m (c (z t))) (𝓝[>] 0) (𝓝 (b + m (c 0))) ∧
      Tendsto (fun t => t⁻¹ • (c (z t) - c 0)) (𝓝[>] 0)
        (𝓝 (fderiv ℝ c 0 (D (b + m (c 0))))) := by
  obtain ⟨Z,_,_,root,_,var⟩ := Return.small_operator_refit hc b m 0
  let z := Z ∘ S
  have h0 : Tendsto z (𝓝[>] 0) (𝓝 0) := scaled_small (var _ _ hs).1
  have hz : Tendsto (fun t => b + m (c (z t))) (𝓝[>] 0) (𝓝 (b + m (c 0))) :=
    tendsto_const_nhds.add (m.continuous.continuousAt.tendsto.comp (hc.continuousAt.tendsto.comp h0))
  refine ⟨z,h0,?_,hz,?_⟩
  · filter_upwards [(scaled_small hs).eventually root] with t he
    simpa only [z,Function.comp_apply,ContinuousLinearMap.zero_apply,add_zero] using he
  simpa only [z,Function.comp_apply,ContinuousLinearMap.zero_apply,add_zero] using (var S D hs).2

/-- Both the variation and the unscaled field converge uniformly up to
the remote exterior, away from the new center. -/
theorem combined_limits [CompleteSpace C] {M : Single} (m : Isolated M) (y : ℂ)
    {ρ : ℝ} (hr : 0 < ρ) {K : Set ℂ} {u : C → ℂ → ℂ} (lin : LinearAt Kᶜ u)
    (emit : ∀ v, Emitted K (u v)) {c : ℝ → C} {c₀ d : C}
    (hc : Tendsto (fun t => t⁻¹ • (c t - c₀)) (𝓝[>] 0) (𝓝 d))
    {f : ℝ → Input} {f₀ : Input} (hf : Tendsto f (𝓝[>] 0) (𝓝 f₀))
    (g : ℂ → ℂ) :
    let v := fun t : ℝ => g + (u (c t) + M.scatter ⟨y,exp (-t⁻¹)⟩ (f t))
    let V := fun x => monopoleScale * Regular.value f₀ 0 * H 0 ‖y-x‖ + u d x
    let G := Kᶜ ∩ {x | ρ ≤ dist x y}
    TendstoUniformlyOn (fun t x => t⁻¹ • (v t x - (g x + u c₀ x))) V (𝓝[>] 0) G ∧
    TendstoUniformlyOn v (g + u c₀) (𝓝[>] 0) G := by
  intro v V G
  obtain ⟨hfirst,hzero⟩ := uniform_refit_emitted Subset.rfl lin emit hc
  obtain ⟨df,d0⟩ := m.scatter_limits_of_input_tendsto hr y hf
  have dlim : TendstoUniformlyOn
      (fun t x => t⁻¹ • M.scatter ⟨y,exp (-t⁻¹)⟩ (f t) x)
      (fun x => monopoleScale * Regular.value f₀ 0 * H 0 ‖y-x‖)
      (𝓝[>] 0) {x | ρ ≤ dist x y} := by
    simpa only [dist_comm _ y, dist_eq_norm,realH,monopoleScale] using df
  constructor
  · apply ((dlim.mono inter_subset_right).add (hfirst.mono inter_subset_left)).congr
    refine Eventually.of_forall fun t x _ => ?_
    simp only [v,Pi.add_apply,smul_sub,smul_add]
    abel
  · have cg : TendstoUniformlyOn (fun _ : ℝ => g) g (𝓝[>] 0) G :=
      Metric.tendstoUniformlyOn_iff.mpr fun ε hε => Eventually.of_forall fun _ _ _ =>
        by simpa using hε
    have h := cg.add ((hzero.mono inter_subset_left).add (d0.mono inter_subset_right))
    rw [add_zero] at h
    exact h

end OneWave.Many
