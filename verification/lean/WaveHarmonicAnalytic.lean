import WaveNewtonKernel
import WaveNewtonGreen
import WaveNewtonAnalytic

/-! # Real analyticity of classical harmonic fields in even dimensions

Localize the field once. Its Laplacian is supported away from the point
of interest. Moving the Laplacian across the regularized kernel, then
taking the limit, represents the original field near the point by an
analytic potential of this separated source.
-/

open Filter Topology Set MeasureTheory InnerProductSpace
noncomputable section

namespace Schiffer.Newton
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

theorem local_formula [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]
    {m : ℕ} (hm : 0<m) (hd : Module.finrank ℝ E = 2*m+2) :
    ∃ C : ℝ, C ≠ 0 ∧ ∀ v : E → ℂ, ContDiff ℝ 2 v → HasCompactSupport v →
      ∀ x, x ∉ tsupport (laplacian v) →
        C • v x = ∫ z, ((‖z-x‖^2)^m)⁻¹ • laplacian v z ∂μ := by
  obtain ⟨C,hC,lim⟩ := concentration μ hm hd
  refine ⟨C,hC,?_⟩
  intro v hv hc x hx
  have left := lim v hv.continuous hc x
  have right := potential_limit μ m (lap_continuous hv) (lap_compact hc) hx
  apply tendsto_nhds_unique (left.congr' _) right
  filter_upwards [self_mem_nhdsWithin] with s hs
  exact green μ hv hc (kernel_smooth m hs x)

theorem harmonic_analytic {m : ℕ} (hm : 0<m) (hd : Module.finrank ℝ E = 2*m+2)
    {G : Set E} {u : E → ℂ} (ho : IsOpen G) (hu : ContDiffOn ℝ 2 u G)
    (he : ∀ z ∈ G, laplacian u z = 0) : AnalyticOnNhd ℝ u G := by
  letI : MeasurableSpace E := borel E
  letI : BorelSpace E := ⟨rfl⟩
  let μ : Measure E := Measure.addHaar
  haveI : μ.IsAddHaarMeasure := by dsimp [μ]; infer_instance
  obtain ⟨C,hC,rep⟩ := local_formula μ hm hd
  intro x hx
  obtain ⟨v,hv,hc,near,out⟩ := cutoff ho hu he hx
  have ha := potential_analytic μ m (lap_continuous hv) (lap_compact hc) out
  have scale : AnalyticAt ℝ (fun _ : E => C⁻¹) x := analyticAt_const
  apply (scale.smul ha).congr
  filter_upwards [(isClosed_tsupport (laplacian v)).isOpen_compl.mem_nhds out,near] with y hy hy'
  change C⁻¹ • (∫ z, ((‖z-y‖^2)^m)⁻¹ • laplacian v z ∂μ) = u y
  rw [← rep v hv hc y hy,inv_smul_smul₀ hC,hy']

end Schiffer.Newton
