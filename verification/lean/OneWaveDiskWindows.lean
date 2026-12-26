import OneWaveDiskLimit
import OneWaveSourceProbe

/-! # First variation on a fixed window and on a separated exterior

A separated receiver sees the rank-one disk response in operator norm. Its
kernel extends analytically to all source positions outside the window.
On the whole exterior of any fixed positive radius the physical field also
has a uniform first variation for convergent, parameter-dependent inputs.
-/

open Set Metric Filter Topology Real
noncomputable section

namespace OneWave.Observation

open DiskGeometry Hankel
open private zeroMode_bound from OneWaveDiskLimit

private theorem far_of_margin {L : ℝ} {c y : ℂ} (hy : L + 2 < ‖y-c‖) : Far L c y := by
  intro x hx
  have ht := dist_triangle y x c
  rw [dist_eq_norm y c, dist_comm y x] at ht
  linarith [mem_closedBall.mp hx]

/-- The shrinking disk converges in the norm of real-linear operators from
the incident-field space into the receiving regular-field space. -/
theorem Isolated.scaled_emit_tendsto {M : Single} (hM : Isolated M) {L : ℝ} {c y : ℂ}
    (hy : L + 2 < ‖y-c‖) :
    Tendsto (fun s : ℝ ↦ s⁻¹ • emit hM L c ⟨y, exp (-s⁻¹)⟩)
      (𝓝[>] 0) (𝓝 (diskDerivative L c y)) := by
  obtain ⟨C, _, δ, hδ, bound⟩ := hM.scaled_emit_error
  let F := fun s : ℝ ↦ s⁻¹ • emit hM L c ⟨y, exp (-s⁻¹)⟩
  apply (tendsto_iff_norm_sub_tendsto_zero (f := F) (a := 𝓝[>] (0:ℝ))).mpr
  apply squeeze_zero' (Eventually.of_forall fun _ ↦ norm_nonneg _) _
    (show Tendsto (fun s : ℝ ↦ C*s) (𝓝[>] 0) (𝓝 0) by
      simpa using (tendsto_id.mono_left (nhdsWithin_le_nhds (a := (0:ℝ)) (s := Ioi 0))).const_mul C)
  filter_upwards [Ioo_mem_nhdsGT hδ] with s hs using bound s hs L c y (far_of_margin hy)

/-- Rank-one extension of the derivative to the full separated-source region. -/
def sourceDerivative (L : ℝ) (c y : ℂ) : Input →L[ℝ] Regular L :=
  ((-Complex.I * (π:ℂ) / 2) • (Regular.eval 1 0).smulRight (sourceField L c y)).restrictScalars ℝ

theorem sourceDerivative_apply (L : ℝ) (c y : ℂ) (f : Input) :
    sourceDerivative L c y f = ((-Complex.I * (π:ℂ) / 2) * Regular.value f 0) • sourceField L c y := by
  change (-Complex.I * (π:ℂ) / 2) • (Regular.value f 0 • sourceField L c y) = _
  rw [smul_smul]

theorem diskDerivative_eq_sourceDerivative {L : ℝ} {c y : ℂ} (hy : L + 2 < ‖y-c‖) :
    diskDerivative L c y = sourceDerivative L c y := by
  unfold diskDerivative sourceDerivative
  rw [point_eq_sourceField (by linarith) (far_of_margin hy)]

theorem diskDerivative_apply_sourceField {L : ℝ} {c y : ℂ} (hy : L + 2 < ‖y-c‖) (f : Input) :
    diskDerivative L c y f = ((-Complex.I * (π:ℂ) / 2) * Regular.value f 0) • sourceField L c y := by
  rw [diskDerivative_eq_sourceDerivative hy, sourceDerivative_apply]

/-- For each fixed incident input the derivative extends analytically from
the receiving regime to every point outside the closed window. -/
theorem sourceDerivative_analytic_apply {L : ℝ} {c y : ℂ} (hy : L < ‖y-c‖) (f : Input) :
    AnalyticAt ℝ (fun z ↦ sourceDerivative L c z f) y := by
  simp only [sourceDerivative_apply]
  exact analyticAt_const.fun_smul (sourceField_analytic hy)

/-- Both limits hold uniformly over the unbounded separated exterior, for
any incident inputs converging to the prescribed limiting input. -/
theorem Isolated.scatter_limits_of_input_tendsto {M : Single} (hM : Isolated M) {ρ : ℝ}
    (hρ : 0 < ρ) (y : ℂ) {f : ℝ → Input} {f₀ : Input} (hf : Tendsto f (𝓝[>] 0) (𝓝 f₀)) :
    TendstoUniformlyOn (fun s x ↦ s⁻¹ • M.scatter ⟨y, exp (-s⁻¹)⟩ (f s) x)
      (fun x ↦ (-Complex.I * (π:ℂ) / 2) * Regular.value f₀ 0 * realH 0 (dist x y))
      (𝓝[>] 0) {x | ρ ≤ dist x y} ∧
    TendstoUniformlyOn (fun s x ↦ M.scatter ⟨y, exp (-s⁻¹)⟩ (f s) x)
      0 (𝓝[>] 0) {x | ρ ≤ dist x y} := by
  let k := -Complex.I * (π:ℂ) / 2
  let g := fun (v : Input) ↦ k * Regular.value v 0
  let h := fun x : ℂ ↦ realH 0 (dist x y)
  let F := fun s x ↦ M.scatter ⟨y, exp (-s⁻¹)⟩ (f s) x
  have hg : Tendsto (fun s ↦ g (f s)) (𝓝[>] 0) (𝓝 (g f₀)) :=
    (((Regular.eval 1 0).continuous.tendsto _).comp hf).const_mul k
  obtain ⟨G, _, green⟩ := zeroMode_bound hρ
  obtain ⟨C, _, δ, hδ, disk⟩ := hM.scaled_disk_error hρ
  let E := fun s ↦ C*s*‖f s‖ + ‖g (f s) - g f₀‖*G
  have hs : Tendsto id (𝓝[>] (0:ℝ)) (𝓝 0) := tendsto_id.mono_left nhdsWithin_le_nhds
  have hE : Tendsto E (𝓝[>] 0) (𝓝 0) := by
    simpa only [E, id_eq, mul_zero, zero_mul, add_zero] using
      (((hs.const_mul C).mul hf.norm).add ((tendsto_iff_norm_sub_tendsto_zero.mp hg).mul_const G))
  have error (s : ℝ) (hs' : s ∈ Ioo 0 δ) (x : ℂ) (hx : ρ ≤ dist x y) :
      ‖s⁻¹ • F s x - g f₀ * h x‖ ≤ E s := by
    apply (norm_sub_le_norm_sub_add_norm_sub _ (g (f s) * h x) _).trans
    apply add_le_add (disk s hs' y x hx (f s))
    rw [← sub_mul, norm_mul]
    exact mul_le_mul_of_nonneg_left (green _ hx) (norm_nonneg _)
  constructor
  · apply Metric.tendstoUniformlyOn_iff.mpr
    intro ε hε
    filter_upwards [Ioo_mem_nhdsGT hδ, hE.eventually_lt_const hε] with s hs' he x hx
    rw [dist_comm, dist_eq_norm]
    exact (error s hs' x hx).trans_lt he
  have small : Tendsto (fun s ↦ s * (E s + ‖g f₀‖ * G)) (𝓝[>] 0) (𝓝 0) := by
    simpa using hs.mul (hE.add_const (‖g f₀‖ * G))
  apply Metric.tendstoUniformlyOn_iff.mpr
  intro ε hε
  filter_upwards [Ioo_mem_nhdsGT hδ, small.eventually_lt_const hε] with s hs' he x hx
  have bound := (norm_le_norm_sub_add (s⁻¹ • F s x) (g f₀ * h x)).trans <|
    add_le_add (error s hs' x hx) (show ‖g f₀ * h x‖ ≤ ‖g f₀‖ * G by
      rw [norm_mul]; exact mul_le_mul_of_nonneg_left (green _ hx) (norm_nonneg _))
  change dist 0 (F s x) < ε
  rw [dist_zero_left]
  calc
    ‖F s x‖ = ‖s • (s⁻¹ • F s x)‖ := by rw [smul_inv_smul₀ hs'.1.ne']
    _ = s * ‖s⁻¹ • F s x‖ := by rw [norm_smul, Real.norm_of_nonneg hs'.1.le]
    _ ≤ _ := mul_le_mul_of_nonneg_left bound hs'.1.le
    _ < ε := he

end OneWave.Observation
