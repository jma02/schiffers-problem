import OneWaveDiskWindows
import OneWaveFullArray

/-! # Simultaneous physical disk readouts on central and reporting windows -/

open Set Metric Filter Topology Real
noncomputable section
set_option maxHeartbeats 1200000
set_option synthInstance.maxHeartbeats 200000

namespace OneWave.Many

open Observation DiskGeometry
open private far_of_margin from OneWaveDiskWindows

abbrev External (q : ℕ) (L : ℝ) (W : Finset ℂ) := (Fin q → Regular L) × Reports W

/-- Physical emission on every window, with its original center and radius. -/
def windowEmit {M : Single} (m : Isolated M) {q : ℕ} (L : ℝ) (s : Fin q → ℂ)
    (W : Finset ℂ) (d : Disk) : Input →L[ℝ] External q L W :=
  (ContinuousLinearMap.pi (fun i ↦ emit m L (s i) d)).prod
    (ContinuousLinearMap.pi (fun w : ↥W ↦ emit m 1 w.val d))

/-- Rank-one derivative using the analytic source-field extension on every window. -/
def windowDerivative {q : ℕ} (L : ℝ) (s : Fin q → ℂ) (W : Finset ℂ) (y : ℂ) :
    Input →L[ℝ] External q L W :=
  (ContinuousLinearMap.pi (fun i ↦ sourceDerivative L (s i) y)).prod
    (ContinuousLinearMap.pi (fun w : ↥W ↦ sourceDerivative 1 w.val y))

/-- The vector of regular incident point-source fields. -/
def windowSource {q : ℕ} (L : ℝ) (s : Fin q → ℂ) (W : Finset ℂ) (y : ℂ) : External q L W :=
  (fun i ↦ sourceField L (s i) y, fun w ↦ sourceField 1 w.val y)

theorem windowDerivative_apply {q : ℕ} (L : ℝ) (s : Fin q → ℂ) (W : Finset ℂ) (y : ℂ) (f : Input) :
    windowDerivative L s W y f = ((-Complex.I * (π:ℂ) / 2) * Regular.value f 0) •
      windowSource L s W y := by
  apply Prod.ext <;> funext w <;> exact sourceDerivative_apply _ _ _ f

theorem windowSource_analytic {q : ℕ} {L : ℝ} {s : Fin q → ℂ} {W : Finset ℂ} {y : ℂ}
    (central : ∀ i, L < ‖y - s i‖) (reports : ∀ w : ↥W, 1 < ‖y - w.val‖) :
    AnalyticAt ℝ (windowSource L s W) y :=
  (AnalyticAt.pi (f := fun i : Fin q ↦ sourceField L (s i))
    (fun i ↦ sourceField_analytic (central i))).prod
      (AnalyticAt.pi (f := fun w : ↥W ↦ sourceField 1 w.val) (fun w ↦ sourceField_analytic (reports w)))

/-- The product derivative acting on an analytic family of incident inputs
depends analytically on the source throughout the full separated region. -/
theorem windowDerivative_analytic_apply {q : ℕ} {L : ℝ} {s : Fin q → ℂ} {W : Finset ℂ} {y : ℂ}
    (central : ∀ i, L < ‖y - s i‖) (reports : ∀ w : ↥W, 1 < ‖y - w.val‖)
    {f : ℂ → Input} (hf : AnalyticAt ℝ f y) :
    AnalyticAt ℝ (fun z ↦ windowDerivative L s W z (f z)) y := by
  simp only [windowDerivative_apply]
  have he := (((Regular.eval 1 0).restrictScalars ℝ).analyticAt _).comp hf
  exact (analyticAt_const.fun_mul he).fun_smul (windowSource_analytic central reports)

private theorem analytic_rank_one {E F : Type*} [NormedAddCommGroup E]
    [NormedSpace ℝ E] [NormedSpace ℂ E] [IsScalarTower ℝ ℂ E] [NormedAddCommGroup F]
    [NormedSpace ℝ F] [NormedSpace ℂ F] [IsScalarTower ℝ ℂ F] (e : E →L[ℂ] ℂ)
    {g : ℂ → F} {y : ℂ} (hg : AnalyticAt ℝ g y) :
    AnalyticAt ℝ (fun z ↦ (e.smulRight (g z)).restrictScalars ℝ) y := by
  let rank := (ContinuousLinearMap.smulRightL ℂ E F e).restrictScalars ℝ
  let forget := ContinuousLinearMap.restrictScalarsL ℂ E F ℝ ℝ
  let T : F →L[ℝ] (E →L[ℝ] F) := forget.comp rank
  exact (T.analyticAt (g y)).comp hg

/-- The full product derivative is real analytic in operator norm wherever
the source is outside every closed receiving window. -/
theorem windowDerivative_analytic {q : ℕ} {L : ℝ} {s : Fin q → ℂ} {W : Finset ℂ} {y : ℂ}
    (central : ∀ i, L < ‖y - s i‖) (reports : ∀ w : ↥W, 1 < ‖y - w.val‖) :
    AnalyticAt ℝ (windowDerivative L s W) y := by
  let e := (-Complex.I * (π:ℂ) / 2) • (Regular.eval 1 0)
  have he : windowDerivative L s W =
      fun z ↦ (e.smulRight (windowSource L s W z)).restrictScalars ℝ := by
    funext z
    apply ContinuousLinearMap.ext
    intro f
    exact windowDerivative_apply L s W z f
  rw [he]
  exact analytic_rank_one (E := Input) (F := External q L W) e (g := windowSource L s W)
    (windowSource_analytic central reports)

/-- The physical difference quotients converge in the product operator norm.
The same estimate includes empty families of central or reporting windows. -/
theorem scaled_windowEmit_tendsto {M : Single} (m : Isolated M) {q : ℕ} {L : ℝ}
    {s : Fin q → ℂ} {W : Finset ℂ} {y : ℂ} (central : ∀ i, L + 2 < ‖y - s i‖)
    (reports : ∀ w : ↥W, 3 < ‖y - w.val‖) :
    Tendsto (fun t : ℝ ↦ t⁻¹ • windowEmit m L s W ⟨y, exp (-t⁻¹)⟩) (𝓝[>] 0)
      (𝓝 (windowDerivative L s W y)) := by
  obtain ⟨C, hC, δ, hδ, bound⟩ := m.scaled_emit_error
  let F := fun t : ℝ ↦ t⁻¹ • windowEmit m L s W ⟨y, exp (-t⁻¹)⟩
  apply (tendsto_iff_norm_sub_tendsto_zero (f := F) (a := 𝓝[>] (0:ℝ))).mpr
  apply squeeze_zero' (Eventually.of_forall fun _ ↦ norm_nonneg _) _
    (show Tendsto (fun t : ℝ ↦ C*t) (𝓝[>] 0) (𝓝 0) by
      simpa using (tendsto_id.mono_left (nhdsWithin_le_nhds (a := (0:ℝ)) (s := Ioi 0))).const_mul C)
  filter_upwards [Ioo_mem_nhdsGT hδ] with t ht
  apply ContinuousLinearMap.opNorm_le_bound _ (mul_nonneg hC ht.1.le)
  intro f
  have each (R : ℝ) (z : ℂ) (hz : R+2 < ‖y-z‖) :
      ‖t⁻¹ • emit m R z ⟨y, exp (-t⁻¹)⟩ f - sourceDerivative R z y f‖ ≤ C*t*‖f‖ := by
    have B := bound t ht R z y (far_of_margin hz)
    rw [diskDerivative_eq_sourceDerivative hz] at B
    exact ContinuousLinearMap.le_of_opNorm_le _ B f
  rw [Prod.norm_def, max_le_iff]
  have hn := mul_nonneg (mul_nonneg hC ht.1.le) (norm_nonneg f)
  exact ⟨(pi_norm_le_iff_of_nonneg hn).2 (fun i ↦ each L (s i) (central i)),
    (pi_norm_le_iff_of_nonneg hn).2 (fun w ↦ each 1 w.val (by linarith [reports w]))⟩

/-- Each component gives the scattered field at the physical observation
point, expressed in the receiving window's local coordinates. -/
theorem windowEmit_readout {M : Single} (m : Isolated M) {q : ℕ} {L : ℝ}
    {s : Fin q → ℂ} {W : Finset ℂ} {d : Disk} (hd : 0 < d.radius) (hd' : d.radius < 1)
    (central : ∀ i, L + 2 < ‖d.center - s i‖) (reports : ∀ w : ↥W, 3 < ‖d.center - w.val‖)
    (f : Input) :
    (∀ i, ∀ z ∈ closedBall (s i) L, Regular.value ((windowEmit m L s W d f).1 i) (z-s i) =
      M.scatter d f z) ∧
    (∀ w : ↥W, ∀ z ∈ closedBall w.val 1, Regular.value ((windowEmit m L s W d f).2 w)
      (z-w.val) = M.scatter d f z) := by
  have read (R : ℝ) (c : ℂ) (h : R + 2 < ‖d.center - c‖) (z : ℂ) (hz : z ∈ closedBall c R) :
      Regular.value (emit m R c d f) (z-c) = M.scatter d f z := by
    rw [emit_value m (d := d) ⟨hd, hd', far_of_margin h⟩ f (relative_mem hz), add_sub_cancel]
  exact ⟨fun i z hz ↦ read _ _ (central i) _ hz,
    fun w z hz ↦ read 1 _ (by linarith [reports w]) _ hz⟩

end OneWave.Many
