import OneWaveProbe
import OneWaveContinuationExpansion
import OneWaveAngularField
import OneWaveRegularExpansion

/-!
# The central normalized angular expansion as an incident field at each remote disk

The signed radial signs cancel. Absolute summability gives continuous
point evaluation, while the uniform radiation estimate gives small
operator norm on every sufficiently distant translated unit disk.
-/

open Set Metric Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave.Observation
open DiskGeometry

open Angular Derivative Hankel Real

def control (h : ℝ) := outgoingValue H h

theorem norm_sum (v : Coefficients) : HasSum (fun k => ‖v k‖) ‖v‖ := by
  simpa using lp.hasSum_norm (by norm_num : 0 < (1:ENNReal).toReal) v

theorem control_eq (h : ℝ) (v : Coefficients) {z : ℂ} (hz : z ≠ 0) :
    control h v z = angularField H h v 0 z := by
  unfold control outgoingValue angularField
  apply tsum_congr
  intro k
  rw [angularTerm_eq_fourier _ _ _ hz,sub_zero,dist_zero_right,← Regular.character_arg k _ hz]
  rw [mul_assoc,mul_comm]
  rfl

theorem control_linear {h : ℝ} (hh : 0 < h) :
    LinearAt {z | h ≤ ‖z‖} (control h) := by
  intro z hz
  have hs (v : Coefficients) := outgoing_sum outgoing.toHankelAnalytic hh (z:=z) hz v
  let T : Coefficients →ₗ[ℝ] ℂ := {
    toFun := fun v => control h v z
    map_add' := fun v w => (hs (v+w)).unique (by
      convert (hs v).add (hs w) using 1
      ext k : 1
      simp only [lp.coeFn_add,Pi.add_apply]
      ring)
    map_smul' := fun a v => (hs (a • v)).unique (by
      convert (hs v).const_smul a using 1
      ext k : 1
      simp only [lp.coeFn_smul,Pi.smul_apply,Complex.real_smul]
      ring) }
  obtain ⟨K,hK,bound⟩ := outgoing.real_bound (T:=‖z‖) hh
  have hn : z ≠ 0 := norm_pos_iff.mp (hh.trans_le hz)
  have hl (v : Coefficients) : ‖T v‖ ≤ K*‖v‖ := by
    change ‖control h v z‖ ≤ _
    rw [control_eq _ _ hn,angularField]
    apply tsum_of_norm_bounded ((norm_sum v).mul_left K)
    intro k
    rw [norm_angularTerm _ _ _ _ _ hn,dist_zero_right,mul_comm ‖v k‖]
    exact mul_le_mul_of_nonneg_right (bound _ _ ⟨hz,le_rfl⟩) (norm_nonneg _)
  exact ⟨T.mkContinuous K hl,fun _ => rfl⟩

theorem control_decay {h : ℝ} (hh : 0 < h) (hh' : h ≤ 1) :
    ∃ K ≥ 0, ∀ v z, 32 ≤ ‖z‖ → ‖control h v z‖ ≤ K/sqrt ‖z‖ * ‖v‖ := by
  obtain ⟨δ,hδ,low⟩ := lower h hh
  obtain ⟨K,hK,bound⟩ := outgoing.angularField_far_bound hh hh' hδ low
  refine ⟨K,hK,fun v z hz => ?_⟩
  have hn : z ≠ 0 := norm_pos_iff.mp (by linarith only [hz])
  rw [control_eq _ _ hn,←(norm_sum v).tsum_eq]
  simpa only [dist_zero_right] using bound v (norm_sum v).summable.of_norm 0 z (by rwa [dist_zero_right])

/-- The core may be any larger radius below the inner moving level. -/
def Emitter (h : ℝ) := ∀ v, Emitted (closedBall 0 h) (control h v)

variable {h : ℝ}

theorem launch_exists (hh : 0 < h) (hh' : h ≤ 1) (E : Emitter h) {y : ℂ} (hy : 3 ≤ ‖y‖) :
    ∃ T : Coefficients →L[ℝ] Input, ∀ v q, q ∈ closedBall (0:ℂ) 1 →
      Regular.value (T v) q = control h v (y+q) := by
  have sep (x : ℂ) (hx : x ∈ closedBall y 1) : h < ‖x‖ := by
    rw [mem_closedBall,dist_eq_norm_sub,norm_sub_rev] at hx
    linarith only [norm_sub_norm_le y x,hx,hh',hy]
  apply operator_exists
  · intro v
    apply near_of_emitted isClosed_closedBall _ (E v)
    exact fun x hx => by simpa only [mem_compl_iff,mem_closedBall,dist_zero_right,not_le] using sep x hx
  exact fun x hx => control_linear hh x (sep x hx).le

def launch (hh : 0 < h) (hh' : h ≤ 1) (E : Emitter h) (y : ℂ) : Coefficients →L[ℝ] Input :=
  if hy : 3 ≤ ‖y‖ then (launch_exists hh hh' E hy).choose else 0

theorem launch_value (hh : 0 < h) (hh' : h ≤ 1) (E : Emitter h) {y : ℂ} (hy : 3 ≤ ‖y‖)
    (v : Coefficients) {q : ℂ} (hq : ‖q‖ ≤ 1) :
    Regular.value (launch hh hh' E y v) q = control h v (y+q) := by
  rw [launch,dif_pos hy]
  exact (launch_exists hh hh' E hy).choose_spec v q (by rwa [mem_closedBall,dist_zero_right])

theorem launch_decay (hh : 0 < h) (hh' : h ≤ 1) (E : Emitter h) :
    ∀ ε > 0, ∃ R : ℝ, ∀ z : ℂ, R < ‖z‖ → ‖launch hh hh' E z‖ < ε := by
  obtain ⟨K,hK,bound⟩ := control_decay hh hh'
  intro ε hε
  refine ⟨max 33 ((K/ε)^2+1),fun z hz => ?_⟩
  have hp := (le_max_left ..).trans_lt hz
  apply lt_of_le_of_lt (b:=K/sqrt (‖z‖-1))
  · apply ContinuousLinearMap.opNorm_le_bound _ (by positivity)
    intro v
    apply sup_bound (by positivity)
    intro q hq
    rw [mem_closedBall,dist_zero_right] at hq
    have hsub : ‖z‖-1 ≤ ‖z+q‖ := by
      have hw := norm_sub_norm_le z (-q)
      rw [sub_neg_eq_add,norm_neg] at hw
      linarith only [hw,hq]
    rw [launch_value hh hh' E (by linarith only [hp]) v hq]
    apply (bound v (z+q) (by linarith only [hp,hsub])).trans
    exact mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_left hK
      (sqrt_pos.mpr (by linarith only [hp])) (sqrt_le_sqrt hsub)) (norm_nonneg _)
  · apply (div_lt_iff₀ (sqrt_pos.mpr (by linarith only [hp]))).mpr
    rw [mul_comm,← div_lt_iff₀ hε]
    have hsq := (le_max_right ..).trans_lt hz
    exact lt_sqrt_of_sq_lt (by linarith only [hsq])

end OneWave.Observation
