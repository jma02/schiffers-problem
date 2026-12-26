import OneWaveCharts
import OneWaveRegularInterior

/-! # Reading a common illumination and bounding interactions among distant sites -/

open Set Metric Real
open scoped Classical BigOperators
noncomputable section

namespace OneWave.Many

open Observation DiskGeometry Derivative

/-- Translate a subdisk into its local coordinates. Its sup norm is bounded by
the sup norm of the field on the original disk. -/
private theorem restrict_disk {L B : ℝ} {y : ℂ} (hy : ‖y‖ + L < B) :
    ∃ T : Regular B →L[ℝ] Regular L, ‖T‖ ≤ 1 ∧
      ∀ v z, z ∈ closedBall (0 : ℂ) L → Regular.value (T v) z = Regular.value v (y + z) := by
  have hsub : closedBall y L ⊆ ball (0 : ℂ) B := by
    intro w hw
    apply mem_ball_zero_iff.mpr
    have hw' := mem_closedBall.mp hw
    rw [dist_eq_norm] at hw'
    linarith only [hw', hy, norm_le_norm_sub_add w y]
  obtain ⟨T, hT⟩ := operator_exists (y := y) (R := L) (Regular.value (R := B))
    (fun v => ⟨ball 0 B, isOpen_ball, hsub, fun _ hz => (Regular.interior_equation v hz).1,
      fun _ hz => (Regular.interior_equation v hz).2⟩)
    (fun z _ => ⟨(Regular.eval B z).restrictScalars ℝ, fun _ => rfl⟩)
  refine ⟨T, T.opNorm_le_bound zero_le_one (fun v => ?_), hT⟩
  rw [one_mul]
  apply sup_bound (norm_nonneg v)
  intro z hz
  rw [hT v z hz]
  apply Regular.norm_value_le

/-- The far-field decay gives an operator estimate on the whole receiving disk. -/
private theorem distant_disk {L h τ : ℝ} (hh : 0 < h) (hh' : h ≤ 1) (E : Emitter h)
    (hτ : 0 < τ) :
    ∃ R : ℝ, 0 ≤ R ∧ ∀ y : ℂ, R + L < ‖y‖ →
      ∃ T : Coefficients →L[ℝ] Regular L, ‖T‖ ≤ τ ∧
        ∀ v z, z ∈ closedBall (0 : ℂ) L → Regular.value (T v) z = control h v (y + z) := by
  obtain ⟨K, hK, decay⟩ := control_decay hh hh'
  let R := max 32 ((K / τ)^2)
  have hR : 32 ≤ R := le_max_left ..
  refine ⟨R, by linarith only [hR], fun y hy => ?_⟩
  have hfar (x : ℂ) (hx : x ∈ closedBall y L) : R < ‖x‖ := by
    have hxy := mem_closedBall.mp hx
    rw [dist_comm, dist_eq_norm] at hxy
    linarith only [hy, hxy, norm_le_norm_sub_add y x]
  obtain ⟨T, hT⟩ := operator_exists (y := y) (R := L) (control h)
    (fun v => near_of_emitted isClosed_closedBall (fun x hx => by
      rw [Set.mem_compl_iff, mem_closedBall_zero_iff, not_le]
      linarith only [hfar x hx, hR, hh']) (E v))
    (fun x hx => control_linear hh x (by
      change h ≤ ‖x‖
      linarith only [hfar x hx, hR, hh']))
  refine ⟨T, T.opNorm_le_bound hτ.le (fun v => ?_), hT⟩
  apply sup_bound (mul_nonneg hτ.le (norm_nonneg v))
  intro z hz
  have hx := hfar (y + z) (translated_mem hz)
  have h32 := hR.trans hx.le
  have hroot : K / τ < sqrt ‖y + z‖ := lt_sqrt_of_sq_lt ((le_max_right ..).trans_lt hx)
  have hrate : K / sqrt ‖y + z‖ ≤ τ := by
    apply (div_le_iff₀ (sqrt_pos.mpr (by linarith only [h32]))).mpr
    simpa [mul_comm] using ((div_lt_iff₀ hτ).mp hroot).le
  rw [hT v z hz]
  exact (decay v _ h32).trans (mul_le_mul_of_nonneg_right hrate (norm_nonneg v))

/-- Restriction to the observation disks is contractive. By increasing the
separation one makes the joint off-diagonal emission operator arbitrarily small. -/
theorem many_direct (q : ℕ) {L h : ℝ} (hL : 0 < L) (hh : 0 < h) (hh' : h ≤ 1)
    (E : Emitter h) {ε : ℝ} (pos : 0 < ε) :
    ∃ sep : ℝ, 2 * L < sep ∧ ∀ (s : Fin q → ℂ) (B : ℝ),
      (∀ i, ‖s i‖ + L < B) → (∀ i j, i ≠ j → sep < dist (s i) (s j)) →
      ∃ (read : Regular B →L[ℝ] (Fin q → Regular L))
        (direct : (Fin q → Coefficients) →L[ℝ] (Fin q → Regular L)),
        ‖read‖ ≤ 1 ∧ ‖direct‖ < ε ∧
        (∀ v i z, z ∈ closedBall (0 : ℂ) L →
          Regular.value (read v i) z = Regular.value v (s i + z)) ∧
        (∀ C i z, z ∈ closedBall (0 : ℂ) L →
          Regular.value (direct C i) z = ∑ j ∈ Finset.univ.erase i, control h (C j) (s i + z - s j)) := by
  let τ := ε / ((q : ℝ) + 1)
  have hτ : 0 < τ := div_pos pos (by positivity)
  obtain ⟨R, hR, hfar⟩ := distant_disk (L := L) hh hh' E hτ
  refine ⟨2 * L + R + 1, by linarith, fun s B inside separated => ?_⟩
  choose read hread read_value using fun i => restrict_disk (inside i)
  have hp (i j : Fin q) : ∃ A : Coefficients →L[ℝ] Regular L, j ≠ i →
      ‖A‖ ≤ τ ∧ ∀ v z, z ∈ closedBall (0 : ℂ) L →
        Regular.value (A v) z = control h v (s i + z - s j) := by
    by_cases hij : j = i
    · exact ⟨0, fun hne => (hne hij).elim⟩
    have hd := separated i j (Ne.symm hij)
    rw [dist_eq_norm] at hd
    obtain ⟨A, hA, val⟩ := hfar (s i - s j) (by linarith only [hd, hL])
    refine ⟨A, fun _ => ⟨hA, fun v z hz => ?_⟩⟩
    rw [val v z hz]
    congr 1
    abel
  choose A hA using hp
  let row (i : Fin q) := collectSites (A i) (fun j => j ≠ i)
  have hrow (i : Fin q) : ‖row i‖ ≤ (q : ℝ) * τ := by
    simpa [row] using collectSites_norm (A i) (fun j => j ≠ i) (fun _ => τ)
      (fun _ => hτ.le) (fun j hj => (hA i j hj).1)
  have hsum : (q : ℝ) * τ < ε := by
    have heq : ((q : ℝ) + 1) * τ = ε := by dsimp [τ]; field_simp
    linarith only [heq, hτ]
  refine ⟨ContinuousLinearMap.pi read, ContinuousLinearMap.pi row,
    ContinuousLinearMap.norm_pi_le_of_le hread zero_le_one,
    (ContinuousLinearMap.norm_pi_le_of_le hrow (by positivity)).trans_lt hsum,
    fun v i => read_value i v, ?_⟩
  intro C i z hz
  change Regular.eval L z (collectSites (A i) _ C) = _
  rw [collectSites_apply, map_sum, Finset.filter_ne']
  exact Finset.sum_congr rfl (fun j hj => (hA i j (Finset.ne_of_mem_erase hj)).2 (C j) z hz)

end OneWave.Many
