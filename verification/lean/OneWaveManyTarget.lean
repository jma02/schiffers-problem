import OneWaveReferenceTarget
import OneWaveCharts
import OneWaveHankelSeed

/-! # A common Herglotz illumination on finitely many distant windows -/

open Set Metric MeasureTheory Real
open scoped BigOperators Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry

/-- The scalar Herglotz field of an angular density, averaged over one turn. -/
def herglotzMean (θ : ℝ) (ρ : ℝ → ℂ) (x : ℂ) : ℂ :=
  ⨍ t in Icc θ (θ+2*π), ρ t * incidentPhase t x

private theorem phase_continuous (x : ℂ) : Continuous (fun t => incidentPhase t x) := by
  unfold incidentPhase
  fun_prop

private theorem phase_shift (t : ℝ) (s x : ℂ) :
    incidentPhase t (-s) * incidentPhase t x = incidentPhase t (x-s) := by
  unfold incidentPhase
  rw [←Complex.exp_add]
  congr 1
  push_cast
  simp only [Complex.neg_re,Complex.neg_im,Complex.sub_re,Complex.sub_im]
  push_cast
  ring

theorem average_value {R : ℝ} (θ : ℝ) (g : ℝ → ℂ) (hg : Continuous g)
    {x : ℂ} (hx : x ∈ closedBall (0:ℂ) R) :
    Regular.value (⨍ t in Icc θ (θ+2*π), g t • Observation.plane R 0 t) x =
      ⨍ t in Icc θ (θ+2*π), g t * incidentPhase t x := by
  let A := (Regular.eval R x).restrictScalars ℝ
  change A (⨍ t in Icc θ (θ+2*π), g t • Observation.plane R 0 t) = _
  rw [setAverage_eq,setAverage_eq,map_smul,← A.integral_comp_comm
    ((hg.smul (Observation.plane_continuous R 0)).integrableOn_Icc)]
  apply congrArg
  apply integral_congr_ae
  exact ae_of_all _ fun t => by
    change (Regular.eval R x) (g t • Observation.plane R 0 t) = _
    rw [map_smul,smul_eq_mul]
    exact congrArg _ (Observation.central_plane t hx)

theorem modeOne_decay (β θ : ℝ) {δ : ℝ} (hδ : 0 < δ) :
    ∃ A : ℝ, ∀ x : ℂ, A < ‖x‖ → ‖herglotzMean θ (Density.modeOne β) x‖ ≤ δ := by
  obtain ⟨K,hK,hdec⟩ := Hankel.common_decay
  let M := ‖1 + Complex.I*(β:ℂ)‖*K
  refine ⟨max 2 ((M/δ)^2),fun x hx => ?_⟩
  have hx₂ := (le_max_left ..).trans_lt hx
  have hx₀ : 0 < ‖x‖ := by linarith
  have hroot : M/δ < sqrt ‖x‖ := lt_sqrt_of_sq_lt ((le_max_right ..).trans_lt hx)
  have hbound : M / sqrt ‖x‖ ≤ δ := (div_le_iff₀ (sqrt_pos.mpr hx₀)).mpr (by
    have := (div_lt_iff₀ hδ).mp hroot
    linarith only [this])
  have hxmem : x ∈ closedBall (0:ℂ) ‖x‖ := mem_closedBall_zero_iff.mpr le_rfl
  have he := average_value θ (Density.modeOne β) (Reference.mode_continuous β) hxmem
  have hr := Reference.target_value_radial (Observation.plane_continuous ‖x‖ 0)
    (fun t z hz => Observation.central_plane t hz) β θ hxmem
  change Regular.value (Reference.target (Observation.plane ‖x‖ 0) β θ) x =
    herglotzMean θ (Density.modeOne β) x at he
  have hb : ‖RegularBessel.Jc 1 (‖x‖:ℝ)‖ ≤ K/sqrt ‖x‖ := by
    rw [← RegularBessel.Jc_ofReal,Complex.norm_real,Real.norm_eq_abs,← Hankel.regular 1 hx₀]
    exact (Complex.abs_re_le_norm _).trans (hdec _ hx₂.le).2
  rw [← he,hr,norm_mul,norm_mul,norm_div,Complex.norm_real,Real.norm_of_nonneg (norm_nonneg _),
    div_self hx₀.ne',mul_one]
  exact (mul_le_mul_of_nonneg_left hb (norm_nonneg _)).trans
    ((by dsimp [M]; ring : ‖1+Complex.I*(β:ℂ)‖*(K/sqrt ‖x‖)=M/sqrt ‖x‖).le.trans hbound)

private theorem separated_sum {q : ℕ} (s : Fin q → ℂ) (θ : ℝ) (ρ : ℝ → ℂ) (hρ : Continuous ρ) (x : ℂ) :
    (⨍ t in Icc θ (θ+2*π),
      (∑ j, ρ t * incidentPhase t (-s j)) * incidentPhase t x) =
      ∑ j, herglotzMean θ ρ (x-s j) := by
  have he (t : ℝ) : (∑ j, ρ t * incidentPhase t (-s j)) * incidentPhase t x =
      ∑ j, ρ t * incidentPhase t (x-s j) := by
    simp_rw [Finset.sum_mul,mul_assoc,phase_shift]
  simp_rw [he,herglotzMean,setAverage_eq]
  rw [integral_finset_sum,Finset.smul_sum]
  exact fun i _ => (hρ.mul (phase_continuous _)).integrableOn_Icc

/-- Every regular input read from a decaying Herglotz field can be approximated
uniformly on any finite number of arbitrarily separated windows by one density. -/
theorem many_target_of_decay (q : ℕ) (θ : ℝ) {L : ℝ} (hL : 0 < L)
    (ρ : ℝ → ℂ) (hρ : Continuous ρ) (p : Regular L)
    (read : ∀ z ∈ closedBall (0:ℂ) L, Regular.value p z = herglotzMean θ ρ z)
    (decay : ∀ δ > 0, ∃ A : ℝ, ∀ x : ℂ, A < ‖x‖ → ‖herglotzMean θ ρ x‖ ≤ δ)
    (sep : ℝ) {ε : ℝ} (pos : 0 < ε) :
    ∃ (s : Fin q → ℂ) (B : ℝ) (density : ℝ → ℂ),
      0 < B ∧ (∀ i, ‖s i‖ + L < B) ∧ (∀ i j, i ≠ j → sep < dist (s i) (s j)) ∧
      Continuous density ∧ ∀ i z, z ∈ closedBall (0:ℂ) L →
        ‖Regular.value (⨍ t in Icc θ (θ+2*π), density t • Observation.plane B 0 t) (s i + z) -
          Regular.value p z‖ ≤ ε := by
  let δ := ε / ((q:ℝ)+1)
  have qpos : 0 < (q:ℝ)+1 := by positivity
  have hδ : 0 < δ := div_pos pos qpos
  obtain ⟨A,hA⟩ := decay δ hδ
  let D := max 0 (max sep (A+L)) + 1
  have hD : 0 < D := by dsimp [D]; linarith only [le_max_left 0 (max sep (A+L))]
  have ds : sep < D := by
    dsimp [D]; linarith only [(le_max_left sep (A+L)).trans (le_max_right 0 _)]
  have da : A+L < D := by
    dsimp [D]; linarith only [(le_max_right sep (A+L)).trans (le_max_right 0 _)]
  let s (i : Fin q) : ℂ := ((i.val:ℝ)*D : ℝ)
  let B := (q:ℝ)*D+L+1
  let g (t : ℝ) := ∑ j, ρ t * incidentPhase t (-s j)
  have hg : Continuous g := continuous_finset_sum _ (fun j _ =>
    hρ.mul (phase_continuous _))
  have inB (i : Fin q) : ‖s i‖ + L < B := by
    have hi : (i.val:ℝ) ≤ q := by exact_mod_cast i.isLt.le
    dsimp only [s,B]
    rw [Complex.norm_real,Real.norm_of_nonneg (mul_nonneg (Nat.cast_nonneg _) hD.le)]
    linarith only [mul_le_mul_of_nonneg_right hi hD.le]
  have ordered (i j : Fin q) (h : i < j) : D ≤ dist (s i) (s j) := by
    have hij : (i.val:ℝ)+1 ≤ (j.val:ℝ) := by exact_mod_cast (Nat.succ_le_of_lt h)
    change D ≤ dist (((i.val:ℝ)*D:ℝ):ℂ) (((j.val:ℝ)*D:ℝ):ℂ)
    rw [dist_eq_norm_sub,←Complex.ofReal_sub,Complex.norm_real,Real.norm_eq_abs,abs_of_nonpos (by
      have := mul_le_mul_of_nonneg_right (show (i.val:ℝ) ≤ j.val by linarith only [hij]) hD.le
      linarith only [this])]
    nlinarith only [mul_le_mul_of_nonneg_right hij hD.le]
  have spaced (i j : Fin q) (hne : i ≠ j) : D ≤ dist (s i) (s j) := by
    rcases lt_or_gt_of_ne hne with lt|gt
    · exact ordered i j lt
    · rw [dist_comm]; exact ordered j i gt
  refine ⟨s,B,g,by dsimp [B]; positivity,inB,fun i j ne => ds.trans_le (spaced i j ne),hg,?_⟩
  intro i z hz
  have hnorm := mem_closedBall_zero_iff.mp hz
  have hx : s i+z ∈ closedBall (0:ℂ) B :=
    mem_closedBall_zero_iff.mpr ((norm_add_le ..).trans ((add_le_add_left hnorm _).trans (inB i).le))
  rw [average_value θ g hg hx,read z hz,separated_sum s θ ρ hρ]
  let v (j : Fin q) := herglotzMean θ ρ (s i+z-s j)
  have hself : v i = herglotzMean θ ρ z := by simp [v,add_sub_cancel_left]
  have hrow (j : Fin q) (hne : j ≠ i) : ‖v j‖ ≤ δ := by
    apply hA
    have ht := dist_triangle (s i) (s i+z) (s j)
    rw [dist_eq_norm_sub (s i+z) (s j),dist_comm (s i) (s i+z),dist_self_add_left] at ht
    linarith only [ht,hnorm,da,spaced i j hne.symm]
  change ‖(∑ j, v j)-herglotzMean θ ρ z‖ ≤ ε
  rw [← hself,← Finset.sum_erase_add _ v (Finset.mem_univ i),add_sub_cancel_right]
  calc
    _ ≤ ∑ j ∈ Finset.univ.erase i, δ :=
      norm_sum_le_of_le _ (fun j hj => hrow j (Finset.ne_of_mem_erase hj))
    _ ≤ ∑ _j : Fin q, δ := Finset.sum_le_sum_of_subset_of_nonneg (Finset.erase_subset ..)
      (fun _ _ _ => hδ.le)
    _ = (q:ℝ)*δ := by simp [nsmul_eq_mul]
    _ ≤ ε := by
      have eq : ((q:ℝ)+1)*δ = ε := by dsimp [δ]; field_simp
      linarith only [eq,hδ]

/-- Translated first modes comprise one continuous angular density. On each receiving
disk all terms from the other centers are uniformly small. -/
theorem many_target (q : ℕ) (θ β : ℝ) {L : ℝ} (hL : 0 < L) (sep : ℝ)
    {ε : ℝ} (pos : 0 < ε) :
    ∃ (s : Fin q → ℂ) (B : ℝ) (density : ℝ → ℂ),
      0 < B ∧ (∀ i, ‖s i‖ + L < B) ∧ (∀ i j, i ≠ j → sep < dist (s i) (s j)) ∧
      Continuous density ∧ ∀ i z, z ∈ closedBall (0:ℂ) L →
        ‖Regular.value (⨍ t in Icc θ (θ+2*π), density t • Observation.plane B 0 t) (s i + z) -
          Regular.value (Reference.target (Observation.plane L 0) β θ) z‖ ≤ ε := by
  exact many_target_of_decay q θ hL (Density.modeOne β) (Reference.mode_continuous β) _
    (fun _ hz => average_value θ _ (Reference.mode_continuous β) hz)
    (fun _ => modeOne_decay β θ) sep pos

end OneWave.Many
