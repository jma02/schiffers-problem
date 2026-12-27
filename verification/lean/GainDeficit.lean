import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! # Bounds from the axial concavity deficit -/

open MeasureTheory Set

namespace Schiffer.Gain

/-- The distance to a source with axial displacement `s` and transverse radius `ρ`. -/
noncomputable def axialRadius (t s ρ : ℝ) : ℝ := Real.sqrt ((t + s) ^ 2 + ρ ^ 2)

/-- Comparing distances on the final three quarters of an axial interval. -/
theorem axialRadius_quarter {t v s ρ : ℝ} (ht : 0 < t) (hs : 0 ≤ s)
    (hv : v ∈ Icc (t / 4) t) :
    axialRadius t s ρ / 4 ≤ axialRadius v s ρ ∧ axialRadius v s ρ ≤ axialRadius t s ρ := by
  have hn : 0 ≤ v + s := by linarith [hv.1]
  have h₁ := (sq_le_sq₀ (by linarith : 0 ≤ (t + s) / 4) hn).2 (by linarith [hv.1])
  have h₂ := (sq_le_sq₀ hn (by linarith : 0 ≤ t + s)).2 (by linarith [hv.2])
  unfold axialRadius
  constructor
  · apply (sq_le_sq₀ (by positivity) (Real.sqrt_nonneg _)).1
    rw [div_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by positivity)]
    nlinarith only [h₁, sq_nonneg ρ]
  · exact Real.sqrt_le_sqrt (by linarith only [h₂])

/-- The pointwise kernel of the negative second axial derivative. -/
noncomputable def axialCurvatureKernel (t s ρ : ℝ) : ℝ :=
  (3 * ρ ^ 2) * ((t + s) / axialRadius t s ρ ^ 5)

/-- The endpoint comparison remains valid for sources on the axis, where the kernel is zero. -/
theorem axialCurvatureKernel_quarter {t v s ρ : ℝ} (ht : 0 < t) (hs : 0 ≤ s)
    (hv : v ∈ Icc (t / 4) t) :
    axialCurvatureKernel t s ρ / 4 ≤ axialCurvatureKernel v s ρ ∧
    axialCurvatureKernel v s ρ ≤ 4 ^ 5 * axialCurvatureKernel t s ρ := by
  obtain ⟨hlo, hhi⟩ := axialRadius_quarter (ρ := ρ) ht hs hv
  have hrt : 0 < axialRadius t s ρ := by
    unfold axialRadius
    exact Real.sqrt_pos.2 (add_pos_of_pos_of_nonneg (pow_pos (by linarith) 2) (sq_nonneg ρ))
  have hrv : 0 < axialRadius v s ρ := lt_of_lt_of_le (by positivity) hlo
  have hnum : 0 ≤ t + s := by linarith
  have hcoef : 0 ≤ 3 * ρ ^ 2 := by positivity
  unfold axialCurvatureKernel
  constructor
  · calc
      _ = (3 * ρ ^ 2) * (((t + s) / 4) / axialRadius t s ρ ^ 5) := by ring
      _ ≤ (3 * ρ ^ 2) * (((t + s) / 4) / axialRadius v s ρ ^ 5) :=
        mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_left (by positivity)
          (pow_pos hrv 5) (pow_le_pow_left₀ hrv.le hhi 5)) hcoef
      _ ≤ _ := mul_le_mul_of_nonneg_left
        (div_le_div_of_nonneg_right (by linarith [hv.1]) (pow_nonneg hrv.le 5)) hcoef
  · calc
      _ ≤ (3 * ρ ^ 2) * ((t + s) / axialRadius v s ρ ^ 5) :=
        mul_le_mul_of_nonneg_left
          (div_le_div_of_nonneg_right (by linarith [hv.2]) (pow_nonneg hrv.le 5)) hcoef
      _ ≤ (3 * ρ ^ 2) * ((t + s) / (axialRadius t s ρ / 4) ^ 5) :=
        mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_left hnum (by positivity)
          (pow_le_pow_left₀ (by positivity) hlo 5)) hcoef
      _ = _ := by rw [div_pow, div_div_eq_mul_div]; ring

/-- Integrating the scalar comparison against a positive source measure gives the two
comparison hypotheses for the deficit estimate. -/
theorem integral_axialCurvatureKernel_quarter {Y : Type*} [MeasurableSpace Y] {μ : Measure Y}
    {t v : ℝ} {s ρ : Y → ℝ} (ht : 0 < t) (hv : v ∈ Icc (t / 4) t)
    (hs : ∀ᵐ y ∂μ, 0 ≤ s y)
    (hKi : Integrable (fun y ↦ axialCurvatureKernel t (s y) (ρ y)) μ)
    (hKj : Integrable (fun y ↦ axialCurvatureKernel v (s y) (ρ y)) μ) :
    (∫ y, axialCurvatureKernel t (s y) (ρ y) ∂μ) / 4 ≤
      (∫ y, axialCurvatureKernel v (s y) (ρ y) ∂μ) ∧
    (∫ y, axialCurvatureKernel v (s y) (ρ y) ∂μ) ≤
      4 ^ 5 * (∫ y, axialCurvatureKernel t (s y) (ρ y) ∂μ) := by
  constructor
  · rw [← integral_div]
    apply integral_mono_ae (hKi.div_const _) hKj
    filter_upwards [hs] with y hy using (axialCurvatureKernel_quarter (ρ := ρ y) ht hy hv).1
  · rw [← integral_const_mul]
    apply integral_mono_ae hKj (hKi.const_mul _)
    filter_upwards [hs] with y hy using (axialCurvatureKernel_quarter (ρ := ρ y) ht hy hv).2

/-- A quadratic upper bound for the weighted deficit controls both the endpoint and the
unweighted mass. Nonnegativity is needed only in the open interval. -/
theorem deficit_bounds {G : ℝ → ℝ} {t C : ℝ} (ht : 0 < t)
    (hG : IntervalIntegrable G volume 0 t) (hpos : ∀ s ∈ Ioo 0 t, 0 ≤ G s)
    (hquarter : ∀ v ∈ Icc (t / 4) t, G t / 4 ≤ G v ∧ G v ≤ 4 ^ 5 * G t)
    (hdef : (∫ s in 0..t, (t - s) * G s) ≤ C * t ^ 2) :
    G t ≤ 32 * C ∧ (∫ s in 0..t, G s) ≤ 16386 * C * t := by
  let w := fun s : ℝ ↦ (t - s) * G s
  have hw : IntervalIntegrable w volume 0 t :=
    hG.continuousOn_mul (continuous_const.sub continuous_id).continuousOn
  have restrictInt {f : ℝ → ℝ} {a b : ℝ} (hf : IntervalIntegrable f volume 0 t)
      (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ t) : IntervalIntegrable f volume a b :=
    hf.mono_set (by rw [uIcc_of_le hab, uIcc_of_le ht.le]; exact Icc_subset_Icc ha hb)
  have hwpos : 0 ≤ᵐ[volume.restrict (Ioc 0 t)] w := by
    apply (ae_restrict_iff' measurableSet_Ioc).2
    apply Filter.Eventually.of_forall
    intro s hs
    rcases eq_or_lt_of_le hs.2 with h | h
    · simp [w, h]
    · exact mul_nonneg (sub_nonneg.mpr h.le) (hpos _ ⟨hs.1, h⟩)
  have segment {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ t) :
      (∫ s in a..b, w s) ≤ C * t ^ 2 :=
    (intervalIntegral.integral_mono_interval ha hab hb hwpos hw).trans hdef
  have hmid := intervalIntegral.integral_mono_on (show t / 4 ≤ t / 2 by linarith)
    (intervalIntegrable_const (μ := volume) (c := (t / 2) * (G t / 4)))
    (restrictInt hw (by linarith) (by linarith) (by linarith)) (by
      intro s hs
      have hsG := (hquarter s ⟨hs.1, by linarith [hs.2]⟩).1
      calc
        _ ≤ (t / 2) * G s := mul_le_mul_of_nonneg_left hsG (by linarith)
        _ ≤ w s := mul_le_mul_of_nonneg_right (by linarith [hs.2])
          (hpos s ⟨by linarith [hs.1], by linarith [hs.2]⟩))
  rw [intervalIntegral.integral_const, smul_eq_mul] at hmid
  have hend : G t ≤ 32 * C := by
    apply le_of_mul_le_mul_right (a := t ^ 2) _ (pow_pos ht 2)
    nlinarith only [hmid.trans (segment (by linarith) (by linarith) (by linarith))]
  have hleft := intervalIntegral.integral_mono_on_of_le_Ioo (show 0 ≤ t / 2 by linarith)
    ((restrictInt hG le_rfl (by linarith) (by linarith)).const_mul (t / 2))
    (restrictInt hw le_rfl (by linarith) (by linarith)) (by
      intro s hs
      exact mul_le_mul_of_nonneg_right (by linarith [hs.2])
        (hpos s ⟨hs.1, by linarith [hs.2]⟩))
  rw [intervalIntegral.integral_const_mul] at hleft
  have hfirst : (∫ s in 0..t / 2, G s) ≤ 2 * C * t := by
    apply le_of_mul_le_mul_left (a := t) _ ht
    nlinarith only [hleft.trans (segment le_rfl (by linarith) (by linarith))]
  have hright := intervalIntegral.integral_mono_on (show t / 2 ≤ t by linarith)
    (restrictInt hG (by linarith) (by linarith) le_rfl)
    (intervalIntegrable_const (μ := volume) (c := 4 ^ 5 * G t)) (by
      intro s hs
      exact (hquarter s ⟨by linarith [hs.1], hs.2⟩).2)
  rw [intervalIntegral.integral_const, smul_eq_mul] at hright
  refine ⟨hend, ?_⟩
  rw [← intervalIntegral.integral_add_adjacent_intervals
    (restrictInt hG le_rfl (by linarith : 0 ≤ t / 2) (by linarith))
    (restrictInt hG (by linarith) (by linarith) le_rfl)]
  nlinarith only [hfirst, hright, mul_le_mul_of_nonneg_right hend ht.le]

end Schiffer.Gain
