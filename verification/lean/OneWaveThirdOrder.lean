import OneWaveHankelOutgoing
import OneWaveDiskFar

/-! # Third-order to first-order outgoing Hankel ratio -/

open Set Filter Topology
open scoped ComplexConjugate
noncomputable section

namespace OneWave.Hankel

open DiskGeometry

/-- Ratio of the third and first outgoing angular modes on a circle. -/
def thirdRatio (r : ℝ) : ℂ := realH 3 r / realH 1 r

theorem thirdRatio_continuous : ContinuousOn thirdRatio (Ioi 0) :=
  fun _ hr ↦ ((real_analytic 3 hr).continuousAt.div (real_analytic 1 hr).continuousAt
    (nonzero 1 hr)).continuousWithinAt

/-- The normalizing factors of orders three and one have ratio eight. -/
theorem thirdRatio_origin :
    Tendsto (fun r : ℝ ↦ (r : ℂ)^2 * thirdRatio r) (𝓝[>] 0) (𝓝 8) := by
  have h := ((D_origin 2).div (D_origin 0) lead_ne).const_mul (8 : ℂ)
  simp only [div_self lead_ne, mul_one] at h
  apply h.congr'
  filter_upwards [self_mem_nhdsWithin (a := (0 : ℝ)) (s := Ioi 0)] with r hr
  have hr' := Complex.ofReal_ne_zero.mpr (show 0 < r from hr).ne'
  have h₃ : scale 3 = 8 := by norm_num [scale, Nat.factorial]
  have h₁ : scale 1 = 1 := by norm_num [scale]
  change 8 * (D 3 r / D 1 r) = _
  simp only [D, h₃, h₁, pow_one, div_one, thirdRatio, realH]
  field_simp [nonzero 1 hr]

/-- Dephasing both outgoing modes gives a phase difference of π. -/
theorem thirdRatio_infty : Tendsto thirdRatio atTop (𝓝 (-1)) := by
  have h₁ : (-Complex.I)^1 * κ ≠ 0 := mul_ne_zero (pow_ne_zero _ (neg_ne_zero.mpr Complex.I_ne_zero)) κ_ne
  have h := (dephase (outgoing.asymptotic_order 3)).div (dephase (outgoing.asymptotic_order 1)) h₁
  have phase : (-Complex.I)^3 * κ / ((-Complex.I)^1 * κ) = -1 := by
    apply (div_eq_iff h₁).mpr
    rw [pow_succ (-Complex.I) 2, neg_sq, Complex.I_sq]
    ring
  rw [phase] at h
  apply h.congr'
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with r hr
  have hroot := Complex.ofReal_ne_zero.mpr (Real.sqrt_pos.mpr hr).ne'
  have hcis : cis r ≠ 0 := norm_ne_zero_iff.mp (by rw [cis_norm]; exact one_ne_zero)
  change ((Real.sqrt r : ℂ) * H 3 r / cis r) / ((Real.sqrt r : ℂ) * H 1 r / cis r) =
    H 3 r / H 1 r
  field_simp [nonzero 1 hr]

/-- The imaginary part is strictly negative at every positive radius. -/
theorem thirdRatio_im {r : ℝ} (hr : 0 < r) :
    (thirdRatio r).im = -8 / (Real.pi * (r^2 * ‖realH 1 r‖^2)) := by
  have hr' := Complex.ofReal_ne_zero.mpr hr.ne'
  have h₁ := nonzero 1 hr
  have expansion : thirdRatio r =
      ((8/r^2-1 : ℝ) : ℂ) - ((4/r : ℝ) : ℂ) * (H 0 r / H 1 r) := by
    change H (1+2) r / H 1 r = _
    rw [recurrence 1, show 1+1=0+2 by decide, recurrence 0]
    push_cast
    field_simp
    ring
  have normIm : (H 0 r / H 1 r).im = (H 0 r * conj (H 1 r)).im / ‖H 1 r‖^2 := by
    rw [Complex.div_im, Complex.mul_im, Complex.conj_im, Complex.conj_re,
      Complex.normSq_eq_norm_sq]
    ring
  have flux := consecutive_flux 0 hr
  change r * (H 0 r * conj (H 1 r)).im = 2 / Real.pi at flux
  rw [expansion, Complex.sub_im, Complex.ofReal_im, zero_sub, Complex.im_ofReal_mul,
    normIm]
  change -(4 / r * ((H 0 r * conj (H 1 r)).im / ‖H 1 r‖^2)) =
    -8 / (Real.pi * (r^2 * ‖H 1 r‖^2))
  field_simp [norm_ne_zero_iff.mpr h₁, Real.pi_ne_zero, hr.ne'] at flux ⊢
  linear_combination -4 * flux

end OneWave.Hankel
