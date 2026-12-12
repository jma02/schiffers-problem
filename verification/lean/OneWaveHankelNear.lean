import OneWaveHankelFar

/-!
# The logarithmic singularity and its normalization

The derivative error is integrable. After the substitution r = u²,
subtracting the principal logarithm leaves a Lipschitz function on (0,1].
-/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

open DiskGeometry

def nearConstant := ‖factor‖ * (sqrt π + sqrt π/2 + 1/2)

theorem near_nonneg : 0 ≤ nearConstant := by unfold nearConstant; positivity

theorem zero_near_bound {r : ℝ} (hr : 0 < r) :
    ‖(r:ℂ)*zeroMode r‖ ≤ ‖factor‖*(sqrt π/2)*sqrt r := by
  rw [zeroMode,mul_comm I (r:ℂ),← show cis r = cexp ((r:ℂ)*I) from rfl,norm_mul,norm_mul,
    norm_mul,cis_norm,mul_one,norm_real,Real.norm_of_nonneg hr.le]
  apply (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (zero_rough hr)
    (norm_nonneg _)) hr.le).trans_eq
  have hp := (sqrt_pos.mpr hr).ne'
  field_simp
  rw [sq_sqrt hr.le,mul_comm]

theorem one_near_bound {r : ℝ} (hr : 0 < r) (hr' : r ≤ 1) :
    ‖(r:ℂ)*oneMode r-factor/2‖ ≤ nearConstant*sqrt r := by
  have hr₀ : (r:ℂ) ≠ 0 := by exact_mod_cast hr.ne'
  have hs := sqrt_pos.mpr hr
  have e : (r:ℂ)*oneMode r-factor/2 =
      factor * (cis r * ((r:ℂ)*(moment 1 r - (2*(r:ℂ))⁻¹) - I*((r:ℂ)*moment 0 r)) +
        (cis r-1)/2) := by
    unfold oneMode cis
    rw [mul_comm I (r:ℂ)]
    field_simp
    ring
  have ha : ‖(r:ℂ)*(moment 1 r - (2*(r:ℂ))⁻¹)‖ ≤ sqrt π * sqrt r := by
    rw [norm_mul,norm_real,Real.norm_of_nonneg hr.le]
    apply (mul_le_mul_of_nonneg_left (one_near hr) hr.le).trans_eq
    field_simp
    rw [sq_sqrt hr.le]
  have hb : ‖(r:ℂ)*moment 0 r‖ ≤ sqrt π/2*sqrt r := by
    rw [norm_mul,norm_real,Real.norm_of_nonneg hr.le]
    apply (mul_le_mul_of_nonneg_left (zero_rough hr) hr.le).trans_eq
    field_simp
    rw [sq_sqrt hr.le]
  have hc : ‖cis r-1‖ ≤ sqrt r := by
    have hl : ‖cis r-1‖ ≤ r := by
      simpa [cis,abs_of_pos hr] using cis_lipschitz r 0
    exact hl.trans (by nlinarith [sqrt_le_one.mpr hr',sq_sqrt hr.le])
  rw [e,norm_mul,nearConstant,mul_assoc]
  apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
  apply (norm_add_le _ _).trans
  rw [norm_mul,cis_norm,one_mul,norm_div,Complex.norm_ofNat,add_mul,add_mul]
  apply add_le_add
  · apply (norm_sub_le _ _).trans
    rw [norm_mul I,norm_I,one_mul]
    exact add_le_add ha hb
  · linarith

theorem zero_near_limit :
    Tendsto (fun r : ℝ => (r:ℂ)*zeroMode r) (𝓝[>] 0) (𝓝 0) := by
  apply tendsto_zero_iff_norm_tendsto_zero.mpr
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _)
    (Eventually.mono self_mem_nhdsWithin (fun _ h => zero_near_bound h))
  exact tendsto_nhdsWithin_of_tendsto_nhds
    (by simpa using (continuous_sqrt.tendsto (0:ℝ)).const_mul (‖factor‖*(sqrt π/2)))

theorem one_near_limit :
    Tendsto (fun r : ℝ => (r:ℂ)*oneMode r) (𝓝[>] 0) (𝓝 (-2*I/(π:ℂ))) := by
  rw [show -2*I/(π:ℂ) = factor/2 by unfold factor; ring]
  apply tendsto_iff_norm_sub_tendsto_zero.mpr
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) _
    (show Tendsto (fun r : ℝ => nearConstant*sqrt r) (𝓝[>] 0) (𝓝 0) from
      tendsto_nhdsWithin_of_tendsto_nhds
        (by simpa using (continuous_sqrt.tendsto (0:ℝ)).const_mul nearConstant))
  filter_upwards [self_mem_nhdsWithin,mem_nhdsWithin_of_mem_nhds
    (gt_mem_nhds (by norm_num : (0:ℝ)<1))] with r hr h
  exact one_near_bound hr h.le

private def remainder (u : ℝ) := zeroMode ((u:ℂ)^2) + factor * (log u:ℂ)

private theorem remainder_deriv {u : ℝ} (hu : 0 < u) :
    HasDerivAt remainder ((-2/(u:ℂ))*((u:ℂ)^2*oneMode ((u:ℂ)^2) - factor/2)) u := by
  have hu' : (u:ℂ) ≠ 0 := by exact_mod_cast hu.ne'
  have hs : 0 < ((u:ℂ)^2).re := by rw [← ofReal_pow,ofReal_re]; positivity
  have hd := ((zero_deriv hs).comp (u:ℂ) (hasDerivAt_pow 2 (u:ℂ))).comp_ofReal
  convert hd.fun_add ((Real.hasDerivAt_log hu.ne').ofReal_comp.const_mul factor) using 1
  simp only [Nat.cast_ofNat,Nat.reduceSub,pow_one,ofReal_inv]
  field_simp
  ring

private theorem remainder_bound {u : ℝ} (hu : 0 < u) (hu' : u ≤ 1) :
    ‖deriv remainder u‖ ≤ 2*nearConstant := by
  rw [(remainder_deriv hu).deriv,norm_mul,norm_div,norm_neg,Complex.norm_ofNat,
    norm_real,Real.norm_of_nonneg hu.le,← ofReal_pow]
  apply (mul_le_mul_of_nonneg_left
    (one_near_bound (pow_pos hu 2) (by nlinarith)) (by positivity : 0 ≤ 2/u)).trans_eq
  rw [sqrt_sq hu.le]
  field_simp

theorem logarithm :
    ∃ B ≥ 0, ∀ r : ℝ, 0 < r → r ≤ 1 →
      ‖zeroMode r - (-I)*((2/π)*log (1/r):ℝ)‖ ≤ B := by
  refine ⟨2*nearConstant+‖remainder 1‖,add_nonneg (mul_nonneg zero_le_two near_nonneg)
    (norm_nonneg _),?_⟩
  intro r hr hr'
  have hs := sqrt_pos.mpr hr
  have hs' := sqrt_le_one.mpr hr'
  have he : zeroMode r - (-I)*((2/π)*log (1/r):ℝ) = remainder (sqrt r) := by
    have hl := log_pow (sqrt r) 2
    rw [sq_sqrt hr.le] at hl
    rw [remainder,← ofReal_pow,sq_sqrt hr.le,one_div,Real.log_inv,hl]
    unfold factor
    push_cast
    ring
  rw [he]
  have h := (convex_Ioc (0:ℝ) 1).norm_image_sub_le_of_norm_deriv_le
    (fun u hu => (remainder_deriv hu.1).differentiableAt)
    (fun u hu => remainder_bound hu.1 hu.2) ⟨zero_lt_one,le_rfl⟩ ⟨hs,hs'⟩
  apply (norm_le_norm_sub_add _ (remainder 1)).trans
  apply add_le_add_right
  apply h.trans
  apply mul_le_of_le_one_right (mul_nonneg zero_le_two near_nonneg)
  rw [Real.norm_eq_abs,abs_le]
  constructor <;> linarith

end OneWave.Hankel
