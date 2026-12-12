import OneWaveHankelBounds
import OneWaveHankelTranslate

/-! # Outgoing amplitudes obtained from the integral, with the error uniform in radius -/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

open DiskGeometry

def κ : ℂ := factor * (root 0)⁻¹ * ((sqrt π:ℂ)/2)

theorem factor_norm : ‖factor‖ = 4/π := by
  rw [factor,norm_div,norm_mul,norm_neg,norm_I,mul_one,norm_real,Real.norm_of_nonneg pi_pos.le]
  norm_num

theorem κ_norm : ‖κ‖^2 = 2/π := by
  rw [κ,norm_mul,norm_mul,factor_norm,norm_inv,norm_div,norm_real,
    Real.norm_of_nonneg (sqrt_nonneg _),Complex.norm_ofNat,mul_pow,mul_pow,inv_pow,root_zero_norm,
    div_pow (sqrt π),sq_sqrt pi_pos.le]
  field_simp [pi_ne_zero]
  ring

theorem κ_ne : κ ≠ 0 := by
  have he := κ_norm
  intro hz
  rw [hz,norm_zero,zero_pow (by decide : 2 ≠ 0)] at he
  exact (div_pos (by norm_num) pi_pos).ne he

theorem zero_estimate {r : ℝ} (hr : 0 < r) :
    ‖zeroMode r - (κ/(sqrt r:ℂ))*cis r‖ ≤ (‖factor‖*sqrt (2*π))/(r*sqrt r) := by
  have he : zeroMode r - (κ/(sqrt r:ℂ))*cis r =
      (factor * cis r) * (moment 0 r - (root 0)⁻¹*((sqrt π:ℂ)/(2*(sqrt r:ℂ)))) := by
    unfold zeroMode κ cis
    rw [mul_comm I (r:ℂ)]
    ring
  rw [he,norm_mul,norm_mul,cis_norm,mul_one,mul_div_assoc]
  exact mul_le_mul_of_nonneg_left (zero_far hr) (norm_nonneg _)

theorem zero_outgoing : RadialAsymptotic (fun r => zeroMode r) κ :=
  ⟨_,by positivity,1,fun _ hr => zero_estimate (zero_lt_one.trans_le hr)⟩

theorem one_outgoing : RadialAsymptotic (fun r => oneMode r) (-I*κ) := by
  refine ⟨2*(‖factor‖*sqrt (2*π)),by positivity,1,fun r hr => ?_⟩
  have hp := zero_lt_one.trans_le hr
  have he : oneMode r - ((-I*κ)/(sqrt r:ℂ))*cis r =
      factor * cis r * moment 1 r - I * (zeroMode r - (κ/(sqrt r:ℂ))*cis r) := by
    unfold oneMode zeroMode cis
    rw [mul_comm I (r:ℂ)]
    ring
  rw [he]
  apply (norm_sub_le _ _).trans
  rw [norm_mul,norm_mul,norm_mul,cis_norm,mul_one,norm_I,one_mul,two_mul,add_div]
  apply add_le_add _ (zero_estimate hp)
  rw [mul_div_assoc]
  exact mul_le_mul_of_nonneg_left (one_far hp) (norm_nonneg _)

/-- Remove the oscillatory factor before taking the limit. -/
theorem dephase {H : ℝ → ℂ} {c : ℂ} (h : RadialAsymptotic H c) :
    Tendsto (fun r : ℝ => (sqrt r:ℂ) * H r / cis r) atTop (𝓝 c) := by
  obtain ⟨A,_,R,err⟩ := h
  apply tendsto_iff_norm_sub_tendsto_zero.mpr
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) _
    (tendsto_const_nhds.div_atTop (a:=A) tendsto_id)
  filter_upwards [eventually_ge_atTop R, eventually_gt_atTop (0:ℝ)] with r hr hp
  have hn := (sqrt_pos.mpr hp).ne'
  have hn' : (sqrt r:ℂ) ≠ 0 := by exact_mod_cast hn
  have he : cis r ≠ 0 := norm_pos_iff.mp (by rw [cis_norm]; exact zero_lt_one)
  rw [show (sqrt r:ℂ)*H r/cis r - c = (sqrt r:ℂ)*(H r-(c/(sqrt r:ℂ))*cis r)/cis r by
    field_simp,norm_div,norm_mul,norm_real,Real.norm_of_nonneg (sqrt_nonneg _),cis_norm,div_one]
  exact (mul_le_mul_of_nonneg_left (err r hr) (sqrt_nonneg r)).trans_eq (by dsimp; field_simp)

end OneWave.Hankel
