import OneWaveHankelIntegral

/-! # Integrating the moment recurrence and obtaining the order-zero equation -/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

theorem tail_zero (n : ℕ) {b : ℝ} (hb : 0 < b) :
    Tendsto (fun t : ℝ => t^n * exp (-b*t^2)) atTop (𝓝 0) := by
  have h := (rpow_mul_exp_neg_mul_sq_isLittleO_exp_neg hb (n:ℝ)).trans_tendsto
    (tendsto_exp_atBot.comp (tendsto_id.const_mul_atTop_of_neg
      (by norm_num : -(1/2:ℝ) < 0)))
  simpa only [rpow_natCast] using h

private def endpoint (z : ℂ) (t : ℝ) := (t:ℂ) * root t * cexp (-z*(t:ℂ)^2)

private theorem endpoint_zero {z : ℂ} (hz : 0 < z.re) : Tendsto (endpoint z) atTop (𝓝 0) := by
  have h := (tail_zero 3 hz).add ((tail_zero 1 hz).const_mul 2)
  rw [mul_zero,add_zero] at h
  apply tendsto_zero_iff_norm_tendsto_zero.mpr
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) _ h
  filter_upwards [eventually_ge_atTop (0:ℝ)] with t ht
  have h₁ : ‖root t‖ ≤ t^2+2 := by
    calc
      _ ≤ ‖root t‖^2 := by nlinarith [root_one t]
      _ = ‖(t:ℂ)^2-2*I‖ := by rw [← norm_pow,root_sq]
      _ ≤ _ := by
        apply (norm_sub_le ..).trans
        rw [norm_pow,norm_real,Real.norm_of_nonneg ht]
        simp
  simp only [endpoint,norm_mul,norm_real,Real.norm_of_nonneg ht,norm_cexp_neg_mul_sq]
  exact (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h₁ ht) (exp_pos _).le).trans_eq
    (by ring)

private def differential (z : ℂ) (t : ℝ) :=
  2 * (term 1 z t - I*term 0 z t - z*term 2 z t + (2*I*z)*term 1 z t)

private theorem endpoint_deriv (z : ℂ) (t : ℝ) :
    HasDerivAt (endpoint z) (differential z t) t := by
  have ht : HasDerivAt (fun u : ℝ => (u:ℂ)) 1 t := (hasDerivAt_id' (t:ℂ)).comp_ofReal
  have he := (((hasDerivAt_pow 2 (t:ℂ)).const_mul (-z)).cexp).comp_ofReal
  convert (ht.mul (root_deriv t)).mul he using 1
  simp only [differential,term,Nat.cast_ofNat,Nat.reduceSub,pow_one,Nat.reduceMul,pow_zero,Pi.mul_apply]
  field_simp [root_ne]
  linear_combination (-1 + 2*z*(t:ℂ)^2) * root_sq t

theorem moment_recurrence {z : ℂ} (hz : 0 < z.re) :
    moment 1 z - I*moment 0 z - z*moment 2 z + (2*I*z)*moment 1 z = 0 := by
  have h₀ := (term_integrable 0 hz).const_mul I
  have h₁ := term_integrable 1 hz
  have h₂ := (term_integrable 2 hz).const_mul z
  have h₃ := h₁.const_mul (2*I*z)
  have h := integral_Ioi_of_hasDerivAt_of_tendsto' (a:=0) (f:=endpoint z) (f':=differential z)
    (fun t _ => endpoint_deriv z t) ((((h₁.sub' h₀).sub' h₂).add h₃).const_mul _) (endpoint_zero hz)
  unfold differential at h
  rw [integral_const_mul,integral_add ((h₁.sub' h₀).sub' h₂) h₃,integral_sub (h₁.sub' h₀) h₂,
    integral_sub h₁ h₀,integral_const_mul,integral_const_mul,integral_const_mul] at h
  simpa only [endpoint,ofReal_zero,zero_mul,sub_zero,mul_eq_zero,OfNat.ofNat_ne_zero,false_or]
    using h

def factor : ℂ := -4*I/(π:ℂ)
def zeroMode (z : ℂ) := factor * cexp (I*z) * moment 0 z
def oneMode (z : ℂ) := factor * cexp (I*z) * (moment 1 z - I*moment 0 z)

theorem wave_deriv (z : ℂ) :
    HasDerivAt (fun w => factor * cexp (I*w)) (I * (factor * cexp (I*z))) z := by
  convert (((hasDerivAt_id' z).const_mul I).cexp.const_mul factor) using 1
  ring

theorem zero_deriv {z : ℂ} (hz : 0 < z.re) : HasDerivAt zeroMode (-oneMode z) z := by
  convert (wave_deriv z).mul (moment_deriv 0 hz) using 1
  simp only [oneMode,Nat.zero_add]
  ring

theorem one_deriv {z : ℂ} (hz : 0 < z.re) :
    HasDerivAt oneMode (zeroMode z - oneMode z/z) z := by
  have hn : z ≠ 0 := fun h => by simp [h] at hz
  convert (wave_deriv z).mul ((moment_deriv 1 hz).sub ((moment_deriv 0 hz).const_mul I)) using 1
  simp only [oneMode,zeroMode,Nat.zero_add,Nat.reduceAdd,Pi.sub_apply]
  field_simp
  linear_combination -factor * moment_recurrence hz +
    (factor * z * moment 0 z) * Complex.I_sq

end OneWave.Hankel
