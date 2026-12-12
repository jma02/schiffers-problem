import OneWaveHankelEquation

/-! # Explicit error estimates for the two Gaussian moments

The expansion at infinity uses the constant value of the kernel at
zero. For the singular behaviour at the origin we use the linear
approximation of the second moment integrand at infinity.
-/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

theorem root_zero_norm : ‖root 0‖ ^ 2 = 2 := by
  rw [← norm_pow,root_sq]
  simp

theorem root_zero_re : (root 0).re = 1 := by
  rw [root,cpow_inv_two_re]
  norm_num

theorem kernel_quadratic {t : ℝ} (ht : 0 ≤ t) :
    ‖(root t)⁻¹ - (root 0)⁻¹‖ ≤ t^2 := by
  have ha : 1 ≤ ‖root t+root 0‖ := by
    apply le_trans _ (re_le_norm _)
    rw [add_re,root_zero_re]
    exact le_add_of_nonneg_left (root_re t)
  have hs : ‖root t-root 0‖ ≤ t^2 := by
    calc
      _ ≤ ‖root t-root 0‖*‖root t+root 0‖ := le_mul_of_one_le_right (norm_nonneg _) ha
      _ = _ := by
        rw [←norm_mul,mul_comm,← sq_sub_sq,root_sq,root_sq,ofReal_zero,zero_pow (by decide : 2 ≠ 0),
          sub_sub_sub_cancel_right,sub_zero,norm_pow,norm_real,Real.norm_of_nonneg ht]
  rw [inv_sub_inv (root_ne _) (root_ne _),norm_div,norm_mul,norm_sub_rev]
  exact (div_le_self (norm_nonneg _) (one_le_mul_of_one_le_of_one_le (root_one _) (root_one _))).trans hs

theorem kernel_linear {t : ℝ} (ht : 0 ≤ t) :
    ‖(t:ℂ)^2/root t - t‖ ≤ 2 := by
  have ha : t ≤ ‖(t:ℂ)+root t‖ := by
    apply le_trans _ (re_le_norm _)
    rw [add_re,ofReal_re]
    exact le_add_of_nonneg_right (root_re t)
  rw [div_sub' (root_ne _),norm_div]
  apply (div_le_self (norm_nonneg _) (root_one _)).trans
  rw [show (t:ℂ)^2-root t*t = (t:ℂ)*(t-root t) by ring,norm_mul,norm_real,Real.norm_of_nonneg ht]
  apply (mul_le_mul_of_nonneg_right ha (norm_nonneg _)).trans_eq
  rw [←norm_mul,←sq_sub_sq,root_sq,sub_sub_cancel]
  simp

theorem mass (r : ℝ) :
    ∫ t in Ioi (0:ℝ), exp (-r*t^2) = sqrt π/(2*sqrt r) := by
  rw [integral_gaussian_Ioi,sqrt_div pi_pos.le]
  ring

theorem cmass (r : ℝ) :
    ∫ t in Ioi (0:ℝ), cexp (-(r:ℂ)*(t:ℂ)^2) = (sqrt π:ℂ)/(2*(sqrt r:ℂ)) := by
  have h := congrArg (fun x : ℝ => (x:ℂ)) (mass r)
  dsimp only at h
  rw [←integral_complex_ofReal] at h
  simpa only [ofReal_exp,ofReal_mul,ofReal_neg,ofReal_pow,ofReal_div,ofReal_ofNat] using h

theorem error_integral {r : ℝ} (hr : 0 < r) :
    ∫ t in Ioi (0:ℝ), t^2*exp (-r*t^2) ≤ sqrt (2*π)/(r*sqrt r) := by
  calc
    _ ≤ ∫ t in Ioi (0:ℝ), (2/r)*exp (-(r/2)*t^2) := by
      apply integral_mono_ae (integrable_gauss 2 hr)
        ((integrable_exp_neg_mul_sq (half_pos hr)).integrableOn.const_mul (2/r))
      filter_upwards with t
      have h := (le_add_of_nonneg_right zero_le_one).trans (add_one_le_exp (r/2*t^2))
      have h' : t^2 ≤ (2/r)*exp (r/2*t^2) :=
        (show t^2 = (2/r)*(r/2*t^2) by field_simp).trans_le
          (mul_le_mul_of_nonneg_left h (by positivity))
      apply (mul_le_mul_of_nonneg_right h' (exp_pos (-r*t^2)).le).trans_eq
      rw [mul_assoc,← Real.exp_add,show r/2*t^2 + -r*t^2 = -(r/2)*t^2 by ring]
    _ = _ := by
      rw [integral_const_mul,integral_gaussian_Ioi,show π/(r/2)=2*π/r by ring,
        sqrt_div (by positivity)]
      ring

theorem zero_rough {r : ℝ} (hr : 0 < r) :
    ‖moment 0 r‖ ≤ sqrt π/(2*sqrt r) := by
  rw [← mass]
  apply norm_integral_le_of_norm_le (integrable_exp_neg_mul_sq hr).integrableOn
  filter_upwards [ae_restrict_mem (μ:=volume) measurableSet_Ioi] with t ht
  simpa using term_le 0 (z:=(r:ℂ)) (b:=r) le_rfl ht.le

theorem one_far {r : ℝ} (hr : 0 < r) :
    ‖moment 1 r‖ ≤ sqrt (2*π)/(r*sqrt r) := by
  apply le_trans _ (error_integral hr)
  apply norm_integral_le_of_norm_le (integrable_gauss 2 hr)
  filter_upwards [ae_restrict_mem (μ:=volume) measurableSet_Ioi] with t ht
  exact term_le 1 (z:=(r:ℂ)) le_rfl ht.le

theorem zero_far {r : ℝ} (hr : 0 < r) :
    ‖moment 0 r - (root 0)⁻¹*((sqrt π:ℂ)/(2*(sqrt r:ℂ)))‖ ≤ sqrt (2*π)/(r*sqrt r) := by
  rw [moment,←cmass,←integral_const_mul,←integral_sub (term_integrable 0 hr)
    ((integrable_cexp_neg_mul_sq (b:=(r:ℂ)) hr).integrableOn.const_mul _)]
  apply le_trans _ (error_integral hr)
  apply norm_integral_le_of_norm_le (integrable_gauss 2 hr)
  filter_upwards [ae_restrict_mem (μ:=volume) measurableSet_Ioi] with t ht
  rw [term, Nat.mul_zero,pow_zero,one_mul,div_eq_inv_mul,←sub_mul,norm_mul,norm_cexp_neg_mul_sq,ofReal_re]
  exact mul_le_mul_of_nonneg_right (kernel_quadratic ht.le) (exp_pos _).le

theorem one_near {r : ℝ} (hr : 0 < r) :
    ‖moment 1 r - (2*(r:ℂ))⁻¹‖ ≤ sqrt π/sqrt r := by
  rw [moment,←integral_mul_cexp_neg_mul_sq (b:=(r:ℂ)) hr,←integral_sub (term_integrable 1 hr)
    (integrable_mul_cexp_neg_mul_sq (b:=(r:ℂ)) hr).integrableOn]
  have h := (integrable_exp_neg_mul_sq hr).integrableOn (s:=Ioi (0:ℝ))
  apply le_trans _ (show ∫ t in Ioi (0:ℝ), 2*exp (-r*t^2) ≤ sqrt π/sqrt r by
    rw [integral_const_mul,mass]; exact le_of_eq (by ring))
  apply norm_integral_le_of_norm_le (h.const_mul 2)
  filter_upwards [ae_restrict_mem (μ:=volume) measurableSet_Ioi] with t ht
  rw [term, Nat.mul_one,mul_div_right_comm,← sub_mul,norm_mul,norm_cexp_neg_mul_sq,ofReal_re]
  exact mul_le_mul_of_nonneg_right (kernel_linear ht.le) (exp_pos _).le

end OneWave.Hankel
