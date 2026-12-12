import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.Complex.CauchyIntegral

/-!
# The Gaussian integral for the outgoing cylindrical wave

We work in the right half-plane. Our integral has no singularity at
the lower endpoint. We need only a Gaussian majorant to differentiate it
and a single integration by parts to obtain the Bessel equation.
-/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

def root (t : ℝ) : ℂ := ((t:ℂ)^2 - 2*I) ^ (2⁻¹ : ℂ)

theorem root_sq (t : ℝ) : root t ^ 2 = (t:ℂ)^2 - 2*I := cpow_ofNat_inv_pow _ 2

theorem root_re (t : ℝ) : 0 ≤ (root t).re := by
  rw [root,cpow_inv_two_re]
  exact sqrt_nonneg _

theorem root_large (t : ℝ) : 2 ≤ ‖root t‖^2 := by
  rw [← norm_pow,root_sq]
  apply le_trans _ (abs_im_le_norm _)
  norm_num [← ofReal_pow]

theorem root_one (t : ℝ) : 1 ≤ ‖root t‖ := by
  nlinarith [root_large t,norm_nonneg (root t)]

theorem root_ne (t : ℝ) : root t ≠ 0 :=
  norm_pos_iff.mp (zero_lt_one.trans_le (root_one t))

theorem root_lower (t : ℝ) : t ≤ ‖root t‖ := by
  have h := re_le_norm ((t:ℂ)^2-2*I)
  rw [← root_sq,norm_pow,root_sq] at h
  simp [← ofReal_pow] at h
  nlinarith [norm_nonneg (root t)]

theorem root_deriv (t : ℝ) : HasDerivAt root ((t:ℂ)/root t) t := by
  let g := fun z : ℂ => (z^2 - 2*I) ^ (2⁻¹:ℂ)
  have hs : (t:ℂ)^2-2*I ∈ slitPlane :=
    mem_slitPlane_iff.mpr (.inr (by norm_num [← ofReal_pow]))
  have h : DifferentiableAt ℂ g t :=
    ((differentiableAt_id.pow 2).sub_const (2*I)).cpow_const hs
  have hg : HasDerivAt root (deriv g t) t := h.hasDerivAt.comp_ofReal
  have he := (hg.pow 2).unique (show HasDerivAt (root^2) (2*(t:ℂ)) t by
    have eq : root^2 = fun u : ℝ => (u:ℂ)^2 - 2*I := funext root_sq
    rw [eq]
    simpa using ((hasDerivAt_pow 2 (t:ℂ)).sub_const (2*I)).comp_ofReal)
  simp only [Nat.cast_ofNat, Nat.reduceSub, pow_one] at he
  rw [show (t:ℂ)/root t = deriv g t from (div_eq_iff (root_ne t)).mpr (by linear_combination -he/2)]
  exact hg

theorem root_continuous : Continuous root :=
  continuous_iff_continuousAt.mpr fun t => (root_deriv t).continuousAt

def term (n : ℕ) (z : ℂ) (t : ℝ) :=
  ((t:ℂ)^(2*n) * cexp (-z*(t:ℂ)^2)) / root t

def moment (n : ℕ) (z : ℂ) := ∫ t in Ioi (0:ℝ), term n z t

theorem term_continuous (n : ℕ) (z : ℂ) : Continuous (term n z) :=
  Continuous.div (by fun_prop) root_continuous root_ne

theorem term_le (n : ℕ) {z : ℂ} {b : ℝ} (hb : b ≤ z.re) {t : ℝ} (ht : 0 ≤ t) :
    ‖term n z t‖ ≤ t^(2*n)*exp (-b*t^2) := by
  rw [term,norm_div,norm_mul,norm_pow,norm_real,Real.norm_of_nonneg ht,norm_cexp_neg_mul_sq]
  apply (div_le_self (by positivity) (root_one _)).trans
  exact mul_le_mul_of_nonneg_left (exp_le_exp.mpr (mul_le_mul_of_nonneg_right (neg_le_neg hb)
    (sq_nonneg _))) (by positivity)

theorem integrable_gauss (n : ℕ) {b : ℝ} (hb : 0 < b) :
    IntegrableOn (fun t : ℝ => t^n * exp (-b*t^2)) (Ioi 0) := by
  simpa only [rpow_natCast] using integrableOn_rpow_mul_exp_neg_mul_sq hb
    (show -1 < (n:ℝ) by linarith [Nat.cast_nonneg (α:=ℝ) n])

theorem term_integrable (n : ℕ) {z : ℂ} (hz : 0 < z.re) :
    IntegrableOn (term n z) (Ioi 0) := by
  apply (integrable_gauss (2*n) hz).mono' (term_continuous n z).aestronglyMeasurable
  filter_upwards [ae_restrict_mem (μ:=volume) measurableSet_Ioi] with t ht
  exact term_le n le_rfl ht.le

theorem term_deriv (n : ℕ) (z : ℂ) (t : ℝ) :
    HasDerivAt (fun w => term n w t) (-term (n+1) z t) z := by
  convert ((((hasDerivAt_id' z).neg.mul_const ((t:ℂ)^2)).cexp.const_mul
    ((t:ℂ)^(2*n))).div_const (root t)) using 1
  simp only [term,mul_add,mul_one,pow_add,Pi.neg_apply]
  ring

theorem moment_deriv (n : ℕ) {z : ℂ} (hz : 0 < z.re) :
    HasDerivAt (moment n) (-moment (n+1) z) z := by
  have he := half_pos hz
  have b := hasDerivAt_integral_of_dominated_loc_of_deriv_le (F:=term n)
    (F':=fun w t => -term (n+1) w t) he
    (Eventually.of_forall fun w => (term_continuous n w).aestronglyMeasurable)
    (term_integrable n hz) (term_continuous (n+1) z).neg.aestronglyMeasurable
    (bound:=fun t => t^(2*(n+1))*exp (-(z.re/2)*t^2))
    (by
      filter_upwards [ae_restrict_mem (μ:=volume) measurableSet_Ioi] with t ht w hw
      rw [norm_neg]
      apply term_le _ _ ht.le
      rw [mem_ball,dist_eq_norm_sub'] at hw
      have i := (re_le_norm _).trans hw.le
      rw [sub_re] at i
      linarith only [i])
    (integrable_gauss _ he) (ae_of_all _ (fun t w _ => term_deriv n w t))
  simpa only [integral_neg] using b.2

theorem moment_analytic (n : ℕ) : AnalyticOnNhd ℂ (moment n) {z | 0 < z.re} :=
  DifferentiableOn.analyticOnNhd
    (fun _ h => (moment_deriv n h).differentiableAt.differentiableWithinAt)
    (isOpen_lt continuous_const continuous_re)

end OneWave.Hankel
