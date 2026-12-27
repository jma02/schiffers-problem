import OneWaveRootPassage

/-! # A negative reference profile at radius four -/

open Set Filter Topology
noncomputable section

namespace OneWave.RegularBessel

/-- At radius four the first six Taylor coefficients already determine the
sign of the regular order-one Bessel function. -/
theorem J_one_four_neg : J 1 4 < 0 := by
  let term (k : ℕ) : ℝ := coeff 1 k * 16^k
  have series : HasSum term (profile 1 16).re := by
    convert Complex.reCLM.hasSum (hasSum_profile 1 16) using 1
    ext k
    simp [term,← Complex.ofReal_ofNat,← Complex.ofReal_pow]
  have step (j : ℕ) (hj : 6 ≤ j) : |term (j+1)| ≤ |term j| / 2 := by
    have recurrence : ((j:ℝ)+1)*((j:ℝ)+2)*term (j+1) = -4*term j := by
      simp only [term,pow_succ]
      linear_combination (4*(16:ℝ)^j) * coeff_step 1 j
    have ab := congrArg abs recurrence
    have pos : 0 ≤ ((j:ℝ)+1)*((j:ℝ)+2) := by positivity
    rw [abs_mul _ (term (j+1)),abs_of_nonneg pos,abs_mul (-4) (term j)] at ab
    norm_num only [abs_of_neg (by norm_num : (-4:ℝ) < 0),neg_neg] at ab
    have hj' : (6:ℝ) ≤ j := by exact_mod_cast hj
    have factor : 8 ≤ ((j:ℝ)+1)*((j:ℝ)+2) := by nlinarith [sq_nonneg (j:ℝ)]
    linarith only [ab,mul_le_mul_of_nonneg_right factor (abs_nonneg (term (j+1)))]
  have tail (k : ℕ) : ‖term (k+6)‖ ≤ (1/512:ℝ)*(1/2)^k := by
    rw [Real.norm_eq_abs]
    induction k with
    | zero => norm_num [term,coeff,Nat.factorial_succ]
    | succ k ih =>
      rw [show k+1+6 = (k+6)+1 by omega,pow_succ]
      linarith only [step (k+6) (by omega),ih]
  have geom := (hasSum_geometric_of_lt_one (by norm_num : (0:ℝ) ≤ 1/2)
    (by norm_num : (1/2:ℝ) < 1)).mul_left (1/512:ℝ)
  have bound := ((hasSum_nat_add_iff' 6).mpr series).norm_le_of_bounded geom tail
  rw [Real.norm_eq_abs] at bound
  have upper := (abs_le.mp bound).2
  norm_num [Finset.sum_range_succ,term,coeff,Nat.factorial_succ] at upper
  have neg : (profile 1 16).re < 0 := by linarith only [upper]
  norm_num [J,Jc,← Complex.ofReal_ofNat,← Complex.ofReal_div,Complex.mul_re]
  rw [show ((4:ℝ):ℂ)^2 = 16 by norm_num]
  linarith only [neg]

end OneWave.RegularBessel

namespace OneWave.Reference
open Hankel

/-- The quadrature correction tends to zero at a shrinking inner root, so the
strict sign at four persists for the fitted reference profile. -/
theorem eventually_profile_four_neg :
    ∀ᶠ a : ℝ in 𝓝[>] 0, profile (realH 1) (-(realH 1 a).re/(realH 1 a).im) 4 < 0 := by
  have lim : Tendsto (fun a : ℝ => profile (realH 1) (-(realH 1 a).re/(realH 1 a).im) 4)
      (𝓝[>] 0) (𝓝 (realH 1 4).re) := by
    simpa only [profile,zero_mul,add_zero] using
      (tendsto_const_nhds (x:=(realH 1 4).re)).add
        (inner_coefficient_tendsto_zero.mul_const (realH 1 4).im)
  exact lim.eventually_lt_const ((regular 1 (by norm_num : 0 < (4:ℝ))) ▸ RegularBessel.J_one_four_neg)

end OneWave.Reference
