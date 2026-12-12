import OneWaveRegularBessel
import OneWaveRegularRatio

/-! # Order recurrences and uniform estimates for the regular Bessel series -/

noncomputable section
open Filter Set Topology
namespace OneWave.RegularBessel

private theorem Jc_factor (n : ℕ) (z : ℂ) :
    Jc n z = ((2:ℂ)^n*(n.factorial:ℂ))⁻¹ * z^n * profile n (z^2) := by
  simp only [Jc,div_eq_mul_inv,mul_inv_rev,mul_pow,inv_pow]
  ring

/-- The regular solution satisfies the same first-order identities as the outgoing solution. -/
theorem Jc_scaled_deriv (n : ℕ) (z : ℂ) :
    z * deriv (Jc n) z = (n : ℂ)*Jc n z - z*Jc (n+1) z := by
  let c := ((2:ℂ)^n*(n.factorial:ℂ))⁻¹
  have hP := ((hasDerivAt_pow n z).const_mul c).mul
    (((profile_analytic n (z^2)).differentiableAt.hasDerivAt).comp z (hasDerivAt_pow 2 z))
  have hJ : HasDerivAt (Jc n) _ z := hP.congr_of_eventuallyEq (Eventually.of_forall (Jc_factor n))
  rw [hJ.deriv,deriv_profile,Jc_factor n z,Jc_factor (n+1) z]
  have hzn : z * ((n:ℂ)*z^(n-1)) = n*z^n := by
    cases n with
    | zero => simp
    | succ n => simp [pow_succ]; ring
  have hc : ((2:ℂ)^(n+1)*((n+1).factorial:ℂ))⁻¹ = c*((n:ℂ)+1)⁻¹*2⁻¹ := by
    simp only [c,pow_succ,Nat.factorial_succ,Nat.cast_mul,Nat.cast_add,Nat.cast_one,mul_inv_rev]
    ring
  rw [hc]
  change z * (c * _ * profile n (z^2) + c * z^n * (-(1/(4*((n:ℂ)+1)))*_*(2*z^1))) = _
  simp only [pow_one,pow_succ z n,div_eq_mul_inv,mul_inv_rev,one_mul]
  rw [show (↑n.factorial : ℂ)⁻¹ * (2 ^ n)⁻¹ = c by simp [c]]
  linear_combination c*profile n (z^2)*hzn

theorem Jc_hasDerivAt (n : ℕ) {z : ℂ} (hz : z ≠ 0) :
    HasDerivAt (Jc n) ((n:ℂ)/z*Jc n z - Jc (n+1) z) z := by
  convert (Jc_analytic n z).differentiableAt.hasDerivAt using 1
  field_simp
  linear_combination -(Jc_scaled_deriv n z)

theorem Jc_recurrence (n : ℕ) {z : ℂ} (hz : z ≠ 0) :
    Jc (n+2) z = (2*((n:ℂ)+1)/z)*Jc (n+1) z - Jc n z := by
  let f := Jc n
  let g := Jc (n+1)
  have df := (Jc_analytic n z).differentiableAt.hasDerivAt
  have ddf := (Jc_analytic n z).deriv.differentiableAt.hasDerivAt
  have dg := (Jc_analytic (n+1) z).differentiableAt.hasDerivAt
  have eqd := ((hasDerivAt_id' z).fun_mul ddf).unique
    (((df.const_mul (n:ℂ)).sub ((hasDerivAt_id' z).fun_mul dg)).congr_of_eventuallyEq
      (Eventually.of_forall (Jc_scaled_deriv n)))
  have eqn := Jc_scaled_deriv (n+1) z
  simp only [Nat.cast_add,Nat.cast_one,one_mul] at eqn eqd
  field_simp
  apply (mul_left_cancel₀ hz)
  linear_combination Jc_ode n z - z*eqd - (n:ℂ)*Jc_scaled_deriv n z + z*eqn

theorem Jc_succ_hasDerivAt (n : ℕ) {z : ℂ} (hz : z ≠ 0) :
    HasDerivAt (Jc (n+1)) (Jc n z - (((n:ℂ)+1)/z)*Jc (n+1) z) z := by
  convert Jc_hasDerivAt (n+1) hz using 1
  rw [Jc_recurrence n hz,Nat.cast_add,Nat.cast_one]
  ring

/-- Uniform in the angular order, including order zero. -/
theorem Jc_small (n : ℕ) {z : ℂ} (hz : ‖z‖ ≤ 1) : ‖Jc n z‖ ≤ 2*‖z‖^n := by
  have hs : ‖z^2‖ ≤ 1 := by rw [norm_pow]; exact pow_le_one₀ (norm_nonneg _) hz
  have h := profile_near_one n hs
  have hh : ‖profile n (z^2)‖ ≤ 2 := by
    have hn := norm_add_le (profile n (z^2)-1) 1
    rw [sub_add_cancel,norm_one] at hn
    linarith
  rw [Jc,norm_mul,norm_div,norm_pow,norm_div,Complex.norm_ofNat,Complex.norm_natCast]
  have hf : 1 ≤ (n.factorial:ℝ) := by exact_mod_cast Nat.factorial_pos n
  calc
    _ ≤ ((‖z‖/2)^n/(n.factorial:ℝ))*2 := mul_le_mul_of_nonneg_left hh (by positivity)
    _ ≤ ‖z‖^n*2 := mul_le_mul_of_nonneg_right
      ((div_le_self (by positivity) hf).trans (pow_le_pow_left₀ (by positivity) (by linarith [norm_nonneg z]) _)) (by norm_num)
    _ = _ := mul_comm ..

/-- Quadratic remainder of the regular order-zero solution near the origin. -/
theorem Jc_zero_remainder {z : ℂ} (hz : ‖z‖ ≤ 1) : ‖Jc 0 z-1‖ ≤ ‖z‖^2 := by
  have hs : ‖z^2‖ ≤ 1 := by rw [norm_pow]; exact pow_le_one₀ (norm_nonneg _) hz
  have hq : ‖z^2‖ / (4*((0:ℝ)+1)) < 1 := by linarith
  have h := profile_deviation 0 (z^2) (by simpa using hq)
  simp only [Nat.cast_zero,zero_add,mul_one] at h
  simpa only [Jc,pow_zero,Nat.factorial_zero,Nat.cast_one,div_one,one_mul] using
    h.trans (show ‖z^2‖/4/(1-‖z^2‖/4) ≤ ‖z‖^2 by
      rw [div_le_iff₀ (by linarith : 0 < 1-‖z^2‖/4),← norm_pow]
      nlinarith [mul_nonneg (norm_nonneg (z^2)) (sub_nonneg.mpr hs)])

end OneWave.RegularBessel
