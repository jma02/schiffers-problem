import OneWaveRegularSeries

/-! # Radial ODEs for the explicit integral-order Bessel functions -/

open Set Metric Filter Topology
noncomputable section

namespace OneWave.RegularBessel

theorem coeff_step (n k : ℕ) :
    4*((k:ℝ)+1)*((n:ℝ)+(k:ℝ)+1)*coeff n (k+1) = -coeff n k := by
  simp only [coeff,pow_succ,← Nat.add_assoc,Nat.factorial_succ,Nat.cast_mul,Nat.cast_add,Nat.cast_one]
  field_simp

theorem coeff_diff (n k : ℕ) :
    ((k:ℝ)+1)*coeff n (k+1) = -(1/(4*((n:ℝ)+1)))*coeff (n+1) k := by
  simp only [coeff,pow_succ,Nat.factorial_succ,Nat.cast_mul,Nat.cast_add,Nat.cast_one]
  rw [show n+1+k=n+(k+1) by omega]
  field_simp

theorem hasSum_deriv_profile (n : ℕ) (z : ℂ) :
    HasSum (fun k : ℕ ↦ ((k:ℂ)+1)*(coeff n (k+1):ℂ)*z^k) (deriv (profile n) z) := by
  let B := ‖z‖+1
  have H := Complex.hasSum_deriv_of_summable_norm (Real.summable_pow_div_factorial (B/4))
    (F:=fun k (w:ℂ) ↦ (coeff n k : ℂ)*w^k) (U:=ball 0 B)
    (fun k ↦ by fun_prop) isOpen_ball (fun k w hw ↦ term_bound n k w B (mem_ball_zero_iff.mp hw).le)
    (mem_ball_zero_iff.mpr (by dsimp [B]; linarith) : z ∈ ball 0 B)
  have H' := (hasSum_nat_add_iff' 1).mpr H
  have eq' (k : ℕ) : deriv (fun w : ℂ ↦ (coeff n (k+1):ℂ)*w^(k+1)) z =
      ((k:ℂ)+1)*(coeff n (k+1):ℂ)*z^k := by
    rw [deriv_const_mul _ (by fun_prop),(hasDerivAt_pow (k+1) z).deriv]; push_cast; ring
  simpa only [Finset.sum_range_one,coeff_zero,pow_zero,one_mul,Complex.ofReal_one,deriv_const,sub_zero,eq']
    using H'

theorem deriv_profile (n : ℕ) (z : ℂ) :
    deriv (profile n) z = -(1/(4*((n:ℂ)+1)))*profile (n+1) z := by
  apply (hasSum_deriv_profile n z).unique
  apply ((hasSum_profile (n+1) z).mul_left _).congr_fun
  intro k
  have h : ((k:ℂ)+1)*(coeff n (k+1):ℂ) = -(1/(4*((n:ℂ)+1)))*(coeff (n+1) k:ℂ) := by
    simpa using congrArg Complex.ofReal (coeff_diff n k)
  rw [h,mul_assoc]

/-- The normalized radial factor satisfies a nonsingular power-series
identity at zero and Kummer's differential equation away from zero. -/
theorem profile_ode (n : ℕ) (z : ℂ) :
    4*z*deriv (deriv (profile n)) z + 4*((n:ℂ)+1)*deriv (profile n) z + profile n z=0 := by
  let c := -(1/(4*((n:ℂ)+1)))
  have hd : deriv (profile n) = fun z ↦ c*profile (n+1) z := funext (deriv_profile n)
  have H := ((hasSum_deriv_profile (n+1) z).mul_left (4*z*c))
  have H₁ := (hasSum_deriv_profile n z).mul_left (4*((n:ℂ)+1))
  have hr : HasSum (fun k : ℕ ↦ 4*c*(k:ℂ)*(coeff (n+1) k : ℂ)*z^k)
      (4*z*deriv (deriv (profile n)) z) := by
    rw [hd,deriv_const_mul _ (profile_analytic (n+1) z).differentiableAt]
    rw [← hasSum_nat_add_iff' 1]
    simp only [Finset.sum_range_one,Nat.cast_zero,mul_zero,zero_mul,sub_zero]
    convert H.congr_fun (fun k ↦ ?_) using 1
    · ring
    · push_cast; rw [pow_succ]; ring
  have hsum := (hr.add H₁).add (hasSum_profile n z)
  apply hsum.unique
  convert (hasSum_zero (α := ℂ) (β := ℕ)) using 1
  funext k
  have h : 4*((k:ℂ)+1)*((n:ℂ)+(k:ℂ)+1)*(coeff n (k+1):ℂ) = -(coeff n k:ℂ) := by
    simpa using congrArg Complex.ofReal (coeff_step n k)
  have h' : ((k:ℂ)+1)*(coeff n (k+1):ℂ)=c*(coeff (n+1) k : ℂ) := by
    simpa [c] using congrArg Complex.ofReal (coeff_diff n k)
  calc
    _ = (4*((k:ℂ)+1)*((n:ℂ)+(k:ℂ)+1)*(coeff n (k+1):ℂ)+(coeff n k:ℂ))*z^k := by linear_combination 4*k*z^k*h'.symm
    _ = 0 := by rw [h]; ring

end OneWave.RegularBessel
