import OneWaveRegular
import Mathlib.Analysis.Complex.LocallyUniformLimit

/-! # The entire normalized regular Bessel functions -/

open Set Metric Topology Filter
noncomputable section

namespace OneWave.RegularBessel

/-- Taylor coefficients of the regular radial factor after removing its
leading angular monomial. -/
def coeff (n k : ℕ) : ℝ := (-1/4)^k / k.factorial * ((n.factorial : ℝ)/(n+k).factorial)

def profile (n : ℕ) (s : ℂ) : ℂ := ∑' k, (coeff n k : ℂ)*s^k

/-- The usual Bessel function of the first kind at integral order. -/
def Jc (n : ℕ) (z : ℂ) : ℂ := (z/2)^n/(n.factorial : ℂ)*profile n (z^2)

def J (n : ℕ) (r : ℝ) : ℝ := (Jc n r).re

@[simp] theorem coeff_zero (n : ℕ) : coeff n 0=1 := by simp [coeff,Nat.factorial_ne_zero]

theorem coeff_bound (n k : ℕ) : |coeff n k| ≤ (1/4:ℝ)^k/k.factorial := by
  have hrat : (n.factorial:ℝ)/(n+k).factorial ≤ 1 := by
    rw [div_le_one (by positivity)]
    exact_mod_cast Nat.factorial_le (Nat.le_add_right n k)
  simp only [coeff,abs_mul,abs_div,abs_pow,abs_of_nonneg (by positivity : (0:ℝ) ≤ k.factorial),
    abs_of_nonneg (by positivity : (0:ℝ) ≤ n.factorial),abs_of_nonneg (by positivity : (0:ℝ) ≤ (n+k).factorial)]
  norm_num only [abs_neg,abs_one,abs_of_pos (by norm_num : 0<(4:ℝ))]
  exact mul_le_of_le_one_right (by positivity) hrat

theorem term_bound (n k : ℕ) (z : ℂ) (B : ℝ) (hz : ‖z‖ ≤ B) :
    ‖(coeff n k : ℂ)*z^k‖ ≤ (B/4)^k/k.factorial := by
  rw [norm_mul,Complex.norm_real,Real.norm_eq_abs,norm_pow]
  calc
    _ ≤ ((1/4:ℝ)^k/k.factorial)*B^k :=
      mul_le_mul (coeff_bound n k) (pow_le_pow_left₀ (norm_nonneg _) hz _) (by positivity) (by positivity)
    _ = _ := by simp only [div_eq_mul_inv,one_mul,mul_pow]; ring

theorem hasSum_profile (n : ℕ) (z : ℂ) : HasSum (fun k ↦ (coeff n k : ℂ)*z^k) (profile n z) :=
  (Summable.of_norm_bounded (Real.summable_pow_div_factorial (‖z‖/4))
    (fun k ↦ term_bound n k z ‖z‖ le_rfl)).hasSum

theorem profile_analytic (n : ℕ) (z : ℂ) : AnalyticAt ℂ (profile n) z := by
  let B := ‖z‖+1
  have hd := Complex.differentiableOn_tsum_of_summable_norm (Real.summable_pow_div_factorial (B/4))
    (F:=fun k (w:ℂ) ↦ (coeff n k : ℂ)*w^k) (U:=ball 0 B)
    (fun k ↦ by fun_prop) isOpen_ball (fun k w hw ↦ term_bound n k w B (mem_ball_zero_iff.mp hw).le)
  exact hd.analyticAt (isOpen_ball.mem_nhds (mem_ball_zero_iff.mpr (by dsimp [B]; linarith)))

theorem Jc_analytic (n : ℕ) (z : ℂ) : AnalyticAt ℂ (Jc n) z :=
  (((analyticAt_id.div analyticAt_const (by norm_num : (2:ℂ)≠0)).pow n).div analyticAt_const
    (by exact_mod_cast Nat.factorial_ne_zero n)).mul ((profile_analytic n _).comp (analyticAt_id.pow 2))

theorem J_analytic (n : ℕ) (r : ℝ) : AnalyticAt ℝ (J n) r :=
  (Complex.reCLM.analyticAt _).comp ((Jc_analytic n _).restrictScalars.comp (Complex.ofRealCLM.analyticAt _))

@[simp] theorem profile_zero (n : ℕ) : profile n 0=1 := by
  simpa [profile] using (tsum_eq_single 0 (f:=fun k : ℕ ↦ (coeff n k : ℂ)*(0:ℂ)^k)
    (by intro k hk; simp [zero_pow hk]))

theorem profile_real (n : ℕ) (r : ℝ) : (profile n r).im=0 := by
  have h := Complex.imCLM.hasSum (hasSum_profile n (r:ℂ))
  have hz : HasSum (fun _ : ℕ ↦ (0:ℝ)) (profile n r).im := by
    convert h using 1
    funext k
    simp [← Complex.ofReal_pow]
  exact hz.unique hasSum_zero

theorem Jc_ofReal (n : ℕ) (r : ℝ) : (J n r : ℂ)=Jc n r := by
  apply Complex.ext
  · rfl
  · simp [Jc,← Complex.ofReal_pow,← Complex.ofReal_ofNat,← Complex.ofReal_div,profile_real]

theorem profile_near_one (n : ℕ) {s : ℂ} (hs : ‖s‖ ≤ 1) : ‖profile n s-1‖ ≤ 1/3 := by
  have H := hasSum_profile n s
  have ht := (hasSum_nat_add_iff' 1).mpr H
  have Ht : HasSum (fun k : ℕ ↦ (coeff n (k+1) : ℂ)*s^(k+1)) (profile n s-1) := by simpa using ht
  have hG := (hasSum_geometric_of_lt_one (by norm_num : (0:ℝ)≤1/4) (by norm_num : (1/4:ℝ)<1)).mul_left (1/4)
  have hb (k : ℕ) : ‖(coeff n (k+1) : ℂ)*s^(k+1)‖ ≤ (1/4:ℝ)*(1/4)^k := by
    apply (term_bound n (k+1) s 1 hs).trans
    rw [div_le_iff₀ (by positivity),pow_succ]
    have hfac : (1:ℝ) ≤ (k+1).factorial := by exact_mod_cast Nat.factorial_pos (k+1)
    nlinarith [mul_le_mul_of_nonneg_left hfac (by positivity : 0≤(1/4:ℝ)*(1/4)^k)]
  exact (Ht.norm_le_of_bounded hG hb).trans (by norm_num)

end OneWave.RegularBessel
