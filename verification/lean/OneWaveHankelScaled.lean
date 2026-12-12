import OneWaveHankelOrders

/-!
# Normalizing the angular orders

For positive orders the leading singularity is the same after removing
the factor 2ⁿ n! / zⁿ⁺¹. The normalized order recurrence has a summable
perturbation. Its spatial derivative has an extra factor of 1/(n+1).
-/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

def lead := -2*I/(π:ℂ)
theorem lead_ne : lead ≠ 0 := by
  unfold lead
  exact div_ne_zero (mul_ne_zero (by norm_num) I_ne_zero) (ofReal_ne_zero.mpr pi_ne_zero)

def scale : ℕ → ℂ
  | 0 => 1
  | n+1 => 2^n * n.factorial

theorem scale_ne (n : ℕ) : scale n ≠ 0 := by
  cases n with
  | zero => exact one_ne_zero
  | succ n =>
    exact mul_ne_zero (pow_ne_zero n (by norm_num)) (by exact_mod_cast Nat.factorial_ne_zero n)

theorem scale_step (n : ℕ) :
    scale (n+2) = 2*((n:ℂ)+1)*scale (n+1) := by
  rw [scale,scale,Nat.factorial_succ,pow_succ]
  push_cast
  ring

def D (n : ℕ) (z : ℂ) := z^n * H n z / scale n

theorem D_ne (n : ℕ) {r : ℝ} (hr : 0 < r) : D n r ≠ 0 :=
  div_ne_zero (mul_ne_zero (pow_ne_zero _ (ofReal_ne_zero.mpr hr.ne')) (nonzero n hr)) (scale_ne n)

theorem D_continuous (n : ℕ) : ContinuousOn (D n) {z : ℂ | 0 < z.re} :=
  ((continuousOn_id.pow _).mul (analytic n).continuousOn).div_const _

theorem D_real_continuous (n : ℕ) : ContinuousOn (fun r : ℝ => D n r) (Ioi 0) :=
  (D_continuous n).comp continuous_ofReal.continuousOn (fun _ h => h)

theorem D_zero (z : ℂ) : D 0 z = zeroMode z := by simp [D,H,scale]
theorem D_one (z : ℂ) : D 1 z = z*oneMode z := by simp [D,H,scale]

theorem D_step (n : ℕ) {z : ℂ} (hz : z ≠ 0) :
    D (n+2) z = D (n+1) z - z^2 * (scale n/scale (n+2)) * D n z := by
  have he : (n:ℂ)+1 ≠ 0 := by exact_mod_cast (Nat.succ_ne_zero n)
  unfold D
  rw [recurrence,scale_step,pow_succ z (n+1),pow_succ]
  field_simp [scale_ne]

theorem D_recurrence (n : ℕ) {z : ℂ} (hz : z ≠ 0) :
    D (n+3) z = D (n+2) z - z^2 / (4*((n:ℂ)+1)*(n+2)) * D (n+1) z := by
  rw [D_step (n+1) hz,scale_step (n+1),scale_step,Nat.cast_succ]
  have he : (n:ℂ)+1 ≠ 0 := by exact_mod_cast (Nat.succ_ne_zero n)
  have he' : (n:ℂ)+2 ≠ 0 := by exact_mod_cast (Nat.succ_ne_zero (n+1))
  rw [add_assoc (n:ℂ) 1 1,one_add_one_eq_two]
  field_simp [scale_ne]
  ring

theorem D_deriv (n : ℕ) {z : ℂ} (hz : 0 < z.re) :
    HasDerivAt (D (n+2)) (z/(2*((n:ℂ)+1))*D (n+1) z) z := by
  have hn : z ≠ 0 := fun h => by simp [h] at hz
  have he : (n:ℂ)+1 ≠ 0 := by exact_mod_cast (Nat.succ_ne_zero n)
  have h := ((hasDerivAt_pow (n+2) z).mul (system (n+1) hz).2).div_const (scale (n+2))
  convert h using 1
  simp only [D,Nat.cast_succ,show n+2-1=n+1 by omega,
    pow_succ z (n+1),scale_step]
  field_simp [scale_ne]
  ring

theorem D_origin (n : ℕ) :
    Tendsto (fun t : ℝ => D (n+1) t) (𝓝[>] 0) (𝓝 lead) := by
  have ht : Tendsto (fun t : ℝ => (t:ℂ)) (𝓝[>] 0) (𝓝 0) :=
    tendsto_nhdsWithin_of_tendsto_nhds (by simpa using continuous_ofReal.tendsto (0:ℝ))
  have h0 : Tendsto (fun t : ℝ => D 1 t) (𝓝[>] 0) (𝓝 lead) := by
    simp only [D_one]; exact one_near_limit
  induction n using Nat.twoStepInduction with
  | zero => exact h0
  | one =>
    have h := h0.sub ((ht.mul zero_near_limit).mul_const (scale 0/scale 2))
    rw [mul_zero,zero_mul,sub_zero] at h
    apply h.congr'
    filter_upwards [self_mem_nhdsWithin] with t ht'
    rw [D_step 0 (ofReal_ne_zero.mpr (show (0:ℝ)<t from ht').ne'),D_zero]
    ring
  | more n ih ih' =>
    have h := ih'.sub ((((ht.pow 2).mul_const (scale (n+1)/scale (n+3)))).mul ih)
    simp only [zero_pow,ne_eq,OfNat.ofNat_ne_zero,not_false_eq_true,zero_mul,sub_zero] at h
    apply h.congr'
    filter_upwards [self_mem_nhdsWithin] with t ht'
    exact (D_step (n+1) (ofReal_ne_zero.mpr (show (0:ℝ)<t from ht').ne')).symm

end OneWave.Hankel
