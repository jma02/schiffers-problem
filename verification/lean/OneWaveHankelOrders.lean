import OneWaveHankelWronskian

/-! # All outgoing orders from the two initial moments

The first order system propagates through the three-term recurrence.
The same flux is conserved between every pair of consecutive orders.
-/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

open scoped ComplexConjugate

def H : ℕ → ℂ → ℂ
  | 0 => zeroMode
  | 1 => oneMode
  | n+2 => fun z => (2*((n:ℂ)+1)/z) * H (n+1) z - H n z

def realH (n : ℕ) (r : ℝ) := H n r

theorem recurrence (n : ℕ) (z : ℂ) :
    H (n+2) z = (2*((n:ℂ)+1)/z) * H (n+1) z - H n z := by rw [H]

theorem real_recurrence (n : ℕ) (r : ℝ) :
    H (n+2) r = ((2*((n:ℝ)+1)/r:ℝ):ℂ)*H (n+1) r - H n r := by
  rw [recurrence]
  push_cast
  rfl

theorem system (n : ℕ) {z : ℂ} (hz : 0 < z.re) :
    HasDerivAt (H n) ((n:ℂ)/z*H n z - H (n+1) z) z ∧
    HasDerivAt (H (n+1)) (H n z - ((n:ℂ)+1)/z*H (n+1) z) z := by
  have hn : z ≠ 0 := fun h => by simp [h] at hz
  induction n with
  | zero =>
    constructor
    · simpa [H] using zero_deriv hz
    · simpa [H,div_eq_inv_mul] using one_deriv hz
  | succ n ih =>
    constructor
    · convert ih.2 using 1
      rw [recurrence,Nat.cast_succ]
      ring
    · have hd := ((((hasDerivAt_const z (2*((n:ℂ)+1))).div (hasDerivAt_id' z) hn).mul
        ih.2).sub ih.1)
      rw [show H (n+1+1) = fun y => (2*((n:ℂ)+1)/y)*H (n+1) y - H n y from
        funext (recurrence n)]
      convert hd using 1
      simp only [Pi.div_apply,Nat.cast_succ]
      field_simp
      ring

theorem analytic (n : ℕ) : AnalyticOnNhd ℂ (H n) {z | 0 < z.re} :=
  DifferentiableOn.analyticOnNhd
    (fun _ h => (system n h).1.differentiableAt.differentiableWithinAt)
    (isOpen_lt continuous_const continuous_re)

theorem real_deriv (n : ℕ) {r : ℝ} (hr : 0 < r) :
    HasDerivAt (realH n) (((n:ℝ)/r:ℝ)*H n r-H (n+1) r) r := by
  push_cast
  exact (system n (z:=(r:ℂ)) hr).1.comp_ofReal

theorem real_analytic (n : ℕ) {r : ℝ} (hr : 0 < r) : AnalyticAt ℝ (realH n) r :=
  ((analytic n (r:ℂ) hr).restrictScalars (𝕜:=ℝ)).comp
    (ofRealCLM.analyticAt r)

theorem consecutive_flux (n : ℕ) {r : ℝ} (hr : 0 < r) :
    r * (H n r * conj (H (n+1) r)).im = 2/π := by
  induction n with
  | zero => exact wronskian hr
  | succ n ih =>
    rw [real_recurrence,map_sub,map_mul,conj_ofReal,mul_sub,mul_left_comm,mul_conj,
      ← ofReal_mul,sub_im,ofReal_im,zero_sub]
    rw [← ih]
    simp only [mul_im,conj_im,conj_re]
    ring

theorem nonzero (n : ℕ) {r : ℝ} (hr : 0 < r) : H n r ≠ 0 := by
  intro he
  have h := consecutive_flux n hr
  rw [he,zero_mul,zero_im,mul_zero] at h
  exact (div_pos (by norm_num) pi_pos).ne h

theorem order_one_flux (r : ℝ) (hr : 0 < r) :
    (conj (realH 1 r) * deriv (realH 1) r).im ≠ 0 := by
  have h := consecutive_flux 1 hr
  rw [(real_deriv 1 hr).deriv,realH,mul_sub,mul_left_comm,show conj (H 1 r)*H 1 r =
      (normSq (H 1 r):ℂ) by rw [mul_comm,mul_conj],← ofReal_mul,sub_im,ofReal_im]
  simp only [mul_im,conj_im,conj_re] at h ⊢
  intro he
  apply (div_pos (by norm_num : (0:ℝ)<2) pi_pos).ne
  rw [←h]
  linear_combination -r * he

theorem order_one_equation (r : ℝ) (hr : 0 < r) :
    (r:ℂ)^2 * deriv (deriv (realH 1)) r + r*deriv (realH 1) r +
      ((r:ℂ)^2-1)*realH 1 r = 0 := by
  have hr' : (r:ℂ) ≠ 0 := by exact_mod_cast hr.ne'
  have ha (s : ℝ) (hs : 0 < s) : HasDerivAt (realH 1) (zeroMode s - oneMode s / s) s :=
    (one_deriv (z:=(s:ℂ)) hs).comp_ofReal
  have hd : deriv (realH 1) =ᶠ[𝓝 r] fun s : ℝ => zeroMode s - oneMode s/s := by
    filter_upwards [lt_mem_nhds hr] with s hs using (ha s hs).deriv
  have h : HasDerivAt (fun s : ℝ => (s:ℂ)) 1 r := (hasDerivAt_id' (r:ℂ)).comp_ofReal
  have hi := ((zero_deriv (z:=(r:ℂ)) hr).comp_ofReal.sub
    (((one_deriv (z:=(r:ℂ)) hr).comp_ofReal).div h hr')).congr_of_eventuallyEq hd
  rw [hi.deriv,(ha r hr).deriv]
  change _ + _ + _ * oneMode r = _
  field_simp
  ring

theorem order_one_limit :
    Tendsto (fun t : ℝ => t*(realH 1 t).im) (𝓝[>] 0) (𝓝 (-2/π)) := by
  simpa [Function.comp_def,realH,H,div_ofReal_im] using (continuous_im.tendsto _).comp one_near_limit

end OneWave.Hankel
