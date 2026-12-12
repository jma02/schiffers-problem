import OneWaveBesselIdentities
import OneWaveDiskInputs

/-! # Identification of the real part of the outgoing family

The mixed Wronskian with the explicit regular solution is constant by the
two first-order derivative recurrences. Its limit at the origin and the
nonzero outgoing flux then identify both initial orders. -/

noncomputable section
open Filter Set Topology Real
open scoped ComplexConjugate
namespace OneWave.Hankel

open RegularBessel DiskGeometry

private def mixed (H : ℕ → ℂ → ℂ) (r : ℝ) : ℂ :=
  r*(Jc 0 r*H 1 r - Jc 1 r*H 0 r)

private theorem mixed_const {H : ℕ → ℂ → ℂ} {κ : ℂ} (hH : HankelOutgoing H κ)
    {t : ℝ} (ht : 0<t) : HasDerivAt (mixed H) 0 t := by
  have hn : (t:ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr ht.ne'
  have hf := (Jc_hasDerivAt 0 hn).comp_ofReal (z := t)
  have hg := (Jc_succ_hasDerivAt 0 hn).comp_ofReal (z := t)
  have hh := hH.deriv 0 t ht
  have hi := hH.deriv 1 t ht
  have he := hH.recurrence 0 t ht
  simp only [Nat.cast_zero,zero_div,Complex.ofReal_zero,zero_mul,zero_sub,zero_add,Nat.cast_one,
    Nat.reduceAdd,Complex.ofReal_div,Complex.ofReal_one,Complex.ofReal_ofNat,mul_one] at hf hg hh hi he
  rw [he] at hi
  have hc := ((hasDerivAt_id' t).ofReal_comp).mul ((hf.mul hi).sub (hg.mul hh))
  convert hc using 1
  dsimp
  field_simp
  ring

/-- The mixed Wronskian with J₀,J₁ is normalized by the monopole and dipole limits. -/
theorem mixed_wronskian {H : ℕ → ℂ → ℂ} {κ : ℂ} (hH : HankelOutgoing H κ)
    (h₀ : Tendsto (fun t : ℝ => (t:ℂ)*H 0 t) (𝓝[>] 0) (𝓝 0))
    (h₁ : Tendsto (fun t : ℝ => (t:ℂ)*H 1 t) (𝓝[>] 0) (𝓝 (-(2:ℂ)*Complex.I/π)))
    {r : ℝ} (hr : 0<r) : (r:ℂ)*(Jc 0 r*H 1 r - Jc 1 r*H 0 r) = -(2:ℂ)*Complex.I/π := by
  have hconst : ∀ t > 0, mixed H t = mixed H r := fun t ht =>
    isOpen_Ioi.is_const_of_deriv_eq_zero isPreconnected_Ioi
      (fun x hx => (mixed_const hH hx).differentiableAt.differentiableWithinAt)
      (fun x hx => (mixed_const hH hx).deriv) ht hr
  have hJ0 : Tendsto (fun t : ℝ => Jc 0 t) (𝓝[>] 0) (𝓝 1) := by
    convert (((Jc_analytic 0 0).continuousAt.tendsto.comp Complex.continuous_ofReal.continuousAt.tendsto).mono_left nhdsWithin_le_nhds) using 1
    simp [Jc]
  have hJ1 : Tendsto (fun t : ℝ => Jc 1 t) (𝓝[>] 0) (𝓝 0) := by
    convert (((Jc_analytic 1 0).continuousAt.tendsto.comp Complex.continuous_ofReal.continuousAt.tendsto).mono_left nhdsWithin_le_nhds) using 1
    simp [Jc]
  have hl : Tendsto (mixed H) (𝓝[>] 0) (𝓝 (-(2:ℂ)*Complex.I/π)) := by
    convert (hJ0.mul h₁).sub (hJ1.mul h₀) using 1
    · funext t; unfold mixed; ring
    · simp
  have hr' : Tendsto (mixed H) (𝓝[>] 0) (𝓝 (mixed H r)) := by
    apply tendsto_const_nhds.congr'
    filter_upwards [self_mem_nhdsWithin (a := (0:ℝ)) (s := Ioi (0:ℝ))] with t ht using (hconst t ht).symm
  exact tendsto_nhds_unique hr' hl

private theorem compare_pair {a b : ℂ} {x y k t : ℝ}
    (hk : t*(a*conj b).im = k) (hn : k ≠ 0)
    (h : (t:ℂ)*((x:ℂ)*b-(y:ℂ)*a) = -(k:ℂ)*Complex.I) : x = a.re ∧ y = b.re := by
  have h₁ := congrArg Complex.re h
  have h₂ := congrArg Complex.im h
  simp [Complex.mul_re,Complex.mul_im,Complex.sub_re,Complex.sub_im] at h₁ h₂
  simp [Complex.mul_im] at hk
  have e₁ : t*(x*b.re-y*a.re)=0 := mul_eq_zero.mpr h₁
  have e₂ : t*(x*b.im-y*a.im) = -k := h₂
  have ex : (x-a.re)*k = 0 := by
    linear_combination x*(-hk) + a.im*e₁ - a.re*e₂
  have ey : (y-b.re)*k = 0 := by
    linear_combination y*(-hk) + b.im*e₁ - b.re*e₂
  exact ⟨sub_eq_zero.mp ((mul_eq_zero.mp ex).resolve_right hn),sub_eq_zero.mp ((mul_eq_zero.mp ey).resolve_right hn)⟩

/-- The outgoing radial functions have the explicit regular series as their
real parts at every positive radius and in every angular order. -/
theorem real_eq_J {H : ℕ → ℂ → ℂ} {κ : ℂ} (hH : HankelOutgoing H κ)
    (hflux : ∀ (t : ℝ), 0 < t → t*(H 0 t*conj (H 1 t)).im = 2/π)
    (h₀ : Tendsto (fun t : ℝ => (t:ℂ)*H 0 t) (𝓝[>] 0) (𝓝 0))
    (h₁ : Tendsto (fun t : ℝ => (t:ℂ)*H 1 t) (𝓝[>] 0) (𝓝 (-(2:ℂ)*Complex.I/π)))
    (n : ℕ) {r : ℝ} (hr : 0<r) : (H n r).re = J n r := by
  have hm := mixed_wronskian hH h₀ h₁ hr
  rw [← Jc_ofReal,← Jc_ofReal] at hm
  have ec : (J 0 r = (H 0 r).re) ∧ (J 1 r = (H 1 r).re) := by
    apply compare_pair (hflux r hr) (div_ne_zero (by norm_num) pi_pos.ne')
    convert hm using 1
    push_cast
    ring
  induction n using Nat.twoStepInduction with
  | zero => exact ec.1.symm
  | one => exact ec.2.symm
  | more n hn hn' =>
    have he := congrArg Complex.re (hH.recurrence n r hr)
    have hj := congrArg Complex.re (Jc_recurrence n (Complex.ofReal_ne_zero.mpr hr.ne'))
    simp only [Complex.sub_re,Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,zero_mul,sub_zero,hn,hn'] at he
    simp only [← Complex.ofReal_natCast,← Complex.ofReal_one,← Complex.ofReal_add,
      ← Complex.ofReal_ofNat,← Complex.ofReal_mul,← Complex.ofReal_div,← Jc_ofReal,Complex.ofReal_re,
      Complex.sub_re] at hj
    exact he.trans hj.symm

end OneWave.Hankel
