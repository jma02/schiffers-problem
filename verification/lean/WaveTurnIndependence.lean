import WaveTwoQuadraturesPlanes

/-! # Independence at infinity of a total field and its angular derivative -/

open Set Filter Topology InnerProductSpace
open scoped RealInnerProductSpace
noncomputable section

namespace Schiffer.Wave

/-- Angular derivative of the incident plane in the direction of increasing
incident angle. -/
def turnPlane (p : Wave ℂ) (x : ℂ) : ℂ :=
  Complex.I * (p.k : ℂ) * (⟪x,Complex.I*p.d⟫_ℝ : ℂ) * p.plane x

private theorem coefficient_zero (p : Wave ℂ) (C : ℂ)
    (lim : Tendsto (fun x => (C*p.plane x).re) (cocompact ℂ) (𝓝 0)) : C = 0 := by
  have all (x : ℂ) : (C*p.plane x).re = 0 := by
    simpa only [zero_mul,add_zero] using plane_pair_re_eq_zero (p:=p) (r:=p) rfl C 0
      (by simpa only [zero_mul,add_zero] using lim) x
  let t := (Real.pi/2)/p.k
  have quarter : p.plane (t • p.d) = Complex.I := by
    rw [plane,real_inner_smul_left,real_inner_self_eq_norm_sq,p.unit,one_pow,mul_one,
      show p.k*t = Real.pi/2 by dsimp [t]; field_simp [p.positive.ne'],
      Complex.ofReal_div,Complex.ofReal_ofNat,Complex.exp_pi_div_two_mul_I]
  apply Complex.ext
  · simpa [plane] using all 0
  · have imag := all (t • p.d)
    rw [quarter] at imag
    simpa using imag

/-- A total field and an angular response with decaying scattered remainders
have four independent real quadratures on every neighborhood of infinity. -/
theorem turn_independence {p : Wave ℂ} {v f : ℂ → ℂ}
    (hv : Tendsto (p.scattered v) (cocompact ℂ) (𝓝 0))
    (hf : Tendsto (fun x => f x - p.turnPlane x) (cocompact ℂ) (𝓝 0))
    (A B : ℂ) (rel : ∀ᶠ x in cocompact ℂ, (A * v x + B * f x).re = 0) :
    A = 0 ∧ B = 0 := by
  let S (x : ℂ) := (A * p.plane x + B * p.turnPlane x).re
  have limit : Tendsto S (cocompact ℂ) (𝓝 0) := by
    have error := (hv.const_mul A).add (hf.const_mul B)
    simp only [mul_zero,add_zero] at error
    have decay : Tendsto (fun x => -(A * p.scattered v x + B * (f x - p.turnPlane x)).re)
        (cocompact ℂ) (𝓝 0) := by
      simpa only [Complex.zero_re,neg_zero] using (Complex.continuous_re.continuousAt.tendsto.comp error).neg
    apply decay.congr'
    filter_upwards [rel] with x hx
    change -(A * (v x - p.plane x) + B * (f x - p.turnPlane x)).re = _
    simp only [S,mul_sub,Complex.add_re,Complex.sub_re] at hx ⊢
    linarith
  let e := Complex.I * p.d
  have orth : ⟪e,p.d⟫_ℝ = 0 := by
    rw [real_inner_comm]
    exact real_inner_I_smul_self ℂ _
  have unit : ‖e‖ = 1 := by simp [e,p.unit]
  have shifted (x : ℂ) : p.plane (x+e) = p.plane x := by
    simp only [plane,inner_add_left,orth,add_zero]
  have translation : Tendsto (fun x : ℂ => x+e) (cocompact ℂ) (cocompact ℂ) :=
    (Homeomorph.addRight e).map_cocompact.le
  have bLimit : Tendsto (fun x => ((B * Complex.I * p.k) * p.plane x).re)
      (cocompact ℂ) (𝓝 0) := by
    have diff := (limit.comp translation).sub limit
    simp only [sub_zero] at diff
    apply diff.congr
    intro x
    change S (x+e) - S x = _
    rw [← Complex.sub_re]
    apply congrArg Complex.re
    simp only [turnPlane,inner_add_left,shifted]
    change A * p.plane x + B * (Complex.I * p.k * (↑(⟪x,e⟫_ℝ + ⟪e,e⟫_ℝ):ℂ) * p.plane x) -
      (A * p.plane x + B * (Complex.I * p.k * (⟪x,e⟫_ℝ:ℂ) * p.plane x)) = _
    rw [real_inner_self_eq_norm_sq,unit,one_pow,Complex.ofReal_add,Complex.ofReal_one]
    ring
  have bZero : B = 0 := by
    have kNonzero : (p.k:ℂ) ≠ 0 := by exact_mod_cast p.positive.ne'
    simpa [kNonzero,Complex.I_ne_zero] using coefficient_zero p _ bLimit
  refine ⟨coefficient_zero p A ?_,bZero⟩
  simpa only [S,bZero,zero_mul,add_zero] using limit

end Schiffer.Wave
