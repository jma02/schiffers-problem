import Mathlib.Analysis.SpecialFunctions.Complex.Arg

/-! # Angles and unit receiver directions in the plane -/

noncomputable section

namespace Schiffer.Receiver

/-- The unit receiver direction at angle `s` in radians. -/
def ray (s : ℝ) : ℂ := Complex.exp ((s:ℂ) * Complex.I)

@[simp] theorem ray_zero : ray 0 = 1 := by simp [ray]

@[simp] theorem norm_ray (s : ℝ) : ‖ray s‖ = 1 := Complex.norm_exp_ofReal_mul_I s

theorem ray_add (t s : ℝ) : ray (t+s) = ray t * ray s := by
  simp only [ray,Complex.ofReal_add,add_mul,Complex.exp_add]

theorem exists_ray (ω : ℂ) (h : ‖ω‖ = 1) : ∃ s, ray s = ω :=
  (Complex.norm_eq_one_iff ω).mp h

/-- The principal angle supplies a bounded representative even at the
negative real direction, whose principal angle is `π`. -/
theorem exists_ray_Icc (ω : ℂ) (h : ‖ω‖ = 1) :
    ∃ s ∈ Set.Icc (-Real.pi) Real.pi, ray s = ω := by
  refine ⟨ω.arg,⟨(Complex.neg_pi_lt_arg ω).le,Complex.arg_le_pi ω⟩,?_⟩
  simpa only [h,Complex.ofReal_one,one_mul,ray] using Complex.norm_mul_exp_arg_mul_I ω

/-- A step in the closed half-turn interval fixes a unit direction only
when the step is zero. This includes both endpoints. -/
theorem turn_base {d : ℂ} (hd : ‖d‖ = 1) (s : ℝ) (hs : s ∈ Set.Icc (-Real.pi) Real.pi)
    (he : d * ray s = d) : s = 0 := by
  have nonzero : d ≠ 0 := norm_ne_zero_iff.mp (hd.trans_ne one_ne_zero)
  have one : ray s = 1 := mul_left_cancel₀ nonzero (he.trans (mul_one d).symm)
  have cosine : Real.cos s = 1 := by
    simpa only [ray,Complex.exp_ofReal_mul_I_re,Complex.one_re] using congrArg Complex.re one
  exact (Real.cos_eq_one_iff_of_lt_of_lt (by linarith [hs.1,Real.pi_pos])
    (by linarith [hs.2,Real.pi_pos])).mp cosine

theorem turn_step {d : ℂ} (hd : ‖d‖ = 1) (t s : ℝ) (hs : s ∈ Set.Icc (-Real.pi) Real.pi)
    (he : d * ray (t+s) = d * ray t) : s = 0 := by
  apply turn_base (d:=d * ray t) (by simp [hd]) s hs
  rwa [ray_add,← mul_assoc] at he

end Schiffer.Receiver
