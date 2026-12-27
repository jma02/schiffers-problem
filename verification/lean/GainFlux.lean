import Mathlib.Analysis.Complex.Basic

/-!
# What the flux equation gives before the compactness argument

Normalize the complex multiplier by the same nonzero reference Q for the
whole list. On the horizontal line Im(-a/Q) = m ≠ 0 one known phase
allows at most one point. One known magnitude allows at most two.
-/

namespace Schiffer.Gain

variable {a b c Q : ℂ} {m : ℝ}

/-- The measured flux becomes a common imaginary part after normalization. -/
theorem normalized_im (h : ((star a) * Q).im = m) :
    (-a / Q).im = m / Complex.normSq Q := by
  rw [← h, Complex.div_im, Complex.neg_im, Complex.neg_re, Complex.mul_im,
    Complex.star_def, Complex.conj_re, Complex.conj_im]
  ring

theorem same_phase_unique (hm : m ≠ 0)
    (ha : (-a / Q).im = m) (hb : (-b / Q).im = m)
    (h : ∃ t : ℝ, b = t * a) : b = a := by
  obtain ⟨t,rfl⟩ := h
  have eq : -(↑t * a) / Q = ↑t * (-a / Q) := by ring
  rw [eq,Complex.mul_im,Complex.ofReal_re,Complex.ofReal_im,zero_mul,add_zero,ha] at hb
  have one : t = 1 := mul_right_cancel₀ hm (hb.trans (one_mul m).symm)
  simp [one]

private theorem real_dichotomy (him : a.im = b.im) (hn : ‖a‖ = ‖b‖) :
    a = b ∨ a.re = -b.re := by
  have e : a.re ^ 2 = b.re ^ 2 := by
    rw [← Complex.sq_norm_sub_sq_im,← Complex.sq_norm_sub_sq_im,hn,him]
  exact (sq_eq_sq_iff_eq_or_eq_neg.mp e).imp (fun h => Complex.ext h him) id

theorem same_magnitude_pair (hQ : Q ≠ 0)
    (ha : (-a / Q).im = m) (hb : (-b / Q).im = m) (hc : (-c / Q).im = m)
    (hba : ‖b‖ = ‖a‖) (hca : ‖c‖ = ‖a‖) (hne : b ≠ a) : c = a ∨ c = b := by
  have inj : Function.Injective (fun z : ℂ => -z / Q) := by
    intro x y h
    exact neg_injective ((div_left_inj' hQ).mp h)
  have eb : (-b / Q).re = -(-a / Q).re := by
    refine (real_dichotomy (hb.trans ha.symm) ?_).resolve_left (fun h => hne (inj h))
    rw [norm_div,norm_div,norm_neg,norm_neg,hba]
  have ec : ‖-c / Q‖ = ‖-a / Q‖ := by rw [norm_div,norm_div,norm_neg,norm_neg,hca]
  rcases real_dichotomy (hc.trans ha.symm) ec with h|h
  · exact Or.inl (inj h)
  · exact Or.inr (inj (Complex.ext (h.trans eb.symm) (hc.trans hb.symm)))

end Schiffer.Gain
