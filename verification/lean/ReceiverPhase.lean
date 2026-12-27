import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Complex.Basic

/-! # Real receiver readings with a quarter-turn phase shift -/

open Set
open scoped ContDiff
noncomputable section

namespace Schiffer.Receiver

def sample (φ : ℝ) (h : ℝ → ℂ) (s : ℝ) : ℝ :=
  (Complex.exp (-((φ+s/4 : ℝ) : ℂ) * Complex.I) * h s).re

/-- Sampling a full turn later reads the imaginary part in the original
phase frame. Hence a nonzero periodic trace has a nonzero real reading. -/
theorem sample_nonzero (φ : ℝ) (h : ℝ → ℂ) (per : Function.Periodic h (2*Real.pi))
    (nz : ∃ s, h s ≠ 0) : ∃ s, sample φ h s ≠ 0 := by
  obtain ⟨s,hs⟩ := nz
  let z := Complex.exp (-((φ+s/4 : ℝ) : ℂ) * Complex.I) * h s
  have hn : z ≠ 0 := mul_ne_zero (Complex.exp_ne_zero _) hs
  have shift : -((φ+(s+2*Real.pi)/4 : ℝ) : ℂ) * Complex.I =
      -((φ+s/4 : ℝ) : ℂ) * Complex.I + -(Real.pi : ℂ)/2 * Complex.I := by
    push_cast
    ring
  have turn : sample φ h (s+2*Real.pi) = z.im := by
    unfold sample
    rw [shift, Complex.exp_add, Complex.exp_neg_pi_div_two_mul_I, per s]
    rw [mul_right_comm]
    simp [z, Complex.mul_re]
  by_contra! all
  exact hn (Complex.ext (all s) (turn.symm.trans (all _)))

private theorem weight_analytic (φ s : ℝ) :
    AnalyticAt ℝ (fun t : ℝ => Complex.exp (-((φ+t/4 : ℝ) : ℂ) * Complex.I)) s := by
  have linear : AnalyticAt ℝ (fun t : ℝ => φ+t/4) s := by
    simpa only [div_eq_mul_inv] using analyticAt_const.add
      (analyticAt_id.mul (analyticAt_const (v := (4:ℝ)⁻¹)))
  have lift := (Complex.ofRealCLM.analyticAt _).comp linear
  exact (show AnalyticAt ℝ Complex.exp _ from analyticAt_cexp.restrictScalars).comp
    (lift.neg.mul analyticAt_const)

theorem sample_analytic (φ : ℝ) (h : ℝ → ℂ) (a : AnalyticOnNhd ℝ h univ) :
    AnalyticOnNhd ℝ (sample φ h) univ := fun s hs =>
  (Complex.reCLM.analyticAt _).comp ((weight_analytic φ s).mul (a s hs))

theorem sample_smooth {H : (ℝ × ℝ) × ℝ → ℂ} (φ : ℝ) (a : ContDiff ℝ ∞ H) :
    ContDiff ℝ ∞ (fun z : (ℝ × ℝ) × ℝ => sample φ (fun t => H (z.1,t)) z.2) := by
  have weight : ContDiff ℝ ∞ (fun t : ℝ => Complex.exp (-((φ+t/4 : ℝ) : ℂ) * Complex.I)) :=
    contDiff_iff_contDiffAt.mpr fun s => (weight_analytic φ s).contDiffAt
  exact Complex.reCLM.contDiff.comp ((weight.comp contDiff_snd).mul a)

end Schiffer.Receiver
