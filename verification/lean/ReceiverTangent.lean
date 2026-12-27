import ReceiverFamily
import Mathlib.Analysis.Calculus.Deriv.Mul

/-! # Preserving tangents as well as pattern values

Two further uses of the incidence argument preserve nonvanishing
tangents on each circle and independence at the common point.
-/

open Set MeasureTheory
open scoped ContDiff
noncomputable section
namespace Schiffer.Receiver

variable {P Q R : ℝ → ℝ → ℂ}

theorem Angular.detect_zero (q : Angular Q) (φ : ℝ) :
    ∀ᵐ y : Triple, ∀ t, read φ y (Q t) = 0 → ∀ s, Q t s = 0 := by
  have reg : Regular (fun z : State × ℝ => Q z.1.1 z.2) :=
    ⟨q.smooth.comp ((contDiff_fst.comp contDiff_fst).prodMk contDiff_snd),
      fun x => q.analytic x.1,fun x => q.periodic x.1⟩
  filter_upwards [reg.detect φ] with y hy
  exact fun t => hy (t,0)

theorem Angular.detect_lines (q : Angular Q) (r : Angular R) (φ : ℝ) :
    ∀ᵐ y : Triple, ∀ a b : ℝ, a • read φ y (Q 0) = b • read φ y (R 0) →
      ∀ s, a • Q 0 s = b • R 0 s := by
  have reg : Regular (fun z : State × ℝ => z.1.1 • Q 0 z.2 - z.1.2 • R 0 z.2) := by
    refine ⟨?_,fun x => ?_,fun x s => ?_⟩
    · exact ((contDiff_fst.comp contDiff_fst).smul
        (q.smooth.comp (contDiff_const.prodMk contDiff_snd))).sub
        ((contDiff_snd.comp contDiff_fst).smul
          (r.smooth.comp (contDiff_const.prodMk contDiff_snd)))
    · exact ((analyticOnNhd_const (v:=x.1)).smul (q.analytic 0)).sub
        ((analyticOnNhd_const (v:=x.2)).smul (r.analytic 0))
    · simp only [q.periodic 0 s,r.periodic 0 s]
  filter_upwards [reg.detect φ] with y hy
  intro a b eq s
  have h : read φ y (a • Q 0 - b • R 0) = 0 := by
    rw [read_sub,read_smul,read_smul,eq,sub_self]
  exact sub_eq_zero.mp (hy (a,b) h s)

theorem read_deriv (φ : ℝ) (y : Triple) (t : ℝ)
    (h : ∀ s, HasDerivAt (fun a => P a s) (Q t s) t) :
    HasDerivAt (fun a => read φ y (P a)) (read φ y (Q t)) t := by
  have one (s : ℝ) : HasDerivAt (fun a => sample φ (P a) s) (sample φ (Q t) s) t :=
    Complex.reCLM.hasFDerivAt.comp_hasDerivAt t
      ((h s).const_mul (Complex.exp (-((φ+s/4 : ℝ) : ℂ) * Complex.I)))
  exact (one y.1).prodMk ((one y.2.1).prodMk (one y.2.2))

theorem Angular.read_smooth (p : Angular P) (φ : ℝ) (y : Triple) :
    ContDiff ℝ 1 (fun a => read φ y (P a)) := by
  have one (s : ℝ) : ContDiff ℝ 1 (fun a => sample φ (P a) s) := by
    have val : ContDiff ℝ 1 (fun a => P a s) :=
      (p.smooth.of_le (by simp : (1 : WithTop ℕ∞) ≤ ∞)).comp
        (contDiff_id.prodMk contDiff_const)
    exact Complex.reCLM.contDiff.comp (contDiff_const.mul val)
  exact (one y.1).prodMk ((one y.2.1).prodMk (one y.2.2))

end Schiffer.Receiver
