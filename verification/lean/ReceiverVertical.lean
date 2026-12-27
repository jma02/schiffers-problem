import Mathlib.Analysis.Analytic.IsolatedZeros
import Mathlib.Analysis.Calculus.IteratedDeriv.Defs
import Mathlib.Analysis.Calculus.ContDiff.Operations

/-! # Regularizing a zero in one real receiver coordinate -/

open Set Filter Topology
open scoped ContDiff
noncomputable section
namespace Schiffer.Receiver

/-- Differentiate in the last coordinate, keeping both parameters fixed. -/
def vertical (H : (ℝ × ℝ) × ℝ → ℝ) (n : ℕ) (z : (ℝ × ℝ) × ℝ) : ℝ :=
  iteratedDeriv n (fun t => H (z.1,t)) z.2

variable {H : (ℝ × ℝ) × ℝ → ℝ}

/-- Every vertical derivative is jointly smooth in all three variables. -/
theorem vertical_smooth (h : ContDiff ℝ ∞ H) (n : ℕ) :
    ContDiff ℝ ∞ (vertical H n) := by
  induction n with
  | zero => simpa [vertical] using h
  | succ n ih =>
    have eq : vertical H (n+1) = fun z => fderiv ℝ (vertical H n) z (0,1) := by
      funext z
      rw [vertical,iteratedDeriv_succ]
      have path : HasDerivAt (fun t : ℝ => (z.1,t)) (0,1) z.2 :=
        (hasDerivAt_const z.2 z.1).prodMk (hasDerivAt_id z.2)
      exact (((ih.differentiable (by simp) z).hasFDerivAt.comp_hasDerivAt _ path).deriv)
    rw [eq]
    exact (ih.fderiv_right (by simp)).clm_apply contDiff_const

/-- At any zero of a nontrivial analytic slice, some vertical derivative
has a simple zero there. -/
theorem vertical_regular {x : ℝ × ℝ} {t : ℝ}
    (ha : AnalyticOnNhd ℝ (fun s => H (x,s)) univ) (nz : ∃ s, H (x,s) ≠ 0)
    (zero : H (x,t) = 0) :
    ∃ n : ℕ, vertical H n (x,t) = 0 ∧ deriv (fun s => vertical H n (x,s)) t ≠ 0 := by
  classical
  let f := fun s => H (x,s)
  have coeff : ∃ n, iteratedDeriv n f t ≠ 0 := by
    by_contra! all
    have analytic : AnalyticAt ℝ f t := ha t (mem_univ t)
    have series := analytic.hasFPowerSeriesAt
    have germ : f =ᶠ[𝓝 t] 0 := series.locally_zero_iff.mpr (by
      funext n
      apply FormalMultilinearSeries.ofScalars_eq_zero_of_scalar_zero
      rw [all n,zero_div])
    obtain ⟨s,hs⟩ := nz
    exact hs (ha.eqOn_zero_of_preconnected_of_eventuallyEq_zero isPreconnected_univ
      (mem_univ t) germ (mem_univ s))
  obtain ⟨n,hn⟩ : ∃ n, Nat.find coeff = n+1 := by
    cases hN : Nat.find coeff with
    | zero =>
      have hn := Nat.find_spec coeff
      rw [hN,iteratedDeriv_zero] at hn
      exact (hn zero).elim
    | succ n => exact ⟨n,rfl⟩
  have below : n < Nat.find coeff := by omega
  refine ⟨n,not_ne_iff.mp (Nat.find_min coeff below),?_⟩
  have first := Nat.find_spec coeff
  rw [hn,iteratedDeriv_succ] at first
  exact first

end Schiffer.Receiver
