import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Tactic.Ring

open Set MeasureTheory
open scoped Topology
noncomputable section

namespace Schiffer.Receiver

private theorem closed_curve_integral {a b : ℝ} (hab : a ≤ b) {P Q : ℝ → ℝ}
    (d : ∀ x, HasDerivAt P (Q x) x) (cont : Continuous Q) (ends : P b = P a) :
    (∫ x in Icc a b, Q x) = 0 := by
  rw [integral_Icc_eq_integral_Ioc, ← intervalIntegral.integral_of_le hab,
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => d x) (cont.intervalIntegrable _ _),
    ends, sub_self]

private theorem rectangle_cancel {F G : ℝ × ℝ → ℝ} {a b : ℝ}
    (hF : Continuous F) (hG : Continuous G)
    (h₁ : ∀ s, (∫ t in Icc a b, F (t,s)) = 0)
    (h₂ : ∀ t, (∫ s in Icc a b, G (t,s)) = 0) :
    (∫ t in Icc a b, ∫ s in Icc a b, F (t,s) + G (t,s)) = 0 := by
  let I := Icc a b
  have integr {H : ℝ × ℝ → ℝ} (hH : Continuous H) :
      IntegrableOn H (I ×ˢ I) (volume.prod volume) :=
    hH.continuousOn.integrableOn_compact (isCompact_Icc.prod isCompact_Icc)
  change (∫ t in I, ∫ s in I, (F + G) (t,s)) = 0
  rw [← setIntegral_prod (F + G) (integr (H := F + G) (hF.add hG))]
  simp only [Pi.add_apply]
  rw [integral_add (integr hF) (integr hG),
    ← setIntegral_prod_swap I I F, setIntegral_prod (fun z => F z.swap) (integr (hF.comp continuous_swap)),
    setIntegral_prod _ (integr hG)]
  simp only [I, Prod.swap_prod_mk, h₁, h₂, integral_zero, add_zero]

/-- A product weight evaluated on the difference of two closed planar curves integrates
to zero against their signed tangent determinant on the parameter rectangle. -/
theorem torus_integral_zero {a b : ℝ} (hab : a ≤ b)
    {f₁ f₂ g₁ g₂ ρ₁ ρ₂ : ℝ → ℝ}
    (hf₁ : ContDiff ℝ 1 f₁) (hf₂ : ContDiff ℝ 1 f₂)
    (hg₁ : ContDiff ℝ 1 g₁) (hg₂ : ContDiff ℝ 1 g₂)
    (ef₁ : f₁ b = f₁ a) (ef₂ : f₂ b = f₂ a)
    (eg₁ : g₁ b = g₁ a) (eg₂ : g₂ b = g₂ a)
    (hρ₁ : Continuous ρ₁) (hρ₂ : ContDiff ℝ 1 ρ₂) :
    (∫ t in Icc a b, ∫ s in Icc a b,
      ρ₁ (f₁ t - g₁ s) * ρ₂ (f₂ t - g₂ s) *
        (deriv f₁ t * deriv g₂ s - deriv f₂ t * deriv g₁ s)) = 0 := by
  let P (x : ℝ) := ∫ z in 0..x, ρ₁ z
  have dP (x) : HasDerivAt P (ρ₁ x) x :=
    intervalIntegral.integral_hasDerivAt_right (hρ₁.intervalIntegrable _ _)
      hρ₁.aestronglyMeasurable.stronglyMeasurableAtFilter hρ₁.continuousAt
  have cP : Continuous P := continuous_iff_continuousAt.mpr fun x => (dP x).continuousAt
  let X (z : ℝ × ℝ) := f₁ z.1 - g₁ z.2
  let Y (z : ℝ × ℝ) := f₂ z.1 - g₂ z.2
  have cX : Continuous X := (hf₁.continuous.comp continuous_fst).sub
    (hg₁.continuous.comp continuous_snd)
  have cY : Continuous Y := (hf₂.continuous.comp continuous_fst).sub
    (hg₂.continuous.comp continuous_snd)
  let A (z : ℝ × ℝ) := ρ₁ (X z) * ρ₂ (Y z)
  let B (z : ℝ × ℝ) := P (X z) * deriv ρ₂ (Y z)
  let F (z : ℝ × ℝ) := (A z * deriv f₁ z.1 + B z * deriv f₂ z.1) * deriv g₂ z.2
  let G (z : ℝ × ℝ) := -(A z * deriv g₁ z.2 + B z * deriv g₂ z.2) * deriv f₂ z.1
  have d {h : ℝ → ℝ} (hh : ContDiff ℝ 1 h) (x : ℝ) : HasDerivAt h (deriv h x) x :=
    (hh.differentiable (by decide) x).hasDerivAt
  have cA : Continuous A := (hρ₁.comp cX).mul (hρ₂.continuous.comp cY)
  have cB : Continuous B := (cP.comp cX).mul ((hρ₂.continuous_deriv le_rfl).comp cY)
  have cF : Continuous F := ((cA.mul ((hf₁.continuous_deriv le_rfl).comp continuous_fst)).add
    (cB.mul ((hf₂.continuous_deriv le_rfl).comp continuous_fst))).mul
    ((hg₂.continuous_deriv le_rfl).comp continuous_snd)
  have cG : Continuous G := ((cA.mul ((hg₁.continuous_deriv le_rfl).comp continuous_snd)).add
    (cB.mul ((hg₂.continuous_deriv le_rfl).comp continuous_snd))).neg.mul
    ((hf₂.continuous_deriv le_rfl).comp continuous_fst)
  have eq (t s) : ρ₁ (f₁ t - g₁ s) * ρ₂ (f₂ t - g₂ s) *
        (deriv f₁ t * deriv g₂ s - deriv f₂ t * deriv g₁ s) = F (t,s) + G (t,s) := by
    dsimp [F,G,A,B,X,Y]
    ring
  simp_rw [eq]
  apply rectangle_cancel cF cG
  · intro s
    apply closed_curve_integral hab
      (P := fun t => P (f₁ t - g₁ s) * ρ₂ (f₂ t - g₂ s) * deriv g₂ s)
    · intro t
      convert (((dP _).comp t ((d hf₁ t).sub_const (g₁ s))).mul
        ((d hρ₂ _).comp t ((d hf₂ t).sub_const (g₂ s)))).mul_const (deriv g₂ s) using 1
      dsimp [F,A,B,X,Y,Function.comp_def]
      ring
    · exact cF.comp (continuous_id.prodMk continuous_const)
    · rw [ef₁, ef₂]
  · intro t
    apply closed_curve_integral hab
      (P := fun s => P (f₁ t - g₁ s) * ρ₂ (f₂ t - g₂ s) * deriv f₂ t)
    · intro s
      convert (((dP _).comp s ((d hg₁ s).const_sub (f₁ t))).mul
        ((d hρ₂ _).comp s ((d hg₂ s).const_sub (f₂ t)))).mul_const (deriv f₂ t) using 1
      dsimp [G,A,B,X,Y,Function.comp_def]
      ring
    · exact cG.comp (continuous_const.prodMk continuous_id)
    · rw [eg₁, eg₂]

end Schiffer.Receiver
