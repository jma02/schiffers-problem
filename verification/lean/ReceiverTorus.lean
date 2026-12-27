import ReceiverSign
import ReceiverTorusIntegral
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.Deriv.Slope

open Set Filter MeasureTheory
open scoped Topology
noncomputable section

namespace Schiffer.Receiver

local notation "I" => Icc (-Real.pi) Real.pi

private theorem deriv_coordinates {f : ℝ → ℝ × ℝ} (hf : ContDiff ℝ 1 f) (x : ℝ) :
    deriv f x = (deriv (fun t => (f t).1) x, deriv (fun t => (f t).2) x) :=
  (((hf.fst.differentiable le_rfl x).hasDerivAt).prodMk
    (hf.snd.differentiable le_rfl x).hasDerivAt).deriv

/-- If two closed planar curves meet at just one parameter pair, their tangent
determinant vanishes at that pair. -/
theorem closed_curves_tangent_det_zero {f g : ℝ → ℝ × ℝ}
    (hf : ContDiff ℝ 1 f) (hg : ContDiff ℝ 1 g)
    (ef : f Real.pi = f (-Real.pi)) (eg : g Real.pi = g (-Real.pi))
    (base : f 0 = g 0)
    (unique : ∀ t ∈ I, ∀ s ∈ I, f t = g s → t = 0 ∧ s = 0) :
    (deriv f 0).1 * (deriv g 0).2 - (deriv f 0).2 * (deriv g 0).1 = 0 := by
  let H (z : ℝ × ℝ) := f z.1 - g z.2
  let D (z : ℝ × ℝ) := (deriv f z.1).1 * (deriv g z.2).2 - (deriv f z.1).2 * (deriv g z.2).1
  have fc : Continuous (fun z : ℝ × ℝ => deriv f z.1) := (hf.continuous_deriv le_rfl).comp continuous_fst
  have gc : Continuous (fun z : ℝ × ℝ => deriv g z.2) := (hg.continuous_deriv le_rfl).comp continuous_snd
  apply zero_of_test_integrals H D
    ((hf.continuous.comp continuous_fst).sub (hg.continuous.comp continuous_snd))
    ((fc.fst.mul gc.snd).sub (fc.snd.mul gc.fst)) (sub_eq_zero.mpr base)
  · intro z hz eq
    obtain ⟨h₁,h₂⟩ := unique _ hz.1 _ hz.2 (sub_eq_zero.mp eq)
    exact Prod.ext h₁ h₂
  · intro ρ₁ ρ₂ hρ₁ hρ₂
    simp only [H, D, deriv_coordinates hf, deriv_coordinates hg, Prod.fst_sub, Prod.snd_sub]
    exact torus_integral_zero (neg_nonpos.mpr Real.pi_pos.le |>.trans Real.pi_pos.le)
      hf.fst hf.snd hg.fst hg.snd (congrArg Prod.fst ef) (congrArg Prod.snd ef)
      (congrArg Prod.fst eg) (congrArg Prod.snd eg) hρ₁.continuous hρ₂

private theorem tangent_bound {f g : ℝ → ℝ × ℝ} {u v : ℝ × ℝ} {c : ℝ}
    (df : HasDerivAt f u 0) (dg : HasDerivAt g v 0) (base : f 0 = g 0)
    (bound : ∀ t ∈ I, ∀ s ∈ I, c * (|t| + |s|) ≤ ‖f t - g s‖) (a b : ℝ) :
    c * (|a| + |b|) ≤ ‖a • u - b • v‖ := by
  have chain {h : ℝ → ℝ × ℝ} {w : ℝ × ℝ} (dh : HasDerivAt h w 0) (m : ℝ) :
      HasDerivAt (fun t : ℝ => h (t*m)) (m • w) 0 := by
    apply dh.scomp_of_eq 0 (h := fun t : ℝ => t*m)
    · simpa using (hasDerivAt_id (0 : ℝ)).mul_const m
    · simp
  have tend := ((chain df a).sub (chain dg b)).tendsto_slope_zero_right.norm
  simp only [Pi.sub_apply, zero_add, zero_mul, base, sub_self, sub_zero] at tend
  apply ge_of_tendsto tend
  have small (m : ℝ) : ∀ᶠ t in 𝓝[>] (0 : ℝ), t*m ∈ I := by
    have cont : ContinuousAt (fun t : ℝ => t*m) 0 := (continuous_id.mul continuous_const).continuousAt
    apply (cont.tendsto.mono_left nhdsWithin_le_nhds)
    simpa using (Icc_mem_nhds (neg_lt_zero.mpr Real.pi_pos) Real.pi_pos)
  filter_upwards [small a, small b, self_mem_nhdsWithin] with t ha hb (ht : 0 < t)
  rw [norm_smul, Real.norm_eq_abs, abs_inv, abs_of_pos ht, le_inv_mul_iff₀ ht]
  have h := bound _ ha _ hb
  rw [abs_mul, abs_mul, abs_of_pos ht] at h
  nlinarith only [h]

private theorem eq_zero_of_abs_bound {c t s : ℝ} (hc : 0 < c)
    (h : c * (|t| + |s|) ≤ 0) : t = 0 ∧ s = 0 := by
  have hsum := nonpos_of_mul_nonpos_right h hc
  exact ⟨abs_eq_zero.mp (le_antisymm (by linarith [abs_nonneg s]) (abs_nonneg t)),
    abs_eq_zero.mp (le_antisymm (by linarith [abs_nonneg t]) (abs_nonneg s))⟩

/-- Closing both planar response curves rules out a positive lower Lipschitz bound
for the distance between different branches through their shared point. -/
theorem closed_curves_no_cross_bound {f g : ℝ → ℝ × ℝ}
    (hf : ContDiff ℝ 1 f) (hg : ContDiff ℝ 1 g)
    (ef : f Real.pi = f (-Real.pi)) (eg : g Real.pi = g (-Real.pi))
    (base : f 0 = g 0) :
    ¬ ∃ c : ℝ, 0 < c ∧ ∀ t ∈ I, ∀ s ∈ I, c * (|t| + |s|) ≤ ‖f t - g s‖ := by
  rintro ⟨c,hc,bound⟩
  have unique : ∀ t ∈ I, ∀ s ∈ I, f t = g s → t = 0 ∧ s = 0 := by
    intro t ht s hs eq
    have h := bound t ht s hs
    rw [eq, sub_self, norm_zero] at h
    exact eq_zero_of_abs_bound hc h
  let u := deriv f 0
  let v := deriv g 0
  have det : u.1 * v.2 - u.2 * v.1 = 0 := closed_curves_tangent_det_zero hf hg ef eg base unique
  have indep (a b : ℝ) (eq : a • u = b • v) : a = 0 ∧ b = 0 := by
    have h := tangent_bound (hf.differentiable le_rfl 0).hasDerivAt
      (hg.differentiable le_rfl 0).hasDerivAt base bound a b
    change c * (|a| + |b|) ≤ ‖a • u - b • v‖ at h
    rw [eq, sub_self, norm_zero] at h
    exact eq_zero_of_abs_bound hc h
  obtain ⟨_, hu₁⟩ := indep v.1 u.1 (Prod.ext (mul_comm _ _) (by
    change v.1 * u.2 = u.1 * v.2
    linarith only [det]))
  obtain ⟨_, hu₂⟩ := indep v.2 u.2 (Prod.ext (by
    change v.2 * u.1 = u.2 * v.1
    linarith only [det]) (mul_comm _ _))
  exact one_ne_zero (indep 1 0 (by simp [show u = 0 from Prod.ext hu₁ hu₂])).1

end Schiffer.Receiver
