import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv

/-! # Corrected logarithmic convexity from one-sided variational contact -/

namespace Schiffer.Mass
open Real Set Filter Topology
noncomputable section

/-- Touching from above on the right orders the two ordinary derivatives. -/
theorem right_contact {f g : ℝ → ℝ} {t L a b : ℝ} (ht : t < L)
    (hf : HasDerivAt f a t) (hg : HasDerivAt g b t) (touch : f t = g t)
    (bound : ∀ s, t ≤ s → s < L → f s ≤ g s) : a ≤ b := by
  apply le_of_tendsto_of_tendsto (hasDerivAt_iff_tendsto_slope_left_right.mp hf).2
    (hasDerivAt_iff_tendsto_slope_left_right.mp hg).2
  filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds (gt_mem_nhds ht)] with s hs hL
  have hst : t < s := hs
  dsimp [slope,smul_eq_mul]
  rw [touch]
  exact mul_le_mul_of_nonneg_left (sub_le_sub_right (bound s hst.le hL) _) (inv_nonneg.mpr (sub_nonneg.mpr hst.le))

theorem convex_of_contact {k L : ℝ} {A B F T Z : ℝ → ℝ} {G H : ℝ → ℝ → ℝ}
    (dA : DifferentiableOn ℝ A (Iio L)) (dB : DifferentiableOn ℝ B (Iio L))
    (pos : ∀ t < L, 0 < F t) (mass : ∀ t < L, B t ≤ F t)
    (dF : ∀ t < L, HasDerivAt F (2*T t) t)
    (energy : ∀ t < L, A t = k^2*(exp t)^2 * B t + 2*T t)
    (dG : ∀ t < L, HasDerivAt (G t) (deriv B t / 2) t)
    (dH : ∀ t < L, HasDerivAt (H t) (Z t) t)
    (schwarz : ∀ t < L, (T t)^2 ≤ F t * Z t)
    (diagG : ∀ t < L, G t t = B t) (diagH : ∀ t < L, H t t = T t)
    (contact : ∀ t < L, ∀ s, t ≤ s → s < L →
      2*(k^2*(exp t)^2 * G t s + 2*H t s) ≤ A t + A s) :
    ConvexOn ℝ (Iio L) (fun t => log (F t) + k^2*(exp t)^2) := by
  let q := fun t : ℝ => k^2*(exp t)^2
  let V := fun t => A t - q t * B t
  let W := fun t => deriv A t - (2*q t * B t + q t * deriv B t)
  have dQ (t : ℝ) : HasDerivAt q (2*q t) t := by
    convert ((hasDerivAt_exp t).pow 2).const_mul (k^2) using 1
    dsimp [q]
    ring
  have first (t : ℝ) (ht : t < L) : V t = 2*T t := by
    dsimp [V,q]; linarith only [energy t ht]
  have df (t : ℝ) (ht : t < L) : HasDerivAt F (V t) t := by rw [first t ht]; exact dF t ht
  have da (t : ℝ) (ht : t < L) := (dA.differentiableAt (gt_mem_nhds ht)).hasDerivAt
  have db (t : ℝ) (ht : t < L) := (dB.differentiableAt (gt_mem_nhds ht)).hasDerivAt
  have dv (t : ℝ) (ht : t < L) : HasDerivAt V (W t) t := by
    exact (da t ht).sub ((dQ t).mul (db t ht))
  have bound (t : ℝ) (ht : t < L) : q t * deriv B t + 4 * Z t ≤ deriv A t := by
    have h := right_contact ht (((dG t ht).const_mul (q t) |>.add ((dH t ht).const_mul 2)).const_mul 2)
      ((da t ht).const_add (A t)) ?_ (contact t ht)
    · linarith only [h]
    · dsimp [q] at *
      rw [diagG t ht, diagH t ht, energy t ht]
      ring
  let Y := fun t => V t / F t + 2*q t
  let Y' := fun t => (W t * F t - V t * V t)/(F t)^2 + 4*q t
  have dy (t : ℝ) (ht : t < L) : HasDerivAt Y (Y' t) t := by
    convert (((dv t ht).div (df t ht) (pos t ht).ne').add ((dQ t).const_mul 2)) using 1
    dsimp [Y,Y']
    ring
  have dlog (t : ℝ) (ht : t < L) : HasDerivAt (fun t => log (F t) + q t) (Y t) t :=
    ((df t ht).log (pos t ht).ne').add (dQ t)
  have second (t : ℝ) (ht : t < L) : 0 ≤ Y' t := by
    have positive := pos t ht
    have hq : 0 ≤ q t := mul_nonneg (sq_nonneg _) (sq_nonneg _)
    have hA := bound t ht
    have low : 4*Z t-2*q t*B t ≤ W t := by dsimp [W]; linarith only [hA]
    have h₁ := mul_le_mul_of_nonneg_right low positive.le
    have h₂ := mul_le_mul_of_nonneg_left (mass t ht) (show 0 ≤ q t * F t by positivity)
    have h₃ := mul_nonneg hq (sq_nonneg (F t))
    dsimp [Y']
    rw [← neg_le_iff_add_nonneg, le_div_iff₀ (sq_pos_of_pos positive), first t ht]
    nlinarith only [h₁,h₂,h₃,schwarz t ht]
  exact convexOn_of_hasDerivWithinAt2_nonneg (convex_Iio L)
    (fun t ht => (dlog t ht).continuousAt.continuousWithinAt)
    (fun t ht => (dlog t (mem_Iio.mp (interior_subset ht))).hasDerivWithinAt)
    (fun t ht => (dy t (mem_Iio.mp (interior_subset ht))).hasDerivWithinAt)
    (fun t ht => second t (mem_Iio.mp (interior_subset ht)))

end
end Schiffer.Mass
