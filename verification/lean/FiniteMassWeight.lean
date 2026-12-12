import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.Normed.Module.FiniteDimension
import Mathlib.Analysis.Calculus.Deriv.Pow

/-! # Radial weights for the weighted mass and frequency -/

namespace Schiffer.Mass
open Set Metric Filter Topology
open scoped RealInnerProductSpace
noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

def b (x : E) : ℝ := (max (1-‖x‖^2) 0)^3

def w (x : E) : ℝ := (max (1-‖x‖^2) 0)^4 / 4

private theorem power_deriv (n : ℕ) (x : ℝ) :
    HasDerivAt (fun y : ℝ => (max y 0)^(n+2)) (((n+2 : ℕ):ℝ)*(max x 0)^(n+1)) x := by
  rcases lt_trichotomy x 0 with hx | rfl | hx
  · simp only [max_eq_right hx.le, zero_pow (Nat.succ_ne_zero _), mul_zero]
    apply (hasDerivAt_const x (0:ℝ)).congr_of_eventuallyEq
    filter_upwards [gt_mem_nhds hx] with t ht
    simp [max_eq_right ht.le]
  · simp only [max_self, zero_pow (Nat.succ_ne_zero _), mul_zero]
    have hl : HasDerivWithinAt (fun y : ℝ => (max y 0)^(n+2)) 0 (Iic 0) 0 := by
      apply (hasDerivAt_const 0 (0:ℝ)).hasDerivWithinAt.congr
      · intro y hy; simp [max_eq_right (show y ≤ 0 from hy)]
      · simp
    have hr : HasDerivWithinAt (fun y : ℝ => (max y 0)^(n+2)) 0 (Ici 0) 0 := by
      have h := (hasDerivAt_pow (n+2) (0:ℝ)).hasDerivWithinAt (s := Ici 0)
      simp at h
      exact h.congr (fun y hy => by simp [max_eq_left (show 0 ≤ y from hy)]) (by simp)
    simpa only [Iic_union_Ici,hasDerivWithinAt_univ] using hl.union hr
  · rw [max_eq_left hx.le]
    apply (hasDerivAt_pow (n+2) x).congr_of_eventuallyEq
    filter_upwards [lt_mem_nhds hx] with t ht
    simp [max_eq_left ht.le]

private theorem power_contDiff (n : ℕ) : ContDiff ℝ 1 (fun x : ℝ => (max x 0)^(n+2)) := by
  apply contDiff_one_iff_deriv.mpr
  refine ⟨fun x => (power_deriv n x).differentiableAt, ?_⟩
  have h : deriv (fun x : ℝ => (max x 0)^(n+2)) =
      fun x => ((n+2 : ℕ):ℝ)*(max x 0)^(n+1) := funext fun x => (power_deriv n x).deriv
  rw [h]
  fun_prop

theorem contDiff_b : ContDiff ℝ 1 (b (E := E)) :=
  (power_contDiff 1).comp (contDiff_const.sub (contDiff_id.norm_sq ℝ))

theorem contDiff_w : ContDiff ℝ 1 (w (E := E)) :=
  ((power_contDiff 2).comp (contDiff_const.sub (contDiff_id.norm_sq ℝ))).div_const _

omit [InnerProductSpace ℝ E] in
theorem b_nonneg (x : E) : 0 ≤ b x := pow_nonneg (le_max_right ..) _

omit [InnerProductSpace ℝ E] in
theorem w_nonneg (x : E) : 0 ≤ w x := by unfold w; positivity

omit [InnerProductSpace ℝ E] in
theorem w_le_b (x : E) : w x ≤ b x := by
  have h : max (1-‖x‖^2) 0 ≤ 1 := max_le (by nlinarith [sq_nonneg ‖x‖]) (by norm_num)
  have h' := mul_le_mul_of_nonneg_left h (b_nonneg x)
  dsimp [w,b] at *
  nlinarith only [h',pow_nonneg (le_max_right (1-‖x‖^2) 0) 3]

theorem fderiv_w (x v : E) : fderiv ℝ w x v = -2 * b x * ⟪x,v⟫ := by
  have hg := (hasFDerivAt_const (1:ℝ) x).sub (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  have h := ((power_deriv 2 (1-‖x‖^2)).comp_hasFDerivAt x hg).const_smul (4:ℝ)⁻¹
  change HasFDerivAt (fun y : E => (4:ℝ)⁻¹ * (max (1-‖y‖^2) 0)^4) _ x at h
  have heq : w (E := E) = fun y : E => (4:ℝ)⁻¹ * (max (1-‖y‖^2) 0)^4 := by
    funext y; unfold w; ring
  rw [heq,h.fderiv]
  simp [b,smul_eq_mul]
  ring

omit [InnerProductSpace ℝ E] in
theorem tsupport_b : tsupport (b (E := E)) ⊆ closedBall 0 1 := by
  apply closure_minimal _ isClosed_closedBall
  intro x hx
  by_contra hn
  have h : 1 < ‖x‖ := by simpa using hn
  exact hx (by simp [b, max_eq_right (show 1-‖x‖^2 ≤ 0 by nlinarith)])

omit [InnerProductSpace ℝ E] in
theorem tsupport_w : tsupport (w (E := E)) ⊆ closedBall 0 1 := by
  apply closure_minimal _ isClosed_closedBall
  intro x hx
  by_contra hn
  have h : 1 < ‖x‖ := by simpa using hn
  exact hx (by simp [w, max_eq_right (show 1-‖x‖^2 ≤ 0 by nlinarith)])

omit [InnerProductSpace ℝ E] in
theorem compact_b [ProperSpace E] : HasCompactSupport (b (E := E)) :=
  (isCompact_closedBall (0:E) 1).of_isClosed_subset (isClosed_tsupport _) tsupport_b

omit [InnerProductSpace ℝ E] in
theorem compact_w [ProperSpace E] : HasCompactSupport (w (E := E)) :=
  (isCompact_closedBall (0:E) 1).of_isClosed_subset (isClosed_tsupport _) tsupport_w

end
end Schiffer.Mass
