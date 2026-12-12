import FiniteRadialDerivative
import FiniteMassWeight

/-!
# Quadratic masses under dilation

A mixed pairing with one scale held fixed has a derivative by the
truncation argument. Comparing two values of the field by the square of
their difference identifies the derivative of the diagonal mass. This
avoids differentiating the zero extension at the boundary.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

namespace Dilation
open WeakEnergy Mass Real

structure Weight (ρ : E → ℝ) : Prop where
  smooth : ContDiff ℝ 1 ρ
  nonneg : ∀ x, 0 ≤ ρ x
  support : tsupport ρ ⊆ closedBall 0 1

omit [FiniteDimensional ℝ E] in
theorem weightB : Weight (b (E := E)) := ⟨contDiff_b,b_nonneg,tsupport_b⟩

omit [FiniteDimensional ℝ E] in
theorem weightW : Weight (w (E := E)) := ⟨contDiff_w,w_nonneg,tsupport_w⟩

variable {ρ u f g : E → ℝ} {k : ℝ} {U : Set E}

omit [FiniteDimensional ℝ E] in
theorem Weight.off (h : Weight ρ) (x : E) (hx : 1 < ‖x‖) : ρ x = 0 := by
  by_contra hn
  exact hx.not_ge (mem_closedBall_zero_iff.mp (h.support (subset_tsupport ρ hn)))

def view (u : E → ℝ) (t : ℝ) (x : E) := u (exp t • x)

omit [FiniteDimensional ℝ E] in
theorem view_cont (h : Continuous u) (t : ℝ) : Continuous (view u t) :=
  h.comp ((continuous_const (y := exp t)).smul continuous_id)

theorem regular_away_zero (h : Field k U u) : ContDiffOn ℝ 1 u {x | u x ≠ 0} :=
  (h.regular.of_le (by decide)).mono fun _ hx => not_not.mp fun hn => hx (h.exterior _ hn)

variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

def pairing (ρ f g : E → ℝ) := ∫ x, ρ x * f x * g x ∂μ
def quad (ρ f : E → ℝ) := ∫ x, ρ x * f x^2 ∂μ
def mass (ρ u : E → ℝ) (t : ℝ) := quad μ ρ (view u t)

omit [μ.IsAddHaarMeasure] [BorelSpace E] [FiniteDimensional ℝ E] [InnerProductSpace ℝ E]
    [NormedAddCommGroup E] in
theorem pairing_diag (ρ f : E → ℝ) : pairing μ ρ f f = quad μ ρ f := by
  simp only [pairing, quad, mul_assoc, sq]

omit [μ.IsAddHaarMeasure] in
theorem Weight.integrable (h : Weight ρ) (hi : IntegrableOn f (closedBall 0 1) μ) :
    Integrable (fun x => ρ x * f x) μ := by
  have hs : Function.support (fun x => ρ x * f x) ⊆ closedBall 0 1 := by
    intro x hx
    exact h.support (subset_tsupport ρ (left_ne_zero_of_mul hx))
  exact (integrableOn_iff_integrable_of_support_subset hs).mp
    (IntegrableOn.continuousOn_mul h.smooth.continuous.continuousOn hi (isCompact_closedBall _ _))

theorem Weight.quad_int (h : Weight ρ) (hf : Continuous f) :
    Integrable (fun x => ρ x * f x ^ 2) μ :=
  h.integrable μ ((hf.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall _ _))

omit [μ.IsAddHaarMeasure] in
theorem Weight.test (h : Weight ρ) (hm : Measurable f)
    (hi : IntegrableOn (fun x => f x ^ 2) (closedBall 0 1) μ) :
    Test μ (fun x => ρ x * f x) := by
  refine ⟨h.smooth.continuous.measurable.mul hm,?_,fun x hx => by rw [h.off x hx,zero_mul]⟩
  simp_rw [mul_pow]
  exact IntegrableOn.continuousOn_mul (h.smooth.continuous.pow 2).continuousOn
    hi (isCompact_closedBall _ _)

omit [μ.IsAddHaarMeasure] in
theorem Weight.pair_int (h : Weight ρ) (hi : IntegrableOn f (closedBall 0 1) μ)
    (hc : Continuous g) : Integrable (fun x => ρ x * f x * g x) μ := by
  simp_rw [mul_assoc]
  exact h.integrable μ (hi.mul_continuousOn hc.continuousOn (isCompact_closedBall _ _))

theorem int_rate (hu : Field k U u) (t : ℝ) :
    IntegrableOn (rate u t) (closedBall 0 1) μ := by
  have hi := rate_sq μ (radial_loc μ hu.continuous (locallyIntegrable_norm_sq μ hu)) t
  have hc : IntegrableOn (fun _ : E => (1:ℝ)) (closedBall 0 1) μ :=
    continuous_const.continuousOn.integrableOn_compact (isCompact_closedBall _ _)
  apply (hi.add hc).mono' (rate_meas hu.continuous t).aestronglyMeasurable
  filter_upwards with x
  simp only [Pi.add_apply,Real.norm_eq_abs]
  nlinarith [sq_nonneg (|rate u t x|-1),sq_abs (rate u t x)]

theorem mass_diff (h : Weight ρ) (hu : Continuous u) : Differentiable ℝ (mass μ ρ u) :=
  differentiable_weight μ h.smooth h.off (hu.pow 2).locallyIntegrable

/-- Mixed mass with fixed first argument. -/
theorem pairing_diff (h : Weight ρ) (hu : Field k U u)
    (hm : Measurable f) (hi : IntegrableOn (fun x => f x ^ 2) (closedBall 0 1) μ) (t : ℝ) :
    HasDerivAt (fun s => pairing μ ρ f (view u s)) (pairing μ ρ f (rate u t)) t :=
  pair_derivative μ hu.continuous (regular_away_zero hu)
    (radial_loc μ hu.continuous (locallyIntegrable_norm_sq μ hu)) (h.test μ hm hi) t

theorem mass_pairing (h : Weight ρ) (hu : Field k U u) (t : ℝ) :
    HasDerivAt (fun s => pairing μ ρ (view u t) (view u s))
      (pairing μ ρ (rate u t) (view u t)) t := by
  have hv := view_cont hu.continuous t
  convert pairing_diff μ h hu hv.measurable
    ((hv.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall _ _)) t using 1
  simp only [pairing,mul_right_comm (ρ _) (rate u t _)]

theorem mass_derivative (h : Weight ρ) (hu : Field k U u) (t : ℝ) :
    HasDerivAt (mass μ ρ u) (2 * pairing μ ρ (rate u t) (view u t)) t := by
  have m := (mass_diff μ h hu.continuous t).hasDerivAt
  have p := (mass_pairing μ h hu t).const_mul 2
  have hm : IsLocalMin
      (fun s => mass μ ρ u s - 2 * pairing μ ρ (view u t) (view u s)) t := by
    apply Eventually.of_forall
    intro s
    have hv := view_cont hu.continuous
    have hp := h.pair_int μ ((hv t).continuousOn.integrableOn_compact
      (isCompact_closedBall _ _)) (hv s)
    have hi : 2 * pairing μ ρ (view u t) (view u s) ≤ mass μ ρ u t + mass μ ρ u s := by
      unfold pairing mass quad
      rw [← integral_const_mul,← integral_add (h.quad_int μ (hv t)) (h.quad_int μ (hv s))]
      apply integral_mono (hp.const_mul _) ((h.quad_int μ (hv t)).add (h.quad_int μ (hv s)))
      intro x
      simp only [Pi.add_apply]
      nlinarith only [mul_nonneg (h.nonneg x) (sq_nonneg (view u t x - view u s x))]
    change mass μ ρ u t - 2 * pairing μ ρ (view u t) (view u t) ≤ _
    rw [pairing_diag]
    change mass μ ρ u t - 2 * mass μ ρ u t ≤ mass μ ρ u s - 2 * pairing μ ρ (view u t) (view u s)
    linarith
  rw [← sub_eq_zero.mp (hm.hasDerivAt_eq_zero (m.sub p))]
  exact m

/-- Weighted Cauchy–Schwarz on the value and its (possibly weak) rate. -/
theorem rate_schwarz (h : Weight ρ) (hu : Field k U u) (t : ℝ) (pos : 0 < mass μ ρ u t) :
    pairing μ ρ (rate u t) (view u t) ^ 2 ≤ mass μ ρ u t * quad μ ρ (rate u t) := by
  let F := mass μ ρ u t
  let T := pairing μ ρ (rate u t) (view u t)
  have hi := h.integrable μ
    (rate_sq μ (radial_loc μ hu.continuous (locallyIntegrable_norm_sq μ hu)) t)
  have hp := h.pair_int μ (int_rate μ hu t) (view_cont hu.continuous t)
  have hv := h.quad_int μ (view_cont hu.continuous t)
  have hq : 0 ≤ F ^ 2 * quad μ ρ (rate u t) + T ^ 2 * mass μ ρ u t -
      2 * F * T * pairing μ ρ (rate u t) (view u t) := by
    unfold mass quad pairing
    rw [← integral_const_mul,← integral_const_mul,← integral_const_mul,
      ← integral_add (hi.const_mul _) (hv.const_mul _)]
    erw [← integral_sub ((hi.const_mul (F^2)).add (hv.const_mul (T^2)))
      (hp.const_mul (2*F*T))]
    apply integral_nonneg
    intro x
    simp only [Pi.add_apply,Pi.zero_apply]
    nlinarith only [mul_nonneg (h.nonneg x) (sq_nonneg (F*rate u t x - T*view u t x))]
  apply (mul_le_mul_iff_right₀ pos).mp
  dsimp only [T,F] at hq
  nlinarith only [hq]

theorem diag_rate (h : Weight ρ) (hu : Field k U u) (t : ℝ) :
    HasDerivAt (fun s => pairing μ ρ (rate u t) (view u s)) (quad μ ρ (rate u t)) t := by
  rw [← pairing_diag]
  exact pairing_diff μ h hu (rate_meas hu.continuous t)
    (rate_sq μ (radial_loc μ hu.continuous (locallyIntegrable_norm_sq μ hu)) t) t

theorem diag_view (h : Weight ρ) (hu : Field k U u) (t : ℝ) :
    HasDerivAt (fun s => pairing μ ρ (view u t) (view u s)) (deriv (mass μ ρ u) t / 2) t := by
  rw [(mass_derivative μ h hu t).deriv,mul_div_cancel_left₀ _ (by norm_num : (2:ℝ) ≠ 0)]
  exact mass_pairing μ h hu t

theorem mass_le (hu : Continuous u) (t : ℝ) : mass μ w u t ≤ mass μ b u t :=
  integral_mono (weightW.quad_int μ (view_cont hu t)) (weightB.quad_int μ (view_cont hu t))
    fun x => mul_le_mul_of_nonneg_right (w_le_b x) (sq_nonneg _)

end Dilation
end Schiffer
