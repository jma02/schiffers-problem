import FiniteDilationMass
import FiniteFieldScale
import FiniteMassConvex

/-!
# Variational proof of corrected log convexity

Write fₜ(x) = u(exp(t) x) and use the compact weights b and w with
∇w = −2 b x. On a region star-shaped about zero, if t ≤ s then fₛ
vanishes on the material of fₜ. Thus w fₛ is an admissible Green test
for fₜ. Nonnegativity of the weighted energy of fₜ − fₛ gives a
one-sided comparison with equality at s = t. Differentiating it on the
right supplies the frequency inequality without any wall flux formula.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

namespace Dilation
open WeakEnergy Mass Real
variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]
  {k : ℝ} {U : Set E} {u : E → ℝ}

def energy (u : E → ℝ) (t : ℝ) :=
  ∫ x, w x * ‖grad (view u t) x‖ ^ 2 ∂μ

def cross (u : E → ℝ) (t s : ℝ) :=
  ∫ x, w x * ⟪grad (view u t) x,grad (view u s) x⟫_ℝ ∂μ

omit [MeasurableSpace E] [BorelSpace E] in
theorem scaled_field (h : Field k U u) (t : ℝ) :
    Field (k*exp t) ((fun x => exp t • x) ⁻¹' U) (view u t) := h.scale _ (exp_pos _)

theorem energy_integrable (h : Field k U u) (t : ℝ) :
    Integrable (fun x => w x * ‖grad (view u t) x‖ ^ 2) μ :=
  weightW.integrable μ ((locallyIntegrable_norm_sq μ (scaled_field h t)).integrableOn_isCompact
    (isCompact_closedBall _ _))

theorem energy_diff (h : Field k U u) : Differentiable ℝ (energy μ u) := by
  have e : energy μ u = fun t => exp t ^ 2 *
      ∫ x, w x * ‖grad u (exp t • x)‖ ^ 2 ∂μ := by
    funext t
    rw [energy,← integral_const_mul]
    apply integral_congr_ae
    filter_upwards with x
    unfold view
    rw [h.grad_scale _ (exp_pos _),norm_smul,Real.norm_of_nonneg (exp_pos _).le]
    ring
  rw [e]
  exact (Real.differentiable_exp.pow _).mul (differentiable_weight μ contDiff_w weightW.off
    (locallyIntegrable_norm_sq μ h))

theorem cross_le_energy (h : Field k U u) (t s : ℝ) :
    2 * cross μ u t s ≤ energy μ u t + energy μ u s := by
  have ht := energy_integrable μ h t
  have hs := energy_integrable μ h s
  unfold cross energy
  rw [← integral_const_mul,← integral_add ht hs]
  apply le_trans (le_abs_self _)
  rw [← Real.norm_eq_abs]
  apply norm_integral_le_of_norm_le (ht.add hs)
  filter_upwards with x
  simp only [Pi.add_apply,Real.norm_eq_abs, abs_mul,abs_of_nonneg (w_nonneg x),abs_of_pos
    (by norm_num : (0:ℝ)<2)]
  have hxy := abs_real_inner_le_norm (grad (view u t) x) (grad (view u s) x)
  have hle := mul_le_mul_of_nonneg_left hxy (w_nonneg x)
  nlinarith only [hle, mul_nonneg (w_nonneg x)
    (sq_nonneg (‖grad (view u t) x‖ - ‖grad (view u s) x‖))]

/-- When testing from t toward s, only values meeting supp w occur. -/
theorem cross_identity (h : Field k U u) (t s : ℝ)
    (hs : ∀ x, ‖x‖ ≤ 1 → view u s x ≠ 0 → exp t • x ∈ U) :
    cross μ u t s = k^2*(exp t)^2 * pairing μ w (view u t) (view u s) +
      2 * pairing μ b (rate u t) (view u s) := by
  have ht := scaled_field h t
  have hv := scaled_field h s
  have g := mixed_energy μ ht hv.continuous (regular_away_zero hv)
    (locallyIntegrable_norm_sq μ hv) contDiff_w compact_w
    (fun x hx => hs x (mem_closedBall_zero_iff.mp (tsupport_w hx.1)) hx.2)
  have hi := weightW.pair_int μ (ht.continuous.continuousOn.integrableOn_compact
    (isCompact_closedBall _ _)) hv.continuous
  have hj := weightB.pair_int μ (int_rate μ h t) hv.continuous
  unfold cross pairing
  rw [g,← integral_const_mul,← integral_const_mul,← integral_add (hi.const_mul _) (hj.const_mul _)]
  apply integral_congr_ae
  filter_upwards with x
  have hz : ⟪x,grad (view u t) x⟫_ℝ = rate u t x := by
    unfold view
    rw [h.grad_scale _ (exp_pos _),real_inner_smul_right,real_inner_comm,rate,radial,
      real_inner_smul_right]
  rw [fderiv_w,hz]
  ring

theorem energy_eq (h : Field k U u) (t : ℝ) :
    energy μ u t = k^2*(exp t)^2 * mass μ w u t + 2 * pairing μ b (rate u t) (view u t) := by
  have ht := cross_identity μ h t t (fun x _ hx => not_not.mp fun hn => hx (h.exterior _ hn))
  rw [pairing_diag] at ht
  simpa only [energy,cross,real_inner_self_eq_norm_sq,mass] using ht

/-- A local star condition on the fluid is sufficient, since the weight
vanishes off the unit ball. -/
theorem corrected_convexity (h : Field k U u) {R : ℝ} (hR : 0 < R)
    (star : ∀ y ∈ ball (0:E) R ∩ U, ∀ r : ℝ, 0 ≤ r → r ≤ 1 → r • y ∈ U)
    (pos : ∀ t < log R, 0 < mass μ b u t) :
    ConvexOn ℝ (Iio (log R)) (fun t => log (mass μ b u t) + k^2 * exp t ^ 2) := by
  refine convex_of_contact (A := energy μ u) (B := mass μ w u) (F := mass μ b u)
    (G := fun t s => pairing μ w (view u t) (view u s))
    (H := fun t s => pairing μ b (rate u t) (view u s))
    (T := fun t => pairing μ b (rate u t) (view u t)) (Z := fun t => quad μ b (rate u t))
    (energy_diff μ h).differentiableOn (mass_diff μ weightW h.continuous).differentiableOn pos
    (fun t _ => mass_le μ h.continuous t) (fun t _ => mass_derivative μ weightB h t)
    (fun t _ => energy_eq μ h t) (fun t _ => diag_view μ weightW h t)
    (fun t _ => diag_rate μ weightB h t) (fun t ht => rate_schwarz μ weightB h t (pos t ht))
    (fun t _ => pairing_diag μ w _) (fun _ _ => rfl) ?_
  intro t _ s hts hs
  have hsub (x : E) (hx : ‖x‖ ≤ 1) (hne : view u s x ≠ 0) : exp t • x ∈ U := by
    have hb : exp s • x ∈ ball (0:E) R := by
      rw [mem_ball,dist_zero_right,norm_smul,Real.norm_of_nonneg (exp_pos _).le]
      exact (mul_le_of_le_one_right (exp_pos _).le hx).trans_lt ((Real.lt_log_iff_exp_lt hR).mp hs)
    have hf : exp s • x ∈ U := not_not.mp fun hn => hne (h.exterior _ hn)
    have hi := star _ ⟨hb,hf⟩ (exp t / exp s) (by positivity)
      ((div_le_one (exp_pos s)).mpr (exp_le_exp.mpr hts))
    rwa [smul_smul,div_mul_cancel₀ _ (exp_pos s).ne'] at hi
  rw [← cross_identity μ h t s hsub]
  exact cross_le_energy μ h t s

end Dilation
end Schiffer
