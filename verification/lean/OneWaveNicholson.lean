import Mathlib.Analysis.SpecialFunctions.Gamma.Basic
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.MeasureTheory.Integral.ExpDecay
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
# Strict order comparison from Nicholson's formula

The only special-function input of `nicholson_strict_order_ratio` is
Nicholson's formula for the squared Hankel magnitude with the explicit
Laplace integral for K₀. The proof establishes convergence, differentiates
the kernel, derives its modified Bessel equation by integration by parts,
and integrates the strict covariance inequality on the positive half-line.
-/

namespace OneWave.Nicholson
noncomputable section
open Set Filter MeasureTheory
open scoped Topology

local notation "ray" => Ioi (0 : ℝ)
local notation "μ" => volume.restrict ray

/-- Positivity on a tail gives a strictly positive integral even when the
integrand vanishes at a point of the half-line. -/
private theorem integral_pos_on_tail {f : ℝ → ℝ} (hf : Integrable f μ)
    (hn : ∀ x ∈ ray, 0 ≤ f x) {a : ℝ} (ha : 0 ≤ a)
    (hp : ∀ x, a < x → 0 < f x) : 0 < ∫ x, f x ∂μ := by
  apply (setIntegral_pos_iff_support_of_nonneg_ae
    ((ae_restrict_mem measurableSet_Ioi).mono hn) hf).2
  have hz : 0 < volume (Ioo a (a + 1)) := by simp [Real.volume_Ioo]
  apply lt_of_lt_of_le hz
  apply measure_mono
  intro x hx
  exact ⟨(hp x hx.1).ne', ha.trans_lt hx.1⟩

private def pairing (a b c d A B C D : ℝ) := b * C + c * B - a * D - d * A

private theorem pairing_swap (a b c d A B C D : ℝ) :
    pairing a b c d A B C D = pairing A B C D a b c d := by unfold pairing; ring

private theorem integrable_pairing {A B C D : ℝ → ℝ}
    (hA : Integrable A μ) (hB : Integrable B μ) (hC : Integrable C μ) (hD : Integrable D μ)
    (a b c d : ℝ) : Integrable (fun t ↦ pairing a b c d (A t) (B t) (C t) (D t)) μ :=
  ((((hC.const_mul b).add (hB.const_mul c)).sub (hD.const_mul a)).sub (hA.const_mul d))

private theorem integral_pairing {A B C D : ℝ → ℝ}
    (hA : Integrable A μ) (hB : Integrable B μ) (hC : Integrable C μ) (hD : Integrable D μ)
    (a b c d : ℝ) :
    (∫ t, pairing a b c d (A t) (B t) (C t) (D t) ∂μ) =
    pairing a b c d (∫ t, A t ∂μ) (∫ t, B t ∂μ) (∫ t, C t ∂μ) (∫ t, D t ∂μ) := by
  unfold pairing
  rw [integral_sub (f := fun t ↦ b * C t + c * B t - a * D t) (((hC.const_mul b).add (hB.const_mul c)).sub (hD.const_mul a))
      (hA.const_mul d), integral_sub (f := fun t ↦ b * C t + c * B t) ((hC.const_mul b).add (hB.const_mul c)) (hD.const_mul a),
      integral_add (hC.const_mul b) (hB.const_mul c)]
  simp only [integral_const_mul]

/-- Integrating the symmetrized covariance kernel twice yields the strict
determinant inequality for the four weighted integrals. -/
theorem strict_integral_comparison {X Y U V : ℝ → ℝ}
    (hX : ∀ x ∈ ray, 0 < X x) (hU : ∀ x ∈ ray, 0 < U x)
    (hf : StrictAntiOn (fun x ↦ Y x / X x) ray)
    (hg : StrictMonoOn (fun x ↦ V x / U x) ray)
    (hA : Integrable (fun x ↦ X x * U x) μ) (hB : Integrable (fun x ↦ X x * V x) μ)
    (hC : Integrable (fun x ↦ Y x * U x) μ) (hD : Integrable (fun x ↦ Y x * V x) μ) :
    (∫ x, Y x * V x ∂μ) * (∫ x, X x * U x ∂μ) <
    (∫ x, X x * V x ∂μ) * (∫ x, Y x * U x ∂μ) := by
  let A t := X t * U t
  let B t := X t * V t
  let C t := Y t * U t
  let D t := Y t * V t
  let P s t := pairing (A s) (B s) (C s) (D s) (A t) (B t) (C t) (D t)
  have swap s t : P s t = P t s := pairing_swap ..
  have pos {s t} (hs : s ∈ ray) (ht : t ∈ ray) (hst : s < t) : 0 < P s t := by
    have h₁ := (div_lt_div_iff₀ (hX t ht) (hX s hs)).mp (hf hs ht hst)
    have h₂ := (div_lt_div_iff₀ (hU s hs) (hU t ht)).mp (hg hs ht hst)
    have e : P s t = (Y s * X t - Y t * X s) * (V t * U s - V s * U t) := by
      dsimp [P, pairing, A, B, C, D]; ring
    rw [e]
    exact mul_pos (sub_pos.mpr h₁) (sub_pos.mpr h₂)
  let a := ∫ t, A t ∂μ
  let b := ∫ t, B t ∂μ
  let c := ∫ t, C t ∂μ
  let d := ∫ t, D t ∂μ
  have inner (s) (hs : s ∈ ray) : 0 < pairing a b c d (A s) (B s) (C s) (D s) := by
    rw [pairing_swap, ← integral_pairing hA hB hC hD]
    refine integral_pos_on_tail (integrable_pairing hA hB hC hD ..) ?_ (le_of_lt hs) ?_
    · intro t ht
      change 0 ≤ P s t
      rcases lt_trichotomy s t with h | h | h
      · exact (pos hs ht h).le
      · subst t; dsimp [P, pairing, A, B, C, D]; ring_nf; rfl
      · rw [swap]; exact (pos ht hs h).le
    · intro t hst
      exact pos hs (lt_trans hs hst) hst
  have final : 0 < pairing a b c d a b c d := by
    rw [← integral_pairing hA hB hC hD]
    exact integral_pos_on_tail (integrable_pairing hA hB hC hD ..)
      (fun s hs ↦ (inner s hs).le) (le_refl 0) inner
  change d * a < b * c
  unfold pairing at final
  linarith only [final, mul_comm b c, mul_comm a d]

private theorem anti_of_derivative {f : ℝ → ℝ}
    (h : ∀ x ∈ ray, ∃ d, HasDerivAt f d x ∧ d < 0) : StrictAntiOn f ray := by
  apply strictAntiOn_of_deriv_neg (convex_Ioi 0)
  · intro x hx
    obtain ⟨_, hd, _⟩ := h x hx
    exact hd.continuousAt.continuousWithinAt
  · intro x hx
    obtain ⟨_, hd, hn⟩ := h x (interior_subset hx)
    simpa only [hd.deriv] using hn

/-- The order-zero modified Bessel equation and `-K' > K > 0` force the
scaled logarithmic derivative to decrease on the positive half-line. -/
theorem scaled_log_derivative_anti {K K' : ℝ → ℝ}
    (hK : ∀ x ∈ ray, HasDerivAt K (K' x) x)
    (hODE : ∀ x ∈ ray, HasDerivAt K' (K x - K' x / x) x)
    (hp : ∀ x ∈ ray, 0 < K x) (hlt : ∀ x ∈ ray, K x < -K' x) :
    StrictAntiOn (fun x ↦ x * K' x / K x) ray := by
  apply anti_of_derivative
  intro x hx
  have hx0 : 0 < x := hx
  have h₀ := hp x hx
  have h₁ := hlt x hx
  have hd := (((hasDerivAt_id x).mul (hODE x hx)).div (hK x hx) h₀.ne')
  refine ⟨_, hd, ?_⟩
  change ( (1 * K' x + x * (K x - K' x / x)) * K x - x * K' x * K' x) / K x ^ 2 < 0
  apply div_neg_of_neg_of_pos _ (sq_pos_of_pos h₀)
  have e : x * (K' x / x) = K' x := by field_simp
  have ht := mul_neg_of_pos_of_neg hx0
    (mul_neg_of_pos_of_neg (show 0 < K x - K' x by linarith) (show K x + K' x < 0 by linarith))
  rw [mul_sub, e]
  nlinarith only [ht]

/-- Ratio of the same kernel at two scales. -/
theorem scaled_kernel_ratio_anti {K K' : ℝ → ℝ}
    (hK : ∀ x ∈ ray, HasDerivAt K (K' x) x) (hp : ∀ x ∈ ray, 0 < K x)
    (hlog : StrictAntiOn (fun x ↦ x * K' x / K x) ray)
    {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    StrictAntiOn (fun x ↦ K (b * x) / K (a * x)) ray := by
  apply anti_of_derivative
  intro x hx
  have hx0 : 0 < x := hx
  have ha' : 0 < a * x := mul_pos ha hx0
  have hb' : 0 < b * x := mul_pos (ha.trans hab) hx0
  have deriv_scale (r : ℝ) (hr : 0 < r * x) :
      HasDerivAt (fun s ↦ K (r * s)) (K' (r * x) * r) x := by
    simpa using (hK (r * x) hr).comp x ((hasDerivAt_id x).const_mul r)
  refine ⟨_, (deriv_scale b hb').div (deriv_scale a ha') (hp _ ha').ne', ?_⟩
  apply div_neg_of_neg_of_pos _ (sq_pos_of_pos (hp _ ha'))
  have h := (div_lt_div_iff₀ (hp _ hb') (hp _ ha')).mp
    (hlog ha' hb' (mul_lt_mul_of_pos_right hab hx0))
  apply (mul_lt_mul_iff_right₀ hx0).mp
  dsimp
  nlinarith only [h]

/-- The quotient of the two hyperbolic Nicholson factors strictly increases,
including when the lower order is zero. -/
theorem cosh_ratio_mono {a b : ℝ} (ha : 0 ≤ a) (hab : a < b) :
    StrictMonoOn (fun t ↦ Real.cosh (b * t) / Real.cosh (a * t)) ray := by
  have hd (r x : ℝ) : HasDerivAt (fun t ↦ Real.cosh (r * t)) (Real.sinh (r*x) * r) x := by
    simpa using (Real.hasDerivAt_cosh (r * x)).comp x ((hasDerivAt_id x).const_mul r)
  have hd' (x : ℝ) := (hd b x).div (hd a x) (Real.cosh_pos _).ne'
  apply strictMonoOn_of_deriv_pos (convex_Ioi 0) (fun x _ ↦ (hd' x).continuousAt.continuousWithinAt)
  intro x hx
  have hx0 : 0 < x := interior_subset hx
  rw [(hd' x).deriv]
  apply div_pos _ (sq_pos_of_pos (Real.cosh_pos _))
  have e := Real.sinh_sub (b*x) (a*x)
  have h₁ := mul_pos (sub_pos.mpr hab)
    (mul_pos (Real.sinh_pos_iff.mpr (mul_pos (ha.trans_lt hab) hx0)) (Real.cosh_pos (a*x)))
  have h₂ := mul_nonneg ha (Real.sinh_pos_iff.mpr (sub_pos.mpr (mul_lt_mul_of_pos_right hab hx0))).le
  rw [e] at h₂
  nlinarith only [h₁, h₂]

/-- The Laplace representations for orders zero and one imply the strict
kernel inequalities needed by the differential comparison. -/
theorem laplace_kernel_bounds {K₀ K₁ : ℝ → ℝ}
    (h₀ : ∀ x ∈ ray, Integrable (fun t ↦ Real.exp (-x * Real.cosh t)) μ)
    (h₁ : ∀ x ∈ ray, Integrable (fun t ↦ Real.exp (-x * Real.cosh t) * Real.cosh t) μ)
    (r₀ : ∀ x ∈ ray, K₀ x = ∫ t, Real.exp (-x * Real.cosh t) ∂μ)
    (r₁ : ∀ x ∈ ray, K₁ x = ∫ t, Real.exp (-x * Real.cosh t) * Real.cosh t ∂μ)
    (x : ℝ) (hx : x ∈ ray) : 0 < K₀ x ∧ K₀ x < K₁ x := by
  rw [r₀ x hx, r₁ x hx]
  constructor
  · exact integral_pos_on_tail (h₀ x hx) (fun t _ ↦ (Real.exp_pos _).le)
      (le_refl 0) (fun t _ ↦ Real.exp_pos _)
  · apply sub_pos.mp
    rw [← integral_sub (h₁ x hx) (h₀ x hx)]
    have pos (t : ℝ) (ht : 0 < t) : 0 < Real.exp (-x * Real.cosh t) * Real.cosh t -
        Real.exp (-x * Real.cosh t) := by
      have := mul_pos (Real.exp_pos (-x * Real.cosh t)) (sub_pos.mpr (Real.one_lt_cosh.mpr ht.ne'))
      linarith only [this]
    exact integral_pos_on_tail ((h₁ x hx).sub (h₀ x hx)) (fun t ht ↦ (pos t ht).le)
      (le_refl 0) pos

/-- The integrand in Nicholson's representation on the positive half-line. -/
def integrand (K : ℝ → ℝ) (n : ℕ) (r t : ℝ) :=
  K (2 * r * Real.sinh t) * Real.cosh (2 * (n : ℝ) * t)

private theorem norm_pos_of_representation {z : ℂ} {f : ℝ → ℝ}
    (hi : Integrable f μ) (hf : ∀ t ∈ ray, 0 < f t)
    (he : ‖z‖ ^ 2 = (8 / Real.pi ^ 2) * ∫ t, f t ∂μ) : 0 < ‖z‖ := by
  have ht := integral_pos_on_tail hi (fun t h ↦ (hf t h).le) (le_refl 0) hf
  have hc : 0 < 8 / Real.pi ^ 2 := by positivity
  have h2 : 0 < ‖z‖ ^ 2 := he.symm ▸ mul_pos hc ht
  exact lt_of_le_of_ne (norm_nonneg _) (by intro h; rw [← h] at h2; norm_num at h2)

/-- Conditional form of the strict order comparison for complex Hankel
values. The analytic inputs are Nicholson's representation and its
integrability, the modified Bessel equation, the first derivative recurrence,
and the two strict kernel bounds proved above from the Laplace formulas. -/
theorem strict_order_ratio {H : ℕ → ℝ → ℂ} {K K' : ℝ → ℝ}
    (hK : ∀ x ∈ ray, HasDerivAt K (K' x) x)
    (hODE : ∀ x ∈ ray, HasDerivAt K' (K x - K' x / x) x)
    (hbound : ∀ x ∈ ray, 0 < K x ∧ K x < -K' x)
    (hint : ∀ m r, 0 < r → Integrable (integrand K m r) μ)
    (hNich : ∀ m r, 0 < r → ‖H m r‖ ^ 2 = (8 / Real.pi ^ 2) * ∫ t, integrand K m r t ∂μ)
    {l n : ℕ} (hln : l < n) :
    StrictAntiOn (fun r ↦ ‖H n r‖ / ‖H l r‖) ray := by
  intro a ha b hb hab
  have ha0 : 0 < a := ha
  have hb0 : 0 < b := hb
  have hp (x : ℝ) (hx : x ∈ ray) := (hbound x hx).1
  have hlog := scaled_log_derivative_anti hK hODE hp (fun x hx ↦ (hbound x hx).2)
  have hscale := scaled_kernel_ratio_anti hK hp hlog (a := 2*a) (b := 2*b)
    (by linarith) (by linarith)
  have hf : StrictAntiOn (fun t ↦ K (2*b*Real.sinh t) / K (2*a*Real.sinh t)) ray := by
    intro s hs t ht hst
    exact hscale (Real.sinh_pos_iff.mpr hs) (Real.sinh_pos_iff.mpr ht)
      (Real.sinh_strictMono hst)
  have hl : 0 ≤ 2 * (l : ℝ) := by positivity
  have hn : 2 * (l : ℝ) < 2 * (n : ℝ) := by exact_mod_cast Nat.mul_lt_mul_of_pos_left hln (by decide : 0 < 2)
  have kpos (r : ℝ) (hr : 0 < r) (t : ℝ) (ht : t ∈ ray) :
      0 < K (2*r*Real.sinh t) := hp _ (mul_pos (by positivity) (Real.sinh_pos_iff.mpr ht))
  have cross := strict_integral_comparison (kpos a ha) (fun t _ ↦ Real.cosh_pos (2*(l:ℝ)*t))
    hf (cosh_ratio_mono hl hn) (hint l a ha) (hint n a ha) (hint l b hb) (hint n b hb)
  let I m r := ∫ t, integrand K m r t ∂μ
  change I n b * I l a < I n a * I l b at cross
  have hc : 0 < 8 / Real.pi ^ 2 := by positivity
  have norm_pos' (m : ℕ) (r : ℝ) (hr : 0 < r) : 0 < ‖H m r‖ := by
    exact norm_pos_of_representation (hint m r hr)
      (fun t ht ↦ mul_pos (kpos r hr t ht) (Real.cosh_pos _)) (hNich m r hr)
  apply (div_lt_div_iff₀ (norm_pos' l b hb) (norm_pos' l a ha)).2
  apply lt_of_pow_lt_pow_left₀ 2 (mul_nonneg (norm_nonneg _) (norm_nonneg _))
  rw [mul_pow, mul_pow, hNich n b hb, hNich l a ha, hNich n a ha, hNich l b hb]
  change (8 / Real.pi ^ 2 * I n b) * (8 / Real.pi ^ 2 * I l a) <
    (8 / Real.pi ^ 2 * I n a) * (8 / Real.pi ^ 2 * I l b)
  convert mul_lt_mul_of_pos_left cross (mul_pos hc hc) using 1 <;> ring


/-- The Laplace integrand with an extra power of `cosh` for differentiation. -/
private def weight (n : ℕ) (x t : ℝ) : ℝ := Real.exp (-x * Real.cosh t) * Real.cosh t ^ n

private lemma weight_pos (n : ℕ) (x t : ℝ) : 0 < weight n x t :=
  mul_pos (Real.exp_pos _) (pow_pos (Real.cosh_pos _) _)

private lemma weight_bound (n : ℕ) {x : ℝ} (hx : 0 < x) (t : ℝ) (ht : 0 ≤ t) :
    weight n x t ≤ (n.factorial / (x/2)^n) * Real.exp (-(x/2) * t) := by
  let c := (n.factorial : ℝ) / (x/2)^n
  have hc : 0 < c := by dsimp [c]; positivity
  have hpow := Real.pow_div_factorial_le_exp _
    (mul_nonneg (show 0 ≤ x / 2 by linarith) (Real.cosh_pos t).le) n
  have hle : Real.cosh t ^ n ≤ Real.exp ((x/2)*Real.cosh t) * c := by
    calc Real.cosh t ^ n = (((x/2)*Real.cosh t)^n / n.factorial) * c := by
           dsimp [c]
           rw [mul_pow]
           field_simp
       _ ≤ _ := mul_le_mul_of_nonneg_right hpow hc.le
  have htc := (Real.self_le_sinh_iff.mpr ht).trans (Real.sinh_lt_cosh (x := t)).le
  calc weight n x t ≤ Real.exp (-x * Real.cosh t) * (Real.exp ((x/2)*Real.cosh t) * c) :=
         mul_le_mul_of_nonneg_left hle (Real.exp_pos _).le
       _ = c * Real.exp (-(x/2) * Real.cosh t) := by
         rw [← mul_assoc, ← Real.exp_add, mul_comm]
         congr 2
         ring
       _ ≤ _ := mul_le_mul_of_nonneg_left
         (Real.exp_le_exp.mpr (mul_le_mul_of_nonpos_left htc (by linarith))) hc.le

private lemma weight_integrable (n : ℕ) {x : ℝ} (hx : 0 < x) : Integrable (weight n x) μ := by
  apply ((exp_neg_integrableOn_Ioi 0 (show 0 < x/2 by linarith)).const_mul
    ((n.factorial : ℝ) / (x/2)^n)).mono'
  · exact ((Real.continuous_exp.comp (continuous_const.mul Real.continuous_cosh)).mul
      (Real.continuous_cosh.pow n)).aestronglyMeasurable
  · have he : ∀ᵐ t ∂μ, t ∈ ray := ae_restrict_mem measurableSet_Ioi
    filter_upwards [he] with t ht
    rw [Real.norm_eq_abs, abs_of_pos (weight_pos _ _ _)]
    exact weight_bound n hx t (le_of_lt ht)

/-- Moments of the Laplace kernel. Orders zero and one give K₀ and K₁. -/
private def moment (n : ℕ) (x : ℝ) := ∫ t, weight n x t ∂μ

private lemma moment_deriv (n : ℕ) {x : ℝ} (hx : 0 < x) :
    HasDerivAt (moment n) (-moment (n+1) x) x := by
  let D (s t : ℝ) := -weight (n+1) s t
  have measurable (m : ℕ) (s : ℝ) : AEStronglyMeasurable (weight m s) μ :=
    ((Real.continuous_exp.comp (continuous_const.mul Real.continuous_cosh)).mul
      (Real.continuous_cosh.pow m)).aestronglyMeasurable
  have h := hasDerivAt_integral_of_dominated_loc_of_deriv_le
    (F := weight n) (F' := D) (show 0 < x/2 by linarith)
    (Eventually.of_forall (measurable n)) (weight_integrable n hx)
    ((measurable (n+1) x).neg) (bound := weight (n+1) (x/2)) ?_
    (weight_integrable _ (by linarith)) ?_
  · simpa only [D, integral_neg, moment] using h.2
  · apply Eventually.of_forall
    intro t s hs
    have hs' : x/2 ≤ s := by
      rw [Metric.mem_ball, Real.dist_eq, abs_lt] at hs
      linarith only [hs.1]
    change ‖-weight (n+1) s t‖ ≤ weight (n+1) (x/2) t
    rw [norm_neg, Real.norm_eq_abs, abs_of_pos (weight_pos _ _ _)]
    apply mul_le_mul_of_nonneg_right _ (pow_nonneg (Real.cosh_pos _).le _)
    exact Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_right (neg_le_neg hs') (Real.cosh_pos _).le)
  · apply Eventually.of_forall
    intro t s _
    have h := (((hasDerivAt_id s).neg.mul_const (Real.cosh t)).exp).mul_const (Real.cosh t ^ n)
    convert h using 1
    dsimp [D, weight]
    rw [pow_succ]
    ring

/-- Integration of the derivative of `exp(-x cosh t) sinh t` gives the
order-zero modified Bessel equation for the Laplace integral. -/
private theorem moment_recurrence {x : ℝ} (hx : 0 < x) :
    moment 2 x = moment 0 x + moment 1 x / x := by
  let F t := Real.exp (-x * Real.cosh t) * Real.sinh t
  let F' t := weight 1 x t - x * (weight 2 x t - weight 0 x t)
  have hd (t) : HasDerivAt F (F' t) t := by
    have h := ((Real.hasDerivAt_cosh t).const_mul (-x)).exp.mul (Real.hasDerivAt_sinh t)
    convert h using 1
    dsimp [F',weight]
    nlinarith only [congrArg (fun z : ℝ ↦ x * Real.exp (-x * Real.cosh t) * z) (Real.sinh_sq t)]
  have hi : Integrable F' μ := (weight_integrable 1 hx).sub
    (((weight_integrable 2 hx).sub (weight_integrable 0 hx)).const_mul x)
  have he : Tendsto (fun t : ℝ ↦ Real.exp (-(x/2) * t)) atTop (𝓝 0) :=
    Real.tendsto_exp_atBot.comp (tendsto_id.const_mul_atTop_of_neg (by linarith))
  have hf : Tendsto F atTop (𝓝 0) := by
    apply squeeze_zero' (g := fun t ↦ (1 : ℕ).factorial / (x/2)^1 * Real.exp (-(x/2)*t))
    · filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
      exact mul_nonneg (Real.exp_pos _).le (Real.sinh_nonneg_iff.mpr ht)
    · filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
      apply le_trans _ (weight_bound 1 hx t ht)
      simpa only [F, weight, pow_one] using
        mul_le_mul_of_nonneg_left (Real.sinh_lt_cosh (x := t)).le (Real.exp_pos (-x * Real.cosh t)).le
    · simpa only [mul_zero] using he.const_mul ((1 : ℕ).factorial / (x/2)^1)
  have heq := integral_Ioi_of_hasDerivAt_of_tendsto' (a := 0) (fun t _ ↦ hd t) hi hf
  change (∫ t, weight 1 x t - x * (weight 2 x t - weight 0 x t) ∂μ) = 0 - F 0 at heq
  rw [integral_sub (g := fun t ↦ x * (weight 2 x t - weight 0 x t)) (weight_integrable 1 hx)
    (((weight_integrable 2 hx).sub (weight_integrable 0 hx)).const_mul x), integral_const_mul,
    integral_sub (weight_integrable 2 hx) (weight_integrable 0 hx)] at heq
  simp only [F, Real.sinh_zero, mul_zero, sub_zero] at heq
  change moment 1 x - x * (moment 2 x - moment 0 x) = 0 at heq
  field_simp
  linarith only [heq]

/-- The order-zero Macdonald kernel in its Laplace representation. -/
def laplaceKernel (x : ℝ) := ∫ t in Ioi (0 : ℝ), Real.exp (-x * Real.cosh t)

private theorem moment_zero : moment 0 = laplaceKernel := by
  funext x
  simp [moment, weight, laplaceKernel]

private theorem moment_bounds (x : ℝ) (hx : 0 < x) : 0 < moment 0 x ∧ moment 0 x < moment 1 x := by
  apply laplace_kernel_bounds (K₀ := moment 0) (K₁ := moment 1) _ _ _ _ x hx
  · intro y hy
    have h : Integrable (fun t ↦ weight 0 y t) μ := weight_integrable 0 hy
    simpa [weight] using h
  · intro y hy
    have h : Integrable (fun t ↦ weight 1 y t) μ := weight_integrable 1 hy
    simpa [weight] using h
  · intro y _; simp [moment, weight]
  · intro y _; simp [moment, weight]

private theorem strict_order_ratio_of_laplace {H : ℕ → ℝ → ℂ}
    (hint : ∀ m r, 0 < r → Integrable (integrand laplaceKernel m r) μ)
    (hNich : ∀ m r, 0 < r → ‖H m r‖ ^ 2 =
      (8 / Real.pi ^ 2) * ∫ t, integrand laplaceKernel m r t ∂μ)
    {l n : ℕ} (hln : l < n) : StrictAntiOn (fun r ↦ ‖H n r‖ / ‖H l r‖) ray := by
  rw [← moment_zero] at hint hNich
  apply strict_order_ratio (K' := fun x ↦ -moment 1 x) _ _ _ hint hNich hln
  · intro x hx; exact moment_deriv 0 hx
  · intro x hx
    convert (moment_deriv 1 hx).neg using 1
    simp [moment_recurrence hx (x := x), neg_div]
  · intro x hx
    simpa using moment_bounds x hx

private lemma quadratic_cosh_lower {u : ℝ} (hu : 0 ≤ u) :
    1 + u ^ 2 / 2 ≤ Real.cosh u := by
  have h := Real.self_le_sinh_iff.mpr (show 0 ≤ u/2 by linarith)
  have h₂ := mul_self_le_mul_self (show 0 ≤ u/2 by linarith) h
  have he : Real.cosh u = 2 * Real.sinh (u/2)^2 + 1 := by
    calc Real.cosh u = Real.cosh (2 * (u/2)) := by congr 1; ring
         _ = _ := by rw [Real.cosh_two_mul, Real.cosh_sq]; ring
  rw [he]
  nlinarith only [h₂]

/-- An exponential majorant at infinity with at most an inverse square-root
singularity at zero suffices for every integer order. -/
private lemma laplace_kernel_upper {x : ℝ} (hx : 0 < x) :
    laplaceKernel x ≤ Real.exp (1/2 - x/2) / Real.sqrt x := by
  have hs := Real.sqrt_pos.mpr hx
  have hi : Integrable (fun t ↦ Real.exp (-x * Real.cosh t)) μ := by
    have h : Integrable (fun t ↦ weight 0 x t) μ := weight_integrable 0 hx
    simpa [weight] using h
  have hb (t : ℝ) (ht : 0 ≤ t) : Real.exp (-x * Real.cosh t) ≤
      Real.exp (1/2 - x/2) * Real.exp (-Real.sqrt x * t) := by
    rw [← Real.exp_add, Real.exp_le_exp]
    have he : (Real.sqrt x * t)^2 = x * t^2 := by rw [mul_pow, Real.sq_sqrt hx.le]
    have h := mul_le_mul_of_nonneg_left (quadratic_cosh_lower ht) hx.le
    nlinarith only [he, h, sq_nonneg (Real.sqrt x * t - 1), hx]
  calc laplaceKernel x ≤ ∫ t, Real.exp (1/2 - x/2) * Real.exp (-Real.sqrt x * t) ∂μ := by
         apply integral_mono_ae hi ((exp_neg_integrableOn_Ioi 0 hs).const_mul _)
         exact (ae_restrict_mem measurableSet_Ioi).mono (fun t ht ↦ hb t (le_of_lt ht))
       _ = _ := by
         rw [integral_const_mul, integral_exp_mul_Ioi (neg_lt_zero.mpr hs)]
         simp [div_eq_mul_inv]

/-- Absolute convergence of Nicholson’s integral for each order and positive radius. -/
theorem nicholson_integrable (n : ℕ) {r : ℝ} (hr : 0 < r) :
    Integrable (integrand laplaceKernel n r) μ := by
  let d := 2 * (n : ℝ)
  let q := (d+1)^2 / (2*r)
  let C := Real.exp (1/2 + q) / Real.sqrt (2*r)
  have h₂r : 0 < 2*r := by linarith
  have hsq : 0 < Real.sqrt (2*r) := Real.sqrt_pos.mpr h₂r
  have hKcont : ContinuousOn laplaceKernel ray := by
    rw [← moment_zero]
    exact fun x hx ↦ (moment_deriv 0 hx).continuousAt.continuousWithinAt
  have hi : Integrable (fun t : ℝ ↦ Real.exp (-t) * t ^ (1/2 - 1 : ℝ)) μ :=
    Real.GammaIntegral_convergent (by norm_num : (0:ℝ) < 1/2)
  apply (hi.const_mul C).mono'
  · apply ContinuousOn.aestronglyMeasurable _ measurableSet_Ioi
    apply ContinuousOn.mul _ (Real.continuous_cosh.comp (continuous_const.mul continuous_id)).continuousOn
    apply hKcont.comp (continuous_const.mul Real.continuous_sinh).continuousOn
    exact fun t ht ↦ mul_pos h₂r (Real.sinh_pos_iff.mpr ht)
  · have he : ∀ᵐ t ∂μ, t ∈ ray := ae_restrict_mem measurableSet_Ioi
    filter_upwards [he] with t ht
    have ht0 : 0 < t := ht
    have hst := Real.sinh_pos_iff.mpr ht0
    have hdt : 0 ≤ d*t := mul_nonneg (by dsimp [d]; positivity) ht0.le
    have harg := mul_pos h₂r hst
    have hk := (moment_bounds _ harg).1
    rw [moment_zero] at hk
    change ‖laplaceKernel (2*r*Real.sinh t) * Real.cosh (d*t)‖ ≤
      C * (Real.exp (-t) * t ^ (1/2 - 1 : ℝ))
    rw [Real.norm_eq_abs, abs_of_pos (mul_pos hk (Real.cosh_pos _))]
    have hch : Real.cosh (d*t) ≤ Real.exp (d*t) := by
      rw [← Real.cosh_add_sinh]
      exact le_add_of_nonneg_right (Real.sinh_nonneg_iff.mpr hdt)
    have hquad : t^2/2 ≤ Real.sinh t := by
      have h := Real.cosh_sub_sinh (x := t)
      have e : Real.exp (-t) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
      linarith only [quadratic_cosh_lower ht0.le, h, e]
    have hexp : 1/2 - 2*r*Real.sinh t/2 + d*t ≤ 1/2 + q + -t := by
      have hq : q * (2*r) = (d+1)^2 := by dsimp [q]; field_simp
      apply (mul_le_mul_iff_left₀ h₂r).mp
      have hq' := mul_le_mul_of_nonneg_left hquad (show 0 ≤ 2*r^2 by positivity)
      nlinarith only [hq, hq', sq_nonneg (r*t - (d+1))]
    calc
      _ ≤ (Real.exp (1/2 - (2*r*Real.sinh t)/2) / Real.sqrt (2*r*Real.sinh t)) *
          Real.exp (d*t) := mul_le_mul (laplace_kernel_upper harg) hch (Real.cosh_pos _).le
            (div_nonneg (Real.exp_pos _).le (Real.sqrt_nonneg _))
      _ = Real.exp (1/2 - 2*r*Real.sinh t/2 + d*t) /
          (Real.sqrt (2*r) * Real.sqrt (Real.sinh t)) := by
            rw [Real.exp_add, Real.sqrt_mul h₂r.le]; ring
      _ ≤ Real.exp (1/2 + q + -t) / (Real.sqrt (2*r) * Real.sqrt t) := by
            apply div_le_div₀ (Real.exp_pos _).le (Real.exp_le_exp.mpr hexp)
              (mul_pos hsq (Real.sqrt_pos.mpr ht0))
            exact mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (Real.self_le_sinh_iff.mpr ht0.le)) hsq.le
      _ = _ := by
            rw [Real.exp_add, show (1/2 - 1 : ℝ) = -(1/2) by norm_num, Real.rpow_neg ht0.le,
              ← Real.sqrt_eq_rpow]
            dsimp [C]
            ring

/-- Nicholson's representation alone implies the strict ratio comparison.
The kernel here is explicitly the Laplace integral, including its convergence. -/
theorem nicholson_strict_order_ratio {H : ℕ → ℝ → ℂ}
    (hNich : ∀ m r, 0 < r → ‖H m r‖ ^ 2 =
      (8 / Real.pi ^ 2) * ∫ t, integrand laplaceKernel m r t ∂μ)
    {l n : ℕ} (hln : l < n) : StrictAntiOn (fun r ↦ ‖H n r‖ / ‖H l r‖) ray :=
  strict_order_ratio_of_laplace (fun m _ hr ↦ nicholson_integrable m hr) hNich hln


/-- The two special-function premises for the individual Fourier modes in
`OneWaveModes.fourier_bounded_inverse_l1`. -/
theorem fourier_mode_inputs {H : ℕ → ℝ → ℂ}
    (hNich : ∀ m r, 0 < r → ‖H m r‖ ^ 2 =
      (8 / Real.pi ^ 2) * ∫ t, integrand laplaceKernel m r t ∂μ)
    {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    (∀ m r, 0 < r → H m r ≠ 0) ∧
    ∀ k, ‖H (k+2) a‖ / ‖H k a‖ ≠ ‖H (k+2) b‖ / ‖H k b‖ := by
  constructor
  · intro m r hr
    apply norm_pos_iff.mp
    apply norm_pos_of_representation (nicholson_integrable m hr) _ (hNich m r hr)
    intro t ht
    have hp := (moment_bounds _ (mul_pos (mul_pos zero_lt_two hr) (Real.sinh_pos_iff.mpr ht))).1
    rw [moment_zero] at hp
    exact mul_pos hp (Real.cosh_pos _)
  · intro k
    have h := nicholson_strict_order_ratio (l := k) hNich (Nat.lt_add_of_pos_right (by decide : 0 < 2))
    exact (h ha (ha.trans hab) hab).ne'

end
end OneWave.Nicholson
