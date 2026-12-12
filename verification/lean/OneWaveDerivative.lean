import OneWaveModes
import OneWaveNicholson
import OneWaveSubstitution
import OneWaveRealization
import Mathlib.Analysis.Normed.Lp.lpSpace
import Mathlib.Analysis.Calculus.FDeriv.Analytic

/-!
# The two-wall derivative on signed absolutely summable coefficients

The nonzero projected orders form two complex rows. The order-one coefficient
is complex as well: the last two real outputs impose the real constant on the
inner wall and the imaginary gauge. Appending the gauge makes the coefficient
space the actual Banach space of signed complex ℓ¹ sequences.
-/

namespace OneWave.Derivative

open OneWaveModes Filter Set MeasureTheory
open scoped Topology ComplexConjugate
noncomputable section

abbrev Coefficients := lp (fun _ : ℤ => ℂ) 1
abbrev Orders := lp (fun _ : ℕ => ℂ) 1
abbrev Residual := (Orders × Orders) × (ℝ × ℝ)

private theorem summable_coeff {ι : Type*} (x : lp (fun _ : ι => ℂ) 1) :
    Summable (fun i => ‖x i‖) := by
  simpa using (lp.memℓp x).summable (show 0 < (1 : ENNReal).toReal by simp)

private theorem signed_mem {x : ℤ → ℂ} (h : Summable (fun j => ‖x j‖)) :
    Memℓp x 1 := by
  apply memℓp_gen
  simpa using h

/-- These identities identify the partial derivative with the projected
Laurent coefficients. The rows are multiplied by 2i here so that the actual
physical derivative retains the factor 1/(2i) in the manuscript. The last
component is the derivative of Im(C₁/H₁(h)). -/
structure PartialFormula {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P]
    (L : Coefficients × P →L[ℝ] Residual) (H : ℕ → ℝ → ℂ) (h a b : ℝ) : Prop where
  rows : ∀ C : Coefficients, ∀ k,
    (fourierBlock H h a b k).act (pairedCoefficients C k) =
      ((2 * Complex.I) * (L (C,0)).1.1 k, (2 * Complex.I) * (L (C,0)).1.2 k)
  constant : ∀ C : Coefficients, (L (C,0)).2.1 = (C 1 / H 1 h * H 1 a).im / a
  gauge : ∀ C : Coefficients, (L (C,0)).2.2 = (C 1 / H 1 h).im

/-- One signed angular coefficient of the outgoing field at the reference
circle of radius j. -/
def radialCoefficient (H : ℕ → ℝ → ℂ) (h j : ℝ) (C : ℤ → ℂ) (m : ℤ) : ℂ :=
  C m * (H m.natAbs j / H m.natAbs h)

/-- The coefficient of z^t in the quadrature Q=(u/z-u♯/ζ)/(2i) at s=0.
Here ζ=j²/z. The two divisions select signed angular orders t+1 and 1-t. -/
def traceCoefficient (H : ℕ → ℝ → ℂ) (h j : ℝ) (C : ℤ → ℂ) (t : ℤ) : ℂ :=
  ((j : ℂ)^(-t-1) / (2*Complex.I)) *
    (radialCoefficient H h j C (t+1) - conj (radialCoefficient H h j C (1-t)))

/-- Either projected trace row after multiplying by 2i. -/
def row (H : ℕ → ℝ → ℂ) (h j : ℝ) (C : ℤ → ℂ) (k : ℕ) : ℂ :=
  (rowScale h j k * (H k j / H k h)) * (pairedCoefficients C k).1 +
  (-rowScale h j k * conj (H (k+2) j / H (k+2) h)) * (pairedCoefficients C k).2

theorem negative_trace {h j : ℝ} (hh : 0 < h) (hj : 0 < j)
    (H : ℕ → ℝ → ℂ) (C : ℤ → ℂ) (k : ℕ) :
    (2*Complex.I) * (((h:ℂ)^(k+1))⁻¹ * traceCoefficient H h j C (-(k+1:ℕ))) =
      row H h j C k := by
  let t : ℤ := -((k+1 : ℕ) : ℤ)
  have low : t+1 = -(k:ℤ) := by dsimp [t]; omega
  have high : 1-t = ((k+2:ℕ):ℤ) := by dsimp [t]; omega
  have ex : -t-1 = (k:ℤ) := by dsimp [t]; omega
  have hiL : modeIndex (.inr (.inl k)) = -(k:ℤ) := by rw [modeIndex_left]; omega
  have hiR : modeIndex (.inr (.inr k)) = ((k+2:ℕ):ℤ) := by rw [modeIndex_right]; omega
  change (2*Complex.I) * (((h:ℂ)^(k+1))⁻¹ * traceCoefficient H h j C t) = _
  rw [traceCoefficient, low, high, ex, zpow_natCast]
  simp only [radialCoefficient, Int.natAbs_neg, Int.natAbs_natCast, map_mul, row,
    pairedCoefficients, hiL, hiR]
  have coeff : (2*Complex.I) * (((h:ℂ)^(k+1))⁻¹ * ((j:ℂ)^k/(2*Complex.I))) =
      rowScale h j k := by
    unfold rowScale
    rw [div_pow, pow_succ (j:ℂ)]
    field_simp [Complex.ofReal_ne_zero.mpr hh.ne', Complex.ofReal_ne_zero.mpr hj.ne',
      Complex.I_ne_zero]
  rw [← coeff]
  ring

theorem constant_trace {j : ℝ} (hj : 0 < j) (h : ℝ) (H : ℕ → ℝ → ℂ) (C : ℤ → ℂ) :
    (traceCoefficient H h j C 0).re = (C 1 / H 1 h * H 1 j).im / j := by
  let z := C 1 * (H 1 j / H 1 h)
  have he : C 1 / H 1 h * H 1 j = z := by dsimp [z]; ring
  rw [he]
  change (((j:ℂ)^(-(0:ℤ)-1) / (2*Complex.I)) * (z - conj z)).re = z.im / j
  have hj' := Complex.ofReal_ne_zero.mpr hj.ne'
  rw [Complex.sub_conj]
  have eq : ((j:ℂ)^(-(0:ℤ)-1) / (2*Complex.I)) * (2 * (z.im:ℂ) * Complex.I) =
      ((z.im / j : ℝ) : ℂ) := by
    simp only [neg_zero, zero_sub, zpow_neg_one, Complex.ofReal_div]
    field_simp [hj', Complex.I_ne_zero]
  push_cast
  simp only [neg_zero, zero_sub] at eq
  rw [eq, Complex.ofReal_re]

/-- It suffices to identify the differential of the two wall traces at
the zero graph with their actual shifted Fourier coefficients. -/
structure TraceFormula {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P]
    (L : Coefficients × P →L[ℝ] Residual) (H : ℕ → ℝ → ℂ) (h a b : ℝ) : Prop where
  inner : ∀ C : Coefficients, ∀ k, (L (C,0)).1.1 k =
    ((h:ℂ)^(k+1))⁻¹ * traceCoefficient H h a C (-(k+1:ℕ))
  outer : ∀ C : Coefficients, ∀ k, (L (C,0)).1.2 k =
    ((h:ℂ)^(k+1))⁻¹ * traceCoefficient H h b C (-(k+1:ℕ))
  constant : ∀ C : Coefficients, (L (C,0)).2.1 = (traceCoefficient H h a C 0).re
  gauge : ∀ C : Coefficients, (L (C,0)).2.2 = (C 1 / H 1 h).im

theorem TraceFormula.partialFormula {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P]
    {L : Coefficients × P →L[ℝ] Residual} {H : ℕ → ℝ → ℂ} {h a b : ℝ}
    (form : TraceFormula L H h a b) (hh : 0 < h) (ha : 0 < a) (hb : 0 < b) :
    PartialFormula L H h a b where
  rows C k := by
    rw [form.inner, form.outer, negative_trace hh ha, negative_trace hh hb]
    rfl
  constant C := (form.constant C).trans (constant_trace ha h H C)
  gauge := form.gauge

/-- Explicit solution of the exceptional complex coefficient from two
arbitrary real target values. The reference zero implies that Im(H₁(a))
cannot vanish when H₁(a) is nonzero. -/
theorem solve_exceptional {ha hh : ℂ} {a β : ℝ} (h₁ : ha ≠ 0) (h₂ : hh ≠ 0)
    (h₃ : a ≠ 0) (hzero : ha.re + β * ha.im = 0) (q g : ℝ) :
    ∃ z : ℂ, (z / hh * ha).im / a = q ∧ (z / hh).im = g := by
  have him : ha.im ≠ 0 := by
    intro hi
    apply h₁ (Complex.ext (by simpa [hi] using hzero) hi)
  let t : ℂ := ⟨(a*q-g*ha.re)/ha.im, g⟩
  refine ⟨t * hh, ?_, ?_⟩
  · rw [mul_div_cancel_right₀ _ h₂, Complex.mul_im]
    dsimp [t]
    field_simp
    ring
  · rw [mul_div_cancel_right₀ _ h₂]

/-- Solve the complete partial derivative for every target in the product of
the two genuine ℓ¹ residual spaces and the two real scalar constraints. -/
theorem partial_surjective_of_mode_inputs {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P]
    {L : Coefficients × P →L[ℝ] Residual} {H : ℕ → ℝ → ℂ} {h a b β : ℝ}
    (formula : PartialFormula L H h a b) (hh : 0 < h) (ha : 0 < a) (hab : a < b)
    (hnz : ∀ m r, 0 < r → H m r ≠ 0)
    (sep : ∀ k, ‖H (k+2) a‖ / ‖H k a‖ ≠ ‖H (k+2) b‖ / ‖H k b‖)
    (lim_a : Tendsto (normalizedRatio H h a) atTop (𝓝 1))
    (lim_b : Tendsto (normalizedRatio H h b) atTop (𝓝 1))
    (root : (H 1 a).re + β * (H 1 a).im = 0) :
    ∀ y : Residual, ∃ C : Coefficients, L (C,0) = y := by
  obtain ⟨_, _, blocks⟩ := fourier_bounded_inverse_l1 H hh ha hab hnz sep lim_a lim_b
  intro y
  let z := (2 : ℂ) * Complex.I
  have hzi : z ≠ 0 := mul_ne_zero (by norm_num) Complex.I_ne_zero
  let rhs (k : ℕ) := (z * y.1.1 k, z * y.1.2 k)
  have hy : Summable (fun k => pairNorm (rhs k)) := by
    simpa only [rhs, pairNorm, norm_mul] using
      ((summable_coeff y.1.1).mul_left ‖z‖).add ((summable_coeff y.1.2).mul_left ‖z‖)
  obtain ⟨x, ⟨hx, hs, _⟩, _⟩ := blocks rhs hy
  obtain ⟨s, hconstant, hgauge⟩ := solve_exceptional (hnz 1 a ha) (hnz 1 h hh) ha.ne' root y.2.1 y.2.2
  let C : Coefficients := ⟨assembleCoefficients s x, signed_mem ((paired_summable_iff _).2 (by
    simpa only [paired_assemble] using hs))⟩
  have hpair : pairedCoefficients C = x := paired_assemble s x
  have h₁ : C 1 = s := rfl
  have rows (k : ℕ) : (z * (L (C,0)).1.1 k, z * (L (C,0)).1.2 k) = rhs k := by
    rw [← formula.rows, hpair, hx]
  refine ⟨C, Prod.ext (Prod.ext ?_ ?_) (Prod.ext ?_ ?_)⟩
  · apply lp.ext
    funext k
    exact mul_left_cancel₀ hzi (congrArg Prod.fst (rows k))
  · apply lp.ext
    funext k
    exact mul_left_cancel₀ hzi (congrArg Prod.snd (rows k))
  · rw [formula.constant, h₁, hconstant]
  · rw [formula.gauge, h₁, hgauge]

/-- Nicholson's integral gives nonvanishing at positive radii and excludes
every singular paired block. Only the two normalized fixed-radius asymptotics
and the reference zero are additionally needed. -/
theorem surjective_partial {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P]
    {L : Coefficients × P →L[ℝ] Residual} {H : ℕ → ℝ → ℂ} {h a b β : ℝ}
    (formula : PartialFormula L H h a b) (hh : 0 < h) (ha : 0 < a) (hab : a < b)
    (nich : ∀ n r, 0 < r → ‖H n r‖^2 = (8 / Real.pi^2) *
      ∫ t in Ioi (0 : ℝ), Nicholson.integrand Nicholson.laplaceKernel n r t)
    (lim_a : Tendsto (normalizedRatio H h a) atTop (𝓝 1))
    (lim_b : Tendsto (normalizedRatio H h b) atTop (𝓝 1))
    (root : (H 1 a).re + β * (H 1 a).im = 0) :
    ∀ y : Residual, ∃ C : Coefficients, L (C,0) = y := by
  obtain ⟨hnz, sep⟩ := Nicholson.fourier_mode_inputs nich ha hab
  exact partial_surjective_of_mode_inputs formula hh ha hab hnz sep lim_a lim_b root

/-- At the zero graph only the degree-zero Taylor coefficient remains. -/
theorem substitution_zero_graph {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
    [NormedCommRing A] [NormedAlgebra ℝ A] (a : ℕ → V →L[ℝ] A) (v : V) :
    OneWaveSubstitution.substitute a (v,0) = a 0 v := by
  unfold OneWaveSubstitution.substitute
  rw [tsum_eq_single 0 (fun n hn => by simp [zero_pow hn])]
  simp

/-- If the reference quadrature is constant for every nearby graph, the
graph displacement makes zero contribution to its first variation. The
Cauchy bound supplies strict differentiability of substitution itself. -/
theorem graph_derivative {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
    [NormedCommRing A] [NormedAlgebra ℝ A] [NormOneClass A] [CompleteSpace A]
    (a : ℕ → V →L[ℝ] A) {δ M : ℝ} (hδ : 0 < δ) (hC : ∀ n, ‖a n‖ * δ^n ≤ M)
    (v₀ : V) {s : V → A} {ds : V →L[ℝ] A} (hs : HasStrictFDerivAt s ds v₀)
    (hs₀ : s v₀ = 0)
    (flat : ∀ᶠ t in 𝓝 (0 : A), OneWaveSubstitution.substitute a (v₀,t) = a 0 v₀) :
    HasStrictFDerivAt (fun v => OneWaveSubstitution.substitute a (v,s v)) (a 0) v₀ := by
  let Q := OneWaveSubstitution.substitute a
  let D := fderiv ℝ Q (v₀,0)
  have hQ : HasStrictFDerivAt Q D (v₀,0) :=
    (OneWaveSubstitution.analyticAt_substitute a hδ hC (v₀,0) (by simpa using hδ)).hasStrictFDerivAt
  have along := hQ.comp v₀ ((hasStrictFDerivAt_id (𝕜 := ℝ) v₀).prodMk
    (hasStrictFDerivAt_const (𝕜 := ℝ) (0 : A) v₀))
  have h₁ : ∀ v, D (v,0) = a 0 v := by
    have hs' : HasFDerivAt (fun v => Q (v,0)) (a 0) v₀ := by
      simpa only [Q, substitution_zero_graph] using (a 0).hasFDerivAt
    have e := along.hasFDerivAt.unique hs'
    exact fun v => DFunLike.congr_fun e v
  have transverse := hQ.comp (0 : A) ((hasStrictFDerivAt_const (𝕜 := ℝ) v₀ (0 : A)).prodMk
    (hasStrictFDerivAt_id (𝕜 := ℝ) (0 : A)))
  have h₂ : ∀ t, D (0,t) = 0 := by
    have z : HasFDerivAt (fun t => Q (v₀,t)) 0 0 :=
      (hasFDerivAt_const (𝕜 := ℝ) (a 0 v₀) (0 : A)).congr_of_eventuallyEq flat
    exact fun t => DFunLike.congr_fun (transverse.hasFDerivAt.unique z) t
  have hpair := (hasStrictFDerivAt_id (𝕜 := ℝ) v₀).prodMk hs
  have f := (show HasStrictFDerivAt Q D (v₀,s v₀) by rw [hs₀]; exact hQ).comp v₀ hpair
  convert f using 1
  ext v
  change a 0 v = D (v,ds v)
  rw [show (v,ds v) = (v,(0:A)) + ((0:V),ds v) by simp, map_add, h₁, h₂, add_zero]

/-- Return-neighborhood conclusion with the surjectivity hypothesis itself
discharged on the signed ℓ¹ coefficient model. -/
theorem exact_configuration_of_trace_formula {ι P : Type*}
    [NormedAddCommGroup P] [NormedSpace ℝ P] [CompleteSpace P]
    {plane p : P} {c : Coefficients} {background : ι → P} {returned : ι → Coefficients → P}
    {F : Coefficients × P → Residual} {L : Coefficients × P →L[ℝ] Residual}
    {U : Set (Coefficients × P)} (arrays : Realization.ArrayFamily plane p background returned)
    (hf : HasStrictFDerivAt F L (c,p)) (hz : F (c,p) = 0) (hU : U ∈ 𝓝 (c,p))
    {H : ℕ → ℝ → ℂ} {h a b β : ℝ} (form : TraceFormula L H h a b)
    (hh : 0 < h) (ha : 0 < a) (hab : a < b)
    (nich : ∀ n r, 0 < r → ‖H n r‖^2 = (8 / Real.pi^2) *
      ∫ t in Ioi (0 : ℝ), Nicholson.integrand Nicholson.laplaceKernel n r t)
    (lim_a : Tendsto (normalizedRatio H h a) atTop (𝓝 1))
    (lim_b : Tendsto (normalizedRatio H h b) atTop (𝓝 1))
    (root : (H 1 a).re + β * (H 1 a).im = 0) :
    ∃ (i : ι) (x : Coefficients), (x,background i + returned i x) ∈ U ∧
      F (x,background i + returned i x) = 0 :=
  Realization.exact_finite_configuration arrays hf hz
    (surjective_partial (form.partialFormula hh ha (ha.trans hab)) hh ha hab nich lim_a lim_b root) hU

end

end OneWave.Derivative
