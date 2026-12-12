import Mathlib.Analysis.Analytic.Constructions
import Mathlib.Analysis.Analytic.Uniqueness
import Mathlib.Analysis.Complex.CauchyIntegral
import Mathlib.Analysis.Complex.LocallyUniformLimit
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
# Substitution in the moving-wall equations

`modes_to_algebra` starts with individual modes that depend real-linearly on
the field data and holomorphically on the scalar graph parameter. A summable
majorant for each datum, with total bounded by its norm times a common constant,
gives a jointly real analytic function of the data and the algebra-valued graph.
Evaluation by a continuous character gives the original mode sum at that graph
value. `scalar_to_algebra` proves the Cauchy coefficient bound used in this
construction, and `substitution_tail` gives an explicit truncation error.

The intended Banach algebra is the weighted Laurent algebra of Lemma 3 in
`counterexample/one_wave_construction.tex`. The last two theorems check the geometric factors
for both angular signs given bounds on the Hankel and Bessel radial ratios.
The concrete Laurent algebra, the individual special-function estimates, and the
identification of its angular modes with the two physical quadratures are inputs
to the application.
-/

namespace OneWaveSubstitution

noncomputable section

open scoped ENNReal NNReal Topology

variable {E A : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [NormedCommRing A] [NormedAlgebra ℝ A]

/-- Multiplication of the output of a data coefficient by an algebra element. -/
private def multiplyOutput (b : E →L[ℝ] A) : A →L[ℝ] (E →L[ℝ] A) :=
  (((ContinuousLinearMap.compL ℝ E A A).flip b).comp (ContinuousLinearMap.mul ℝ A))

private theorem norm_multiplyOutput (b : E →L[ℝ] A) : ‖multiplyOutput b‖ ≤ ‖b‖ := by
  apply ContinuousLinearMap.opNorm_le_bound _ (norm_nonneg _)
  intro v
  calc
    ‖(ContinuousLinearMap.mul ℝ A v).comp b‖ ≤ ‖ContinuousLinearMap.mul ℝ A v‖ * ‖b‖ :=
      ContinuousLinearMap.opNorm_comp_le _ _
    _ ≤ ‖v‖ * ‖b‖ :=
      mul_le_mul_of_nonneg_right (ContinuousLinearMap.opNorm_mul_apply_le ℝ A v) (norm_nonneg _)
    _ = ‖b‖ * ‖v‖ := mul_comm _ _

/-- On the diagonal, degree `n` is the operator `x ↦ a n x * s ^ n`. -/
private def operatorSeries (a : ℕ → E →L[ℝ] A) : FormalMultilinearSeries ℝ A (E →L[ℝ] A) :=
  fun n => (multiplyOutput (a n)).compContinuousMultilinearMap
    (ContinuousMultilinearMap.mkPiAlgebraFin ℝ n A)

private theorem operatorSeries_diagonal (a : ℕ → E →L[ℝ] A) (s : A) (x : E) (n : ℕ) :
    operatorSeries a n (fun _ => s) x = a n x * s ^ n := by
  change (ContinuousMultilinearMap.mkPiAlgebraFin ℝ n A (fun _ => s)) * a n x = _
  simp only [ContinuousMultilinearMap.mkPiAlgebraFin_apply, List.ofFn_const, List.prod_replicate,
    mul_comm]

variable [NormOneClass A]

private theorem norm_operatorSeries (a : ℕ → E →L[ℝ] A) (n : ℕ) :
    ‖operatorSeries a n‖ ≤ ‖a n‖ := by
  calc
    ‖operatorSeries a n‖ ≤ ‖multiplyOutput (a n)‖ *
        ‖ContinuousMultilinearMap.mkPiAlgebraFin ℝ n A‖ :=
      ContinuousLinearMap.norm_compContinuousMultilinearMap_le _ _
    _ = ‖multiplyOutput (a n)‖ := by rw [ContinuousMultilinearMap.norm_mkPiAlgebraFin, mul_one]
    _ ≤ ‖a n‖ := norm_multiplyOutput _

/-- Graph substitution, defined using the algebra multiplication. -/
def substitute (a : ℕ → E →L[ℝ] A) (v : E × A) : A := ∑' n, a n v.1 * v.2 ^ n

variable [CompleteSpace A]

/-- A Cauchy bound on the Taylor coefficients implies joint real analyticity
in the field data and the graph. The field data can have arbitrary norm. -/
theorem analyticAt_substitute (a : ℕ → E →L[ℝ] A) {δ M : ℝ} (hδ : 0 < δ)
    (hC : ∀ n, ‖a n‖ * δ ^ n ≤ M) (v : E × A) (hv : ‖v.2‖ < δ) :
    AnalyticAt ℝ (substitute a) v := by
  let p := operatorSeries a
  let r : ℝ≥0 := ⟨δ, hδ.le⟩
  have hr : (r : ℝ≥0∞) ≤ p.radius := by
    apply p.le_radius_of_bound M
    intro n
    exact (mul_le_mul_of_nonneg_right (norm_operatorSeries a n) (pow_nonneg hδ.le n)).trans (hC n)
  have hmem (s : A) (hs : ‖s‖ < δ) : s ∈ EMetric.ball 0 p.radius := by
    rw [EMetric.mem_ball, edist_zero_right, enorm_eq_nnnorm]
    exact (ENNReal.coe_lt_coe.mpr (show ‖s‖₊ < r from hs)).trans_le hr
  have hpos : 0 < p.radius := lt_of_le_of_lt (zero_le _) (hmem _ hv)
  have han := (p.hasFPowerSeriesOnBall hpos).analyticAt_of_mem (hmem _ hv)
  have heval : AnalyticAt ℝ (fun w : E × A => p.sum w.2 w.1) v :=
    ((ContinuousLinearMap.apply ℝ A : E →L[ℝ] (E →L[ℝ] A) →L[ℝ] A).analyticAt_bilinear
      (v.1, p.sum v.2)).comp₂ analyticAt_fst (han.comp analyticAt_snd)
  apply heval.congr
  have hopen : IsOpen {w : E × A | ‖w.2‖ < δ} := isOpen_lt continuous_snd.norm continuous_const
  filter_upwards [hopen.mem_nhds hv] with w hw
  have happ := (ContinuousLinearMap.apply ℝ A w.1).hasSum (p.hasSum (hmem _ hw))
  exact (happ.congr_fun (fun n => (operatorSeries_diagonal a _ _ n).symm)).tsum_eq.symm

/-- Absolute convergence, with an explicit truncation error at every order.
At `N = 2` this controls the remainder after the constant and linear terms. -/
theorem substitution_tail (a : ℕ → E →L[ℝ] A) {δ M : ℝ} (hδ : 0 < δ)
    (hC : ∀ n, ‖a n‖ * δ ^ n ≤ M) (x : E) (s : A) (hs : ‖s‖ < δ) (N : ℕ) :
    Summable (fun n => ‖a n x * s ^ n‖) ∧
      ‖substitute a (x,s) - ∑ n ∈ Finset.range N, a n x * s ^ n‖ ≤
        M * ‖x‖ * (‖s‖ / δ)^N * (1 - ‖s‖ / δ)⁻¹ := by
  let q := ‖s‖ / δ
  have hgeom := hasSum_geometric_of_lt_one (div_nonneg (norm_nonneg s) hδ.le) ((div_lt_one hδ).2 hs)
  have hterm (n : ℕ) : ‖a n x * s ^ n‖ ≤ M * ‖x‖ * q^n := by
    have hq : ‖s‖ ^ n = δ ^ n * q ^ n := by
      rw [← mul_pow]
      congr 1
      dsimp [q]
      field_simp
    calc
      ‖a n x * s^n‖ ≤ (‖a n‖ * ‖x‖) * ‖s‖^n :=
        (norm_mul_le _ _).trans (mul_le_mul ((a n).le_opNorm x)
          (norm_pow_le s n) (norm_nonneg _) (mul_nonneg (norm_nonneg _) (norm_nonneg _)))
      _ = (‖a n‖ * δ^n) * ‖x‖ * q^n := by rw [hq]; ring
      _ ≤ M * ‖x‖ * q^n := mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_right (hC n) (norm_nonneg _))
        (pow_nonneg (div_nonneg (norm_nonneg _) hδ.le) _)
  have habs := Summable.of_nonneg_of_le (fun n => norm_nonneg (a n x * s^n))
    hterm (hgeom.mul_left (M * ‖x‖)).summable
  refine ⟨habs, ?_⟩
  have hsplit := habs.of_norm.sum_add_tsum_nat_add N
  unfold substitute
  simp only at hsplit ⊢
  rw [← hsplit, add_sub_cancel_left]
  apply tsum_of_norm_bounded (hgeom.mul_left (M * ‖x‖ * q ^ N))
  intro n
  exact (hterm (n + N)).trans_eq (by rw [pow_add]; ring)

/-- Cauchy's estimate for a Banach-valued function, expressed as a bound
on the actual coefficients obtained by integrating on the boundary circle. -/
private theorem cauchy_bound {B : Type*} [NormedAddCommGroup B] [NormedSpace ℂ B]
    (f : ℂ → B) {δ M : ℝ} (hδ : 0 < δ) (hf : ∀ z ∈ Metric.sphere 0 δ, ‖f z‖ ≤ M) (n : ℕ) :
    ‖(cauchyPowerSeries f 0 δ).coeff n‖ ≤ M / δ ^ n := by
  change ‖cauchyPowerSeries f 0 δ n (fun _ => (1 : ℂ))‖ ≤ _
  rw [cauchyPowerSeries_apply]
  calc
    _ ≤ δ * (δ⁻¹ ^ n * (δ⁻¹ * M)) := by
      apply circleIntegral.norm_two_pi_i_inv_smul_integral_le_of_norm_le_const hδ.le
      intro z hz
      simp only [sub_zero, one_div, norm_smul, norm_pow, norm_inv, mem_sphere_zero_iff_norm.1 hz]
      exact mul_le_mul_of_nonneg_left
        (mul_le_mul_of_nonneg_left (hf z hz) (inv_nonneg.2 hδ.le))
        (pow_nonneg (inv_nonneg.2 hδ.le) _)
    _ = _ := by rw [inv_pow]; field_simp

private theorem character_norm_le {B : Type*} [NormedCommRing B] [NormedAlgebra ℂ B]
    [NormOneClass B] (χ : B →A[ℂ] ℂ) (s : B) : ‖χ s‖ ≤ ‖s‖ := by
  by_cases h : s = 0
  · simp [h]
  have hs := norm_pos_iff.2 h
  let L : B →L[ℂ] ℂ := ⟨χ.toAlgHom.toLinearMap, χ.continuous⟩
  by_contra! hlt
  obtain ⟨n, hn⟩ := pow_unbounded_of_one_lt ‖L‖ ((one_lt_div hs).2 hlt)
  apply hn.not_ge
  rw [div_pow, div_le_iff₀ (pow_pos hs n)]
  calc
    ‖χ s‖ ^ n = ‖χ (s^n)‖ := by rw [map_pow, norm_pow]
    _ ≤ ‖L‖ * ‖s^n‖ := L.le_opNorm _
    _ ≤ ‖L‖ * ‖s‖^n := mul_le_mul_of_nonneg_left (norm_pow_le s n) (norm_nonneg _)

/-- Evaluation at a continuous character (in particular, evaluation at a point
of the Laurent annulus) commutes with the graph substitution. -/
theorem evaluate_substitute {B : Type*} [NormedCommRing B] [NormedAlgebra ℂ B]
    [NormOneClass B] [CompleteSpace B] (a : ℕ → E →L[ℝ] B)
    {δ M : ℝ} (hδ : 0 < δ) (hC : ∀ n, ‖a n‖ * δ^n ≤ M)
    (χ : B →A[ℂ] ℂ) (x : E) (s : B) (hs : ‖s‖ < δ) :
    χ (substitute a (x,s)) = χ (substitute a (x, algebraMap ℂ B (χ s))) := by
  have evalSum (t : B) (ht : ‖t‖ < δ) :
      χ (substitute a (x,t)) = ∑' n, χ (a n x) * (χ t)^n := by
    have h := (substitution_tail a hδ hC x t ht 0).1.of_norm.hasSum.map χ χ.continuous
    exact (h.congr_fun (by intro n; simp only [Function.comp_apply, map_mul, map_pow])).tsum_eq.symm
  rw [evalSum s hs, evalSum _ (by rw [norm_algebraMap']; exact (character_norm_le χ s).trans_lt hs),
    AlgHomClass.commutes, Algebra.algebraMap_self_apply]

/-- Starting from a scalar graph variable, holomorphy for each fixed real field
datum and a uniform boundary bound give real-linear Taylor coefficients. The
resulting substitution agrees with the original family on constant graphs
and is jointly real analytic at every graph of norm smaller than the radius. -/
theorem scalar_to_algebra {B : Type*} [NormedCommRing B] [NormedAlgebra ℂ B]
    [NormOneClass B] [CompleteSpace B]
    (F : ℂ → E →L[ℝ] B) (δ : ℝ≥0) (hδ : 0 < δ) {M : ℝ} (hM : 0 ≤ M)
    (hF : ∀ x : E, DiffContOnCl ℂ (fun z => F z x) (Metric.ball 0 (δ : ℝ)))
    (hbound : ∀ z ∈ Metric.sphere 0 (δ : ℝ), ‖F z‖ ≤ M) :
    ∃ a : ℕ → E →L[ℝ] B,
      (∀ n, ‖a n‖ * (δ : ℝ)^n ≤ M) ∧
      (∀ x : E, ∀ z : ℂ, ‖z‖ < δ → substitute a (x, algebraMap ℂ B z) = F z x) ∧
      (∀ v : E × B, ‖v.2‖ < δ → AnalyticAt ℝ (substitute a) v) ∧
      (∀ (χ : B →A[ℂ] ℂ) (x : E) (s : B), ‖s‖ < δ → χ (substitute a (x,s)) = χ (F (χ s) x)) := by
  let p (x : E) := cauchyPowerSeries (fun z => F z x) 0 (δ : ℝ)
  have hp (x : E) : HasFPowerSeriesOnBall (fun z => F z x) (p x) 0 δ :=
    (hF x).hasFPowerSeriesOnBall hδ
  have hδ' : 0 < (δ : ℝ) := hδ
  have hcoef (x : E) (n : ℕ) : ‖(p x).coeff n‖ ≤ (M / (δ : ℝ)^n) * ‖x‖ := calc
    _ ≤ (M * ‖x‖) / (δ : ℝ)^n := cauchy_bound _ hδ'
      (fun z hz => ((F z).le_opNorm x).trans
        (mul_le_mul_of_nonneg_right (hbound z hz) (norm_nonneg _))) _
    _ = _ := by ring
  let b (n : ℕ) : E →ₗ[ℝ] B := {
    toFun := fun x => (p x).coeff n
    map_add' := by
      intro x y
      have heq : p (x+y) = p x + p y :=
        (hp (x+y)).hasFPowerSeriesAt.eq_formalMultilinearSeries_of_eventually
          ((hp x).hasFPowerSeriesAt.add (hp y).hasFPowerSeriesAt)
          (Filter.Eventually.of_forall (fun z => map_add (F z) x y))
      rw [heq]
      rfl
    map_smul' := by
      intro t x
      have heq : p (t • x) = (t : ℂ) • p x :=
        (hp (t • x)).hasFPowerSeriesAt.eq_formalMultilinearSeries_of_eventually
          ((hp x).hasFPowerSeriesAt.const_smul (c := (t : ℂ))) (Filter.Eventually.of_forall (by
            intro z
            change F z (t • x) = (t : ℂ) • F z x
            rw [map_smul, Complex.coe_smul]))
      rw [heq]
      change (t : ℂ) • (p x).coeff n = t • (p x).coeff n
      rw [Complex.coe_smul] }
  let a (n : ℕ) := (b n).mkContinuous (M / (δ : ℝ)^n) (fun x => hcoef x n)
  have ha (n : ℕ) : ‖a n‖ * (δ : ℝ)^n ≤ M := by
    apply (le_div_iff₀ (pow_pos hδ' n)).1
    exact (b n).mkContinuous_norm_le (div_nonneg hM (pow_nonneg hδ'.le _)) _
  have hconst (x : E) (z : ℂ) (hz : ‖z‖ < δ) : substitute a (x, algebraMap ℂ B z) = F z x := by
    have hmem : z ∈ EMetric.ball (0 : ℂ) (δ : ℝ≥0∞) := by
      rw [EMetric.mem_ball, edist_zero_right, enorm_eq_nnnorm, ENNReal.coe_lt_coe]
      exact hz
    have hsum := (hp x).hasSum hmem
    rw [zero_add] at hsum
    apply HasSum.tsum_eq
    apply hsum.congr_fun
    intro n
    rw [FormalMultilinearSeries.apply_eq_pow_smul_coeff, Algebra.smul_def, map_pow]
    exact mul_comm _ _
  refine ⟨a, ha, hconst, analyticAt_substitute a hδ' ha, ?_⟩
  intro χ x s hs
  rw [evaluate_substitute a hδ' ha χ x s hs, hconst _ _ ((character_norm_le χ s).trans_lt hs)]

/-- A family of holomorphic angular modes may have a different summable
majorant for each datum, as happens with the absolute Fourier coefficients
of the outgoing field. It suffices that the sums of the majorants are bounded
by one constant times the data norm. Then the mode sum admits joint analytic
substitution, and its value at each character is the sum evaluated on the graph. -/
theorem modes_to_algebra {ι B : Type*} [NormedCommRing B] [NormedAlgebra ℂ B]
    [NormOneClass B] [CompleteSpace B] (U : ι → ℂ → E →L[ℝ] B)
    (δ : ℝ≥0) (hδ : 0 < δ) {M : ℝ} (hM : 0 ≤ M) (g : E → ι → ℝ)
    (hu : ∀ i x, DiffContOnCl ℂ (fun z => U i z x) (Metric.ball 0 (δ : ℝ)))
    (hg : ∀ x, Summable (g x)) (htotal : ∀ x, (∑' i, g x i) ≤ M * ‖x‖)
    (hbound : ∀ x i z, z ∈ Metric.closedBall 0 (δ : ℝ) → ‖U i z x‖ ≤ g x i) :
    ∃ a : ℕ → E →L[ℝ] B,
      (∀ n, ‖a n‖ * (δ : ℝ)^n ≤ M) ∧
      (∀ x : E, ∀ z : ℂ, ‖z‖ < δ → substitute a (x, algebraMap ℂ B z) = ∑' i, U i z x) ∧
      (∀ v : E × B, ‖v.2‖ < δ → AnalyticAt ℝ (substitute a) v) ∧
      (∀ (χ : B →A[ℂ] ℂ) (x : E) (s : B), ‖s‖ < δ →
        χ (substitute a (x,s)) = ∑' i, χ (U i (χ s) x)) := by
  classical
  let D := Metric.closedBall (0 : ℂ) (δ : ℝ)
  have hs (z : ℂ) (hz : z ∈ D) (x : E) : Summable (fun i => U i z x) :=
    Summable.of_norm_bounded (hg x) (fun i => hbound x i z hz)
  have hb (z : ℂ) (hz : z ∈ D) (x : E) : ‖∑' i, U i z x‖ ≤ M * ‖x‖ :=
    (tsum_of_norm_bounded (hg x).hasSum (fun i => hbound x i z hz)).trans (htotal x)
  let L (z : ℂ) (hz : z ∈ D) : E →ₗ[ℝ] B := {
    toFun := fun x => ∑' i, U i z x
    map_add' := fun x y => by simp only [map_add, (hs z hz x).tsum_add (hs z hz y)]
    map_smul' := fun t x => by simp only [map_smul, RingHom.id_apply, (hs z hz x).tsum_const_smul] }
  let F (z : ℂ) : E →L[ℝ] B := if hz : z ∈ D then (L z hz).mkContinuous M (hb z hz) else 0
  have heq (z : ℂ) (hz : z ∈ D) (x : E) : F z x = ∑' i, U i z x := by
    simp only [F, dif_pos hz]; rfl
  have hF (x : E) : DiffContOnCl ℂ (fun z => F z x) (Metric.ball 0 (δ : ℝ)) := by
    apply DiffContOnCl.mk_ball
    · exact (Complex.differentiableOn_tsum_of_summable_norm (hg x)
        (fun i => (hu i x).differentiableOn) Metric.isOpen_ball
        (fun i z hz => hbound x i z (Metric.ball_subset_closedBall hz))).congr
        (fun z hz => heq z (Metric.ball_subset_closedBall hz) x)
    · exact (continuousOn_tsum (fun i => (hu i x).continuousOn_ball) (hg x)
        (fun i z hz => hbound x i z hz)).congr (fun z hz => heq z hz x)
  have hFb (z : ℂ) (hz : z ∈ Metric.sphere 0 (δ : ℝ)) : ‖F z‖ ≤ M := by
    apply ContinuousLinearMap.opNorm_le_bound _ hM
    intro x
    have hz' := Metric.sphere_subset_closedBall hz
    rw [heq z hz' x]
    exact hb z hz' x
  obtain ⟨a, ha, hconst, han, hχ⟩ := scalar_to_algebra F δ hδ hM hF hFb
  refine ⟨a, ha, ?_, han, ?_⟩
  · intro x z hz
    rw [hconst x z hz, heq z (mem_closedBall_zero_iff.2 hz.le) x]
  · intro χ x s hs'
    have hz : χ s ∈ D := mem_closedBall_zero_iff.2 ((character_norm_le χ s).trans hs'.le)
    rw [hχ χ x s hs', heq _ hz x]
    exact ((hs _ hz x).hasSum.map χ χ.continuous).tsum_eq.symm

/-- The two outgoing angular factors multiply the radial ratio in opposite
directions. The negative mode cancels its radial exponential exactly on the
inner circle. The positive mode is bounded when `h * ℓ ≤ r²`. Here `r`
denotes the modulus of the complex radial argument. -/
theorem outgoing_mode_bounds {h ℓ r K : ℝ} (hh : 0 < h) (hℓ : 0 ≤ ℓ) (hr : 0 < r)
    (hm : h * ℓ ≤ r^2) (hK : 0 ≤ K) (H : ℕ → ℂ)
    (hH : ∀ n, ‖H n‖ ≤ K * (h/r)^n) (n : ℕ) :
    ‖H n‖ * (r/h)^n ≤ K ∧ ‖H n‖ * (ℓ/r)^n ≤ K * (h*ℓ/r^2)^n ∧
      K * (h*ℓ/r^2)^n ≤ K := by
  have hcan : h/r * (r/h) = 1 := by field_simp
  have hprod : h/r * (ℓ/r) = h*ℓ/r^2 := by ring
  constructor
  · calc
      _ ≤ (K * (h/r)^n) * (r/h)^n :=
        mul_le_mul_of_nonneg_right (hH n) (pow_nonneg (div_nonneg hr.le hh.le) _)
      _ = K := by rw [mul_assoc, ← mul_pow, hcan, one_pow, mul_one]
  constructor
  · calc
      _ ≤ (K * (h/r)^n) * (ℓ/r)^n :=
        mul_le_mul_of_nonneg_right (hH n) (pow_nonneg (div_nonneg hℓ hr.le) _)
      _ = _ := by rw [mul_assoc, ← mul_pow, hprod]
  · exact mul_le_of_le_one_right hK (pow_le_one₀
      (div_nonneg (mul_nonneg hh.le hℓ) (sq_nonneg _)) ((div_le_one (sq_pos_of_pos hr)).2 hm))

/-- For a regular radial ratio bounded by `K (r/L)ⁿ`, both continued angular
signs are absolutely summable when `ℓ<L` and `r²<hL`. The bound is uniform
over radial arguments for which the two geometric ratios have uniform margins. -/
theorem regular_mode_bounds {h ℓ r L K : ℝ} (hh : 0 < h) (hℓ : 0 ≤ ℓ)
    (hr : 0 < r) (hL : 0 < L) (hℓL : ℓ < L) (hrL : r^2 < h*L)
    (J : ℕ → ℂ) (hJ : ∀ n, ‖J n‖ ≤ K * (r/L)^n) :
    Summable (fun n => ‖J n‖ * ((ℓ/r)^n + (r/h)^n)) ∧
    (∀ n, ‖J n‖ * ((ℓ/r)^n + (r/h)^n) ≤ K * ((ℓ/L)^n + (r^2/(h*L))^n)) := by
  have h₁ : r/L * (ℓ/r) = ℓ/L := by field_simp
  have h₂ : r/L * (r/h) = r^2/(h*L) := by ring
  have hterm (n : ℕ) : ‖J n‖ * ((ℓ/r)^n + (r/h)^n) ≤ K * ((ℓ/L)^n + (r^2/(h*L))^n) := calc
    _ ≤ (K * (r/L)^n) * ((ℓ/r)^n + (r/h)^n) := mul_le_mul_of_nonneg_right (hJ n)
      (add_nonneg (pow_nonneg (div_nonneg hℓ hr.le) _) (pow_nonneg (div_nonneg hr.le hh.le) _))
    _ = _ := by rw [mul_assoc, mul_add, ← mul_pow, ← mul_pow, h₁, h₂]
  have hs₁ := summable_geometric_of_lt_one (div_nonneg hℓ hL.le) ((div_lt_one hL).2 hℓL)
  have hs₂ := summable_geometric_of_lt_one (div_nonneg (sq_nonneg r) (mul_nonneg hh.le hL.le))
    ((div_lt_one (mul_pos hh hL)).2 hrL)
  exact ⟨Summable.of_nonneg_of_le (fun n => mul_nonneg (norm_nonneg _)
    (add_nonneg (pow_nonneg (div_nonneg hℓ hr.le) _) (pow_nonneg (div_nonneg hr.le hh.le) _)))
    hterm ((hs₁.add hs₂).mul_left K), hterm⟩

end

end OneWaveSubstitution
