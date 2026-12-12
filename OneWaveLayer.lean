import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Normed.Operator.Banach
import Mathlib.Analysis.Normed.Ring.InfiniteSum
import Mathlib.Analysis.Normed.Group.Tannery
import Mathlib.Analysis.Normed.Lp.lpSpace
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Touching logarithmic single layers

The exterior trace has two logarithms. Their Fourier indices are
`-(k+1)-p` and `(k+1)-p`. In both cases the map from the log order
and coefficient index to the pair of coefficient and density indices is
injective. This lets us bound the boundary series directly by the
product of the two weighted norms.
-/

namespace OneWave.Layer

open Filter Topology

noncomputable section

/-- The term at order `k+1` samples the Fourier density at this index. -/
def index (positive : Bool) (k : ℕ) (p : ℤ) : ℤ :=
  (if positive then ((k+1 : ℕ) : ℤ) else -((k+1 : ℕ) : ℤ)) - p

def densityWeight (n : ℤ) : ℝ := 1 + |(n : ℝ)|

def coeffWeight (p : ℤ) : ℝ := 2 + |(p : ℝ)|

theorem weight_le (positive : Bool) (k : ℕ) (p : ℤ) :
    densityWeight (index positive k p) ≤ coeffWeight p * (k+1 : ℕ) := by
  let l : ℝ := (k+1 : ℕ)
  have hl : 1 ≤ l := by dsimp [l]; simp
  have hl₀ : 0 ≤ l := zero_le_one.trans hl
  have h : |((index positive k p : ℤ) : ℝ)| ≤ l + |(p : ℝ)| := by
    cases positive
    · have h := abs_sub (-l) (p : ℝ)
      rw [abs_neg, abs_of_nonneg hl₀] at h
      simpa [index, l] using h
    · have h := abs_sub l (p : ℝ)
      rw [abs_of_nonneg hl₀] at h
      simpa [index, l] using h
  unfold densityWeight coeffWeight
  change 1 + _ ≤ (2 + |(p : ℝ)|) * l
  nlinarith [mul_nonneg (sub_nonneg.mpr hl) (abs_nonneg (p : ℝ))]

private def reindex (positive : Bool) (i : ℕ × ℤ) : ℤ × ℤ :=
  (i.2, index positive i.1 i.2)

private theorem reindex_injective (positive : Bool) : Function.Injective (reindex positive) := by
  rintro ⟨k,p⟩ ⟨j,q⟩ h
  have hp := congrArg Prod.fst h
  change p = q at hp
  subst q
  have hk := congrArg Prod.snd h
  cases positive <;> simp [reindex, index] at hk <;> simp [hk]

variable {A : Type*} [NormedRing A]

def coeffMass (D : ℤ → A) (p : ℤ) : ℝ := coeffWeight p * ‖D p‖

def densityMass (f : ℤ → ℂ) (n : ℤ) : ℝ := ‖f n‖ / densityWeight n

theorem coeffMass_nonneg (D : ℤ → A) (p : ℤ) : 0 ≤ coeffMass D p := by
  unfold coeffMass coeffWeight
  positivity

theorem densityMass_nonneg (f : ℤ → ℂ) (n : ℤ) : 0 ≤ densityMass f n := by
  unfold densityMass densityWeight
  positivity

variable [NormedSpace ℂ A]

/-- The overall minus sign of the log can be included in `L`. -/
def term (positive : Bool) (L : ℕ → A) (D : ℤ → A) (f : ℤ → ℂ) (i : ℕ × ℤ) : A :=
  (f (index positive i.1 i.2) / ((i.1+1 : ℕ) : ℂ)) • (L i.1 * D i.2)

private theorem term_bound (positive : Bool) (L : ℕ → A) (hL : ∀ k, ‖L k‖ ≤ 1)
    (D : ℤ → A) (f : ℤ → ℂ) (i : ℕ × ℤ) :
    ‖term positive L D f i‖ ≤ coeffMass D i.2 * densityMass f (index positive i.1 i.2) := by
  obtain ⟨k,p⟩ := i
  let n := index positive k p
  have hw : 0 < densityWeight n := by unfold densityWeight; positivity
  have ht : 0 < ((k+1 : ℕ) : ℝ) := by positivity
  have hratio : 1 / ((k+1 : ℕ) : ℝ) ≤ coeffWeight p / densityWeight n := by
    rw [div_le_div_iff₀ ht hw, one_mul]
    exact weight_le positive k p
  have hprod : ‖L k * D p‖ ≤ ‖D p‖ :=
    (norm_mul_le _ _).trans ((mul_le_mul_of_nonneg_right (hL k) (norm_nonneg _)).trans_eq (one_mul _))
  change ‖(f n / ((k+1 : ℕ) : ℂ)) • (L k * D p)‖ ≤ coeffMass D p * densityMass f n
  rw [norm_smul, norm_div, Complex.norm_natCast]
  calc
    _ ≤ ‖f n‖ / ((k+1 : ℕ) : ℝ) * ‖D p‖ :=
      mul_le_mul_of_nonneg_left hprod (by positivity)
    _ = (‖f n‖ * ‖D p‖) * (1 / ((k+1 : ℕ) : ℝ)) := by ring
    _ ≤ (‖f n‖ * ‖D p‖) * (coeffWeight p / densityWeight n) :=
      mul_le_mul_of_nonneg_left hratio (by positivity)
    _ = _ := by unfold coeffMass densityMass; ring

/-- Absolute convergence and the sharp weighted majorant on either touching contour. -/
theorem absolute_bound (positive : Bool) (L : ℕ → A) (hL : ∀ k, ‖L k‖ ≤ 1)
    (D : ℤ → A) (f : ℤ → ℂ) (hD : Summable (coeffMass D)) (hf : Summable (densityMass f)) :
    Summable (fun i => ‖term positive L D f i‖) ∧
      (∑' i, ‖term positive L D f i‖) ≤ (∑' p, coeffMass D p) * ∑' n, densityMass f n := by
  let major : ℤ × ℤ → ℝ := fun j => coeffMass D j.1 * densityMass f j.2
  have hm : Summable major := hD.mul_of_nonneg hf (coeffMass_nonneg D) (densityMass_nonneg f)
  have hm₀ (j) : 0 ≤ major j := mul_nonneg (coeffMass_nonneg D _) (densityMass_nonneg f _)
  have hr := hm.comp_injective (reindex_injective positive)
  have H (i) : ‖term positive L D f i‖ ≤ (major ∘ reindex positive) i :=
    term_bound positive L hL D f i
  have hs := Summable.of_nonneg_of_le (fun i => norm_nonneg _) H hr
  refine ⟨hs, (hs.tsum_le_tsum H hr).trans ?_⟩
  exact (tsum_comp_le_tsum_of_inj hm hm₀ (reindex_injective positive)).trans_eq
    (hD.tsum_mul_tsum hf hm).symm

def trace (positive : Bool) (L : ℕ → A) (D : ℤ → A) (f : ℤ → ℂ) : A :=
  ∑' i, term positive L D f i

theorem trace_bound (positive : Bool) (L : ℕ → A) (hL : ∀ k, ‖L k‖ ≤ 1)
    (D : ℤ → A) (f : ℤ → ℂ) (hD : Summable (coeffMass D)) (hf : Summable (densityMass f)) :
    ‖trace positive L D f‖ ≤ (∑' p, coeffMass D p) * ∑' n, densityMass f n := by
  obtain ⟨hs, h⟩ := absolute_bound positive L hL D f hD hf
  exact (norm_tsum_le_tsum_norm hs).trans h

variable [CompleteSpace A]

/-- With a fixed density, the radial weights converge to the boundary value.
Here the radial parameter is the ratio of the source radius to the field radius. -/
theorem radial_limit (positive : Bool) (L : ℕ → A) (hL : ∀ k, ‖L k‖ ≤ 1)
    (D : ℤ → A) (f : ℤ → ℂ) (hD : Summable (coeffMass D)) (hf : Summable (densityMass f)) :
    Tendsto (fun r : ℝ => ∑' i, (r : ℂ) ^ (i.1+1) • term positive L D f i)
      (𝓝[<] 1) (𝓝 (trace positive L D f)) := by
  have hs := (absolute_bound positive L hL D f hD hf).1
  apply tendsto_tsum_of_dominated_convergence hs
  · intro i
    have hc : Tendsto (fun r : ℝ => (r : ℂ)) (𝓝[<] 1) (𝓝 1) := by
      simpa using (Complex.continuous_ofReal.tendsto 1).mono_left nhdsWithin_le_nhds
    simpa using ((hc.pow (i.1+1)).smul
      (tendsto_const_nhds (x := term positive L D f i)))
  · have hlo : ∀ᶠ r : ℝ in 𝓝[<] 1, 0 < r :=
      mem_nhdsWithin_of_mem_nhds (Ioi_mem_nhds zero_lt_one)
    have hhi : ∀ᶠ r : ℝ in 𝓝[<] 1, r < 1 := self_mem_nhdsWithin
    filter_upwards [hlo, hhi] with r hr hr' i
    rw [norm_smul, norm_pow, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hr]
    exact (mul_le_mul_of_nonneg_right (pow_le_one₀ hr.le hr'.le) (norm_nonneg _)).trans_eq
      (one_mul _)

/-- In these coordinates the weighted density space is ordinary complex ℓ¹.
The `n`th coordinate equals the physical Fourier coefficient divided by
`1+|n|`. -/
abbrev Density := ↥(lp (fun _ : ℤ => ℂ) 1)

def fourier (g : Density) (n : ℤ) : ℂ := g n * (densityWeight n : ℂ)

private theorem densityWeight_pos (n : ℤ) : 0 < densityWeight n := by
  unfold densityWeight
  positivity

private theorem mass_fourier (g : Density) : HasSum (densityMass (fourier g)) ‖g‖ := by
  have e (n) : densityMass (fourier g) n = ‖g n‖ := by
    simp [densityMass, fourier, Real.norm_eq_abs, abs_of_pos (densityWeight_pos n),
      (densityWeight_pos n).ne']
  rw [show densityMass (fourier g) = fun n => ‖g n‖ from funext e]
  simpa using (lp.hasSum_norm (p := 1) (by simp) g)

/-- Any density satisfying the manuscript's weighted summability hypothesis is
represented by its normalized Fourier coefficients. -/
def ofFourier (f : ℤ → ℂ) (hf : Summable (densityMass f)) : Density := by
  refine ⟨fun n => f n / (densityWeight n : ℂ), memℓp_gen ?_⟩
  simpa [densityMass, norm_div, Real.norm_eq_abs, abs_of_pos (densityWeight_pos _)] using hf

@[simp] theorem fourier_ofFourier (f : ℤ → ℂ) (hf : Summable (densityMass f)) :
    fourier (ofFourier f hf) = f := by
  funext n
  change f n / (densityWeight n : ℂ) * (densityWeight n : ℂ) = f n
  exact div_mul_cancel₀ _ (by exact_mod_cast (densityWeight_pos n).ne')

theorem norm_ofFourier (f : ℤ → ℂ) (hf : Summable (densityMass f)) :
    ‖ofFourier f hf‖ = ∑' n, densityMass f n := by
  simpa using (mass_fourier (ofFourier f hf)).tsum_eq.symm

private theorem term_summable (positive : Bool) (L : ℕ → A) (hL : ∀ k, ‖L k‖ ≤ 1)
    (D : ℤ → A) (hD : Summable (coeffMass D)) (g : Density) :
    Summable (term positive L D (fourier g)) :=
  (absolute_bound positive L hL D _ hD (mass_fourier g).summable).1.of_norm

/-- The trace is a bounded complex linear map on the weighted density space. -/
def traceOperator (positive : Bool) (L : ℕ → A) (hL : ∀ k, ‖L k‖ ≤ 1)
    (D : ℤ → A) (hD : Summable (coeffMass D)) : Density →L[ℂ] A := by
  let op : Density →ₗ[ℂ] A := {
    toFun := fun g => trace positive L D (fourier g)
    map_add' := by
      intro g h
      unfold trace
      rw [← (term_summable positive L hL D hD g).tsum_add
        (term_summable positive L hL D hD h)]
      apply tsum_congr
      intro i
      simp [term, fourier, add_mul, add_div, add_smul]
    map_smul' := by
      intro c g
      unfold trace
      rw [RingHom.id_apply, ← Summable.tsum_const_smul c (term_summable positive L hL D hD g)]
      apply tsum_congr
      intro i
      simp [term, fourier, lp.coeFn_smul, mul_assoc, smul_smul, mul_div_assoc] }
  refine op.mkContinuous (∑' p, coeffMass D p) (fun g => ?_)
  change ‖trace positive L D (fourier g)‖ ≤ _
  simpa only [(mass_fourier g).tsum_eq] using
    (trace_bound positive L hL D _ hD (mass_fourier g).summable)

@[simp] theorem traceOperator_apply (positive : Bool) (L : ℕ → A) (hL : ∀ k, ‖L k‖ ≤ 1)
    (D : ℤ → A) (hD : Summable (coeffMass D)) (g : Density) :
    traceOperator positive L hL D hD g = trace positive L D (fourier g) := rfl

omit [NormedSpace ℂ A] [CompleteSpace A] in
private theorem coeffMass_sub {D E : ℤ → A}
    (hD : Summable (coeffMass D)) (hE : Summable (coeffMass E)) :
    Summable (coeffMass (D - E)) := by
  apply Summable.of_nonneg_of_le (coeffMass_nonneg _) _ (hD.add hE)
  intro p
  change coeffWeight p * ‖D p - E p‖ ≤ coeffWeight p * ‖D p‖ + coeffWeight p * ‖E p‖
  rw [← mul_add]
  exact mul_le_mul_of_nonneg_left (norm_sub_le _ _) (by unfold coeffWeight; positivity)

/-- Coefficient perturbations are bounded in the actual operator norm on
continuous complex linear maps. -/
theorem traceOperator_sub_bound (positive : Bool) (L : ℕ → A) (hL : ∀ k, ‖L k‖ ≤ 1)
    (D E : ℤ → A) (hD : Summable (coeffMass D)) (hE : Summable (coeffMass E)) :
    ‖traceOperator positive L hL D hD - traceOperator positive L hL E hE‖ ≤
      ∑' p, coeffMass (D - E) p := by
  apply ContinuousLinearMap.opNorm_le_bound _ (tsum_nonneg (coeffMass_nonneg _))
  intro g
  have sub : trace positive L (D - E) (fourier g) =
      trace positive L D (fourier g) - trace positive L E (fourier g) := by
    unfold trace
    rw [← (term_summable positive L hL D hD g).tsum_sub (term_summable positive L hL E hE g)]
    apply tsum_congr
    intro i
    simp [term, mul_sub, smul_sub]
  rw [ContinuousLinearMap.sub_apply, traceOperator_apply, traceOperator_apply, ← sub]
  simpa only [(mass_fourier g).tsum_eq] using
    trace_bound positive L hL (D - E) _ (coeffMass_sub hD hE) (mass_fourier g).summable

/-- Weighted convergence of the regular kernel coefficients gives operator-norm
convergence at the touching contour. The parameter may run along any filter. -/
theorem traceOperator_tendsto {I : Type*} {l : Filter I} (positive : Bool)
    (L : ℕ → A) (hL : ∀ k, ‖L k‖ ≤ 1) (D : I → ℤ → A) (E : ℤ → A)
    (hD : ∀ i, Summable (coeffMass (D i))) (hE : Summable (coeffMass E))
    (hlim : Tendsto (fun i => ∑' p, coeffMass (D i - E) p) l (𝓝 0)) :
    Tendsto (fun i => traceOperator positive L hL (D i) (hD i)) l
      (𝓝 (traceOperator positive L hL E hE)) :=
  tendsto_iff_norm_sub_tendsto_zero.mpr <| squeeze_zero (fun _ => norm_nonneg _)
    (fun i => traceOperator_sub_bound positive L hL (D i) E (hD i) hE) hlim

/-- The regular coefficient may also move as the field circle approaches the
source circle. Weighted convergence of these coefficients and the strong
radial limit for the fixed boundary coefficient suffice. -/
theorem radial_limit_varying [IsScalarTower ℂ A A]
    (positive : Bool) (L : ℕ → A) (hL : ∀ k, ‖L k‖ ≤ 1) (D : ℝ → ℤ → A) (E : ℤ → A)
    (hD : ∀ r ∈ Set.Ioo 0 1, Summable (coeffMass (D r))) (hE : Summable (coeffMass E))
    (hlim : Tendsto (fun r => ∑' p, coeffMass (D r - E) p) (𝓝[<] 1) (𝓝 0))
    (f : ℤ → ℂ) (hf : Summable (densityMass f)) :
    Tendsto (fun r : ℝ => ∑' i, (r : ℂ) ^ (i.1+1) • term positive L (D r) f i)
      (𝓝[<] 1) (𝓝 (trace positive L E f)) := by
  let damp (r : ℝ) (k : ℕ) := (r : ℂ) ^ (k+1) • L k
  have eqn (r : ℝ) (K : ℤ → A) : trace positive (damp r) K f =
      ∑' i, (r : ℂ) ^ (i.1+1) • term positive L K f i := by
    apply tsum_congr
    intro i
    unfold term damp
    rw [smul_mul_assoc, smul_comm]
  let g := ofFourier f hf
  have small : Tendsto (fun r => trace positive (damp r) (D r) f -
      trace positive (damp r) E f) (𝓝[<] 1) (𝓝 0) := by
    apply tendsto_zero_iff_norm_tendsto_zero.mpr
    apply squeeze_zero' (.of_forall fun _ => norm_nonneg _)
      (g := fun r => (∑' p, coeffMass (D r - E) p) * ‖g‖)
    · have hlo : ∀ᶠ r : ℝ in 𝓝[<] 1, 0 < r :=
        mem_nhdsWithin_of_mem_nhds (Ioi_mem_nhds zero_lt_one)
      have hhi : ∀ᶠ r : ℝ in 𝓝[<] 1, r < 1 := self_mem_nhdsWithin
      filter_upwards [hlo, hhi] with r hlo hhi
      have hR (k) : ‖damp r k‖ ≤ 1 := by
        dsimp [damp]
        rw [norm_smul, norm_pow, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hlo]
        exact mul_le_one₀ (pow_le_one₀ hlo.le hhi.le) (norm_nonneg _) (hL k)
      let T := traceOperator positive (damp r) hR (D r) (hD r ⟨hlo, hhi⟩) -
        traceOperator positive (damp r) hR E hE
      have hb : ‖T‖ ≤ ∑' p, coeffMass (D r - E) p :=
        traceOperator_sub_bound positive (damp r) hR (D r) E _ _
      simpa [T, g] using
        (T.le_opNorm g).trans (mul_le_mul_of_nonneg_right hb (norm_nonneg _))
    · simpa using hlim.mul_const ‖g‖
  have fixed : Tendsto (fun r : ℝ => trace positive (damp r) E f) (𝓝[<] 1)
      (𝓝 (trace positive L E f)) := by
    simpa only [eqn] using (radial_limit positive L hL E f hE hf)
  simpa only [sub_add_cancel, zero_add, eqn] using small.add fixed

/-- The two factors may act between different spaces. A small return on
the incident-field space gives the stated inverse on the coordinate space. -/
theorem coupled_inverse {𝕜 E F : Type*} [NontriviallyNormedField 𝕜]
    [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]
    [NormedAddCommGroup F] [NormedSpace 𝕜 F]
    (B : F →L[𝕜] E) (C : E →L[𝕜] F) (h : ‖B.comp C‖ < 1) :
    IsUnit (1 - C.comp B) ∧ Ring.inverse (1 - C.comp B) =
      1 + C.comp ((Ring.inverse (1 - B.comp C)).comp B) := by
  let Q := Ring.inverse (1 - B.comp C)
  let S := 1 + C.comp (Q.comp B)
  have hu := isUnit_one_sub_of_norm_lt_one h
  have left (x : E) : Q (x - B (C x)) = x :=
    DFunLike.congr_fun (Ring.inverse_mul_cancel _ hu) x
  have right (x : E) : Q x - B (C (Q x)) = x :=
    DFunLike.congr_fun (Ring.mul_inverse_cancel _ hu) x
  have h₁ : (1 - C.comp B) * S = 1 := by
    ext x
    change x + C (Q (B x)) - C (B (x + C (Q (B x)))) = x
    rw [map_add, map_add]
    calc
      _ = x + ((C (Q (B x)) - C (B (C (Q (B x))))) - C (B x)) := by abel
      _ = x := by rw [← map_sub, right]; simp
  have h₂ : S * (1 - C.comp B) = 1 := by
    ext x
    change x - C (B x) + C (Q (B (x - C (B x)))) = x
    rw [map_sub, left]
    abel
  let u : (F →L[𝕜] F)ˣ := ⟨1 - C.comp B, S, h₁, h₂⟩
  exact ⟨⟨u, rfl⟩, Ring.inverse_unit u⟩

end

end OneWave.Layer
