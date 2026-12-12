import Mathlib.MeasureTheory.Constructions.HaarToSphere
import Mathlib.Topology.ContinuousMap.StoneWeierstrass
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap

/-!
# Recovering a field from all its angular moments

On the sphere, multiplication by a linear form takes a test monomial to
a test monomial. The algebra of multipliers therefore contains every
polynomial. Stone–Weierstrass and positivity on open sets turn the
resulting integral identities into pointwise vanishing.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

namespace Rellich

variable [MeasurableSpace E] [BorelSpace E]

/-- In polar coordinates each nonempty open patch has positive mass,
as its cone between radii 0 and 1 is open, nonempty and has positive Haar mass. -/
theorem toSphere_open_pos (μ : Measure E) [μ.IsAddHaarMeasure] [Nontrivial E] :
    μ.toSphere.IsOpenPosMeasure := by
  refine ⟨fun s hs hn => ?_⟩
  let r : Ioi (0 : ℝ) := ⟨1, mem_Ioi.mpr one_pos⟩
  have hi : (Iio r).Nonempty := ⟨⟨1/2, by norm_num⟩, show (1:ℝ)/2 < 1 by norm_num⟩
  have op := (isClosed_singleton (X := E) (x := 0)).isOpen_compl.isOpenMap_subtype_val _
    ((hs.prod (isOpen_Iio (a := r))).preimage (homeomorphUnitSphereProd E).continuous)
  have h := op.measure_pos μ
    (((hn.prod hi).preimage (homeomorphUnitSphereProd E).surjective).image _)
  rw [μ.toSphere_apply_aux] at h
  rw [μ.toSphere_apply' hs.measurableSet]
  exact mul_ne_zero (Nat.cast_ne_zero.mpr (Module.finrank_pos (R := ℝ) (M := E)).ne') h.ne'

local notation "S" => sphere (0 : E) 1

private def lin (a : E) : C(S,ℝ) :=
  ⟨fun ω => ⟪a,(ω:E)⟫_ℝ,continuous_const.inner continuous_subtype_val⟩

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
private theorem separates : (Algebra.adjoin ℝ (range (lin (E := E)))).SeparatesPoints := by
  intro x y hne
  let v : E := (x:E) - (y:E)
  refine ⟨lin v,⟨lin v,Algebra.subset_adjoin (mem_range_self v),rfl⟩,?_⟩
  change ⟪v,(x:E)⟫_ℝ ≠ ⟪v,(y:E)⟫_ℝ
  intro he
  have hz : ⟪v,v⟫_ℝ = 0 := by
    change ⟪v,(x:E) - (y:E)⟫_ℝ = 0
    rw [inner_sub_right, he, sub_self]
  exact hne (Subtype.ext (sub_eq_zero.mp (inner_self_eq_zero.mp hz)))

variable (σ : Measure (sphere (0 : E) 1)) [IsFiniteMeasure σ]

private def allZero (σ : Measure S) (f : S → ℂ) : Prop :=
  ∀ (n : ℕ) (a : Fin n → E), (∫ ω : S, (∏ j, ⟪a j,(ω:E)⟫_ℝ) • f ω ∂σ) = 0

private theorem multiply {q : C(S,ℝ)} (hq : q ∈ Algebra.adjoin ℝ (range lin)) :
    ∀ f : S → ℂ, Continuous f → allZero σ f → allZero σ (fun ω => q ω • f ω) := by
  induction hq using Algebra.adjoin_induction with
  | mem q hq =>
    obtain ⟨v,rfl⟩ := hq
    intro f _ h n a
    simpa only [Fin.prod_univ_succ, Fin.cons_zero, Fin.cons_succ, mul_smul,
      smul_comm ⟪v,_⟫_ℝ, lin, ContinuousMap.coe_mk] using
        h (n+1) (Fin.cons v a)
  | algebraMap r =>
    intro f _ h n a
    change (∫ ω : S, (∏ j, ⟪a j,(ω:E)⟫_ℝ) • (r • f ω) ∂σ) = 0
    simp_rw [smul_comm _ r, integral_smul, h n a, smul_zero]
  | add p q _ _ hp hq =>
    intro f hf h n a
    have hi (t : C(S,ℝ)) : Integrable
        (fun ω : S => (∏ j, ⟪a j,(ω:E)⟫_ℝ) • (t ω • f ω)) σ :=
      ((continuous_finset_prod _ fun _ _ => continuous_const.inner continuous_subtype_val).smul
        (t.continuous.smul hf)).integrable_of_hasCompactSupport (.of_compactSpace _)
    simp only [ContinuousMap.add_apply, add_smul, smul_add]
    rw [integral_add (hi p) (hi q), hp f hf h n a, hq f hf h n a, add_zero]
  | mul p q _ _ hp hq =>
    intro f hf h
    simp only [ContinuousMap.mul_apply, mul_smul]
    exact hp _ (q.continuous.smul hf) (hq _ hf h)

private theorem continuous_test {f : S → ℂ} (hf : Continuous f) :
    Continuous (fun q : C(S,ℝ) => ∫ ω, q ω • f ω ∂σ) := by
  rw [continuous_iff_continuousAt]
  intro q
  refine continuousAt_of_dominated (F := fun t : C(S,ℝ) => fun ω => t ω • f ω)
    (bound := fun ω => (‖q‖+1) * ‖f ω‖) ?_ ?_ ?_ ?_
  · exact Eventually.of_forall fun t => (t.continuous.smul hf).aestronglyMeasurable
  · filter_upwards [continuous_norm.continuousAt.eventually
      (gt_mem_nhds (show ‖q‖ < ‖q‖ + 1 by linarith))] with t ht
    exact Eventually.of_forall fun ω => by
      rw [norm_smul]
      exact mul_le_mul_of_nonneg_right ((t.norm_coe_le_norm ω).trans ht.le) (norm_nonneg _)
  · exact (continuous_const.mul hf.norm).integrable_of_hasCompactSupport (.of_compactSpace _)
  · exact Eventually.of_forall fun ω =>
      ((continuous_eval_const ω).smul continuous_const).continuousAt

/-- A continuous complex field on the unit sphere is determined by the
integrals against finite products of real linear forms. -/
theorem zero_of_moments [σ.IsOpenPosMeasure] {f : S → ℂ} (hf : Continuous f)
    (h : ∀ (n : ℕ) (a : Fin n → E), (∫ ω : S, (∏ j, ⟪a j,(ω:E)⟫_ℝ) • f ω ∂σ) = 0) :
    f = 0 := by
  have hall (q : C(S,ℝ)) : (∫ ω, q ω • f ω ∂σ) = 0 := by
    have hc := isClosed_eq (continuous_test σ hf) (continuous_const (y := (0:ℂ)))
    have hq : q ∈ closure (↑(Algebra.adjoin ℝ (range (lin (E := E)))) : Set C(S,ℝ)) :=
      ContinuousMap.continuousMap_mem_subalgebra_closure_of_separatesPoints _ separates q
    refine closure_minimal ?_ hc hq
    intro t ht
    change (∫ ω, t ω • f ω ∂σ) = 0
    simpa using multiply σ ht f hf h 0 (Fin.elim0 : Fin 0 → E)
  have proj (L : ℂ →L[ℝ] ℝ) (x : S) : L (f x) = 0 := by
    let q : C(S,ℝ) := ⟨fun ω => L (f ω), L.continuous.comp hf⟩
    have hi := (q.continuous.smul hf).integrable_of_hasCompactSupport
      (μ := σ) (.of_compactSpace _)
    have hz : (∫ ω, q ω * q ω ∂σ) = 0 := by
      have e := L.integral_comp_comm hi
      rw [hall, map_zero] at e
      simpa only [map_smul,smul_eq_mul] using e
    by_contra hne
    have hc := q.continuous.mul q.continuous
    exact (integral_pos_of_integrable_nonneg_nonzero hc
      (hc.integrable_of_hasCompactSupport (μ := σ) (.of_compactSpace _))
      (fun ω => mul_self_nonneg _) (x := x) (mul_ne_zero hne hne)).ne' hz
  funext x
  exact Complex.ext (proj Complex.reCLM x) (proj Complex.imCLM x)

end Rellich
end Schiffer
