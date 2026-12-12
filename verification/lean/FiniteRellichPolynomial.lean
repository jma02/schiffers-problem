import FiniteRellichMoments

/-!
# Lowering the degree of spherical polynomial moments

Twice differentiating a product of linear forms removes two distinct
factors. The spherical integral weighted by its Laplacian therefore vanishes
whenever all lower-degree moments vanish at the same radius.
-/

namespace Schiffer.Rellich

open MeasureTheory Set InnerProductSpace Metric
open scoped RealInnerProductSpace

noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  {ι : Type*} [DecidableEq ι]

private def monomial (a : ι → E) (s : Finset ι) (x : E) : ℝ := ∏ i ∈ s, ⟪a i,x⟫_ℝ

omit [DecidableEq ι] in
private theorem monomial_smooth {n : WithTop ℕ∞} (a : ι → E) (s : Finset ι) :
    ContDiff ℝ n (monomial a s) :=
  contDiff_prod fun i _ ↦ (innerSL ℝ (a i)).contDiff

private theorem first (a : ι → E) (s : Finset ι) (v x : E) :
    fderiv ℝ (monomial a s) x v = ∑ i ∈ s, ⟪a i,v⟫_ℝ * monomial a (s.erase i) x := by
  have h := (HasFDerivAt.finset_prod (u := s) fun i _ ↦ (innerSL ℝ (a i)).hasFDerivAt (x := x)).fderiv
  change fderiv ℝ (fun y ↦ ∏ i ∈ s, (innerSL ℝ (a i)) y) x v = _
  rw [h]
  simp [monomial, smul_eq_mul, mul_comm]

private theorem second (a : ι → E) (s : Finset ι) (v x : E) :
    iteratedFDeriv ℝ 2 (monomial a s) x ![v,v] =
      ∑ i ∈ s, ⟪a i,v⟫_ℝ * ∑ j ∈ s.erase i, ⟪a j,v⟫_ℝ * monomial a ((s.erase i).erase j) x := by
  have hs := (monomial_smooth (n := 2) a s).contDiffAt (x := x)
  have he : iteratedFDeriv ℝ 2 (monomial a s) x ![v,v] =
      fderiv ℝ (fun y ↦ fderiv ℝ (monomial a s) y v) x v := by
    rw [fderiv_clm_apply ((hs.fderiv_right (by decide : (1 : WithTop ℕ∞)+1 ≤ 2)).differentiableAt le_rfl)
      (differentiableAt_const _), iteratedFDeriv_two_apply]
    simp
  rw [he]
  simp_rw [first a s]
  have hdiff (i : ι) : DifferentiableAt ℝ (monomial a (s.erase i)) x :=
    (monomial_smooth (n := 1) a (s.erase i)).differentiable le_rfl x
  rw [fderiv_fun_sum (fun i _ ↦ (hdiff i).const_mul _)]
  simp [fderiv_const_mul, hdiff, first, smul_eq_mul]

variable [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E]
  {μ : Measure E} [μ.IsAddHaarMeasure]

private def weighted (μ : Measure E) (u : E → ℂ) (r : ℝ) (P : E → ℝ) :=
  ∫ ω : sphere (0:E) 1, P (r • (ω:E)) • u (r • (ω:E)) ∂μ.toSphere

private theorem weighted_sum {u : E → ℂ} {r : ℝ}
    (hu : Continuous (fun ω : sphere (0:E) 1 ↦ u (r • (ω:E)))) {κ : Type*} (s : Finset κ)
    (P : κ → E → ℝ) (hc : ∀ i ∈ s, Continuous (P i)) :
    weighted μ u r (fun x ↦ ∑ i ∈ s, P i x) = ∑ i ∈ s, weighted μ u r (P i) := by
  unfold weighted
  simp_rw [Finset.sum_smul]
  apply integral_finset_sum
  intro i hi
  exact (((hc i hi).comp (continuous_const.smul continuous_subtype_val)).smul hu).integrable_of_hasCompactSupport
    (HasCompactSupport.of_compactSpace _)

omit [FiniteDimensional ℝ E] [BorelSpace E] [μ.IsAddHaarMeasure] in
private theorem weighted_mul {u : E → ℂ} {r : ℝ} (t : ℝ) (P : E → ℝ) :
    weighted μ u r (fun x ↦ t * P x) = t • weighted μ u r P := by
  unfold weighted
  simp_rw [mul_smul, integral_smul]

omit [FiniteDimensional ℝ E] [BorelSpace E] [μ.IsAddHaarMeasure] in
private theorem weighted_monomial {l : ℕ} {u : E → ℂ} {r : ℝ} (a : Fin l → E) (s : Finset (Fin l))
    (hl : ∀ m < l, ∀ b : Fin m → E, moment μ b u r = 0) (hs : s.card < l) :
    weighted μ u r (monomial a s) = 0 := by
  let e := s.equivFin
  let b : Fin s.card → E := fun i ↦ a (e.symm i)
  have hm (ω : E) : monomial a s (r • ω) = r ^ s.card * ∏ i, ⟪b i,ω⟫_ℝ := by
    unfold monomial
    simp_rw [real_inner_smul_right, Finset.prod_mul_distrib, Finset.prod_const]
    congr 1
    rw [← Finset.prod_coe_sort]
    exact Fintype.prod_equiv e _ _ (fun i ↦ by simp [b])
  unfold weighted
  simp_rw [hm, mul_smul, integral_smul]
  change r ^ s.card • moment μ b u r = 0
  simp [hl _ hs]

/-- At any fixed radius, lower moments kill the Laplacian term in the radial
weak equation for a product of real linear forms. -/
theorem laplacian_moment_zero {l : ℕ} {u : E → ℂ} (a : Fin l → E) (r : ℝ)
    (huc : Continuous (fun ω : sphere (0:E) 1 ↦ u (r • (ω:E))))
    (hlo : ∀ m < l, ∀ b : Fin m → E, moment μ b u r = 0) :
    (∫ ω : sphere (0:E) 1, laplacian (fun x ↦ ∏ j, ⟪a j,x⟫_ℝ) (r • (ω:E)) •
      u (r • (ω:E)) ∂μ.toSphere) = 0 := by
  let s : Finset (Fin l) := Finset.univ
  change weighted μ u r (laplacian (monomial a s)) = 0
  rw [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis]
  simp_rw [second]
  rw [weighted_sum huc]
  · apply Finset.sum_eq_zero
    intro k _
    rw [weighted_sum huc]
    · apply Finset.sum_eq_zero
      intro i hi
      rw [weighted_mul, weighted_sum huc]
      · apply smul_eq_zero_of_right
        apply Finset.sum_eq_zero
        intro j hj
        rw [weighted_mul, weighted_monomial a _ hlo, smul_zero]
        exact (Finset.card_le_card (Finset.erase_subset _ _)).trans_lt
          ((Finset.card_erase_lt_of_mem hi).trans_eq (by simp [s]))
      · intro j _
        exact continuous_const.mul (monomial_smooth (n := 1) a _).continuous
    · intro i _
      exact continuous_const.mul (continuous_finset_sum _ fun j _ ↦
        continuous_const.mul (monomial_smooth (n := 1) a _).continuous)
  · intro k _
    exact continuous_finset_sum _ fun i _ ↦ continuous_const.mul (continuous_finset_sum _ fun j _ ↦
      continuous_const.mul (monomial_smooth (n := 1) a _).continuous)

end

end Schiffer.Rellich
