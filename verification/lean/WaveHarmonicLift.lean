import Scattering
import Mathlib.Analysis.InnerProductSpace.ProdL2
import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-! # A harmonic lift of the classical Helmholtz equation

Multiplication by a real exponential in the second factor turns the Helmholtz
equation into the Laplace equation on an even-dimensional Euclidean space.
Restriction to the first factor recovers the original field. -/

open Set Metric Topology Filter InnerProductSpace
open scoped RealInnerProductSpace
noncomputable section

namespace Schiffer.HarmonicLift

abbrev Double (E : Type*) := WithLp 2 (E × E)

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

theorem finrank_double (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [FiniteDimensional ℝ E] : Module.finrank ℝ (Double E) = 2 * Module.finrank ℝ E := by
  rw [(WithLp.linearEquiv 2 ℝ (E × E)).finrank_eq, Module.finrank_prod, two_mul]

private abbrev incl₁ : E →L[ℝ] Double E :=
  (WithLp.prodContinuousLinearEquiv 2 ℝ E E).symm.toContinuousLinearMap.comp
    (ContinuousLinearMap.inl ℝ E E)

private abbrev incl₂ : E →L[ℝ] Double E :=
  (WithLp.prodContinuousLinearEquiv 2 ℝ E E).symm.toContinuousLinearMap.comp
    (ContinuousLinearMap.inr ℝ E E)

private abbrev proj₁ : Double E →L[ℝ] E :=
  (ContinuousLinearMap.fst ℝ E E).comp (WithLp.prodContinuousLinearEquiv 2 ℝ E E).toContinuousLinearMap

private abbrev proj₂ : Double E →L[ℝ] E :=
  (ContinuousLinearMap.snd ℝ E E).comp (WithLp.prodContinuousLinearEquiv 2 ℝ E E).toContinuousLinearMap

omit [FiniteDimensional ℝ E] in
private theorem second_slice {V : Set (Double E)} {f : Double E → ℂ}
    (ho : IsOpen V) (hf : ContDiffOn ℝ 2 f V) {z : Double E} (hz : z ∈ V)
    (ι : E →L[ℝ] Double E) (v : E) :
    iteratedFDeriv ℝ 2 (fun x => f (z + ι x)) 0 ![v,v] =
      iteratedFDeriv ℝ 2 f z ![ι v,ι v] := by
  let V' := (fun t => z+t) ⁻¹' V
  have hV' : IsOpen V' := ho.preimage (continuous_const.add continuous_id)
  have hh : ContDiffOn ℝ 2 (fun t => f (z+t)) V' :=
    hf.comp (contDiff_const.add contDiff_id).contDiffOn fun _ h => h
  have h0 : ι 0 ∈ V' := by simpa [V'] using hz
  have op := hV'.preimage ι.continuous
  have eq := ι.iteratedFDerivWithin_comp_right hh hV'.uniqueDiffOn op.uniqueDiffOn h0
    (i := 2) (by decide)
  rw [iteratedFDerivWithin_of_isOpen _ op h0,iteratedFDerivWithin_of_isOpen _ hV' h0,
    iteratedFDeriv_comp_add_left, map_zero, add_zero] at eq
  change iteratedFDeriv ℝ 2 ((fun t => f (z+t)) ∘ ι) 0 ![v,v] = _
  rw [eq,ContinuousMultilinearMap.compContinuousLinearMap_apply]
  congr 1
  funext i
  fin_cases i <;> rfl

private theorem laplacian_slices {V : Set (Double E)} {f : Double E → ℂ}
    (ho : IsOpen V) (hf : ContDiffOn ℝ 2 f V) {z : Double E} (hz : z ∈ V) :
    laplacian f z = laplacian (fun x => f (z + incl₁ x)) 0 +
      laplacian (fun y => f (z + incl₂ y)) 0 := by
  let b := stdOrthonormalBasis ℝ E
  rw [laplacian_eq_iteratedFDeriv_orthonormalBasis f (b.prod b),
    laplacian_eq_iteratedFDeriv_orthonormalBasis _ b,laplacian_eq_iteratedFDeriv_orthonormalBasis _ b]
  dsimp only
  rw [Fintype.sum_sum_type]
  simp only [OrthonormalBasis.prod_apply, Sum.elim_inl, Sum.elim_inr, Function.comp_apply,
    second_slice ho hf hz]
  rfl

private def weight (k : ℝ) (d : E) (x : E) := Real.exp (k * ⟪d,x⟫_ℝ)

omit [FiniteDimensional ℝ E] in
private theorem weight_smooth (k : ℝ) (d : E) : ContDiff ℝ 2 (weight k d) :=
  Real.contDiff_exp.comp (k • innerSL ℝ d).contDiff

private theorem weight_laplacian (k : ℝ) {d : E} (hd : ‖d‖ = 1) (x : E) :
    laplacian (weight k d) x = k^2 * weight k d x := by
  let L := k • innerSL ℝ d
  have der : fderiv ℝ (weight k d) = fun x => (weight k d x) • L := by
    funext x
    exact (L.hasFDerivAt (x := x)).exp.fderiv
  have second (v : E) : iteratedFDeriv ℝ 2 (weight k d) x ![v,v] =
      ⟪d,v⟫_ℝ^2 * (k^2 * weight k d x) := by
    rw [iteratedFDeriv_two_apply,der,fderiv_smul_const ((weight_smooth k d).differentiable (by decide) x) L,der]
    simp only [ContinuousLinearMap.smulRight_apply, ContinuousLinearMap.smul_apply, Matrix.cons_val_zero,
      Matrix.cons_val_one, L, innerSL_apply, smul_eq_mul]
    ring
  simp [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,second,← Finset.sum_mul,
    OrthonormalBasis.sum_sq_inner_left,hd]

/-- The doubled-space field, with the given field recovered at second coordinate zero. -/
def lift (k : ℝ) (d : E) (u : E → ℂ) (z : Double E) : ℂ :=
  weight k d z.2 • u z.1

omit [FiniteDimensional ℝ E] in
theorem lift_apply (k : ℝ) (d : E) (u : E → ℂ) (z : Double E) :
    lift k d u z = Real.exp (k * ⟪d,z.2⟫_ℝ) • u z.1 := rfl

private theorem laplacian_translate {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    (f : E → F) (a : E) : laplacian (fun x => f (a+x)) 0 = laplacian f a := by
  simp [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,iteratedFDeriv_comp_add_left]

/-- The lifted field is classically harmonic on the whole cylinder above the open set. -/
theorem harmonic (k : ℝ) {d : E} (hd : ‖d‖ = 1) {G : Set E} {u : E → ℂ}
    (hG : IsOpen G) (hu : ContDiffOn ℝ 2 u G)
    (hpde : ∀ x ∈ G, laplacian u x = -(k^2) • u x) :
    let V := {z : Double E | z.1 ∈ G}
    IsOpen V ∧ ContDiffOn ℝ 2 (lift k d u) V ∧ ∀ z ∈ V, laplacian (lift k d u) z = 0 := by
  let V := {z : Double E | z.1 ∈ G}
  have op : IsOpen V := hG.preimage (proj₁ (E := E)).continuous
  have sm : ContDiffOn ℝ 2 (lift k d u) V := by
    have h₂ : ContDiff ℝ 2 ((weight k d) ∘ (proj₂ (E := E))) :=
      (weight_smooth k d).comp (proj₂ (E := E)).contDiff
    have h₁ : ContDiffOn ℝ 2 (u ∘ (proj₁ (E := E))) V :=
      hu.comp_continuousLinearMap (proj₁ (E := E))
    exact h₂.contDiffOn.smul h₁
  refine ⟨op,sm,?_⟩
  intro z hz
  have l : (fun x => lift k d u (z + incl₁ x)) =
      weight k d z.2 • (fun x => u (z.1+x)) := by
    funext x
    change weight k d (z.2+0) • u (z.1+x) = _
    rw [add_zero]
    rfl
  let c := (ContinuousLinearMap.id ℝ ℝ).smulRight (u z.1)
  have r : (fun y => lift k d u (z + incl₂ y)) =
      c ∘ (fun y => weight k d (z.2+y)) := by
    funext y
    change weight k d (z.2+y) • u (z.1+0) = _
    rw [add_zero]
    rfl
  have su := (hu z.1 hz).contDiffAt (hG.mem_nhds hz)
  have su' : ContDiffAt ℝ 2 (fun x => u (z.1+x)) 0 :=
    (by simpa using su : ContDiffAt ℝ 2 u (z.1+0)).comp 0 (contDiffAt_const.add contDiffAt_id)
  have sw : ContDiffAt ℝ 2 (fun y => weight k d (z.2+y)) 0 :=
    ((weight_smooth k d).comp (contDiff_const.add contDiff_id)).contDiffAt
  rw [laplacian_slices op sm hz, l, r, laplacian_smul _ su',sw.laplacian_CLM_comp_left,
    Function.comp_apply,laplacian_translate,laplacian_translate,hpde _ hz,weight_laplacian k hd]
  change weight k d z.2 • (-(k^2) • u z.1) + (k^2 * weight k d z.2) • u z.1 = 0
  rw [smul_smul, mul_neg, mul_comm (weight k d z.2), neg_smul, neg_add_cancel]

/-- Local harmonic analyticity on the doubled space implies local analyticity of every
classical Helmholtz solution on the original space. -/
theorem analyticOnNhd
    (hreg : ∀ {V : Set (Double E)} {f : Double E → ℂ}, IsOpen V → ContDiffOn ℝ 2 f V →
      (∀ z ∈ V, laplacian f z = 0) → AnalyticOnNhd ℝ f V)
    (k : ℝ) {d : E} (hd : ‖d‖ = 1) {G : Set E} {u : E → ℂ}
    (hG : IsOpen G) (hu : ContDiffOn ℝ 2 u G)
    (hpde : ∀ x ∈ G, laplacian u x = -(k^2) • u x) : AnalyticOnNhd ℝ u G := by
  obtain ⟨ho,hs,hp⟩ := harmonic k hd hG hu hpde
  have ha := hreg ho hs hp
  intro x hx
  have eq : (lift k d u ∘ incl₁) = u := by
    funext t
    change Real.exp (k * ⟪d,0⟫_ℝ) • u t = u t
    simp
  rw [← eq]
  exact (ha (incl₁ x) hx).comp (incl₁.analyticAt x)

end Schiffer.HarmonicLift
