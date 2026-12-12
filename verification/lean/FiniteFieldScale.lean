import FiniteWeakEnergy
import Scattering

/-! # Translation and dilation of the physical Dirichlet field -/

open Set InnerProductSpace
noncomputable section

namespace Schiffer.WeakEnergy

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {k : ℝ} {U : Set E} {u : E → ℝ}

theorem Field.translate (h : Field k U u) (z : E) :
    Field k ((fun x ↦ z+x) ⁻¹' U) (fun x ↦ u (z+x)) := by
  have ht : ContDiff ℝ 2 (fun x : E ↦ z+x) := contDiff_const.add contDiff_id
  refine ⟨h.isOpen.preimage ht.continuous,h.continuous.comp ht.continuous,
    h.regular.comp ht.contDiffOn (fun _ hx ↦ hx),?_,fun x hx ↦ h.exterior _ hx⟩
  intro x hx
  convert h.equation (z+x) hx using 1
  simp [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis, iteratedFDeriv_comp_add_left]

/-- Physical dilation scales the Helmholtz frequency by the dilation factor. -/
theorem Field.scale (h : Field k U u) (s : ℝ) (_hs : 0 < s) :
    Field (k*s) ((fun x ↦ s • x) ⁻¹' U) (fun x ↦ u (s • x)) := by
  let L := s • ContinuousLinearMap.id ℝ E
  have hL : ∀ x, L x = s • x := fun _ ↦ rfl
  have op := h.isOpen.preimage L.continuous
  refine ⟨op,h.continuous.comp L.continuous,h.regular.comp_continuousLinearMap L,
    ?_,fun x hx ↦ h.exterior _ hx⟩
  intro x hx
  have he := L.iteratedFDerivWithin_comp_right h.regular h.isOpen.uniqueDiffOn op.uniqueDiffOn
    (show L x ∈ U from hx) (show (2:ℕ) ≤ (2 : WithTop ℕ∞) by decide)
  rw [iteratedFDerivWithin_of_isOpen 2 op hx,
    iteratedFDerivWithin_of_isOpen 2 h.isOpen (show L x ∈ U from hx)] at he
  have hscale : laplacian (u ∘ L) x = s^2 * laplacian u (L x) := by
    rw [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,laplacian_eq_iteratedFDeriv_stdOrthonormalBasis]
    simp only [he,ContinuousMultilinearMap.compContinuousLinearMap_apply,Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i _
    let e := (stdOrthonormalBasis ℝ E) i
    simpa only [hL,Finset.prod_const,Finset.card_univ,Fintype.card_fin,smul_eq_mul] using
      (iteratedFDeriv ℝ 2 u (L x)).map_smul_univ (fun _ ↦ s) ![e,e]
  change laplacian (u ∘ L) x = -(k*s)^2 * u (L x)
  rw [hscale,h.equation (L x) hx]
  ring

/-- Scaling the zero-extended gradient includes its prescribed values on
the nodal set. -/
theorem Field.grad_scale (_h : Field k U u) (s : ℝ) (_hs : 0<s) (x : E) :
    grad (fun y ↦ u (s • y)) x = s • grad u (s • x) := by
  by_cases hu : u (s • x) = 0
  · simp [grad,hu]
  · simp [grad,hu,fderiv_comp_smul]

theorem Field.grad_translate (_h : Field k U u) (z x : E) :
    grad (fun y ↦ u (z+y)) x = grad u (z+x) := by
  simp [grad,fderiv_comp_add_left]

end Schiffer.WeakEnergy

namespace Schiffer.Wave

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {p : Wave E} {D : Set E} {u : E → ℂ}

theorem Solves.re_field (hu : p.Solves D u) (hD : Solid D) :
    WeakEnergy.Field p.k Dᶜ (fun x ↦ (u x).re) := by
  refine ⟨hD.compact.isClosed.isOpen_compl,Complex.continuous_re.comp hu.continuous,
    fun x hx ↦ ((Complex.reCLM.contDiff.contDiffAt.comp x (hu.analytic x hx).contDiffAt).contDiffWithinAt),
    ?_,fun x hx ↦ by simp [hu.zero x (by simpa using hx)]⟩
  intro x hx
  have h := ((hu.analytic x hx).contDiffAt (n := 2)).laplacian_CLM_comp_left (l := Complex.reCLM)
  change laplacian (Complex.reCLM ∘ u) x = _
  rw [h]
  change (laplacian u x).re = _
  rw [hu.pde x hx,Complex.smul_re,smul_eq_mul]

end Schiffer.Wave
