import Scattering
import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-!
# The incident plane is an entire Helmholtz solution

The phase is linear, so the second derivative in v is the square of the
phase evaluated at v times the plane wave. The unit direction gives
exactly the factor −k² after summing in an orthonormal basis.
-/

open Set Filter Topology InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

namespace Wave
variable (p : Wave E)

private def phase : E →L[ℝ] ℂ :=
  Complex.I • (Complex.ofRealCLM.comp (p.k • innerSL ℝ p.d))

omit [FiniteDimensional ℝ E] in
private theorem as_phase : p.plane = fun y => Complex.exp (p.phase y) := by
  funext y
  simp [plane, phase, real_inner_comm y p.d, mul_comm]

omit [FiniteDimensional ℝ E] in
theorem plane_analytic (x : E) : AnalyticAt ℝ p.plane x := by
  rw [as_phase]
  exact (show AnalyticAt ℝ Complex.exp (p.phase x) from analyticAt_cexp.restrictScalars).comp (p.phase.analyticAt x)

omit [FiniteDimensional ℝ E] in
private theorem plane_deriv : fderiv ℝ p.plane = fun x => p.plane x • p.phase := by
  rw [as_phase]
  funext x
  exact (p.phase.hasFDerivAt (x := x)).cexp.fderiv

omit [FiniteDimensional ℝ E] in
theorem plane_second (x v : E) : iteratedFDeriv ℝ 2 p.plane x ![v,v] =
    ((⟪p.d,v⟫_ℝ ^ 2) : ℝ) • (-(p.k^2) • p.plane x) := by
  rw [iteratedFDeriv_two_apply, plane_deriv,
    fderiv_smul_const (p.plane_analytic x).differentiableAt p.phase, plane_deriv]
  simp only [ContinuousLinearMap.smulRight_apply, ContinuousLinearMap.smul_apply,
    smul_eq_mul, Matrix.cons_val_zero,Matrix.cons_val_one, Complex.real_smul,
    phase, ContinuousLinearMap.comp_apply, Complex.ofRealCLM_apply, innerSL_apply,
    Complex.ofReal_mul,Complex.ofReal_neg,Complex.ofReal_pow]
  ring_nf
  simp [Complex.I_sq]

theorem plane_pde (x : E) : laplacian p.plane x = -(p.k^2) • p.plane x := by
  simp only [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,plane_second,
    ← Finset.sum_smul,OrthonormalBasis.sum_sq_inner_left,p.unit,one_pow,one_smul]

variable {p} {u : E → ℂ} {D : Set E}

theorem Solves.analytic_scattered (h : p.Solves D u) {x : E} (hx : x ∉ D) :
    AnalyticAt ℝ (p.scattered u) x :=
  (h.analytic x hx).sub (p.plane_analytic x)

theorem Solves.scattered_pde (h : p.Solves D u) {x : E} (hx : x ∉ D) :
    laplacian (p.scattered u) x = -(p.k^2) • p.scattered u x := by
  have e : p.scattered u + p.plane = u := sub_add_cancel u p.plane
  have he := ((h.analytic_scattered hx).contDiffAt (n := 2)).laplacian_add
    (p.plane_analytic x).contDiffAt
  rw [e,h.pde x hx,p.plane_pde] at he
  exact (eq_sub_of_add_eq he.symm).trans (smul_sub _ _ _).symm

theorem plane_empty (p : Wave E) (hF : ∀ x, p.F x = 0) : p.Solves ∅ p.plane := by
  have hs : p.scattered p.plane = 0 := sub_self _
  refine ⟨continuous_iff_continuousAt.mpr (fun x => (p.plane_analytic x).continuousAt),
    by simp, fun x _ => p.plane_analytic x,fun x _ => p.plane_pde x,?_⟩
  have hs' : p.sommerfeld p.plane = 0 := by ext x; simp [sommerfeld,hs]
  have hf : p.farError p.plane = 0 := by ext x; simp [farError,hs,hF]
  exact ⟨hs.symm ▸ tendsto_const_nhds,hs'.symm ▸ tendsto_const_nhds,hf.symm ▸ tendsto_const_nhds⟩

end Wave
end Schiffer
