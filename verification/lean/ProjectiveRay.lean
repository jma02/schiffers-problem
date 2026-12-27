import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.InnerProductSpace.Projection.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Analytic.Constructions
import Mathlib.Tactic.FieldSimp

open scoped InnerProductSpace

noncomputable section

namespace Schiffer.Projective

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- The orthogonal projector onto the complex line spanned by `v`. -/
def rayMap (v : E) : E →L[ℂ] E :=
  (inner ℂ v v)⁻¹ • (innerSL ℂ v).smulRight v

theorem rayMap_apply (v x : E) :
    rayMap v x = ((inner ℂ v v)⁻¹ * inner ℂ v x) • v := by
  simp [rayMap, smul_smul]

theorem rayMap_eq_starProjection (v : E) :
    rayMap v = (Submodule.span ℂ {v}).starProjection := by
  ext x
  rw [rayMap_apply, Submodule.starProjection_singleton, inner_self_eq_norm_sq_to_K]
  simp [div_eq_mul_inv, mul_comm]

@[simp] theorem rayMap_self (v : E) : rayMap v v = v := by
  by_cases hv : v = 0
  · simp [hv]
  · simp [rayMap_apply, inner_self_ne_zero.mpr hv]

theorem rayMap_eq_iff {v w : E} (hv : v ≠ 0) (hw : w ≠ 0) :
    rayMap v = rayMap w ↔ ∃ c : ℂ, c ≠ 0 ∧ v = c • w := by
  constructor
  · intro eq
    have fix := rayMap_self v
    rw [eq, rayMap_apply] at fix
    refine ⟨_, ?_, fix.symm⟩
    intro hc
    exact hv (by simpa [hc] using fix.symm)
  · rintro ⟨c, hc, rfl⟩
    ext x
    rw [rayMap_apply, rayMap_apply, inner_smul_left, inner_smul_right, inner_smul_left, smul_smul]
    congr 1
    field_simp [hc, inner_self_ne_zero.mpr hw]

theorem analyticAt_rayMap {v : E} (hv : v ≠ 0) : AnalyticAt ℝ rayMap v := by
  have den : AnalyticAt ℝ (fun x : E ↦ inner ℂ x x) v :=
    (contDiffAt_id.inner ℂ contDiffAt_id).analyticAt
  let L : E →L[ℝ] (E →L[ℂ] ℂ) :=
    (innerSL ℂ).toLinearMap.toAddMonoidHom.toRealLinearMap (innerSL ℂ).continuous
  let B := (ContinuousLinearMap.smulRightL ℂ E E).bilinearRestrictScalars ℝ
  have num : AnalyticAt ℝ (fun x : E ↦ (innerSL ℂ x).smulRight x) v :=
    (B.analyticAt_bilinear (L v, v)).comp₂ (L.analyticAt v) analyticAt_id
  exact (den.fun_inv (inner_self_ne_zero.mpr hv)).fun_smul num

/-- A regular velocity modulo the complex line remains regular after projection. -/
theorem deriv_rayMap_comp_ne_zero {f : ℝ → E} {t : ℝ} (an : AnalyticAt ℝ f t)
    (nz : f t ≠ 0) (transverse : ¬ ∃ c : ℂ, deriv f t = c • f t) :
    deriv (rayMap ∘ f) t ≠ 0 := by
  intro zero
  have proj : HasDerivAt (rayMap ∘ f) 0 t := by
    rw [← zero]
    exact ((analyticAt_rayMap nz).comp an).differentiableAt.hasDerivAt
  let R := ContinuousLinearMap.restrictScalarsL ℂ E E ℝ ℝ
  have realProj := R.hasFDerivAt.comp_hasDerivAt t proj
  have applied := realProj.clm_apply an.differentiableAt.hasDerivAt
  have fixed : deriv f t = rayMap (f t) (deriv f t) := by
    simpa [Function.comp_def, R] using applied.deriv
  exact transverse ⟨_, fixed.trans (rayMap_apply _ _)⟩

end Schiffer.Projective
