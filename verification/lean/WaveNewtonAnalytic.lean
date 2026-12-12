import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.Complex.Basic
import Mathlib.MeasureTheory.Constructions.HaarToSphere
import Mathlib.Topology.ContinuousMap.Compact

/-! # Analyticity of a Newton kernel integrated away from a compact source -/

namespace Schiffer.Newton
open MeasureTheory MeasureTheory.Measure Set Metric Filter InnerProductSpace
open scoped RealInnerProductSpace Topology ContDiff
noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- Integration against a continuous weight on a compact set is a bounded
linear functional of the scalar amplitude. -/
private def integrateWeight {K : Type*} [TopologicalSpace K] [CompactSpace K]
    [MeasurableSpace K] [BorelSpace K] (ν : Measure K) [IsFiniteMeasure ν]
    (g : C(K,ℂ)) : C(K,ℝ) →L[ℝ] ℂ := by
  have integ (f : C(K,ℝ)) : Integrable (fun z => f z • g z) ν :=
    (f.continuous.smul g.continuous).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  let A : C(K,ℝ) →ₗ[ℝ] ℂ :=
    { toFun := fun f => ∫ z, f z • g z ∂ν
      map_add' := fun f h => by
        simp only [ContinuousMap.add_apply,add_smul,integral_add (integ f) (integ h)]
      map_smul' := fun r f => by
        simp only [ContinuousMap.smul_apply,smul_eq_mul,RingHom.id_apply]
        simp only [←smul_smul,integral_smul] }
  apply A.mkContinuous (‖g‖*ν.real univ)
  intro f
  have bound := norm_integral_le_of_norm_le_const (μ:=ν) (f:=fun z => f z • g z) (C:=‖f‖*‖g‖)
    (Eventually.of_forall fun z => (norm_smul _ _).le.trans
      (mul_le_mul (f.norm_coe_le_norm z) (g.norm_coe_le_norm z) (norm_nonneg _) (norm_nonneg _)))
  exact bound.trans_eq (by ring)

private def squareDistance (K : Set E) (y : E) : C(K,ℝ) :=
  ⟨fun z => ‖(z:E)-y‖^2,by fun_prop⟩

private theorem squareDistance_analytic (K : Set E) [CompactSpace K] (x : E) :
    AnalyticAt ℝ (squareDistance K) x := by
  let L : E →ₗ[ℝ] C(K,ℝ) :=
    { toFun := fun y => ⟨fun z => ⟪(z:E),y⟫_ℝ,by fun_prop⟩
      map_add' := fun _ _ => ContinuousMap.ext fun _ => inner_add_right ..
      map_smul' := fun _ _ => ContinuousMap.ext fun _ => real_inner_smul_right .. }
  let T := L.toContinuousLinearMap
  let A : C(K,ℝ) := ⟨fun z => ‖(z:E)‖^2,by fun_prop⟩
  let C : ℝ →L[ℝ] C(K,ℝ) := ContinuousLinearMap.const ℝ K
  have sq : AnalyticAt ℝ (fun y : E => ‖y‖^2) x :=
    (contDiff_norm_sq (n:=ω) ℝ).contDiffAt.analyticAt
  have formula : squareDistance K = fun y => A-(2:ℝ) • T y + C (‖y‖^2) := by
    funext y
    ext z
    exact norm_sub_sq_real (z:E) y
  rw [formula]
  have lin : AnalyticAt ℝ (fun y : E => (2:ℝ) • T y) x := (T.analyticAt x).const_smul
  have addend : AnalyticAt ℝ (fun y : E => C (‖y‖^2)) x := (C.analyticAt (‖x‖^2)).comp (f:=fun y : E => ‖y‖^2) sq
  exact ((analyticAt_const (v:=A)).sub lin).add addend

private def kernelUnit {K : Set E} (y : E) (hy : y ∉ K) : C(K,ℝ)ˣ :=
  let f := squareDistance K y
  have h (z : K) : f z ≠ 0 := pow_ne_zero _ (norm_ne_zero_iff.mpr (sub_ne_zero.mpr (fun eq => hy (eq ▸ z.property))))
  { val := f
    inv := ⟨fun z => (f z)⁻¹,f.continuous.inv₀ h⟩
    val_inv := ContinuousMap.ext fun z => mul_inv_cancel₀ (h z)
    inv_val := ContinuousMap.ext fun z => inv_mul_cancel₀ (h z) }

variable [MeasurableSpace E] [BorelSpace E]

/-- The Newton potential of a compactly supported continuous source is
real analytic at every observation point outside that support. -/
theorem potential_analytic (μ : Measure E) [μ.IsAddHaarMeasure] (m : ℕ)
    {g : E → ℂ} (hg : Continuous g) (hc : HasCompactSupport g) {x : E} (hx : x ∉ tsupport g) :
    AnalyticAt ℝ (fun y : E => ∫ z, ((‖z-y‖^2)^m)⁻¹ • g z ∂μ) x := by
  let K := tsupport g
  letI : CompactSpace K := isCompact_iff_compactSpace.mp hc
  let ν := μ.comap ((↑) : K → E)
  letI : IsFiniteMeasure ν := ⟨by
    change μ.comap ((↑) : K → E) univ < ⊤
    rw [comap_subtype_coe_apply (isClosed_tsupport g).measurableSet,image_univ,Subtype.range_coe]
    exact hc.measure_lt_top⟩
  let G : C(K,ℂ) := ⟨fun z => g z,hg.comp continuous_subtype_val⟩
  let A := integrateWeight ν G
  have uinv : AnalyticAt ℝ Ring.inverse (squareDistance K x) := analyticAt_inverse (𝕜:=ℝ) (kernelUnit x hx)
  have inv : AnalyticAt ℝ (fun y => Ring.inverse (squareDistance K y)) x :=
    uinv.comp (squareDistance_analytic K x)
  have analytic := (A.analyticAt _).comp (inv.pow m)
  apply analytic.congr
  filter_upwards [(isClosed_tsupport g).isOpen_compl.mem_nhds hx] with y hy
  have unitEq : Ring.inverse (squareDistance K y) = ((kernelUnit y hy)⁻¹ : C(K,ℝ)ˣ) :=
    Ring.inverse_unit (kernelUnit y hy)
  change A (Ring.inverse (squareDistance K y)^m) = _
  rw [unitEq]
  change (∫ z : K, ((‖(z:E)-y‖^2)⁻¹)^m • g z ∂ν) = _
  simp only [← inv_pow]
  apply (integral_subtype_comap (μ:=μ) (isClosed_tsupport g).measurableSet
    (fun z : E => (‖z-y‖⁻¹^2)^m • g z)).trans
  apply setIntegral_eq_integral_of_forall_compl_eq_zero
  intro z hz
  simp [image_eq_zero_of_notMem_tsupport hz]

end
end Schiffer.Newton
