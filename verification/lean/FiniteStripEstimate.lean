import FiniteFieldScale
import FiniteStripEnergy
import FiniteStripContact

/-! # Uniform strip contraction from the localized energy inequality -/

open Set Metric Filter Topology MeasureTheory
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- One fixed smooth bump gives cutoffs on all balls with a common rescaled
gradient bound and support strictly inside their doubles. -/
private theorem scaled_cutoffs :
    ∃ C > 0, ∀ (P : E) (s : ℝ), 0<s → ∃ η : E → ℝ,
      ContDiff ℝ 1 η ∧ HasCompactSupport η ∧ tsupport η ⊆ ball P (2*s) ∧
      EqOn η 1 (ball P s) ∧ (∀ x, |η x| ≤ 1) ∧ ∀ x, ‖fderiv ℝ η x‖ ≤ C/s := by
  let φ : ContDiffBump (0:E) := ⟨1,3/2,by norm_num,by norm_num⟩
  obtain ⟨B,hB⟩ := (φ.hasCompactSupport.fderiv ℝ).exists_bound_of_continuous
    ((φ.contDiff (n := 1)).continuous_fderiv le_rfl)
  let C := |B|+1
  have hC : 0<C := by dsimp [C]; positivity
  refine ⟨C,hC,?_⟩
  intro P s hs
  let η := fun x : E ↦ φ (s⁻¹ • (x-P))
  have hnorm (x : E) : ‖s⁻¹ • (x-P)‖ = dist x P / s := by
    rw [norm_smul,Real.norm_of_nonneg (inv_nonneg.mpr hs.le),dist_eq_norm,div_eq_inv_mul]
  have hsupp : Function.support η ⊆ closedBall P (3/2*s) := by
    intro x hx
    have hx' : s⁻¹ • (x-P) ∈ Function.support φ := hx
    rw [φ.support_eq,mem_ball,dist_zero_right,hnorm] at hx'
    exact ((div_lt_iff₀ hs).mp hx').le
  have ht : tsupport η ⊆ closedBall P (3/2*s) := closure_minimal hsupp isClosed_closedBall
  refine ⟨η, φ.contDiff.comp (contDiff_const.smul (contDiff_id.sub contDiff_const)),
    (isCompact_closedBall _ _).of_isClosed_subset (isClosed_tsupport _) ht,
    ht.trans (closedBall_subset_ball (by linarith)),?_,?_,?_⟩
  · intro x hx
    apply φ.one_of_mem_closedBall
    rw [mem_closedBall,dist_zero_right,hnorm]
    exact (div_le_one hs).mpr (mem_ball.mp hx).le
  · intro x
    exact (abs_of_nonneg φ.nonneg).le.trans φ.le_one
  · intro x
    have hder : fderiv ℝ η x = s⁻¹ • fderiv ℝ φ (s⁻¹ • (x-P)) := by
      change fderiv ℝ (fun y ↦ (fun a ↦ φ (s⁻¹ • a)) (y-P)) x = _
      rw [fderiv_comp_sub (f := fun a ↦ φ (s⁻¹ • a)) P, fderiv_comp_smul]
    rw [hder,norm_smul,Real.norm_of_nonneg (inv_nonneg.mpr hs.le),div_eq_inv_mul]
    exact mul_le_mul_of_nonneg_left ((hB _).trans ((le_abs_self B).trans (by dsimp [C]; linarith)))
      (inv_nonneg.mpr hs.le)

variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

/-- A smooth compact cutoff equal to one on the small ball compares its
localized layer energy with the two physical ball masses. -/
private theorem cutoff_integrals {J : Set E} (hJ : IsClosed J) {w η : E → ℝ} (hw : Continuous w)
    (hη : ContDiff ℝ 1 η) (hcomp : HasCompactSupport η) {P : E} {s C : ℝ} (hs : 0<s)
    (ht : tsupport η ⊆ ball P (2*s)) (hi : EqOn η 1 (ball P s))
    (hle : ∀ x, |η x| ≤ 1) (hgrad : ∀ x, ‖fderiv ℝ η x‖ ≤ C/s) :
    let v := J.indicator (fun x ↦ η x*w x)
    layerMass μ w J P s ≤ (∫ x, v x^2 ∂μ) ∧
    (∫ x, v x^2 ∂μ) ≤ layerMass μ w J P (2*s) ∧
    (∫ x in J, w x^2*‖fderiv ℝ η x‖^2 ∂μ) ≤ (C/s)^2 * layerMass μ w J P (2*s) := by
  let v := J.indicator (fun x ↦ η x*w x)
  have huη := hη.continuous.mul hw
  have hcη : HasCompactSupport (fun x ↦ η x*w x) := hcomp.mul_right (f' := w)
  have hv : (fun x ↦ v x^2) = J.indicator (fun x ↦ (η x*w x)^2) := by
    ext x
    by_cases hx : x ∈ J <;> simp [v,hx]
  have hiη : Integrable (fun x ↦ (η x*w x)^2) μ := (huη.pow 2).integrable_of_hasCompactSupport
    (by simpa only [pow_two] using hcη.mul_right (f' := fun x ↦ η x*w x))
  have hwint (r : ℝ) : IntegrableOn (fun x ↦ w x^2) (ball P r ∩ J) μ :=
    ((hw.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall P r)).mono_set
      (inter_subset_left.trans ball_subset_closedBall)
  have hz : ∀ x ∉ ball P (2*s), η x = 0 := fun x hx ↦ image_eq_zero_of_notMem_tsupport (fun hy ↦ hx (ht hy))
  have hI : (∫ x, v x^2 ∂μ) = ∫ x in ball P (2*s) ∩ J, (η x*w x)^2 ∂μ := by
    rw [hv,integral_indicator hJ.measurableSet]
    apply setIntegral_eq_of_subset_of_forall_diff_eq_zero hJ.measurableSet inter_subset_right
    intro x hx
    simp [hz x (fun hh ↦ hx.2 ⟨hh,hx.1⟩)]
  change layerMass μ w J P s ≤ (∫ x, v x^2 ∂μ) ∧ _
  rw [hI]
  constructor
  · unfold layerMass
    calc
      _ = ∫ x in ball P s ∩ J, (η x*w x)^2 ∂μ := by
        apply setIntegral_congr_fun (measurableSet_ball.inter hJ.measurableSet)
        intro x hx
        simp [hi hx.1]
      _ ≤ _ := setIntegral_mono_set hiη.integrableOn (Eventually.of_forall fun x ↦ sq_nonneg _)
        ((inter_subset_inter_left J (ball_subset_ball (by linarith))).eventuallyLE)
  constructor
  · apply setIntegral_mono_on hiη.integrableOn (hwint _) (measurableSet_ball.inter hJ.measurableSet)
    intro x _
    rw [mul_pow]
    exact mul_le_of_le_one_left (sq_nonneg _) (by nlinarith [abs_le.mp (hle x)])
  · let F := fun x ↦ w x^2*‖fderiv ℝ η x‖^2
    have hf : Continuous F := (hw.pow 2).mul ((hη.continuous_fderiv le_rfl).norm.pow 2)
    have hfi : IntegrableOn F (ball P (2*s) ∩ J) μ :=
      (hf.continuousOn.integrableOn_compact (isCompact_closedBall P (2*s))).mono_set
        (inter_subset_left.trans ball_subset_closedBall)
    change (∫ x in J, F x ∂μ) ≤ (C/s)^2 * ∫ x in ball P (2*s) ∩ J, w x^2 ∂μ
    rw [setIntegral_eq_of_subset_of_forall_diff_eq_zero hJ.measurableSet
      (inter_subset_right (s := ball P (2*s)) (t := J)) (fun x hx ↦ by
        have hnot : x ∉ tsupport η := fun hx' ↦ hx.2 ⟨ht hx',hx.1⟩
        simp [F,fderiv_of_notMem_tsupport ℝ hnot]),← integral_const_mul]
    apply setIntegral_mono_on hfi ((hwint _).const_mul _) (measurableSet_ball.inter hJ.measurableSet)
    intro x _
    exact (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) (hgrad x) 2)
      (sq_nonneg (w x))).trans_eq (mul_comm ..)

end Schiffer.FiniteList

namespace Schiffer.FiniteList.GraphCylinder

variable {X Y : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X] [FiniteDimensional ℝ X]
  [MeasurableSpace X] [BorelSpace X] (μ : Measure X) [μ.IsAddHaarMeasure]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y] {D J : Set X} {a q : X}
  (c : GraphCylinder Y q D J)

/-- Use the lower native height to test mass inside any closed region on
whose frontier the native field has zero trace within the chart. -/
theorem layerContractionOn_of_field {w : X → ℝ} {k : ℝ} {K : Set X}
    (hw : WeakEnergy.Field k Dᶜ w) (hK : IsClosed K)
    (hwK : ∀ x ∈ frontier K, c.coord.symm x ∈ c.base ×ˢ Ioo c.low c.high → w x = 0)
    (A : (Y × ℝ) ≃L[ℝ] X) (aff : ∀ z, c.coord z = q + A z)
    (hf : ContDiffOn ℝ 1 c.f c.base) : c.LayerContractionOn (μ := μ) K w := by
  have hw0 (x : X) (hx : x ∈ D) : w x = 0 := hw.exterior x (by simpa using hx)
  intro M hM
  have hM0 : 0 ≤ M := by linarith
  obtain ⟨C,hC,hcut⟩ := scaled_cutoffs (E := X)
  let e := A (0,1)
  let Q := M*4*‖e‖^2*(k^2+C^2)
  have hQ : 0 ≤ Q := by dsimp [Q]; positivity
  let ε := 1/(Q+1)
  have hQ1 : 0 < Q+1 := by linarith
  have hε : 0 < ε := by dsimp [ε]; positivity
  have hε₁ : ε ≤ 1 := (div_le_iff₀ hQ1).mpr (by linarith)
  have hcoef : Q*ε^2 ≤ 1 := by
    have hcancel : (Q+1)*ε = 1 := by dsimp [ε]; field_simp
    nlinarith [mul_le_mul_of_nonneg_left hε₁ (mul_nonneg hQ hε.le)]
  have hcy := c.coord.symm.continuous.continuousAt
    ((c.baseOpen.prod isOpen_Ioo).mem_nhds c.center)
  obtain ⟨δ,hδ,hδU⟩ := Metric.mem_nhds_iff.mp hcy
  let d := min 1 (δ/4)
  have hd : 0 < d := lt_min zero_lt_one (by positivity)
  have hdδ : d ≤ δ/4 := min_le_right ..
  refine ⟨ε,hε,d,hd,?_⟩
  intro b hb P hp s hs hsd hthin
  obtain ⟨η,hη,hcomp,ht,hi,hle,hgrad⟩ := hcut P s hs
  let Z := fun x : X ↦ A.symm (x-q)
  have hZ (x : X) : Z x = c.coord.symm x := by
    apply A.injective
    rw [show A (Z x) = x-q from A.apply_symm_apply _,sub_eq_iff_eq_add',← aff,c.coord.apply_symm_apply]
  let height := fun x ↦ (Z x).2 - c.f (Z x).1
  have hZreg : ContDiff ℝ 1 Z := A.symm.contDiff.comp (contDiff_id.sub contDiff_const)
  have heSub (x : X) : HasFDerivAt Z A.symm.toContinuousLinearMap x := by
    convert A.symm.toContinuousLinearMap.hasFDerivAt.comp x (hasFDerivAt_sub_const (𝕜 := ℝ) q) using 1
  have hbcy {x : X} (hx : x ∈ ball P (2*s)) : c.coord.symm x ∈ c.base ×ˢ Ioo c.low c.high := by
    apply hδU
    have hxP : dist x P < 2*s := hx
    change dist x q < δ
    linarith [dist_triangle x P q]
  have hreg {x : X} (hx : x ∈ tsupport η) : ContDiffAt ℝ 1 c.f (Z x).1 := by
    rw [hZ]
    exact ((hf _ (hbcy (ht hx)).1).contDiffAt (c.baseOpen.mem_nhds (hbcy (ht hx)).1)).of_le (by decide)
  let v := K.indicator (fun x ↦ η x*w x)
  let V := ∫ x, v x^2 ∂μ
  let outer := layerMass μ w K P (2*s)
  have hout : 0 ≤ outer := integral_nonneg fun _ ↦ sq_nonneg _
  have hc := cutoff_integrals μ hK hw.continuous hη hcomp hs ht hi hle hgrad
  have hen : V ≤ 4*(ε*s)^2*‖e‖^2*(k^2*V + ∫ x in K, w x^2*‖fderiv ℝ η x‖^2 ∂μ) := by
    apply WeakEnergy.layer_estimate μ hw hK (h := height) hη hcomp
    · exact fun x hx hxt ↦ hwK x hx (hbcy (ht hxt))
    · exact fun x hx ↦ hZreg.snd.contDiffAt.sub ((hreg hx).comp x hZreg.fst.contDiffAt)
    · intro x hx
      have hf' := ((hreg hx).differentiableAt le_rfl).hasFDerivAt
      have he := ((heSub x).snd.sub (hf'.comp x (heSub x).fst)).fderiv
      change fderiv ℝ ((fun y ↦ (Z y).2) - (c.f ∘ fun y ↦ (Z y).1)) x e = 1
      rw [he]
      simp [e]
    · intro x hx hn
      have hηx : η x ≠ 0 := left_ne_zero_of_mul hn
      have hxP := ht (subset_tsupport η hηx)
      have hxn : x ∉ D := fun hh ↦ hn (by rw [hw0 x hh,mul_zero])
      have hheight := (c.fluidD _ (hbcy hxP)).mp (by simpa using hxn)
      dsimp [height]
      rw [hZ,abs_of_pos (sub_pos.mpr hheight)]
      exact hthin _ ⟨hxP,hxn,hx⟩
  have hV := hc.2.1
  have hG := hc.2.2
  have hbound : k^2*V + (∫ x in K, w x^2*‖fderiv ℝ η x‖^2 ∂μ) ≤ (k^2+(C/s)^2)*outer := by
    rw [add_mul]
    exact add_le_add (mul_le_mul_of_nonneg_left hV (sq_nonneg _)) hG
  have hs₁ : s ≤ 1 := hsd.le.trans (min_le_left ..)
  have hsq : s^2 ≤ 1 := by nlinarith [mul_le_mul_of_nonneg_left hs₁ hs.le]
  have heq : M*(4*(ε*s)^2*‖e‖^2*((k^2+(C/s)^2)*outer)) =
      (M*4*‖e‖^2*(s^2*k^2+C^2)*ε^2)*outer := by field_simp
  have hsmall : M*4*‖e‖^2*(s^2*k^2+C^2)*ε^2 ≤ Q*ε^2 := by
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    nlinarith only [mul_le_mul_of_nonneg_right hsq (sq_nonneg k)]
  calc
    _ ≤ M*V := mul_le_mul_of_nonneg_left hc.1 hM0
    _ ≤ M*(4*(ε*s)^2*‖e‖^2*((k^2+(C/s)^2)*outer)) := mul_le_mul_of_nonneg_left
      (hen.trans (mul_le_mul_of_nonneg_left hbound (by positivity))) hM0
    _ = _ := heq
    _ ≤ 1*outer := mul_le_mul_of_nonneg_right (hsmall.trans hcoef) hout
    _ = _ := one_mul _

/-- The physical height above the graph is an admissible vertical test.
Rescaled cutoffs turn the resulting energy inequality into uniform
contraction of the layer mass. -/
theorem layerContraction_of_field {w : X → ℝ} {k : ℝ} (hw : WeakEnergy.Field k Dᶜ w) (hJ : IsClosed J)
    (hwJ : ∀ x ∈ frontier J, c.coord.symm x ∈ c.base ×ˢ Ioo c.low c.high → w x = 0)
    (A : (Y × ℝ) ≃L[ℝ] X) (aff : ∀ z, c.coord z = q + A z)
    (hf : ContDiffOn ℝ 1 c.f c.base) : LayerContraction μ w c :=
  c.layerContractionOn_of_field μ hw hJ hwJ A aff hf

end Schiffer.FiniteList.GraphCylinder


namespace Schiffer.Wave

open FiniteList

/-- Every physical pair of Dirichlet solutions agreeing in the sea obeys
the uniform separating-strip contraction in its common affine charts. -/
theorem stripContraction {X : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X] [FiniteDimensional ℝ X]
    [MeasurableSpace X] [BorelSpace X] (μ : Measure X) [μ.IsAddHaarMeasure] (p : Wave X) :
    p.StripContraction μ := by
  intro D J u v hD hJ hu hv a he q hq Y A c ha hf hg
  apply c.layerContraction_of_field μ (hu.re_field hD) hJ.compact.isClosed _ A ha hf
  intro x hxJ hx
  by_cases hxD : x ∈ D
  · simp [hu.zero x hxD]
  · have hz := c.eq_zero_on_upper_frontier hq he hu.continuous hv.continuous hv.zero hx
      (by simpa using hxD) (by simpa using hxJ)
    simpa using congrArg Complex.re hz

end Schiffer.Wave
