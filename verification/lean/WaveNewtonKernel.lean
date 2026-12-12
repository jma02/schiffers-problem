import Mathlib.Analysis.InnerProductSpace.Laplacian
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.Calculus.Deriv.ZPow
import Mathlib.Analysis.SpecialFunctions.JapaneseBracket
import Mathlib.MeasureTheory.Measure.Haar.NormedSpace
import Mathlib.MeasureTheory.Group.Integral
import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap

/-! # Concentration of Laplacians of regularized Newtonian kernels -/

open Set Filter Topology Metric MeasureTheory InnerProductSpace
open scoped RealInnerProductSpace
noncomputable section

namespace Schiffer.Newton

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

def kernel (m : ℕ) (s : ℝ) (x z : E) : ℝ := ((s^2+‖z-x‖^2)^m)⁻¹

theorem kernel_smooth (m : ℕ) {s : ℝ} (hs : 0<s) (x : E) : ContDiff ℝ 2 (kernel m s x) :=
  (((contDiff_const.add ((contDiff_norm_sq ℝ).comp (contDiff_id.sub contDiff_const))).pow m).inv
    (fun z ↦ pow_ne_zero m (add_pos_of_pos_of_nonneg (sq_pos_of_pos hs) (sq_nonneg ‖z-x‖)).ne'))

private theorem inverse_pow (m : ℕ) (t : ℝ) (ht : 0<t) :
    HasDerivAt (fun s : ℝ ↦ (s^m)⁻¹) (-(m:ℝ)*(t^(m+1))⁻¹) t := by
  simpa only [show -(m:ℤ)-1= -((m+1:ℕ):ℤ) by omega,zpow_neg,zpow_natCast,Int.cast_neg,Int.cast_natCast]
    using hasDerivAt_zpow (-(m:ℤ)) t (Or.inl ht.ne')

theorem kernel_first (m : ℕ) {s : ℝ} (hs : 0<s) (x z e : E) :
    fderiv ℝ (kernel m s x) z e = -2*(m:ℝ)*kernel (m+1) s x z * ⟪z-x,e⟫_ℝ := by
  let t := s^2+‖z-x‖^2
  have ht : 0<t := add_pos_of_pos_of_nonneg (sq_pos_of_pos hs) (sq_nonneg _)
  have hd := ((hasFDerivAt_id (𝕜:=ℝ) z).sub_const x).norm_sq.const_add (s^2)
  have hk := (inverse_pow m t ht).comp_hasFDerivAt z hd
  rw [show fderiv ℝ (kernel m s x) z=_ from hk.fderiv]
  simp [kernel,t,inner_sub_left]
  ring

private theorem kernel_second (m : ℕ) {s : ℝ} (hs : 0<s) (x z e : E) :
    iteratedFDeriv ℝ 2 (kernel m s x) z ![e,e] =
      (4*m*(m+1)*kernel (m+2) s x z)*⟪z-x,e⟫_ℝ^2 -
        (2*m*kernel (m+1) s x z)*‖e‖^2 := by
  have h := ((kernel_smooth m hs x).contDiffAt (x:=z)).fderiv_right (by decide : (1:WithTop ℕ∞)+1≤2)
  have he : iteratedFDeriv ℝ 2 (kernel m s x) z ![e,e] =
      fderiv ℝ (fun y ↦ fderiv ℝ (kernel m s x) y e) z e := by
    rw [iteratedFDeriv_two_apply,fderiv_clm_apply (h.differentiableAt le_rfl) (differentiableAt_const _)]
    simp
  let c : ℝ := -2*(m:ℝ)
  let L := innerSL ℝ e
  have hl : HasFDerivAt (fun y : E ↦ ⟪y-x,e⟫_ℝ) L z := by
    convert L.hasFDerivAt.comp z ((hasFDerivAt_id (𝕜:=ℝ) z).sub_const x) using 1
    · ext y; exact real_inner_comm ..
  have H := ((((kernel_smooth (m+1) hs x).differentiable (by decide) z).hasFDerivAt.const_mul c).mul hl)
  simp_rw [he,kernel_first m hs x]
  rw [show fderiv ℝ (fun y ↦ -2*(m:ℝ)*kernel (m+1) s x y * ⟪y-x,e⟫_ℝ) z = _ from H.fderiv]
  simp only [ContinuousLinearMap.add_apply,ContinuousLinearMap.smul_apply,smul_eq_mul,kernel_first (m+1) hs x,
    L,innerSL_apply,real_inner_self_eq_norm_sq,c,Nat.cast_add,Nat.cast_one]
  ring

variable [FiniteDimensional ℝ E]

theorem kernel_laplacian {m : ℕ} (hd : Module.finrank ℝ E=2*m+2) {s : ℝ} (hs : 0<s) (x z : E) :
    laplacian (kernel m s x) z= -2*(m:ℝ)*(2*m+2)*s^2 / (s^2+‖z-x‖^2)^(m+2) := by
  let b := stdOrthonormalBasis ℝ E
  rw [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis]
  change (∑ i, iteratedFDeriv ℝ 2 (kernel m s x) z ![b i,b i]) = _
  simp_rw [kernel_second m hs, b.norm_eq_one,one_pow,mul_one]
  rw [Finset.sum_sub_distrib,← Finset.mul_sum,b.sum_sq_inner_left]
  simp only [Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul,hd,Nat.cast_add,Nat.cast_mul,Nat.cast_ofNat]
  have ht : s^2+‖z-x‖^2≠0 := (add_pos_of_pos_of_nonneg (sq_pos_of_pos hs) (sq_nonneg _)).ne'
  simp only [kernel,pow_add,pow_one]
  field_simp
  ring


variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

private def weight (m : ℕ) (w : E) : ℝ := ((1+‖w‖^2)^(m+2))⁻¹

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
private theorem weight_pos (m : ℕ) (w : E) : 0<weight m w := by dsimp [weight]; positivity

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
private theorem weight_continuous (m : ℕ) : Continuous (weight m (E:=E)) := by
  unfold weight
  exact ((continuous_const.add (continuous_norm.pow 2)).pow (m+2)).inv₀ (fun _ ↦ by positivity)

private theorem weight_integrable {m : ℕ} (hd : Module.finrank ℝ E=2*m+2) :
    Integrable (weight m) μ := by
  have dim : (Module.finrank ℝ E:ℝ) < 2*((m+2:ℕ):ℝ) := by rw [hd]; push_cast; linarith
  have h := integrable_rpow_neg_one_add_norm_sq (μ:=μ) dim
  have expn : -(2*((m+2:ℕ):ℝ))/2= -((m+2:ℕ):ℝ) := by ring
  exact h.congr (ae_of_all _ fun w ↦ by
    change (1+‖w‖^2)^(-(2*((m+2:ℕ):ℝ))/2) = _
    rw [expn,Real.rpow_neg (by positivity),Real.rpow_natCast]; rfl)

private theorem integral_scale {m : ℕ} (hd : Module.finrank ℝ E=2*m+2) {s : ℝ} (hs : 0<s)
    (x : E) (U : E → ℂ) :
    (∫ z, laplacian (kernel m s x) z • U z ∂μ) =
      (-2*(m:ℝ)*(2*m+2)) • ∫ w, weight m w • U (x+s • w) ∂μ := by
  let H (z : E) := laplacian (kernel m s x) z • U z
  have ch := μ.integral_comp_smul_of_nonneg (fun y ↦ H (x+y)) s (hR:=hs.le)
  rw [integral_add_left_eq_self (μ:=μ) H x] at ch
  have scaled (w : E) : s^(Module.finrank ℝ E) * laplacian (kernel m s x) (x+s • w) =
      (-2*(m:ℝ)*(2*m+2))*weight m w := by
    rw [kernel_laplacian hd hs,add_sub_cancel_left,norm_smul,Real.norm_of_nonneg hs.le,
      show s^2+(s*‖w‖)^2=s^2*(1+‖w‖^2) by ring,mul_pow,hd,
      show (s^2)^(m+2)=s^(2*m+2)*s^2 by rw [←pow_mul,←pow_add]; congr 1]
    unfold weight
    field_simp
  have norm : ((s^(Module.finrank ℝ E)) • ∫ w, H (x+s • w) ∂μ) = ∫ z, H z ∂μ := by
    rw [ch,smul_smul,mul_inv_cancel₀ (pow_ne_zero _ hs.ne'),one_smul]
  rw [←norm,←integral_smul,←integral_smul]
  exact integral_congr_ae (ae_of_all _ fun w ↦ by
    dsimp only [H]
    rw [smul_smul,smul_smul,scaled])

/-- In every even dimension at least four, the regularized Laplacians
concentrate at the center with a strictly nonzero, Haar-dependent mass. -/
theorem concentration {m : ℕ} (hm : 0<m) (hd : Module.finrank ℝ E=2*m+2) :
    ∃ C : ℝ, C≠0 ∧ ∀ U : E → ℂ, Continuous U → HasCompactSupport U → ∀ x : E,
      Tendsto (fun s : ℝ ↦ ∫ z, laplacian (kernel m s x) z • U z ∂μ)
        (𝓝[>] 0) (𝓝 (C • U x)) := by
  let a : ℝ := -2*(m:ℝ)*(2*m+2)
  have hw := weight_integrable μ hd
  have mass : 0 < ∫ w : E, weight m w ∂μ :=
    integral_pos_of_integrable_nonneg_nonzero (weight_continuous m) hw (fun _ ↦ (weight_pos ..).le)
      ((weight_pos m (0:E)).ne')
  have ha : a≠0 := by
    have hm' : (0:ℝ)<(m:ℝ) := by exact_mod_cast hm
    exact mul_ne_zero (mul_ne_zero (by norm_num) hm'.ne') (by positivity)
  refine ⟨a*(∫ w : E, weight m w ∂μ),mul_ne_zero ha mass.ne',fun U hu hc x ↦ ?_⟩
  obtain ⟨B,hB⟩ := hc.exists_bound_of_continuous hu
  have hlim : Tendsto (fun s : ℝ ↦ ∫ w, weight m w • U (x+s • w) ∂μ) (𝓝[>] 0)
      (𝓝 (∫ w, weight m w • U x ∂μ)) := by
    apply tendsto_integral_filter_of_dominated_convergence (fun w : E ↦ weight m w*B)
    · exact Eventually.of_forall fun s ↦ ((weight_continuous m).smul (hu.comp (by fun_prop))).aestronglyMeasurable
    · apply Eventually.of_forall
      intro s
      filter_upwards with w
      rw [norm_smul,Real.norm_of_nonneg (weight_pos m w).le]
      exact mul_le_mul_of_nonneg_left (hB _) (weight_pos m w).le
    · exact hw.mul_const B
    · apply ae_of_all
      intro w
      have h : Tendsto (fun s : ℝ ↦ x+s • w) (𝓝[>] 0) (𝓝 x) := by
        simpa using ((show Continuous (fun s : ℝ ↦ x+s • w) by fun_prop).tendsto (0:ℝ)).mono_left
          (nhdsWithin_le_nhds (s:=Ioi (0:ℝ)))
      exact ((hu.tendsto x).comp h).const_smul _
  rw [integral_smul_const] at hlim
  rw [mul_smul]
  apply (hlim.const_smul a).congr'
  filter_upwards [self_mem_nhdsWithin] with s hs using (integral_scale μ hd hs x U).symm

end Schiffer.Newton
