import WaveForwardGreen
import Mathlib.Analysis.SpecialFunctions.Pow.Continuity

/-! # Scaled annular Green flux and its outgoing normalization -/

open Set Filter Topology Metric MeasureTheory InnerProductSpace
open scoped RealInnerProductSpace ComplexConjugate
noncomputable section

namespace Schiffer.Forward

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

def shell (E : Type*) [NormedAddCommGroup E] : Set E := {x | ‖x‖ ∈ Icc 1 2}

theorem shell_compact : IsCompact (shell E) :=
  (isCompact_closedBall (0:E) 2).of_isClosed_subset
    (isClosed_Icc.preimage continuous_norm) (fun _ hx ↦ mem_closedBall_zero_iff.mpr hx.2)

abbrev order (E : Type*) [NormedAddCommGroup E] [NormedSpace ℝ E] := ((Module.finrank ℝ E:ℝ)-1)/2

def density (x : E) := 2*bump (‖x‖^2)*‖x‖/(Wave.spreading x)^2

omit [FiniteDimensional ℝ E] in
theorem spreading_pos {x : E} (hx : x ∈ shell E) : 0<Wave.spreading x :=
  Real.rpow_pos_of_pos (zero_lt_one.trans_le hx.1) _

omit [FiniteDimensional ℝ E] in
theorem density_continuous : ContinuousOn (density (E:=E)) (shell E) := by
  unfold density Wave.spreading
  apply ContinuousOn.div
  · exact ((continuous_const.mul (bump_continuous.comp (continuous_norm.pow 2))).mul continuous_norm).continuousOn
  · apply ContinuousOn.pow
    exact fun x hx ↦ (continuous_norm.continuousAt.rpow_const (Or.inl (zero_lt_one.trans_le hx.1).ne')).continuousWithinAt
  · exact fun x hx ↦ pow_ne_zero _ (spreading_pos hx).ne'

omit [FiniteDimensional ℝ E] in
theorem density_nonneg (x : E) : 0≤density x := div_nonneg
  (mul_nonneg (mul_nonneg (by norm_num) (bump_nonneg _)) (norm_nonneg _)) (sq_nonneg _)

omit [FiniteDimensional ℝ E] in
theorem density_pos {x : E} (hx : 1<‖x‖) (hy : ‖x‖<2) : 0<density x := by
  apply div_pos _ (sq_pos_of_pos (spreading_pos (show x ∈ shell E from ⟨hx.le,hy.le⟩)))
  exact mul_pos (mul_pos (by norm_num) (bump_pos (by nlinarith) (by nlinarith [norm_nonneg x]))) (zero_lt_one.trans hx)

def amplitude (f : E → ℂ) (r : ℝ) (x : E) := Wave.spreading (r • x) • f (r • x)

def velocity (f : E → ℂ) (r : ℝ) (x : E) :=
  Wave.spreading (r • x) • fderiv ℝ f (r • x) (Wave.direction (r • x))

omit [FiniteDimensional ℝ E] in
theorem direction_scale {r : ℝ} (hr : 0<r) (x : E) : Wave.direction (r • x)=Wave.direction x := by
  simp [Wave.direction,norm_smul,Real.norm_of_nonneg hr.le,smul_smul,hr.ne',mul_comm]

omit [FiniteDimensional ℝ E] in
theorem spreading_scale {r : ℝ} (hr : 0<r) (x : E) :
    Wave.spreading (r • x)=r^(order E)*Wave.spreading x := by
  simp [Wave.spreading,order,norm_smul,Real.norm_of_nonneg hr.le,Real.mul_rpow hr.le (norm_nonneg x)]

open Schiffer.WeakEnergy

variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

/-- The compactly supported cross test sees only a closed annulus on
which both fields are classical. -/
theorem scaled_green {k : ℝ} {U : Set E} {f : E → ℂ}
    (hu : Field k U (fun x ↦ (f x).re)) (hv : Field k U (fun x ↦ (f x).im))
    (hf : DifferentiableOn ℝ f U) {r : ℝ} (hr : 0<r) (hS : MapsTo (r • ·) (shell E) U) :
    (∫ x in shell E, density x*(conj (amplitude f r x)*velocity f r x).im ∂μ)=0 := by
  let d := order E
  let a (x : E) := (f (r • x)).re
  let b (x : E) := (f (r • x)).im
  let U' := (fun x : E ↦ r • x) ⁻¹' U
  have ha : Field (k*r) U' a := hu.scale r hr
  have hb : Field (k*r) U' b := hv.scale r hr
  let raw (x : E) := 2*bump (‖x‖^2)*(a x*⟪x,grad b x⟫_ℝ-b x*⟪x,grad a x⟫_ℝ)
  have g : (∫ x, raw x ∂μ)=0 := green μ ha hb
  have S := (shell_compact (E:=E)).isClosed.measurableSet
  have sub : ∀ x ∉ shell E, raw x=0 := by
    intro x hx
    have hn : ‖x‖<1 ∨ 2<‖x‖ := by
      by_contra! h
      exact hx h
    have h : bump (‖x‖^2)=0 := bump_eq_zero (hn.imp (fun _ ↦ by nlinarith [norm_nonneg x]) (fun _ ↦ by nlinarith))
    simp [raw,h]
  have gs : (∫ x in shell E, raw x ∂μ)=0 := by
    rw [←g,←integral_indicator S]
    exact integral_congr_ae (ae_of_all _ fun x ↦ by by_cases hx : x ∈ shell E <;> simp [hx,sub])
  have gc := congrArg (fun z : ℝ ↦ (r^d)^2/r*z) gs
  dsimp only at gc
  rw [←integral_const_mul,mul_zero] at gc
  refine Eq.trans (integral_congr_ae ?_) gc
  filter_upwards [ae_restrict_of_ae (μ:=μ) (s:=shell E) (ae_grad_eq μ ha.isOpen ha.continuous (ha.regular.of_le (by decide))),
    ae_restrict_of_ae (μ:=μ) (s:=shell E) (ae_grad_eq μ hb.isOpen hb.continuous (hb.regular.of_le (by decide))),
    ae_restrict_mem (μ:=μ) S] with x ga gb hx
  have hx' : r • x ∈ U := hS hx
  have hdiff := (hf _ hx').differentiableAt (hu.isOpen.mem_nhds hx')
  let v := fderiv ℝ f (r • x) (Wave.direction x)
  have scal : fderiv ℝ f (r • x) x = ‖x‖ • v := by
    simp [v,Wave.direction,(zero_lt_one.trans_le hx.1).ne']
  have proj (L : ℂ →L[ℝ] ℝ) : fderiv ℝ (fun y ↦ L (f (r • y))) x x = r*(‖x‖ * L v) := by
    change fderiv ℝ (fun y ↦ (L ∘ f) (r • y)) x x = _
    rw [fderiv_comp_smul]
    change r * fderiv ℝ (L ∘ f) (r • x) x = _
    rw [fderiv_comp _ L.differentiableAt hdiff,L.fderiv,ContinuousLinearMap.comp_apply,scal,map_smul,smul_eq_mul]
  have hs : Wave.spreading x≠0 := (spreading_pos hx).ne'
  unfold raw
  have hdual (T : E →L[ℝ] ℝ) : ⟪x,(toDual ℝ E).symm T⟫_ℝ = T x := (real_inner_comm ..).trans toDual_symm_apply
  rw [ga hx',gb hx',hdual,hdual]
  rw [show fderiv ℝ a x x = _ from proj Complex.reCLM,show fderiv ℝ b x x = _ from proj Complex.imCLM]
  simp only [density,amplitude,velocity,direction_scale hr,spreading_scale hr,Complex.mul_im,
    Complex.conj_re,Complex.conj_im,Complex.smul_re,Complex.smul_im,smul_eq_mul,
    Complex.reCLM_apply,Complex.imCLM_apply,a,b,d,v]
  field_simp
  ring

end Schiffer.Forward
