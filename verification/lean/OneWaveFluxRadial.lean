import OneWaveFlux
import Mathlib.LinearAlgebra.Complex.FiniteDimensional

/-! # The annular reference field and radial outer-wall extension -/

noncomputable section
open Complex Set MeasureTheory InnerProductSpace Filter Metric
open scoped ComplexConjugate Topology
open private Schiffer.Rellich.radial_test_laplacian from FiniteRellichMoments
namespace OneWave.Flux

/-- The radial amplitude multiplying the complex coordinate. -/
def radialMode (χ : ℝ → ℝ) (z : ℂ) := χ ‖z‖ • z

/-- Radial part of the Helmholtz operator on fields χ(|z|) z in the plane. -/
def radialOp (k : ℝ) (χ : ℝ → ℝ) (r : ℝ) := deriv (deriv χ) r + 3/r*deriv χ r + k^2*χ r

theorem radialMode_regular {χ : ℝ → ℝ} (hc : ContDiff ℝ 2 χ) {z : ℂ} (hz : z ≠ 0) :
    ContDiffAt ℝ 2 (radialMode χ) z := (hc.contDiffAt.comp z (contDiffAt_norm ℝ hz)).smul contDiffAt_id

private theorem laplacian_linear (l : ℂ →L[ℝ] ℝ) (z : ℂ) : laplacian l z = 0 := by
  have he : fderiv ℝ (l : ℂ → ℝ) = fun _ => l := funext fun x => l.fderiv
  simp [he,laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,iteratedFDeriv_two_apply]

theorem radialMode_operator {χ : ℝ → ℝ} (hc : ContDiff ℝ 2 χ) (k : ℝ) {z : ℂ} (hz : z ≠ 0) :
    laplacian (radialMode χ) z + k^2 • radialMode χ z = radialOp k χ ‖z‖ • z := by
  have he (l : ℂ →L[ℝ] ℝ) : l (laplacian (radialMode χ) z) =
      (deriv (deriv χ) ‖z‖ + 3/‖z‖*deriv χ ‖z‖) * l z := by
    have hh := (radialMode_regular hc hz).laplacian_CLM_comp_left (l := l)
    have hr := Schiffer.Rellich.radial_test_laplacian (l : ℂ → ℝ) l.contDiff (l := 1)
      (fun x => by simp) hc hz
    have hfun : l ∘ radialMode χ = fun x => χ ‖x‖ * l x := by ext x; exact l.map_smul (χ ‖x‖) x
    rw [hfun] at hh
    norm_num [laplacian_linear,Complex.finrank_real_complex] at hr
    simpa using hh.symm.trans hr
  apply Complex.ext
  · have hr := he Complex.reCLM
    change (laplacian (radialMode χ) z).re = _ at hr
    simp only [radialOp,radialMode,Complex.add_re,Complex.smul_re,smul_eq_mul]
    rw [hr]; simp; ring
  · have hr := he Complex.imCLM
    change (laplacian (radialMode χ) z).im = _ at hr
    simp only [radialOp,radialMode,Complex.add_im,Complex.smul_im,smul_eq_mul]
    rw [hr]; simp; ring

theorem radial_phase {χ : ℝ → ℝ} (hc : ContDiff ℝ 2 χ) (k : ℝ) (z : ℂ) :
    (conj (radialMode χ z)*(laplacian (radialMode χ) z + k^2 • radialMode χ z)).im = 0 := by
  by_cases hz : z = 0
  · simp [radialMode,hz]
  rw [radialMode_operator hc _ hz]
  simp only [radialMode,Complex.mul_im,Complex.conj_re,Complex.conj_im,Complex.smul_re,Complex.smul_im,smul_eq_mul]
  ring

def annulus (a b : ℝ) : Set ℂ := (fun z : ℂ => ‖z‖) ⁻¹' Ioo a b

theorem annulus_integral (μ : Measure ℂ) [μ.IsAddHaarMeasure] {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (F : ℝ → ℝ) :
    (∫ z in annulus a b, F ‖z‖ ∂μ) = 2 * μ.real (ball (0:ℂ) 1) * ∫ r in a..b, r*F r := by
  have hme : MeasurableSet (annulus a b) := measurable_norm measurableSet_Ioo
  rw [← integral_indicator hme]
  let G := (Ioo a b).indicator F
  change (∫ z, G ‖z‖ ∂μ) = _
  rw [integral_fun_norm_addHaar μ G,Complex.finrank_real_complex]
  norm_num only [Nat.reduceSub,pow_one,nsmul_eq_mul,Nat.cast_ofNat,smul_eq_mul]
  have he (r : ℝ) : r*G r = (Ioo a b).indicator (fun t => t*F t) r := by
    by_cases hr : r ∈ Ioo a b <;> simp [G,hr]
  simp_rw [he]
  rw [integral_indicator measurableSet_Ioo,Measure.restrict_restrict measurableSet_Ioo,
    inter_eq_left.mpr (show Ioo a b ⊆ Ioi (0:ℝ) from fun x hx => ha.trans_lt hx.1),← integral_Ioc_eq_integral_Ioo,
    ← intervalIntegral.integral_of_le hab]
  ring

private theorem radial_wronskian {A χ : ℝ → ℝ} {a b k : ℝ} (ha : 0 < a) (hab : a < b)
    (hA : ∀ r ∈ Icc a b, ContDiffAt ℝ 2 A r) (hc : ContDiff ℝ 2 χ)
    (hode : ∀ r ∈ Ioo a b, radialOp k A r = 0)
    (hAa : A a = 0) (hAb : A b = 0) (hca : χ a = 0) (hcb : χ b = 1) :
    (∫ r in a..b, r^3*A r*radialOp k χ r) = -b^3*deriv A b := by
  let W := fun r => r^3*(A r*deriv χ r - deriv A r*χ r)
  let T := fun r => r^3*A r*radialOp k χ r
  have dh {r : ℝ} (h : ContDiffAt ℝ 2 A r) : ContDiffAt ℝ 1 (deriv A) r :=
    (h.fderiv_right (by decide : (1:WithTop ℕ∞)+1≤2)).clm_apply contDiffAt_const
  have dχ : ContDiff ℝ 1 (deriv χ) := (contDiff_succ_iff_deriv.mp hc).2.2
  have cont (r : ℝ) (hr : r ∈ Icc a b) : ContinuousAt W r := by
    dsimp [W]
    exact (continuousAt_id.pow 3).mul (((hA r hr).continuousAt.mul dχ.continuous.continuousAt).sub
      ((dh (hA r hr)).continuousAt.mul hc.continuous.continuousAt))
  have diff (r : ℝ) (hr : r ∈ Ioo a b) : HasDerivAt W (T r) r := by
    have h := hA r ⟨hr.1.le,hr.2.le⟩
    have e := hode r hr
    have nr : r ≠ 0 := (ha.trans hr.1).ne'
    have de := ((hasDerivAt_id' r).pow 3).mul
      ((((h.differentiableAt (by decide)).hasDerivAt.mul (dχ.differentiable le_rfl _).hasDerivAt).sub
       (((dh h).differentiableAt le_rfl).hasDerivAt.mul (hc.differentiable (by decide) _).hasDerivAt)))
    convert de using 1
    dsimp [T,radialOp] at *
    field_simp [nr] at e ⊢
    linear_combination χ r * e
  have int : IntervalIntegrable T volume a b := by
    apply ContinuousOn.intervalIntegrable
    rw [uIcc_of_le hab.le]
    intro r hr
    have nr : r ≠ 0 := (ha.trans_le hr.1).ne'
    have h2 : ContinuousAt (deriv (deriv χ)) r := ((dχ.continuous_deriv le_rfl).continuousAt)
    exact ((((continuousAt_id.pow 3).mul (hA r hr).continuousAt).mul
      ((h2.add ((continuousAt_const.div continuousAt_id nr).mul dχ.continuous.continuousAt)).add
        (continuousAt_const.mul hc.continuous.continuousAt))).continuousWithinAt)
  have H := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hab.le
    (fun r hr => (cont r hr).continuousWithinAt) diff int
  simpa [W,T,hAa,hAb,hca,hcb] using H

/-- The reference value is the outer normal derivative times a nonzero
geometric constant. The profile is A(r) z, so in the manuscript A(r)=Z(r)/r. -/
theorem reference_value (μ : Measure ℂ) [μ.IsAddHaarMeasure] {A χ : ℝ → ℝ} {a b k : ℝ}
    (ha : 0 < a) (hab : a < b) (hA : ∀ r ∈ Icc a b, ContDiffAt ℝ 2 A r) (hc : ContDiff ℝ 2 χ)
    (hode : ∀ r ∈ Ioo a b, radialOp k A r = 0) (hAa : A a=0) (hAb : A b=0)
    (hca : χ a=0) (hcb : χ b=1) :
    (∫ z in annulus a b, (conj (radialMode A z)*(laplacian (radialMode χ) z + k^2 • radialMode χ z)).re ∂μ) =
      -(2*μ.real (ball (0:ℂ) 1)*b^3*deriv A b) := by
  have he (z : ℂ) (hz : z ∈ annulus a b) :
    (conj (radialMode A z)*(laplacian (radialMode χ) z + k^2 • radialMode χ z)).re =
      ‖z‖^2 * A ‖z‖ * radialOp k χ ‖z‖ := by
    have hp : a < ‖z‖ := hz.1
    rw [radialMode_operator hc k (norm_pos_iff.mp (ha.trans hp))]
    simp only [radialMode,Complex.mul_re,Complex.conj_re,Complex.conj_im,Complex.smul_re,Complex.smul_im,smul_eq_mul,
      Complex.sq_norm,Complex.normSq_apply]
    ring
  rw [setIntegral_congr_fun (show MeasurableSet (annulus a b) from measurable_norm measurableSet_Ioo) he,
    annulus_integral μ ha.le hab.le (fun r => r^2*A r*radialOp k χ r)]
  simp_rw [show ∀ r : ℝ, r*(r^2*A r*radialOp k χ r) = r^3*A r*radialOp k χ r by intro r; ring]
  rw [radial_wronskian ha hab hA hc hode hAa hAb hca hcb]
  ring

end OneWave.Flux
