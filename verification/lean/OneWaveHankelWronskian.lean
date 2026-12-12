import OneWaveHankelNear
import Mathlib.Analysis.Calculus.Deriv.Star

/-! # A conserved radial flux and its value from the outgoing amplitude -/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

open scoped ComplexConjugate
open DiskGeometry

def flux (r : ℝ) := r * (zeroMode r * conj (oneMode r)).im

theorem flux_deriv {r : ℝ} (hr : 0 < r) : HasDerivAt flux 0 r := by
  have h₀ := (zero_deriv (z:=(r:ℂ)) hr).comp_ofReal
  have h₁ := (one_deriv (z:=(r:ℂ)) hr).comp_ofReal.star
  have h := imCLM.hasFDerivAt.comp_hasDerivAt r (h₀.mul h₁)
  convert (hasDerivAt_id' r).mul h using 1
  change (0:ℝ) = 1 * (zeroMode r * conj (oneMode r)).im +
    r * (-oneMode r * conj (oneMode r) + zeroMode r * conj (zeroMode r - oneMode r / r)).im
  rw [neg_mul,mul_conj,map_sub,map_div₀,conj_ofReal,mul_sub,mul_conj,← mul_div_assoc,
    add_im,neg_im,ofReal_im,sub_im,ofReal_im,div_ofReal_im]
  field_simp
  ring

theorem flux_limit : Tendsto flux atTop (𝓝 (2/π)) := by
  have ht := (dephase zero_outgoing).mul (dephase one_outgoing).star
  change Tendsto (fun r : ℝ => (sqrt r:ℂ)*zeroMode r/cis r *
    conj ((sqrt r:ℂ)*oneMode r/cis r)) atTop (𝓝 (κ * conj (-I * κ))) at ht
  have h := (continuous_im.tendsto _).comp ht
  have e : (κ * conj (-I * κ)).im = 2/π := by
    rw [map_mul,map_neg,conj_I,neg_neg,mul_left_comm,mul_conj,normSq_eq_norm_sq,κ_norm]
    simp
  rw [e] at h
  apply h.congr'
  filter_upwards [eventually_ge_atTop (0:ℝ)] with r hr
  simp only [Function.comp_apply,map_div₀,map_mul,conj_ofReal,div_mul_div_comm,mul_conj,
    normSq_eq_norm_sq,cis_norm,one_pow,ofReal_one,div_one]
  rw [mul_mul_mul_comm,← ofReal_mul,← sq,sq_sqrt hr]
  simp [flux]

theorem wronskian {r : ℝ} (hr : 0 < r) :
    r * (zeroMode r * conj (oneMode r)).im = 2/π := by
  have he : ∀ᶠ t in atTop, flux r = flux t := by
    filter_upwards [eventually_gt_atTop (0:ℝ)] with t ht
    exact isOpen_Ioi.is_const_of_deriv_eq_zero isPreconnected_Ioi
      (fun u hu => (flux_deriv hu).differentiableAt.differentiableWithinAt)
      (fun u hu => (flux_deriv hu).deriv) hr ht
  exact tendsto_nhds_unique (tendsto_const_nhds.congr' he) flux_limit

end OneWave.Hankel
