import OneWaveHankelOutgoing
import OneWaveHankelRegular

/-! # Matching the regular series and the small sound-soft disk coefficient -/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

open RegularBessel DiskGeometry

theorem regular (n : ℕ) {r : ℝ} (hr : 0 < r) : (realH n r).re = J n r :=
  real_eq_J outgoing (fun _ h => consecutive_flux 0 h) zero_near_limit one_near_limit n hr

def amplitude (t : ℝ) := -Jc 0 t / realH 0 t

theorem amplitude_expansion : ScalarExpansion amplitude := by
  obtain ⟨B,hB,h⟩ := logarithm
  refine scalarExpansion_of_log (J:=fun t => Jc 0 t) (H:=realH 0)
    (A:=1) (by norm_num) hB (τ:=1) zero_lt_one ?_ (fun t ht ht' => h t ht ht'.le)
  intro t ht ht'
  have he : ‖(t:ℂ)‖ = t := by rw [norm_real,Real.norm_of_nonneg ht.le]
  simpa only [he,one_mul] using Jc_zero_remainder (he.trans_le ht'.le)

theorem seed : ∃ c > 0, ∃ τ > 0, ∀ t : ℝ, 0 < t → t < τ →
    0 ≤ -(realH 0 t).im ∧ -(realH 0 t).im ≤ -(realH 1 t).im ∧ c/t ≤ -(realH 1 t).im := by
  obtain ⟨B,_,hB⟩ := logarithm
  have hc : (0:ℝ) < 1/π := by positivity
  have h₀ : Tendsto (fun t : ℝ => t*(realH 0 t).im) (𝓝[>] 0) (𝓝 0) := by
    simpa [Function.comp_def,realH,H] using (continuous_im.tendsto _).comp zero_near_limit
  have h₁ := order_one_limit.eventually_lt_const (show -2/π < -(1/π) by
    field_simp; norm_num)
  have h₂ := h₀.eventually_const_lt (show -(1/π) < 0 by linarith)
  obtain ⟨δ,hδ,lim⟩ := Metric.mem_nhdsWithin_iff.mp (h₁.and h₂)
  refine ⟨1/π,hc,min (min 1 δ) (exp (-(π*B/2))),
    lt_min (lt_min zero_lt_one hδ) (exp_pos _),fun t ht h => ?_⟩
  obtain ⟨h',hlog⟩ := lt_min_iff.mp h
  obtain ⟨h₃,h₄⟩ := lt_min_iff.mp h'
  have hne : t ∈ ball (0:ℝ) δ := by rwa [mem_ball,dist_zero_right,Real.norm_of_nonneg ht.le]
  obtain ⟨hu,hv⟩ : t * (realH 1 t).im < -(1/π) ∧ -(1/π) < t * (realH 0 t).im := lim ⟨hne,ht⟩
  refine ⟨?_,neg_le_neg ((mul_le_mul_iff_right₀ ht).mp (hu.trans hv).le),?_⟩
  · have hL := Real.log_lt_log ht hlog
    rw [Real.log_exp] at hL
    have hq : B ≤ 2/π*log (1/t) := by
      rw [one_div,Real.log_inv,div_mul_eq_mul_div,le_div_iff₀ pi_pos]
      linarith
    have he := (le_abs_self _).trans ((abs_im_le_norm _).trans (hB t ht h₃.le))
    rw [sub_im,im_mul_ofReal,neg_im,I_im] at he
    change 0 ≤ -(zeroMode t).im
    linarith
  · rw [div_le_iff₀ ht]
    linarith

end OneWave.Hankel
