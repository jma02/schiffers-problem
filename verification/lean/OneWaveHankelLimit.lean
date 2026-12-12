import OneWaveHankelUniform
import OneWaveModes

/-!
# The normalized high orders converge uniformly down to zero

The spatial derivative of Dₙ₊₂ on (0,R] is bounded by RK/(2(n+1)).
Integration starting at the common limit at zero gives a uniform
nonzero limit as n grows, with no comparison formula for Hankel functions.
-/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

theorem order_estimate {R K : ℝ} (hR : 0 < R) (hk : 1 ≤ K)
    (hK : ∀ n (t : ℝ), 0 < t → t ≤ R → ‖D (n+1) t‖ ≤ K) (n : ℕ) (t : ℝ)
    (ht : 0 < t) (hrt : t ≤ R) :
    ‖D (n+2) t - lead‖ ≤ (R^2*K/2)*(1/((n:ℝ)+1)) := by
  let C := R/(2*((n:ℝ)+1))*K
  have hk₀ := zero_le_one.trans hk
  have hC : 0 ≤ C := by dsimp [C]; positivity
  let f := fun u : ℝ => D (n+2) u
  have hf (u : ℝ) (hu : 0 < u) :
      HasDerivAt f ((u:ℂ)/(2*((n:ℂ)+1))*D (n+1) u) u :=
    (D_deriv n (z:=(u:ℂ)) hu).comp_ofReal
  have hb (u : ℝ) (hu : u ∈ Ioc (0:ℝ) R) : ‖deriv f u‖ ≤ C := by
    have hn₁ : ‖(n:ℂ)+1‖ = (n:ℝ)+1 := by
      rw [←ofReal_natCast,←ofReal_one,←ofReal_add,norm_real,Real.norm_of_nonneg (by positivity)]
    rw [(hf u hu.1).deriv,norm_mul,norm_div,norm_mul,Complex.norm_ofNat,norm_real,
      Real.norm_of_nonneg hu.1.le,hn₁]
    exact mul_le_mul (div_le_div_of_nonneg_right hu.2 (by positivity))
      (hK _ u hu.1 hu.2) (norm_nonneg _) (by positivity)
  have close (s : ℝ) (hs : 0 < s) (hs' : s < t) : ‖D (n+2) t - D (n+2) s‖ ≤ C*R := by
    have h := (convex_Ioc (0:ℝ) R).norm_image_sub_le_of_norm_deriv_le
      (fun u hu => (hf u hu.1).differentiableAt) hb ⟨hs,hs'.le.trans hrt⟩ ⟨ht,hrt⟩
    rw [Real.norm_of_nonneg (sub_nonneg.mpr hs'.le)] at h
    exact h.trans (mul_le_mul_of_nonneg_left ((sub_le_self _ hs.le).trans hrt) hC)
  rw [show R^2*K/2*(1/((n:ℝ)+1)) = C*R by dsimp [C]; field_simp]
  apply le_of_tendsto (tendsto_const_nhds.sub (D_origin (n+1))).norm
  filter_upwards [self_mem_nhdsWithin,mem_nhdsWithin_of_mem_nhds (gt_mem_nhds ht)] with s hs h
  exact close s hs h

theorem D_limit {t : ℝ} (ht : 0 < t) : Tendsto (fun n => D n t) atTop (𝓝 lead) := by
  obtain ⟨K,hk,hK⟩ := real_upper t
  apply (tendsto_add_atTop_iff_nat 2).mp
  apply tendsto_iff_norm_sub_tendsto_zero.mpr
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _)
    (Eventually.of_forall fun n => order_estimate ht hk hK n t ht le_rfl)
  simpa only [mul_zero] using tendsto_one_div_add_atTop_nhds_zero_nat.const_mul (t^2*K/2)

theorem normalized_limit {h t : ℝ} (hh : 0 < h) (ht : 0 < t) :
    Tendsto (OneWaveModes.normalizedRatio realH h t) atTop (𝓝 1) := by
  have hlim := (D_limit ht).div (D_limit hh) lead_ne
  rw [div_self lead_ne] at hlim
  apply hlim.congr'
  filter_upwards with n
  simp only [Pi.div_apply,D,OneWaveModes.normalizedRatio,realH,div_pow]
  field_simp [scale_ne,nonzero n hh,ofReal_ne_zero.mpr hh.ne']

/-- A bound for the inverse uniform in order and radius. The fixed finite
head is bounded at zero by its nonzero radial limit. -/
theorem real_inverse {R : ℝ} (hR : 0 < R) :
    ∃ K ≥ 1, ∀ n (t : ℝ), 0 < t → t ≤ R → ‖(D (n+1) t)⁻¹‖ ≤ K := by
  obtain ⟨K,hk,hK⟩ := real_upper R
  have hp := half_pos (norm_pos_iff.mpr lead_ne)
  have tail := (tendsto_one_div_add_atTop_nhds_zero_nat.const_mul (R^2*K/2))
  rw [mul_zero] at tail
  obtain ⟨N,hN⟩ := eventually_atTop.mp (tail.eventually_lt_const hp)
  choose C hC using fun n => bound_from_limit
    ((D_real_continuous (n+1)).inv₀ (fun _ h => D_ne _ h))
    ((D_origin n).inv₀ lead_ne) R
  obtain ⟨M,hM⟩ := ((finite_Iic N).image C).exists_le
  refine ⟨max 1 (max M (‖lead‖/2)⁻¹),le_max_left ..,fun n t ht hrt => ?_⟩
  apply le_trans _ (le_max_right ..)
  by_cases hn : n ≤ N
  · exact ((hC n t ht hrt).trans (hM _ (mem_image_of_mem C hn))).trans (le_max_left ..)
  cases n with
  | zero => omega
  | succ n =>
    apply le_trans _ (le_max_right ..)
    rw [norm_inv]
    apply inv_anti₀ hp
    have h := (order_estimate hR hk hK n t ht hrt).trans (hN n (by omega)).le
    have tri := norm_sub_norm_le lead (D (n+2) t)
    rw [norm_sub_rev] at tri
    linarith only [h,tri]

end OneWave.Hankel
