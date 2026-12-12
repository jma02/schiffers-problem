import OneWaveHankelOutgoing
import OneWaveReferenceZeros

/-!
# Simultaneous separation without an integral comparison theorem

For small a the quotient of orders k and k+2 is uniformly smaller,
after canceling the known factorials, than its value anywhere in [2,10].
The extra factor of the radius on D₀ absorbs its logarithmic divergence.
-/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

private theorem weighted_upper :
    ∃ K ≥ 1, ∀ n (t : ℝ), 0 < t → t ≤ 10 → t * ‖D n t‖ ≤ K := by
  have hc : ContinuousOn (fun t : ℝ => (t:ℂ)*D 0 t) (Ioi 0) :=
    continuous_ofReal.continuousOn.mul (D_real_continuous _)
  obtain ⟨C,hC⟩ := bound_from_limit hc (c:=0) (by simpa only [D_zero] using zero_near_limit) 10
  obtain ⟨K,_,hK⟩ := real_upper 10
  refine ⟨max 1 (max C (10*K)),le_max_left ..,fun n t ht hR => ?_⟩
  apply le_trans _ (le_max_right ..)
  cases n with
  | zero =>
    have he := hC t ht hR
    rw [norm_mul,norm_real,Real.norm_of_nonneg ht.le] at he
    exact he.trans (le_max_left ..)
  | succ n =>
    exact (mul_le_mul hR (hK n t ht hR) (norm_nonneg _) (by norm_num)).trans (le_max_right ..)

private theorem annulus_inverse :
    ∃ K ≥ 1, ∀ n (b : ℝ), b ∈ Icc (2:ℝ) 10 → ‖(D n b)⁻¹‖ ≤ K := by
  obtain ⟨C,hC⟩ := (isCompact_Icc (a:=(2:ℝ)) (b:=10)).exists_bound_of_continuousOn
    (((D_real_continuous 0).inv₀ (fun _ h => D_ne _ h)).mono
      (fun _ h => (show (0:ℝ) < 2 by norm_num).trans_le h.1))
  obtain ⟨K,hk,hK⟩ := real_inverse (by norm_num : (0:ℝ)<10)
  refine ⟨max K C,hk.trans (le_max_left ..),fun n b hb => ?_⟩
  cases n with
  | zero => exact (hC b hb).trans (le_max_right ..)
  | succ n => exact (hK n b (by linarith [hb.1]) hb.2).trans (le_max_left ..)

private def quotient (n : ℕ) (r : ℝ) := r^2 * ‖D n r‖ * ‖(D (n+2) r)⁻¹‖

private theorem quotient_eq (n : ℕ) {r : ℝ} (hr : 0 < r) :
    quotient n r = ‖scale (n+2)‖/‖scale n‖ / (‖H (n+2) r‖/‖H n r‖) := by
  simp only [quotient,D,norm_inv,norm_div,norm_mul,norm_pow,norm_real,
    Real.norm_of_nonneg hr.le,pow_add]
  field_simp [norm_pos_iff.mpr (scale_ne n),norm_pos_iff.mpr (scale_ne (n+2)),
    norm_pos_iff.mpr (nonzero n hr),norm_pos_iff.mpr (nonzero (n+2) hr)]

private theorem quotient_small :
    ∃ A > 0, ∀ a : ℝ, 0 < a → a ≤ 10 → ∀ n, quotient n a ≤ a*A := by
  obtain ⟨U,hu,hU⟩ := weighted_upper
  obtain ⟨V,hv,hV⟩ := real_inverse (show (0:ℝ)<10 by norm_num)
  refine ⟨U*V,mul_pos (zero_lt_one.trans_le hu) (zero_lt_one.trans_le hv),fun a ha h₁ n => ?_⟩
  have p := mul_le_mul (hU n a ha h₁) (hV (n+1) a ha h₁) (norm_nonneg _) (zero_le_one.trans hu)
  exact (show quotient n a = a * (a * ‖D n a‖ * ‖(D (n+2) a)⁻¹‖) by unfold quotient; ring).trans_le
    (mul_le_mul_of_nonneg_left p ha.le)

private theorem quotient_large :
    ∃ B > 0, ∀ b ∈ Icc (2:ℝ) 10, ∀ n, B ≤ quotient n b := by
  obtain ⟨U,hu,hU⟩ := real_upper 10
  obtain ⟨V,hv,hV⟩ := annulus_inverse
  have hp := mul_pos (zero_lt_one.trans_le hu) (zero_lt_one.trans_le hv)
  refine ⟨1/(U*V),one_div_pos.mpr hp,fun b hb n => ?_⟩
  have hb' : 0 < b := by linarith [hb.1]
  have p := mul_le_mul (hU (n+1) b hb' hb.2) (hV n b hb) (norm_nonneg _) (zero_le_one.trans hu)
  have he : quotient n b * (‖D (n+2) b‖ * ‖(D n b)⁻¹‖) = b^2 := by
    simp only [quotient,norm_inv]
    field_simp [norm_pos_iff.mpr (D_ne n hb'), norm_pos_iff.mpr (D_ne (n+2) hb')]
    exact div_self (mul_ne_zero (norm_ne_zero_iff.mpr (D_ne n hb')) (norm_ne_zero_iff.mpr (D_ne (n+2) hb')))
  rw [div_le_iff₀ hp]
  have hq : 0 ≤ quotient n b := by unfold quotient; positivity
  exact (show (1:ℝ) ≤ b^2 by nlinarith [hb.1]).trans (he.ge.trans (mul_le_mul_of_nonneg_left p hq))

theorem separation :
    ∀ᶠ a : ℝ in 𝓝[>] 0, ∀ b ∈ Icc (2:ℝ) 10, ∀ n : ℕ,
      ‖realH (n+2) a‖ / ‖realH n a‖ ≠ ‖realH (n+2) b‖ / ‖realH n b‖ := by
  obtain ⟨A,ha,hA⟩ := quotient_small
  obtain ⟨B,hb,hB⟩ := quotient_large
  filter_upwards [self_mem_nhdsWithin,mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (div_pos hb ha)),
    mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (show (0:ℝ)<10 by norm_num))] with a ha₀ ha₁ ha₂ b h n e
  have hl := (hA a ha₀ ha₂.le n).trans_lt (((lt_div_iff₀ ha).mp ha₁).trans_le (hB b h n))
  have hf : 0 < b := by linarith [h.1]
  unfold realH at e
  rw [quotient_eq n ha₀,quotient_eq n hf,e] at hl
  exact (lt_irrefl _ hl)

theorem roots :
    ∀ᶠ a : ℝ in 𝓝[>] 0, 0<a ∧ a<2 ∧ (realH 1 a).im ≠ 0 ∧
      let β := -(realH 1 a).re/(realH 1 a).im
      let Z := Reference.profile (realH 1) β
      Z a = 0 ∧ deriv Z a ≠ 0 ∧
      ∃ b ∈ Icc (2:ℝ) 10, a < b ∧ Z b = 0 ∧ deriv Z b ≠ 0 :=
  Reference.eventually_two_simple (fun _ h => real_analytic 1 h) order_one_equation order_one_flux
    order_one_limit

end OneWave.Hankel
