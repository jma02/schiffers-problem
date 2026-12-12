import OneWaveHankelLimit
import OneWaveDiskInputs

/-! # The constructed outgoing modes realize the radial hypotheses for disk scattering -/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

open DiskGeometry

theorem compact_ratio (S : Set ℂ) (hs : IsCompact S) (hS : S ⊆ {z | 0 < z.re})
    (t : ℝ) (ht : 0 < t) :
    ∃ C ≥ 0, ∀ n z, z ∈ S → ‖H n z / H n t‖ ≤ C*(t/‖z‖)^n := by
  obtain ⟨K,hk,hK⟩ := compact_upper hs hS
  obtain ⟨M,hM⟩ := ((D_limit ht).inv₀ lead_ne).norm.bddAbove_range
  refine ⟨K*max 0 M,by positivity,fun n z hz => ?_⟩
  have h : 0 < z.re := hS hz
  have hn : z ≠ 0 := fun e => by simp [e] at h
  have he : H n z / H n t = D n z * (D n t)⁻¹ * ((t:ℂ)/z)^n := by
    unfold D
    rw [div_pow]
    field_simp [scale_ne,nonzero n ht,ofReal_ne_zero.mpr ht.ne']
  rw [he,norm_mul,norm_pow,norm_div,norm_real,Real.norm_of_nonneg ht.le,norm_mul]
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  exact mul_le_mul (hK n z hz) ((hM (mem_range_self n)).trans (le_max_right ..)) (norm_nonneg _) hk

theorem outgoing : HankelOutgoing H κ where
  analytic := analytic
  nonzero := fun n _ ht => nonzero n ht
  compact_ratio := compact_ratio
  recurrence := fun n r _ => real_recurrence n r
  deriv := fun n _ hr => real_deriv n hr
  outgoing_zero := zero_outgoing
  outgoing_one := one_outgoing

theorem uniform_denominator {R : ℝ} (hR : 0 < R) :
    ∃ K ≥ 1, ∀ t : ℝ, 0 < t → t ≤ R → ∀ n : ℕ,
      2^n * (n.factorial:ℝ) / t^(n+1) ≤ K*‖H (n+1) t‖ := by
  obtain ⟨K,hk,hK⟩ := real_inverse hR
  refine ⟨K,hk,fun t ht hr n => ?_⟩
  have h := hK n t ht hr
  rw [D,inv_div,norm_div,norm_mul,norm_pow,norm_real,Real.norm_of_nonneg ht.le,
    scale,norm_mul,norm_pow,Complex.norm_ofNat,Complex.norm_natCast] at h
  rw [div_le_iff₀ (mul_pos (by positivity) (norm_pos_iff.mpr (nonzero _ ht)))] at h
  rw [div_le_iff₀ (by positivity)]
  exact h.trans_eq (by ring)

theorem lower (t : ℝ) (ht : 0 < t) :
    ∃ c > 0, ∀ n : ℕ, c*(n.factorial:ℝ)/t^(n+1) ≤ ‖H (n+1) t‖ := by
  obtain ⟨K,hk,h⟩ := uniform_denominator ht
  have hp := zero_lt_one.trans_le hk
  refine ⟨K⁻¹,by positivity,fun n => ?_⟩
  rw [mul_div_assoc,inv_mul_le_iff₀ hp]
  exact (div_le_div_of_nonneg_right
    (le_mul_of_one_le_left (Nat.cast_nonneg _) (one_le_pow₀ (by norm_num : (1:ℝ) ≤ 2))) (by positivity)).trans
    (h t ht le_rfl n)

theorem common_decay : ∃ F ≥ 0, ∀ r : ℝ, r ≥ 2 → ‖H 0 r‖ ≤ F/sqrt r ∧ ‖H 1 r‖ ≤ F/sqrt r := by
  have hc (n : ℕ) : ContinuousOn (realH n) (Ici 2) :=
    fun _ h => (real_analytic n ((show (0:ℝ) < 2 by norm_num).trans_le h)).continuousAt.continuousWithinAt
  obtain ⟨A,ha,hA⟩ := outgoing.outgoing_zero.decay (hc 0)
  obtain ⟨B,_,hB⟩ := outgoing.outgoing_one.decay (hc 1)
  exact ⟨max A B,ha.trans (le_max_left ..),fun r hr => ⟨(hA _ hr).trans
    (div_le_div_of_nonneg_right (le_max_left ..) (sqrt_nonneg r)),(hB _ hr).trans
    (div_le_div_of_nonneg_right (le_max_right ..) (sqrt_nonneg r))⟩⟩

end OneWave.Hankel
