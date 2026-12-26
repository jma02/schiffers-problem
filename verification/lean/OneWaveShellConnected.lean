import OneWaveTrace
import Mathlib.Analysis.Convex.Gauge
import Mathlib.Analysis.NormedSpace.Connected

/-!
# Connectedness of the gap between nested walls

Along each ray, the two gauges give the reciprocal radii of the two walls.
Interpolating between these gauges parametrizes the gap by the punctured plane
times an open interval.
-/

open Set Topology

namespace OneWave.DiskGeometry

/-- The open region between the two strictly nested convex walls is preconnected. -/
theorem Nested.gap_preconnected {L : ℝ} {K W : Set ℂ} (h : Nested L K W) :
    IsPreconnected (wallGap K W) := by
  have hK₀ : K ∈ 𝓝 (0 : ℂ) := mem_interior_iff_mem_nhds.mp h.origin
  have hW₀ : W ∈ 𝓝 (0 : ℂ) := mem_interior_iff_mem_nhds.mp (h.inside (interior_subset h.origin))
  have hK (z : ℂ) : gauge K z ≤ 1 ↔ z ∈ K := by
    rw [gauge_le_one_iff_mem_closure h.inner.convex.convex hK₀, h.inner.compact.isClosed.closure_eq]
  have hW (z : ℂ) : gauge W z < 1 ↔ z ∈ interior W :=
    gauge_lt_one_iff_mem_interior h.outer.convex.convex hW₀
  have gap (z : ℂ) : z ∈ wallGap K W ↔ gauge W z < 1 ∧ 1 < gauge K z := by
    simp only [wallGap, mem_diff, ← hK, ← hW, not_le]
  have ordered (z : ℂ) (hz : z ≠ 0) : gauge W z < gauge K z := by
    have hp := (gauge_pos (absorbent_nhds_zero hK₀)
      (NormedSpace.isVonNBounded_of_isBounded ℝ h.inner.compact.isBounded)).2 hz
    have hk : (gauge K z)⁻¹ • z ∈ K := by
      rw [← hK, gauge_smul_of_nonneg (inv_nonneg.mpr hp.le), smul_eq_mul, inv_mul_cancel₀ hp.ne']
    have hw := (hW _).2 (h.inside hk)
    rwa [gauge_smul_of_nonneg (inv_nonneg.mpr hp.le), smul_eq_mul, inv_mul_lt_one₀ hp] at hw
  let D : Set (ℂ × ℝ) := ({0}ᶜ : Set ℂ) ×ˢ Ioo 0 1
  let d : ℂ × ℝ → ℝ := fun (z,t) ↦ gauge W z + t * (gauge K z - gauge W z)
  let f : ℂ × ℝ → ℂ := fun p ↦ (d p)⁻¹ • p.1
  have bounds {p : ℂ × ℝ} (hp : p ∈ D) : gauge W p.1 < d p ∧ d p < gauge K p.1 := by
    obtain ⟨hz, ht₀, ht₁⟩ : p.1 ≠ 0 ∧ 0 < p.2 ∧ p.2 < 1 := hp
    have hdiff := sub_pos.mpr (ordered p.1 hz)
    exact ⟨lt_add_of_pos_right _ (mul_pos ht₀ hdiff), by
      dsimp [d]
      linarith [mul_lt_mul_of_pos_right ht₁ hdiff]⟩
  have dpos {p : ℂ × ℝ} (hp : p ∈ D) : 0 < d p := (gauge_nonneg _).trans_lt (bounds hp).1
  have hcK := continuous_gauge h.inner.convex.convex hK₀
  have hcW := continuous_gauge h.outer.convex.convex hW₀
  have hd : Continuous d := (hcW.comp continuous_fst).add
    (continuous_snd.mul ((hcK.comp continuous_fst).sub (hcW.comp continuous_fst)))
  have hf : ContinuousOn f D :=
    (hd.continuousOn.inv₀ fun _ hp ↦ (dpos hp).ne').smul continuous_fst.continuousOn
  have image_eq : f '' D = wallGap K W := by
    apply Set.Subset.antisymm
    · rintro _ ⟨p, hp, rfl⟩
      rw [gap]
      simp only [f, gauge_smul_of_nonneg (inv_nonneg.mpr (dpos hp).le), smul_eq_mul,
        inv_mul_lt_one₀ (dpos hp), one_lt_inv_mul₀ (dpos hp)]
      exact bounds hp
    · intro z hz
      obtain ⟨hw, hk⟩ := (gap z).1 hz
      have hz₀ : z ≠ 0 := fun he ↦ hz.2 (he ▸ interior_subset h.origin)
      have hdiff := sub_pos.mpr (ordered z hz₀)
      let t := (1 - gauge W z) / (gauge K z - gauge W z)
      have ht : t ∈ Ioo 0 1 :=
        ⟨div_pos (sub_pos.mpr hw) hdiff, (div_lt_one hdiff).mpr (by linarith)⟩
      refine ⟨(z,t), ⟨hz₀, ht⟩, ?_⟩
      have hdt : d (z,t) = 1 := by
        dsimp only [d, t]
        rw [div_mul_cancel₀ _ hdiff.ne']
        ring
      simp [f, hdt]
  rw [← image_eq]
  have hplane := isConnected_compl_singleton_of_one_lt_rank
    (Module.one_lt_rank_of_one_lt_finrank (by rw [Complex.finrank_real_complex]; decide)) (0 : ℂ)
  exact (hplane.isPreconnected.prod isPreconnected_Ioo).image f hf

end OneWave.DiskGeometry
