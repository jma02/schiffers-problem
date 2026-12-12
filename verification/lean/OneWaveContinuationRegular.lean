import OneWaveRegularExpansion
import OneWaveReferenceTarget

/-! # The continuations at a simple zero for the actual regular-wave space -/

noncomputable section
open Set Filter Metric Real Topology
namespace OneWave.Reference
open Wiener Angular DiskGeometry Derivative RegularBessel

/-- All regular readout, expansion, ratio, and reference-coefficient conditions
are supplied by the explicit Bessel series and the Herglotz field. -/
noncomputable def regular_radialData (r : Radii) {j L s : ℝ}
    (hj : 0<j) (hs : s ∈ Ioo 0 L) (hl : r.outer < s) (hj₁ : r.inner*r.outer < j^2)
    (hj₂ : j^2 < r.inner*s) (hJ : ∀ n, Jc n s ≠ 0)
    {H : ℕ → ℂ → ℂ} (hH : HankelAnalytic H) (hreal : ∀ t > 0, (H 1 (t:ℝ)).re = J 1 t)
    {plane : ℝ → Regular L} (hc : Continuous plane)
    (hp : ∀ t z, z ∈ closedBall (0:ℂ) L → Regular.value (plane t) z = incidentPhase t z)
    (β a : ℝ) {d : ℝ} (hd : d ≠ 0) (hz : profile (fun t : ℝ => H 1 t) β j = 0)
    (hdZ : HasDerivAt (profile (fun t : ℝ => H 1 t) β) d j)
    (u : Coefficients × Regular L → ℂ → ℂ)
    (hu : ∀ v z, r.inner ≤ ‖z‖ ∧ ‖z‖ ≤ r.outer →
      u v z = outgoingValue H r.inner v.1 z + Regular.value v.2 z) :
    RadialData r j (fun n t => H n t) u (firstOutgoing H r.inner β,target plane β a) := by
  let read (m : ℤ) := (Regular.read L s ((abs_of_pos hs.1).trans_le hs.2.le) m).restrictScalars ℝ
  refine radialData_of_expansions r hj hl hj₁ hj₂ hH (J := Jc) Jc_analytic ?_
    read ?_ Regular.value ?_ u hu _ hd hz hdZ ?_
  · intro S hS
    obtain ⟨B,hB⟩ := hS.isBounded.subset_closedBall (0:ℂ)
    obtain ⟨K,hK,hk⟩ := ratio_bound hs.1 hJ B
    exact ⟨K,hK,fun n w hw => hk n w (mem_closedBall_zero_iff.mp (hB hw))⟩
  · intro m p
    exact (ContinuousLinearMap.le_opNorm _ _).trans
      ((mul_le_mul_of_nonneg_right (Regular.norm_read_le _ m) (norm_nonneg p)).trans_eq (one_mul ..))
  · intro p z hzp
    have hn := norm_pos_iff.mp (r.positive.trans_le hzp.1)
    exact (Regular.hasSum_read p hs hJ hn (hzp.2.trans_lt hl)).congr_fun fun m => by dsimp [read]; ring
  · filter_upwards [Ioi_mem_nhds hj] with t ht
    exact reference_mode (read := read) (p := target plane β a) (hH.nonzero 1 _ r.positive)
      (hJ 1) ((Jc_ofReal 1 t).symm.trans (congrArg Complex.ofReal (hreal t ht).symm))
      (firstOutgoing_apply H r.inner β) (target_read hc hp β a hs.1 _)

end OneWave.Reference
