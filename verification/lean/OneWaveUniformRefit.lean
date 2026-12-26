import OneWaveObservation

/-!
# Uniform first variation of the old emitted field

Pointwise continuous linear evaluations and bounds for each input give a
uniform operator bound by Banach–Steinhaus. An emitted field has the required
bound on the exterior, by continuity on compact sets and decay at infinity.
-/

open Set Filter Metric Topology
noncomputable section

namespace OneWave.DiskGeometry

/-- An emitted field is bounded up to the exterior trace of its core. -/
theorem Emitted.bounded_on_exterior {K : Set ℂ} {u : ℂ → ℂ} (hu : Emitted K u) :
    ∃ M : ℝ, ∀ z ∈ closure Kᶜ, ‖u z‖ ≤ M := by
  obtain ⟨T,hT,hout⟩ := mem_cocompact.mp (hu.far.1 (ball_mem_nhds 0 zero_lt_one))
  obtain ⟨M,hM⟩ := (hT.inter_right isClosed_closure).bddAbove_image
    (hu.continuous.norm.mono (inter_subset_right (s:=T)))
  refine ⟨max M 1,fun z hz => ?_⟩
  by_cases h : z ∈ T
  · exact (hM (mem_image_of_mem _ ⟨h,hz⟩)).trans (le_max_left ..)
  · exact (mem_ball_zero_iff.mp (hout h)).le.trans (le_max_right ..)

end OneWave.DiskGeometry

namespace OneWave.Observation
open DiskGeometry

variable {V : Type} [NormedAddCommGroup V] [NormedSpace ℝ V] [CompleteSpace V]
  {D : Set ℂ} {u : V → ℂ → ℂ}

/-- Every norm-convergent family of inputs gives uniform convergence on the
control set when each fixed input has a bounded readout there. -/
theorem LinearAt.tendstoUniformlyOn (hlin : LinearAt D u)
    (hb : ∀ v, ∃ M : ℝ, ∀ z ∈ D, ‖u v z‖ ≤ M)
    {ι : Type*} {l : Filter ι} {c : ι → V} {c₀ : V} (hc : Tendsto c l (𝓝 c₀)) :
    TendstoUniformlyOn (fun i => u (c i)) (u c₀) l D := by
  choose A hA using fun z : D => hlin z z.property
  obtain ⟨B,hB⟩ := banach_steinhaus (g:=A) (fun v => by
    obtain ⟨M,hM⟩ := hb v
    exact ⟨M,fun z => (hA z v) ▸ hM z z.property⟩)
  have ht : Tendsto (fun i => B * ‖c₀ - c i‖) l (𝓝 0) := by
    simpa using (tendsto_const_nhds (x:=B)).mul
      ((tendsto_const_nhds (x:=c₀)).sub hc).norm
  apply Metric.tendstoUniformlyOn_iff.mpr
  intro ε hε
  filter_upwards [ht.eventually_lt_const hε] with i hi z hz
  let t : D := ⟨z,hz⟩
  rw [dist_eq_norm,← hA t c₀,← hA t (c i),← map_sub]
  exact ((A t).le_opNorm _).trans_lt <|
    (mul_le_mul_of_nonneg_right (hB t) (norm_nonneg _)).trans_lt hi

/-- A one-sided norm variation of the input gives both the unscaled and the
scaled field limits uniformly on the entire control set. -/
theorem LinearAt.uniform_refit (hlin : LinearAt D u)
    (hb : ∀ v, ∃ M : ℝ, ∀ z ∈ D, ‖u v z‖ ≤ M)
    {c : ℝ → V} {c₀ v : V}
    (hc : Tendsto (fun s => s⁻¹ • (c s - c₀)) (𝓝[>] 0) (𝓝 v)) :
    TendstoUniformlyOn (fun s z => s⁻¹ • (u (c s) z - u c₀ z)) (u v) (𝓝[>] 0) D ∧
    TendstoUniformlyOn (fun s => u (c s)) (u c₀) (𝓝[>] 0) D := by
  constructor
  · apply (hlin.tendstoUniformlyOn hb hc).congr
    apply Eventually.of_forall
    intro s z hz
    obtain ⟨A,hA⟩ := hlin z hz
    simp [← hA,map_smul,map_sub]
  · have hs : Tendsto (fun s : ℝ => s) (𝓝[>] 0) (𝓝 0) := nhdsWithin_le_nhds
    have h := (hs.smul hc).add (tendsto_const_nhds (x:=c₀))
    apply hlin.tendstoUniformlyOn hb
    apply (show Tendsto _ _ (𝓝 c₀) by simpa using h).congr'
    filter_upwards [self_mem_nhdsWithin (s:=Ioi (0:ℝ))] with s hpos
    change 0 < s at hpos
    rw [smul_inv_smul₀ hpos.ne',sub_add_cancel]

/-- Uniform first variation for a linear family of emitted fields on any
control set contained in the exterior of the common core. -/
theorem uniform_refit_emitted {K : Set ℂ} (hD : D ⊆ Kᶜ)
    (hlin : LinearAt D u) (hu : ∀ v, Emitted K (u v)) {c : ℝ → V} {c₀ v : V}
    (hc : Tendsto (fun s => s⁻¹ • (c s - c₀)) (𝓝[>] 0) (𝓝 v)) :
    TendstoUniformlyOn (fun s z => s⁻¹ • (u (c s) z - u c₀ z)) (u v) (𝓝[>] 0) D ∧
    TendstoUniformlyOn (fun s => u (c s)) (u c₀) (𝓝[>] 0) D := by
  apply hlin.uniform_refit _ hc
  intro w
  obtain ⟨M,hM⟩ := (hu w).bounded_on_exterior
  exact ⟨M,fun z hz => hM z (subset_closure (hD hz))⟩

end OneWave.Observation
