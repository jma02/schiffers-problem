import OneWaveAccessPaths
import OneWaveCrossingFamily
import OneWaveLogRank

/-! # Clearing physical polygonal paths with one disk center

At a zero on an edge, the logarithmic pole in the center variable gives
full real span on every allowed open set of centers. Pulling each physical
edge back to the unit interval then permits one choice of center and one
positive-parameter threshold for the entire finite family.
-/

open Filter Set Topology

namespace OneWave.Many

/-- Center dependence of the first variation at the observation point `z`. -/
structure DiskResponseAt (O : Set ℂ) (u : ℂ → ℂ) (V : ℂ → ℂ → ℂ) (z : ℂ) : Prop where
  analytic : AnalyticOnNhd ℝ (fun y ↦ V y z) (O \ {z})
  pole : ∃ (B : ℂ → ℂ) (J : ℂ → ℝ), AnalyticAt ℝ B z ∧ AnalyticAt ℝ J z ∧ J z ≠ 0 ∧
    ∀ᶠ y in 𝓝[≠] z, V y z = (J y * Real.log ‖y - z‖) • u y + B y

/-- A nonempty open dense set of admissible centers clears all the edges.
The threshold may depend on the center, and is uniform over edges and points.
The hypotheses on the punctured domain and pole are needed only at path zeros. -/
theorem open_dense_clear_paths {Ω O Y : Set ℂ} {P : Finset (ℂ × ℂ)} {d : ℂ}
    {u : ℂ → ℂ} {v : ℂ → ℝ → ℂ → ℂ} {V : ℂ → ℂ → ℂ}
    (hu : AnalyticOnNhd ℝ u Ω) (hOΩ : O ⊆ Ω) (hO : IsOpen O) (hcO : IsPreconnected O)
    (hpunct : ∀ z ∈ O, IsPreconnected (O \ {z}))
    (hY : IsOpen Y) (hcY : IsConnected Y) (hYO : Y ⊆ O)
    (hends : ∀ e ∈ P, u e.1 ≠ 0 ∧ u e.2 ≠ 0)
    (hseg : ∀ e ∈ P, segment ℝ e.1 e.2 ⊆ Ω)
    (hzeros : ∀ e ∈ P, ∀ z ∈ segment ℝ e.1 e.2, u z = 0 → z ∈ O)
    (hdis : ∀ e ∈ P, Disjoint Y (segment ℝ e.1 e.2))
    (hV : ∀ y ∈ Y, ∀ e ∈ P, ContinuousOn (V y) (segment ℝ e.1 e.2))
    (hfirst : ∀ y ∈ Y, ∀ e ∈ P, TendstoUniformlyOn
      (fun s z ↦ s⁻¹ • (v y s z - u z)) (V y) (𝓝[>] 0) (segment ℝ e.1 e.2))
    (hpole : ∀ e ∈ P, ∀ z ∈ segment ℝ e.1 e.2, u z = 0 → DiskResponseAt O u V z)
    (ray : ∀ᶠ t : ℝ in atTop, t • d ∈ O)
    (far : Tendsto (fun t : ℝ ↦ u (t • d) - Complex.exp (t * Complex.I)) atTop (𝓝 0)) :
    ∃ G : Set Y, IsOpen G ∧ Dense G ∧ G.Nonempty ∧
      ∀ y ∈ G, ∀ᶠ s in 𝓝[>] 0, ∀ e ∈ P, ∀ z ∈ segment ℝ e.1 e.2, v y s z ≠ 0 := by
  let path (e : ↥P) (t : ℝ) := AffineMap.lineMap e.val.1 e.val.2 t
  have onEdge (e : ↥P) : MapsTo (path e) (Icc 0 1) (segment ℝ e.val.1 e.val.2) := by
    rw [segment_eq_image_lineMap]
    exact mapsTo_image _ _
  have pathAnalytic (e : ↥P) (t : ℝ) : AnalyticAt ℝ (path e) t := by
    simp only [path, AffineMap.lineMap_apply_module']
    exact (analyticAt_id.fun_smul analyticAt_const).fun_add analyticAt_const
  have avoids (e : ↥P) {t : ℝ} (ht : t ∈ Icc 0 1) : Y ⊆ O \ {path e t} := by
    intro y hy
    refine ⟨hYO hy, ?_⟩
    rintro rfl
    exact disjoint_left.mp (hdis e.val e.property) hy (onEdge e ht)
  have span (e : ↥P) (t : ℝ) (ht : t ∈ Icc 0 1) (hz : u (path e t) = 0) :
      Submodule.span ℝ ((fun y ↦ V y (path e t)) '' Y) = ⊤ := by
    have hzO := hzeros e.val e.property _ (onEdge e ht) hz
    have resp := hpole e.val e.property _ (onEdge e ht) hz
    obtain ⟨B, J, hB, hJ, hJ₀, hlog⟩ := resp.pole
    exact disk_variations_span hO hcO hzO (hpunct _ hzO) hY hcY.1 (avoids e ht)
      (hu.mono hOΩ) resp.analytic hB hJ hJ₀ hlog ray far
  obtain ⟨G, ho, hd, hn, hclear⟩ := CrossingFamily.open_dense_clearing_sources
    (ι := ↥P) (f := fun e t ↦ u (path e t)) (V := fun y e t ↦ V y (path e t))
    (F := fun y e s t ↦ v y s (path e t)) hY hcY
    (fun e t ht ↦ (hu _ (hseg e.val e.property (onEdge e ht))).comp (pathAnalytic e t))
    (fun e ↦ by simpa [path] using (hends e.val e.property).1)
    (fun e ↦ by simpa [path] using (hends e.val e.property).2)
    (fun y hy e ↦ (hV y hy e.val e.property).comp
      (fun t _ ↦ (pathAnalytic e t).continuousAt.continuousWithinAt) (onEdge e))
    (fun y hy e ↦ ((hfirst y hy e.val e.property).comp (path e)).mono (onEdge e))
    (fun e t ht hz ↦ (hpole e.val e.property _ (onEdge e ht) hz).analytic.mono (avoids e ht))
    span
  refine ⟨G, ho, hd, hn, fun y hy ↦ ?_⟩
  filter_upwards [hclear y hy] with s hs
  intro e he z hz
  rw [segment_eq_image_lineMap] at hz
  obtain ⟨t, ht, rfl⟩ := hz
  exact hs ⟨e, he⟩ t ht

end OneWave.Many
