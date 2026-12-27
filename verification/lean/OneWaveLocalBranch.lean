import OneWaveMovingTrace
import OneWaveRadialArea
import OneWaveSitePassage

/-! # Local access along a perturbed radial branch -/

open Set Filter Topology Metric MeasureTheory AddCircle
open scoped Classical
noncomputable section

namespace OneWave.Many
open Observation Derivative DiskGeometry
attribute [local instance] Regular.period_positive

/-- Fix one radial segment for each reference zero. Finiteness on the compact
annulus lets the perturbation amplitude and input neighborhood serve all rays. -/
private theorem simultaneous_rays {h b R L a : ℝ} {Z : ℝ → ℝ} {p : Regular L}
    {f : Regular L → Coefficients} (hh : 0 < h) (hb : h < b) (hR : b < R) (hL : R < L)
    (E : Emitter h) (hZ : AnalyticOnNhd ℝ Z (Ioi 0)) (zL : Z L ≠ 0)
    (smooth : ContDiffAt ℝ 1 f p) (base : RealRayReference h L (f p,p))
    (quadrature : ∀ z ∈ Ioo b L, Z z = 0 → ∃ θ,
      thirdTraceQuadrature h z ((fderiv ℝ f p) (thirdIncident L 0 a)) θ ≠ 0) :
    ∃ U : ℝ → Set ℝ, (∀ z ∈ Icc R L, Z z = 0 → U z ∈ 𝓝 z) ∧
      ∀ᶠ t : ℝ in 𝓝[>] 0, ∀ᶠ v in 𝓝 (p + t • thirdIncident L 0 a),
        ∀ z ∈ Icc R L, Z z = 0 → ∃ e : ℂ, ‖e‖ = 1 ∧
          ∀ s ∈ Icc R L ∩ U z, total h L (f v,v) (s • e) ≠ 0 := by
  let S := {z ∈ Icc R L | Z z = 0}
  have analytic : AnalyticOnNhd ℝ Z (Icc R L) :=
    hZ.mono (fun _ hz ↦ ((hh.trans hb).trans hR).trans_le hz.1)
  have finite : S.Finite := by
    have roots := CrossingClear.finite_zeros isCompact_Icc isPreconnected_Icc
      (Complex.ofRealCLM.comp_analyticOnNhd analytic) (right_mem_Icc.mpr hL.le)
      (Complex.ofReal_ne_zero.mpr zL)
    simpa [S,Function.comp_def] using roots
  letI : Finite S := finite.to_subtype
  have inside (z : S) : z.val ∈ Ioo b L :=
    ⟨hR.trans_le z.property.1.1,lt_of_le_of_ne z.property.1.2 (fun eq ↦ zL (eq ▸ z.property.2))⟩
  choose θ hθ using fun z : S ↦ quadrature z (inside z) z.property.2
  choose l u _ left _ _ right ray using fun z : S ↦
    third_ne_excludes_refitted_ray hh E (hb.trans (inside z).1) z.property.1.2 a p smooth base (θ z) (hθ z)
  let U (z : ℝ) := if hz : z ∈ S then Ioo (l ⟨z,hz⟩) (u ⟨z,hz⟩) else univ
  refine ⟨U,?_,?_⟩
  · intro z hz zero
    have hzS : z ∈ S := ⟨hz,zero⟩
    let i : S := ⟨z,hzS⟩
    simpa [U,hzS,i] using Ioo_mem_nhds (left i) (right i (inside i).2)
  · filter_upwards [eventually_all.mpr ray] with t ht
    filter_upwards [eventually_all.mpr ht] with v hv
    intro z hz zero
    have hzS : z ∈ S := ⟨hz,zero⟩
    let i : S := ⟨z,hzS⟩
    refine ⟨fourier 1 (θ i),Circle.norm_coe _,?_⟩
    intro s hs
    have interval : s ∈ Ioo (l i) (u i) := by simpa [U,hzS,i] using hs.2
    exact hv i s ⟨interval.1.le,interval.2.le⟩

/-- A fitted radial reference with a trapped outer wall and a nonzero third
quadrature at every exterior zero yields replicable local access data at any
prescribed area tolerance. -/
theorem localBranch_of_radial (q : ℕ) (a β : ℝ) {h b L ε : ℝ} {Z : ℝ → ℝ}
    (hh : 0 < h) (small : h ≤ 1) (hb : h < b) (hL : b < L) (hb₄ : b < 4) (hε : 0 < ε)
    (hZ : AnalyticOnNhd ℝ Z (Ioi 0)) (zL : Z L ≠ 0) (f : Regular L → Coefficients) :
    let p := Reference.target (plane L 0) β a
    ContDiffAt ℝ 1 f p →
    (∀ r₀ ∈ Ioo h b, ∀ r ∈ Ioo b L, ∀ᶠ v in 𝓝 p,
      ∃ walls : SiteWalls h L (f v) v, closedBall (0:ℂ) r₀ ⊆ walls.W ∧
        walls.W ⊆ closedBall 0 r) →
    (∀ x : ℂ, h < ‖x‖ → ‖x‖ ≤ L → ‖total h L (f p,p) x‖ = |Z ‖x‖|) →
    RealRayReference h L (f p,p) →
    (∀ z ∈ Ioo b L, Z z = 0 → ∃ θ,
      thirdTraceQuadrature h z ((fderiv ℝ f p) (thirdIncident L 0 a)) θ ≠ 0) →
    Nonempty (LocalBranch q a ε) := by
  intro p smooth walls normRef base quadrature
  let E := all_series_radiate.central h hh small
  obtain ⟨r₀,hr₀,r',hr',R,hR',_,area⟩ := analytic_radial_area_passage hh hb hL hε hZ zL
  obtain ⟨r,hbr,rb⟩ := exists_between (lt_min hr'.1 hb₄)
  have hr : r ∈ Ioo b L := ⟨hbr,(rb.trans_le (min_le_left _ _)).trans hr'.2⟩
  have hR : R ∈ Ioo r L := ⟨(rb.trans_le (min_le_left _ _)).trans hR'.1,hR'.2⟩
  have hpos := ((hh.trans hb).trans hr.1).trans hR.1
  obtain ⟨U,hU,rays⟩ := simultaneous_rays hh hb (hr.1.trans hR.1) hR.2 E hZ zL smooth base quadrature
  obtain ⟨η,hη,passage⟩ := area U hU
  obtain ⟨_,largeL,connect⟩ := passage η ⟨hη,le_rfl⟩
  let d := thirdIncident L 0 a
  have path : Tendsto (fun t : ℝ ↦ p + t • d) (𝓝[>] 0) (𝓝 p) := by
    have lim : Tendsto (fun t : ℝ ↦ t) (𝓝[>] 0) (𝓝 0) := nhdsWithin_le_nhds
    simpa using (tendsto_const_nhds (x := p)).add (lim.smul (tendsto_const_nhds (x := d)))
  have uniform := total_uniform_on_window hh E (smooth.continuousAt.prodMk continuousAt_id)
  have close := Metric.tendstoUniformlyOn_iff.mp uniform η hη
  have ordinary := (walls r₀ hr₀ r hr).and close
  obtain ⟨t,ray,access,diff⟩ := (rays.and (Filter.Eventually.and (path ordinary.eventually_nhds)
    (path (smooth.eventually (by decide))))).exists
  refine ⟨⟨h,L,r₀,r,hh,small,hr₀.1,hr₀.2.trans hr.1,hr.2,rb.trans_le (min_le_right _ _),p+t • d,
    third_target_replicable q a β t ((hh.trans hb).trans hL),f,diff,?_⟩⟩
  filter_upwards [ray,access] with v lines hdata
  obtain ⟨⟨w,inner,outer⟩,approx⟩ := hdata
  let G := {x : ℂ | ‖x‖ ∈ Icc R L ∧ total h L (f v,v) x ≠ 0}
  have circles (s : ℝ) (hs : s ∈ Icc R L) (amp : η ≤ |Z s|) : sphere (0:ℂ) s ⊆ G := by
    intro x hx
    have eq : ‖x‖ = s := by simpa using hx
    have win : x ∈ traceWindow h L := ⟨eq ▸ (((hb.trans hr.1).trans hR.1).trans_le hs.1),eq ▸ hs.2⟩
    refine ⟨eq ▸ hs,?_⟩
    intro zero
    have near := approx x win
    have far : η ≤ ‖total h L (f p,p) x‖ := by rwa [normRef x win.1 win.2,eq]
    change dist (total h L (f p,p) x) (total h L (f v,v) x) < η at near
    rw [zero,dist_zero_right] at near
    exact near.not_ge far
  have crossed (z : ℝ) (hz : z ∈ Icc R L) (zz : Z z = 0) :
      ∃ e : ℂ, ‖e‖ = 1 ∧ ∀ s ∈ Icc R L ∩ U z, s • e ∈ G := by
    obtain ⟨e,he,line⟩ := lines z hz zz
    refine ⟨e,he,fun s hs ↦ ⟨?_,line s hs⟩⟩
    simpa [norm_smul,he,Real.norm_of_nonneg (hpos.le.trans hs.1.1)] using hs.1
  obtain ⟨K,pre,sub,good,bound⟩ := connect G circles crossed
  refine ⟨⟨w,inner,outer,K,pre,?_,fun x hx ↦ (sub hx).2,good L (right_mem_Icc.mpr hR.2.le) largeL,bound⟩⟩
  intro x hx
  obtain ⟨lo,hi⟩ := (sub hx).1
  exact ⟨mem_closedBall_zero_iff.mpr hi,fun hin ↦ (hR.1.trans_le lo).not_ge (mem_closedBall_zero_iff.mp hin)⟩

end OneWave.Many
