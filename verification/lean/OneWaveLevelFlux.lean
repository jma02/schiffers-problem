import OneWaveLevelConvergence
import OneWaveTrace
import OneWaveFluxReference

/-! # Simultaneous simple levels and a nonzero flux factor -/

open Set Filter Metric Topology MeasureTheory OneWave
open scoped ComplexConjugate
noncomputable section

namespace OneWaveLevel

variable {ι : Type*} {l : Filter ι}

/-- The inner and outer radii of a moving wall both tend to the same number. -/
def Sandwich (l : Filter ι) (j : ℝ) (K : ι → Set ℂ) : Prop :=
  ∀ η>0, ∀ᶠ i in l, closedBall (0:ℂ) (j-η) ⊆ interior (K i) ∧ K i ⊆ ball 0 (j+η)

theorem Sandwich.frontier {j : ℝ} {K : ι → Set ℂ} (h : Sandwich l j K) {η : ℝ} (he : 0<η) :
    ∀ᶠ i in l, ∀ z ∈ frontier (K i), j-η ≤ ‖z‖ ∧ ‖z‖ ≤ j+η := by
  filter_upwards [h η he] with i hi z hz
  refine ⟨le_of_not_gt (fun hlt ↦ hz.2 (hi.1 (mem_closedBall_zero_iff.mpr hlt.le))),
    mem_closedBall_zero_iff.mp (closure_minimal (hi.2.trans ball_subset_closedBall) isClosed_closedBall hz.1)⟩

theorem Sandwich.gap {a b : ℝ} {K W : ι → Set ℂ} (hK : Sandwich l a K) (hW : Sandwich l b W) :
    Flux.AnnulusConvergence (fun i ↦ DiskGeometry.wallGap (K i) (W i)) l a b := by
  intro η he
  filter_upwards [hK η he,hW η he] with i hk hw
  constructor
  · intro z hz
    exact ⟨hw.1 (mem_closedBall_zero_iff.mpr hz.2.le),
      fun h ↦ hz.1.not_ge (mem_ball_zero_iff.mp (hk.2 h)).le⟩
  · intro z hz
    exact ⟨lt_of_not_ge (fun h ↦ hz.2 (interior_subset (hk.1 (mem_closedBall_zero_iff.mpr h)))),
      mem_ball_zero_iff.mp (hw.2 (interior_subset hz.1))⟩

/-- Both analytic solids have the prescribed physical walls, and the same
radial test works for their whole family of gaps. -/
def WallsWithFlux (l : Filter ι) (r a b R L : ℝ) (G : ι → ℂ → ℝ) (u : ι → ℂ → ℂ) : Prop :=
  ∃ (K W : ι → Set ℂ) (χ : ℝ → ℝ), Sandwich l a K ∧ Sandwich l b W ∧ ContDiff ℝ 2 χ ∧
    ∀ᶠ i in l, DiskGeometry.Nested L (K i) (W i) ∧ closedBall 0 r ⊆ interior (K i) ∧ W i ⊆ ball 0 R ∧
      (∀ z ∈ frontier (K i), G i z=0 ∧ fderiv ℝ (G i) z≠0) ∧
      (∀ z ∈ frontier (W i), G i z=0 ∧ fderiv ℝ (G i) z≠0) ∧
      (∀ z ∈ frontier (K i), χ ‖z‖=0) ∧ (∀ z ∈ frontier (W i), χ ‖z‖=1) ∧
      DiskGeometry.Factor (u i) (K i) (W i) χ ≠ 0

private theorem first_profile_wall {Z : ℝ → ℝ} {j δ : ℝ} (hj : 0<j) (hδ : 0<δ)
    (hz : AnalyticAt ℝ Z j) (h0 : Z j=0) (h1 : deriv Z j≠0) {G : ι → ℂ → ℝ}
    (hG : ∀ᶠ i in l, AnalyticOnNhd ℝ (G i) (band j δ))
    (hc : C2ZeroOn l (band j δ) (fun i z ↦ G i z-Flux.firstMode Z ‖z‖)) :
    ∃ K : ι → Set ℂ, Sandwich l j K ∧ ∀ᶠ i in l, DiskGeometry.Piece (K i) ∧
       (0:ℂ) ∈ interior (K i) ∧ (∀ z ∈ frontier (K i), G i z=0 ∧ fderiv ℝ (G i) z≠0) := by
  have hp : AnalyticAt ℝ (Flux.firstMode Z) j := hz.div analyticAt_id hj.ne'
  have hd : deriv (Flux.firstMode Z) j ≠ 0 := by
    rw [Flux.firstMode_deriv hj.ne' hz.differentiableAt,h0,sub_zero]
    exact div_ne_zero (mul_ne_zero h1 hj.ne') (pow_ne_zero _ hj.ne')
  obtain ⟨K,hK,hwall⟩ := eventually_convex_profile hj hδ hp (by simp [Flux.firstMode,h0]) hd hG hc
  refine ⟨K,hK,?_⟩
  filter_upwards [hwall] with i hi
  obtain ⟨hcompact,hcv,h0,hw⟩ := hi
  exact ⟨⟨hcompact,hcv,⟨0,h0⟩,fun z hz ↦ (hw z hz).2.2⟩,h0,fun z hz ↦ ⟨(hw z hz).1,(hw z hz).2.1⟩⟩

theorem nested_flux_of_projected [l.IsCountablyGenerated] {r a b R L da db : ℝ}
    (hr : 0<r) (hra : r<a) (hab : a<b) (hbR : b<R) (hRL : R≤L) (haδ : 0<da) (hbδ : 0<db)
    {Z : ℝ → ℝ} (hZ : ∀ t>0, AnalyticAt ℝ Z t)
    (hode : ∀ t ∈ Ioo a b, t^2*deriv (deriv Z) t+t*deriv Z t+(t^2-1)*Z t=0)
    (hZa : Z a=0) (hZb : Z b=0) (hda : deriv Z a≠0) (hdb : deriv Z b≠0)
    {G : ι → ℂ → ℝ} {u : ι → ℂ → ℂ}
    (hGa : ∀ᶠ i in l, AnalyticOnNhd ℝ (G i) (band a da))
    (hGb : ∀ᶠ i in l, AnalyticOnNhd ℝ (G i) (band b db))
    (hca : C2ZeroOn l (band a da) (fun i z ↦ G i z-Flux.firstMode Z ‖z‖))
    (hcb : C2ZeroOn l (band b db) (fun i z ↦ G i z-Flux.firstMode Z ‖z‖))
    (hu : ∀ i, ContinuousOn (u i) (Flux.band a b))
    (hc : TendstoUniformlyOn u (Flux.radialMode (Flux.firstMode Z)) l (Flux.band a b)) :
    WallsWithFlux l r a b R L G u := by
  classical
  have ha := hr.trans hra
  have hb := ha.trans hab
  obtain ⟨K,hK,hKi⟩ := first_profile_wall ha haδ (hZ _ ha) hZa hda hGa hca
  obtain ⟨W,hW,hWi⟩ := first_profile_wall hb hbδ (hZ _ hb) hZb hdb hGb hcb
  let Ω := fun i ↦ if IsClosed (K i) then DiskGeometry.wallGap (K i) (W i) else ∅
  have hm (i : ι) : MeasurableSet (Ω i) := by
    by_cases h : IsClosed (K i)
    · simpa [Ω,h,DiskGeometry.wallGap] using isOpen_interior.measurableSet.diff h.measurableSet
    · simp [Ω,h]
  have heq : ∀ᶠ i in l, Ω i = DiskGeometry.wallGap (K i) (W i) :=
    hKi.mono fun i hi ↦ if_pos hi.1.compact.isClosed
  have hΩ : Flux.AnnulusConvergence Ω l a b := by
    intro η he
    filter_upwards [heq,hK.gap hW η he] with i h₁ h₂
    rwa [h₁]
  obtain ⟨χ,hχ,hf⟩ := Flux.exists_cutoff_stable (k:=1) volume ha hab (fun t ht ↦ (hZ t ht).contDiffAt)
    (by simpa only [one_mul] using hode) hZa hZb hdb hm hΩ
    (lowerWall:=fun i ↦ frontier (K i)) (upperWall:=fun i ↦ frontier (W i))
    (fun _ he ↦ (hK.frontier he).mono fun i hi z hz ↦ (hi z hz).2)
    (fun _ he ↦ (hW.frontier he).mono fun i hi z hz ↦ (hi z hz).1) hu hc
  let η := min (min ((a-r)/2) ((b-a)/3)) ((R-b)/2)
  have hη : 0<η := lt_min (lt_min (by linarith) (by linarith)) (by linarith)
  have he₁ : η≤(a-r)/2 := (min_le_left ..).trans (min_le_left ..)
  have he₂ : η≤(b-a)/3 := (min_le_left ..).trans (min_le_right ..)
  have he₃ : η≤(R-b)/2 := min_le_right ..
  refine ⟨K,W,χ,hK,hW,hχ,?_⟩
  filter_upwards [hKi,hWi,hK η hη,hW η hη,hf,heq] with i hk hw hs ht hf' he
  have hkw : K i ⊆ interior (W i) := hs.2.trans ((ball_subset_closedBall.trans
    (closedBall_subset_closedBall (by linarith : a+η≤b-η))).trans ht.1)
  have hwr : W i ⊆ ball 0 R := ht.2.trans (ball_subset_ball (by linarith))
  rw [he] at hf'
  exact ⟨⟨hk.1,hw.1,hk.2.1,hkw,hwr.trans (ball_subset_closedBall.trans (closedBall_subset_closedBall hRL))⟩,
    (closedBall_subset_closedBall (by linarith)).trans hs.1,hwr,hk.2.2,hw.2.2,hf'⟩

end OneWaveLevel
