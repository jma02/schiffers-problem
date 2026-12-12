import OneWaveCharts
import OneWaveReference
import OneWaveContinuationRegular
import OneWaveHankelSeparation
import OneWaveRegularInterior

/-!
# Realizing all the fixed-radius hypotheses

Choose the two simple reference zeros and both continuation radii,
the incident Herglotz field and the single outgoing coefficient. The
only data still to be supplied here are the radiation of the normalized
series and the response of an isolated disk. No other physical or
radial hypotheses enter the result.
-/

open Set Metric Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave.Observation
open DiskGeometry

open Angular Derivative Hankel Reference Real

theorem total_analytic {L h : ℝ} (E : Emitter h) (v : Coefficients × Regular L) :
    AnalyticOnNhd ℝ (total h L v) ((closedBall 0 h)ᶜ ∩ ball 0 L) := by
  intro z hz
  exact (Regular.interior_equation v.2 hz.2).1.add ((E v.1).analytic _ hz.1)

theorem central_identity {L h : ℝ} (hh : 0 < h) (β θ : ℝ) :
    EqOn (total h L (firstOutgoing H h β,target (plane L 0) β θ))
      (Flux.radialMode (Flux.firstMode (profile (realH 1) β))) ((closedBall 0 h)ᶜ ∩ ball 0 L) := by
  intro z hz
  rw [total_eq]
  have hp := show h < ‖z‖ by simpa only [mem_compl_iff,mem_closedBall,dist_zero_right,not_le] using hz.1
  exact reference_total (nonzero 1 hh) (fun _ ht => regular 1 ht)
    (plane_continuous L 0) (fun t _ h => central_plane t h) β θ (ball_subset_closedBall hz.2)
    (hh.trans hp)

theorem pair_of_sources {M : Single} (m : Isolated M) (emit : ∀ h, 0 < h → h ≤ 1 → Emitter h)
    (θ : ℝ) : ∃ L, Pair L θ := by
  obtain ⟨a,⟨ha,ha',_,hZa,hda,b,hb,hab,hZb,hdb⟩,sep⟩ := (roots.and separation).exists
  let β := -(realH 1 a).re/(realH 1 a).im
  let Z := profile (realH 1) β
  let r := annulus ha hab
  let L := diskRadius ha hab
  have hp := ha.trans hab
  have hh : 0 < r.inner := r.positive
  have hsmall : r.inner < a/2 := by
    change a^2/(4*b) < a/2
    rw [div_lt_iff₀ (by positivity)]
    nlinarith [mul_pos ha (sub_pos.mpr hab)]
  have hh' := (show r.inner ≤ 1 by linarith only [hsmall,ha'])
  have E := emit r.inner hh hh'
  obtain ⟨hi,hb',hR,s,hs,sr,hJ,hj⟩ := choose_radii ha hab
  have hL : 0 < L := (hp.trans hb').trans hR
  have hs' : s ∈ Ioo 0 L := ⟨(half_pos hL).trans hs.1,hs.2⟩
  have hZ (t : ℝ) (ht : 0 < t) : AnalyticAt ℝ Z t := profile_analytic (real_analytic 1 ht) β
  have hode (t : ℝ) (ht : t ∈ Ioo a b) :
      t^2*deriv (deriv Z) t + t*deriv Z t + (t^2-1)*Z t = 0 :=
    profile_equation (fun _ hy => real_analytic 1 hy) (ha.trans ht.1)
      (order_one_equation t (ha.trans ht.1)) β
  have hg : Flux.band a b ⊆ (closedBall 0 r.inner)ᶜ ∩ ball (0:ℂ) L := by
    intro z hz
    have ho : 2*b < L := hR
    have hm : b+1 < L := by linarith only [hb.1,ho]
    exact ⟨by rw [mem_compl_iff,mem_closedBall,dist_zero_right,not_le]; exact hsmall.trans_le hz.2,
      mem_ball.mpr ((mem_closedBall.mp hz.1).trans_lt hm)⟩
  let data (j : ℝ) (hp : 0 < j) (hin : j ∈ ({a,b}:Set ℝ)) (hz : Z j = 0) (hd : deriv Z j ≠ 0) :=
    regular_radialData r hp hs' sr (hj j hin).1 (hj j hin).2 hJ outgoing.toHankelAnalytic
      (fun _ ht => regular 1 ht) (plane_continuous L 0) (fun t _ h => central_plane t h) β θ
      hd hz (hZ j hp).differentiableAt.hasDerivAt (total r.inner L) (fun v z _ => total_eq v z)
  refine ⟨L,?_⟩
  refine pair_of_fixed_expansions (charts m hL.le hh hh' E θ) (H:=realH) M
    (central_reads m hL.le hh hh' E θ) (local_reads m hL.le hh hh' E θ) κ_ne
    amplitude_expansion zero_outgoing continuous_H (center_value m hL.le hh hh' E θ)
    (fields m hL.le hh hh' E θ) (fun _ hz => central_plane θ hz)
    (mode_continuous β) (target:=target (plane L 0) β θ) rfl (ρ:=r) (r:=r.inner)
    hi hh hi hab hb' hR.le (sources m hL.le hh hh' E θ) (fun n _ ht => nonzero n ht)
    (sep b hb) (normalized_limit hh ha) (normalized_limit hh hp) (β:=β) hZa
    (c:=firstOutgoing H r.inner β) (data a ha (by simp) hZa hda) (data b hp (by simp) hZb hdb)
    hZ hode hZa hZb hda hdb (isClosed_closedBall.isOpen_compl.inter isOpen_ball)
    hg (total_analytic E) ?_ (central_identity hh β θ)
  intro z hz
  have hz' : r.inner < ‖z‖ := by
    simpa only [mem_compl_iff,mem_closedBall,dist_zero_right,not_le] using hz.1
  exact total_linear hh L z hz'.le

end OneWave.Observation
