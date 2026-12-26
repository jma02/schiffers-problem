import OneWaveLevelFlux
import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-! # Nonvanishing between two simple radial walls -/

noncomputable section
open Set Filter Metric Topology OneWave

namespace OneWaveLevel

private theorem norm_ray {w : ℂ} (hw : ‖w‖ = 1) {r : ℝ} (hr : 0 ≤ r) :
    ‖r • w‖ = r := by simp [hw, Real.norm_eq_abs, abs_of_nonneg hr]

private theorem reference_ray (Z : ℝ → ℝ) {w : ℂ} (hw : ‖w‖ = 1) {r : ℝ} (hr : 0 < r) :
    Flux.radialMode (Flux.firstMode Z) (r • w) = Z r • w := by
  rw [Flux.radialMode, Flux.firstMode, norm_ray hw hr.le, smul_smul, div_mul_cancel₀ _ hr.ne']

/-- A closed wall containing the first end of a radial segment in its interior
and excluding its other end intersects that segment on its frontier. -/
private theorem ray_hits_wall {S : Set ℂ} (hS : IsClosed S) {w : ℂ} {p q : ℝ} (hpq : p ≤ q)
    (hp : p • w ∈ interior S) (hq : q • w ∉ S) : ∃ t ∈ Icc p q, t • w ∈ frontier S := by
  by_contra! hn
  let ray : ℝ → ℂ := fun t ↦ t • w
  have hcont : Continuous ray := continuous_id.smul continuous_const
  have hcover : Icc p q ⊆ ray ⁻¹' interior S ∪ ray ⁻¹' Sᶜ := by
    intro t ht
    by_cases hs : ray t ∈ S
    · exact Or.inl (by by_contra hi; exact hn t ht ⟨subset_closure hs, hi⟩)
    · exact Or.inr hs
  obtain ⟨_, _, hi, ho⟩ := isPreconnected_Icc (ray ⁻¹' interior S) (ray ⁻¹' Sᶜ)
    (isOpen_interior.preimage hcont) (hS.isOpen_compl.preimage hcont) hcover
    ⟨p, left_mem_Icc.mpr hpq, hp⟩ ⟨q, right_mem_Icc.mpr hpq, hq⟩
  exact ho (interior_subset hi)

/-- Two zero values on one ray force the secant slope of the reference
profile to be no greater in absolute value than the derivative error. -/
private theorem ordered_ray_zeros {Z : ℝ → ℝ} {u : ℂ → ℂ} {w : ℂ} (hw : ‖w‖ = 1)
    {p q ε : ℝ} (hpq : p < q) (hp : 0 < p) (hZ : ∀ t>0, AnalyticAt ℝ Z t)
    (hlarge : ∀ t ∈ Ioo p q, ε < |deriv Z t|)
    (hreg : ∀ t ∈ Icc p q, DifferentiableAt ℝ (fun z ↦ u z - Flux.radialMode (Flux.firstMode Z) z) (t • w))
    (hbound : ∀ t ∈ Icc p q, ‖fderiv ℝ (fun z ↦ u z - Flux.radialMode (Flux.firstMode Z) z) (t • w)‖ ≤ ε)
    (h₁ : u (p • w) = 0) (h₂ : u (q • w) = 0) : False := by
  let e := fun z ↦ u z - Flux.radialMode (Flux.firstMode Z) z
  have hray (t : ℝ) : HasDerivAt (fun r : ℝ ↦ r • w) w t := by
    simpa using (hasDerivAt_id' t).smul_const w
  have he := norm_image_sub_le_of_norm_deriv_le_segment'
    (f := fun t ↦ e (t • w)) (f' := fun t ↦ fderiv ℝ e (t • w) w)
    (a := p) (b := q) (C := ε)
    (fun t ht ↦ ((hreg t ht).hasFDerivAt.comp_hasDerivAt t (hray t)).hasDerivWithinAt)
    (fun t ht ↦ by simpa [hw] using
      (fderiv ℝ e (t • w)).le_of_opNorm_le (hbound t (Ico_subset_Icc_self ht)) w)
    q (right_mem_Icc.mpr hpq.le)
  have heq (t : ℝ) (ht : 0 < t) (hu : u (t • w) = 0) : e (t • w) = -(Z t • w) := by
    change u (t • w) - _ = _
    rw [hu, reference_ray Z hw ht, zero_sub]
  change ‖e (q • w) - e (p • w)‖ ≤ _ at he
  rw [heq p hp h₁, heq q (hp.trans hpq) h₂, neg_sub_neg, ← sub_smul, norm_smul, hw,
    mul_one, Real.norm_eq_abs, abs_sub_comm (Z p)] at he
  obtain ⟨t, ht, hd⟩ := exists_deriv_eq_slope Z hpq
    (fun r hr ↦ (hZ r (hp.trans_le hr.1)).continuousAt.continuousWithinAt)
    (fun r hr ↦ (hZ r (hp.trans hr.1)).differentiableAt.differentiableWithinAt)
  have hgt := hlarge t ht
  rw [hd, abs_div, abs_of_pos (sub_pos.mpr hpq), lt_div_iff₀ (sub_pos.mpr hpq)] at hgt
  exact hgt.not_ge he

variable {ι : Type*} {l : Filter ι} {a b : ℝ} {Z : ℝ → ℝ} {u : ι → ℂ → ℂ}

/-- In a fixed collar of a simple radial zero, each ray has at most one
zero of the perturbed field. A zero wall therefore exhausts that collar's
zero set. -/
private theorem simple_collar {j : ℝ} (ha : 0 < a) (hab : a < b) (hj : j ∈ Icc a b)
    (hZ : ∀ t>0, AnalyticAt ℝ Z t) (hdj : deriv Z j ≠ 0)
    (hu : ∀ i, AnalyticOnNhd ℝ (u i) (Flux.band a b))
    (hc : C2ZeroOn l (Flux.band a b) (fun i z ↦ u i z - Flux.radialMode (Flux.firstMode Z) z))
    {S : ι → Set ℂ} (hS : Sandwich l j S) :
    ∃ d > 0, d ≤ (b-a)/4 ∧ ∀ᶠ i in l, IsClosed (S i) →
      (∀ z ∈ frontier (S i), u i z = 0) →
      ∀ z : ℂ, ‖z‖ ∈ Icc (j-d) (j+d) → u i z = 0 → z ∈ frontier (S i) := by
  let ε := |deriv Z j| / 2
  have hε : 0 < ε := half_pos (abs_pos.mpr hdj)
  have hderiv : ContinuousAt (fun t ↦ |deriv Z t|) j :=
    (hZ j (ha.trans_le hj.1)).deriv.continuousAt.abs
  obtain ⟨R, hR, hlarge⟩ := Metric.mem_nhds_iff.mp
    (hderiv (lt_mem_nhds (show ε < |deriv Z j| by dsimp [ε]; linarith [abs_pos.mpr hdj])))
  let d := min (min (R/2) (a/2)) (min 1 ((b-a)/4))
  have hd : 0 < d := lt_min (lt_min (half_pos hR) (half_pos ha)) (lt_min one_pos (by linarith))
  have hdR : d ≤ R/2 := (min_le_left ..).trans (min_le_left ..)
  have hda : d ≤ a/2 := (min_le_left ..).trans (min_le_right ..)
  have hd1 : d ≤ 1 := (min_le_right ..).trans (min_le_left ..)
  have hp : 0 < j-d := by linarith [hj.1]
  let J := Icc (j-d) (j+d)
  have hrad {t : ℝ} (ht : t ∈ J) : ε < |deriv Z t| := by
    apply hlarge
    rw [mem_ball, Real.dist_eq, abs_lt]
    constructor <;> linarith [ht.1, ht.2]
  refine ⟨d, hd, (min_le_right ..).trans (min_le_right ..), ?_⟩
  filter_upwards [hS d hd, hc ε hε] with i hs he
  intro hclosed hwall z hz hzero
  let w := ‖z‖⁻¹ • z
  have hzpos := hp.trans_le hz.1
  have hw : ‖w‖ = 1 := by
    rw [show ‖w‖ = ‖‖z‖⁻¹‖ * ‖z‖ from norm_smul .., Real.norm_eq_abs,
      abs_of_pos (inv_pos.mpr hzpos), inv_mul_cancel₀ hzpos.ne']
  have hzray : ‖z‖ • w = z := by
    rw [show ‖z‖ • w = (‖z‖ * ‖z‖⁻¹) • z from smul_smul .., mul_inv_cancel₀ hzpos.ne', one_smul]
  obtain ⟨s, hsJ, hsF⟩ := ray_hits_wall hclosed (w := w) (by linarith : j-d ≤ j+d)
    (hs.1 (mem_closedBall_zero_iff.mpr (norm_ray hw hp.le).le)) (by
      intro h
      have ht := mem_ball_zero_iff.mp (hs.2 h)
      rw [norm_ray hw (by linarith : 0 ≤ j+d)] at ht
      exact ht.false)
  have hband {t : ℝ} (ht : t ∈ J) : t • w ∈ Flux.band a b := by
    have hr := norm_ray hw (hp.trans_le ht.1).le
    refine ⟨mem_closedBall_zero_iff.mpr ?_, ?_⟩
    · rw [hr]; linarith [hj.2, ht.2]
    · change a / 2 ≤ ‖t • w‖
      rw [hr]; linarith [hj.1, ht.1]
  let e := fun z ↦ u i z - Flux.radialMode (Flux.firstMode Z) z
  have hreg {t : ℝ} (ht : t ∈ J) : DifferentiableAt ℝ e (t • w) := by
    have hn := (norm_ray hw (hp.trans_le ht.1).le).symm ▸ hp.trans_le ht.1
    have hnorm := analytic_norm (norm_pos_iff.mp hn)
    have hprofile : AnalyticAt ℝ (Flux.firstMode Z) ‖t • w‖ :=
      (hZ _ hn).div analyticAt_id hn.ne'
    exact ((hu i _ (hband ht)).sub ((hprofile.comp hnorm).fun_smul analyticAt_id)).differentiableAt
  have hbound {t : ℝ} (ht : t ∈ J) : ‖fderiv ℝ e (t • w)‖ ≤ ε := by
    have h := he _ (hband ht) 1 (by decide)
    rwa [← norm_iteratedFDeriv_fderiv, norm_iteratedFDeriv_zero] at h
  have huniq {p q : ℝ} (hpJ : p ∈ J) (hqJ : q ∈ J) (hpq : p < q)
      (h₁ : u i (p • w) = 0) (h₂ : u i (q • w) = 0) : False := by
    have hsub : Icc p q ⊆ J := Icc_subset_Icc hpJ.1 hqJ.2
    exact ordered_ray_zeros hw hpq (hp.trans_le hpJ.1) hZ
      (fun _ ht ↦ hrad (hsub (Ioo_subset_Icc_self ht)))
      (fun _ ht ↦ hreg (hsub ht)) (fun _ ht ↦ hbound (hsub ht)) h₁ h₂
  have hzu : u i (‖z‖ • w) = 0 := hzray.symm ▸ hzero
  rcases lt_trichotomy s ‖z‖ with h | h | h
  · exact (huniq hsJ hz h (hwall _ hsF) hzu).elim
  · rwa [h, hzray] at hsF
  · exact (huniq hz hsJ h hzu (hwall _ hsF)).elim

/-- Uniform first-order control near both simple radial walls and uniform
value control between them exclude every further zero in the open gap. -/
theorem eventually_nonzero_wallGap {L : ℝ} {K W : ι → Set ℂ}
    (ha : 0 < a) (hab : a < b) (hZ : ∀ t>0, AnalyticAt ℝ Z t)
    (hpos : ∀ t ∈ Ioo a b, 0 < Z t) (hda : deriv Z a ≠ 0) (hdb : deriv Z b ≠ 0)
    (hu : ∀ i, AnalyticOnNhd ℝ (u i) (Flux.band a b))
    (hc : C2ZeroOn l (Flux.band a b) (fun i z ↦ u i z - Flux.radialMode (Flux.firstMode Z) z))
    (hK : Sandwich l a K) (hW : Sandwich l b W) :
    ∀ᶠ i in l, DiskGeometry.Nested L (K i) (W i) →
      (∀ z ∈ frontier (K i), u i z = 0) → (∀ z ∈ frontier (W i), u i z = 0) →
      ∀ z ∈ DiskGeometry.wallGap (K i) (W i), u i z ≠ 0 := by
  obtain ⟨d, hd, hd', hk⟩ := simple_collar ha hab (left_mem_Icc.mpr hab.le) hZ hda hu hc hK
  obtain ⟨e, he, he', hw⟩ := simple_collar ha hab (right_mem_Icc.mpr hab.le) hZ hdb hu hc hW
  let M := Icc (a+d) (b-e)
  have hM : M ⊆ Ioo a b := fun t ht ↦ ⟨by linarith [ht.1], by linarith [ht.2]⟩
  have hne : M.Nonempty := nonempty_Icc.mpr (by linarith)
  obtain ⟨m, hm, hmin⟩ := isCompact_Icc.exists_isMinOn hne (f := Z)
    (fun t ht ↦ (hZ t (ha.trans (hM ht).1)).continuousAt.continuousWithinAt)
  have hmpos := hpos m (hM hm)
  filter_upwards [hk, hw, hK d hd, hW e he, hc (Z m/2) (half_pos hmpos)] with i hki hwi hks hws hclose
  intro hn hzK hzW z hz hz0
  have hl : a-d < ‖z‖ := lt_of_not_ge (fun h ↦ hz.2 (interior_subset (hks.1 (mem_closedBall_zero_iff.mpr h))))
  have hr : ‖z‖ < b+e := mem_ball_zero_iff.mp (hws.2 (interior_subset hz.1))
  by_cases hin : ‖z‖ ≤ a+d
  · have hclosed := hn.inner.compact.isClosed
    exact hz.2 (hclosed.frontier_subset (hki hclosed hzK z ⟨hl.le, hin⟩ hz0))
  by_cases hout : b-e ≤ ‖z‖
  · exact (hwi hn.outer.compact.isClosed hzW z ⟨hout, hr.le⟩ hz0).2 hz.1
  have hzM : ‖z‖ ∈ M := ⟨le_of_not_ge hin, le_of_not_ge hout⟩
  have hzrad := hM hzM
  have hzpos := ha.trans hzrad.1
  have hband : z ∈ Flux.band a b :=
    ⟨mem_closedBall_zero_iff.mpr (by linarith [hzrad.2]), by change a/2 ≤ ‖z‖; linarith [hzrad.1]⟩
  have hval := hclose z hband 0 (by decide)
  rw [norm_iteratedFDeriv_zero] at hval
  change ‖u i z - Flux.radialMode (Flux.firstMode Z) z‖ ≤ _ at hval
  rw [hz0, zero_sub, norm_neg, Flux.radialMode, norm_smul, Flux.firstMode, Real.norm_eq_abs,
    abs_div, abs_of_pos (hpos _ hzrad), abs_of_pos hzpos, div_mul_cancel₀ _ hzpos.ne'] at hval
  linarith [isMinOn_iff.mp hmin _ hzM]

end OneWaveLevel
