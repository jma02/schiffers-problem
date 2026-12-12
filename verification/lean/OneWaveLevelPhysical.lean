import OneWaveLevelFlux

/-! # Two moving walls obtained from a complex physical field -/

open Set Filter Metric Topology OneWave
noncomputable section

namespace OneWaveLevel

variable {ι : Type*} {l : Filter ι}

theorem C2ZeroOn.uniform {S : Set ℂ} {u : ι → ℂ → ℂ} {f : ℂ → ℂ}
    (h : C2ZeroOn l S (fun i z ↦ u i z-f z)) : TendstoUniformlyOn u f l S := by
  apply Metric.tendstoUniformlyOn_iff.mpr
  intro ε he
  filter_upwards [h (ε/2) (half_pos he)] with i hi x hx
  rw [dist_comm,dist_eq_norm]
  have H := hi x hx 0 (by decide)
  rw [norm_iteratedFDeriv_zero] at H
  exact H.trans_lt (by linarith)

private theorem C2ZeroOn.realPart {S : Set ℂ} {f : ι → ℂ → ℂ}
    (h : C2ZeroOn l S f) (ha : ∀ᶠ i in l, AnalyticOnNhd ℝ (f i) S) :
    C2ZeroOn l S (fun i x ↦ (f i x).re) := by
  intro ε he
  filter_upwards [ha,h ε he] with i hi hε x hx n hn
  change ‖iteratedFDeriv ℝ n (Complex.reCLM ∘ f i) x‖ ≤ ε
  rw [Complex.reCLM.iteratedFDeriv_comp_left ((hi x hx).contDiffAt (n := (n:WithTop ℕ∞))) le_rfl]
  have hR : ‖Complex.reCLM‖ ≤ 1 := Complex.reCLM.opNorm_le_bound zero_le_one
    (fun z ↦ by simpa [Real.norm_eq_abs] using Complex.abs_re_le_norm z)
  exact (Complex.reCLM.norm_compContinuousMultilinearMap_le _).trans
    ((mul_le_of_le_one_left (norm_nonneg _) hR).trans (hε x hx n hn))

theorem C2ZeroOn.project {a b : ℝ} (ha : 0<a) {Z : ℝ → ℝ} (hZ : ∀ t>0, AnalyticAt ℝ Z t)
    {u : ι → ℂ → ℂ} (hu : ∀ᶠ i in l, AnalyticOnNhd ℝ (u i) (Flux.band a b))
    (hC : C2ZeroOn l (Flux.band a b) (fun i z ↦ u i z-Flux.radialMode (Flux.firstMode Z) z)) :
    C2ZeroOn l (Flux.band a b) (fun i z ↦ (u i z/z).re-Flux.firstMode Z ‖z‖) := by
  let S := Flux.band a b
  let f := Flux.firstMode Z
  let v := Flux.radialMode f
  have hcpt : IsCompact S := (isCompact_closedBall (0:ℂ) (b+1)).inter_right (isClosed_le continuous_const continuous_norm)
  have hpos {z : ℂ} (hz : z ∈ S) : 0<‖z‖ := (half_pos ha).trans_le hz.2
  have hA : AnalyticOnNhd ℝ v S := by
    intro z hz
    have h₁ : AnalyticAt ℝ f ‖z‖ := (hZ _ (hpos hz)).div analyticAt_id (hpos hz).ne'
    exact (h₁.comp (analytic_norm (norm_pos_iff.mp (hpos hz)))).smul analyticAt_id
  have hI : AnalyticOnNhd ℝ (fun z : ℂ ↦ z⁻¹) S := fun _ hx ↦ analyticAt_id.inv (norm_pos_iff.mp (hpos hx))
  have hA' : ∀ᶠ i in l, AnalyticOnNhd ℝ (fun z ↦ u i z-v z) S := hu.mono fun i hi ↦ hi.sub hA
  have hc := (hC.mul_fixed hcpt hI hA').realPart (hA'.mono fun i hi ↦ hI.mul hi)
  intro ε he
  filter_upwards [hc ε he] with i hi z hz n hn
  have eqn : (fun y ↦ (u i y/y).re-Flux.firstMode Z ‖y‖) =ᶠ[𝓝 z]
      (fun y ↦ (y⁻¹*(u i y-v y)).re) := by
    filter_upwards [eventually_ne_nhds (norm_pos_iff.mp (hpos hz))] with y hy
    have hdiv : y⁻¹*(u i y-v y)=u i y/y-(f ‖y‖:ℂ) := by
      simp only [v,Flux.radialMode,Complex.real_smul,div_eq_mul_inv,mul_sub]
      field_simp
    simp [hdiv,f]
  rw [(eqn.iteratedFDeriv ℝ n).self_of_nhds]
  exact hi z hz n hn

/-- A single complex C² convergence assumption gives both walls of the
projected physical field and the nonzero volume factor between them. -/
theorem nested_flux [l.IsCountablyGenerated] {r a b R L : ℝ}
    (hr : 0<r) (hra : r<a) (hab : a<b) (hbR : b<R) (hRL : R≤L)
    {Z : ℝ → ℝ} (hZ : ∀ t>0, AnalyticAt ℝ Z t)
    (hode : ∀ t ∈ Ioo a b, t^2*deriv (deriv Z) t+t*deriv Z t+(t^2-1)*Z t=0)
    (hZa : Z a=0) (hZb : Z b=0) (hda : deriv Z a≠0) (hdb : deriv Z b≠0)
    {u : ι → ℂ → ℂ} (hu : ∀ i, AnalyticOnNhd ℝ (u i) (Flux.band a b))
    (hC : C2ZeroOn l (Flux.band a b) (fun i z ↦ u i z-Flux.radialMode (Flux.firstMode Z) z)) :
    WallsWithFlux l r a b R L (fun i z ↦ (u i z/z).re) u := by
  have ha := hr.trans hra
  let δ := min (a/4) (1/2)
  have hδ : 0<δ := lt_min (by positivity) (by norm_num)
  have hd₁ : δ≤a/4 := min_le_left ..
  have hd₂ : δ≤1/2 := min_le_right ..
  have sub (j : ℝ) (hj : j ∈ Icc a b) : band j δ ⊆ Flux.band a b := by
    intro z hz
    exact ⟨mem_closedBall_zero_iff.mpr (by linarith [hz.2,hj.2]),
      by change a/2≤‖z‖; linarith [hz.1,hj.1]⟩
  have hA (i : ι) : AnalyticOnNhd ℝ (fun z ↦ (u i z/z).re) (Flux.band a b) := by
    intro z hz
    exact (Complex.reCLM.analyticAt _).comp ((hu i z hz).div analyticAt_id (norm_pos_iff.mp ((half_pos ha).trans_le hz.2)))
  have H := hC.project ha hZ (Eventually.of_forall hu)
  have ha' : a ∈ Icc a b := ⟨le_rfl,hab.le⟩
  have hb' : b ∈ Icc a b := ⟨hab.le,le_rfl⟩
  exact nested_flux_of_projected hr hra hab hbR hRL hδ hδ hZ hode hZa hZb hda hdb
    (Eventually.of_forall fun i ↦ (hA i).mono (sub a ha'))
    (Eventually.of_forall fun i ↦ (hA i).mono (sub b hb'))
    (fun ε he ↦ (H ε he).mono fun i hi z hz ↦ hi z (sub a ha' hz))
    (fun ε he ↦ (H ε he).mono fun i hi z hz ↦ hi z (sub b hb' hz))
    (fun i ↦ (hu i).continuousOn) hC.uniform

end OneWaveLevel
