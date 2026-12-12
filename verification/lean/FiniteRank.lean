import FiniteRankTranslation

/-! # Finite measurements on the Dirichlet eigenspace

For any bounded open set, finitely many ball averages distinguish its
continuous zero-extended Helmholtz fields at a fixed frequency. The balls
can intersect the boundary. Their centers and radius depend only on the
bounded set and frequency. -/

noncomputable section
open Set Metric Filter MeasureTheory InnerProductSpace
open scoped Topology

namespace Schiffer.Rank
open WeakEnergy
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

private theorem variance {u : E → ℝ} (hu : Continuous u) (x z : E) (r : ℝ)
    (hz : (∫ y in ball z r, u y ∂μ) = 0) :
    μ.real (ball z r)*u x^2 ≤ ∫ y in ball z r, (u y-u x)^2 ∂μ := by
  have hi : IntegrableOn u (ball z r) μ :=
    (hu.continuousOn.integrableOn_compact (isCompact_closedBall _ _)).mono_set ball_subset_closedBall
  have h2 : IntegrableOn (fun y => u y ^ 2) (ball z r) μ :=
    ((hu.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall _ _)).mono_set ball_subset_closedBall
  have he (y : E) : (u y-u x)^2 = u x^2 - (2*u x)*u y + u y^2 := by ring
  simp_rw [he]
  have hC : IntegrableOn (fun _ : E => u x^2) (ball z r) μ := integrableOn_const measure_ball_lt_top.ne
  have hcross : IntegrableOn (fun y => (2*u x)*u y) (ball z r) μ := hi.const_mul _
  have hdiff : IntegrableOn (fun y => u x^2- (2*u x)*u y) (ball z r) μ := hC.sub hcross
  rw [integral_add hdiff h2, integral_sub hC hcross, setIntegral_const,integral_const_mul,hz]
  rw [smul_eq_mul,mul_zero,sub_zero]
  exact le_add_of_nonneg_right (integral_nonneg (fun y => sq_nonneg (u y)))

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] in
private theorem ball_shift {u : E → ℝ} (x : E) (r : ℝ) :
    (∫ y in ball x r, (u y-u x)^2 ∂μ) = ∫ z in ball 0 r, (u (x+z)-u x)^2 ∂μ := by
  have he : (fun z => x+z) ⁻¹' ball x r = ball 0 r := by ext; simp [mem_ball,dist_eq_norm]
  simpa only [he] using ((measurePreserving_add_left μ x).setIntegral_preimage_emb
    (MeasurableEquiv.addLeft x).measurableEmbedding (fun y => (u y-u x)^2) (ball x r)).symm

private theorem averaged_translation {k : ℝ} {U : Set E} {u : E → ℝ} (hu : Field k U u)
    (hc : HasCompactSupport u) {r : ℝ} (_hr : 0 < r) :
    Integrable (fun x => ∫ z in ball (0:E) r, (u (x+z)-u x)^2 ∂μ) μ ∧
    (∫ x, ∫ z in ball (0:E) r, (u (x+z)-u x)^2 ∂μ ∂μ) ≤
      μ.real (ball (0:E) r) * (r^2 * (k^2 * ∫ x, u x^2 ∂μ)) := by
  let ν := μ.restrict (ball (0:E) r)
  let F := fun x z : E => (u (x+z)-u x)^2
  let C := r^2 * (k^2 * ∫ x, u x^2 ∂μ)
  have hmass : 0 ≤ k^2 * ∫ x, u x^2 ∂μ := mul_nonneg (sq_nonneg _) (integral_nonneg fun _ =>sq_nonneg _)
  have bound (z : E) (hz : z ∈ ball (0:E) r) : ∫ x, F x z ∂μ ≤ C :=
    (translation μ hu hc z).trans (mul_le_mul_of_nonneg_right
      (pow_le_pow_left₀ (norm_nonneg _) (by simpa [mem_ball] using (mem_ball.mp hz).le) 2) hmass)
  have hcont : Continuous (Function.uncurry F) := ((hu.continuous.comp (continuous_fst.add continuous_snd)).sub
    (hu.continuous.comp continuous_fst)).pow 2
  have hIu : Integrable (fun x => u x^2) μ := by
    simpa only [sq] using (hu.continuous.mul hu.continuous).integrable_of_hasCompactSupport (hc.mul_right (f' := u))
  have hI : Integrable (Function.uncurry F) (μ.prod ν) := by
    apply (integrable_prod_iff' hcont.aestronglyMeasurable).mpr
    constructor
    · apply ae_of_all
      intro z
      have hz := ((measurePreserving_add_right μ z).integrable_comp hIu.aestronglyMeasurable).mpr hIu
      apply ((hz.add hIu).const_mul 2).mono' (((hu.continuous.comp (continuous_id.add continuous_const)).sub hu.continuous).pow 2).aestronglyMeasurable
      apply ae_of_all
      intro x
      change ‖(u (x+z)-u x)^2‖ ≤ 2*(u (x+z)^2+u x^2)
      rw [Real.norm_of_nonneg (sq_nonneg _)]
      nlinarith only [sq_nonneg (u (x+z)+u x)]
    · change Integrable (fun z => ∫ x, ‖F x z‖ ∂μ) ν
      have hnn x z : ‖F x z‖ = F x z := Real.norm_of_nonneg (sq_nonneg _)
      simp_rw [hnn]
      apply (integrableOn_const (μ := μ) (s := ball (0:E) r) (C := C) measure_ball_lt_top.ne).mono'
        hcont.stronglyMeasurable.integral_prod_left'.aestronglyMeasurable
      filter_upwards [ae_restrict_mem (μ := μ) (isOpen_ball (x := (0:E)) (ε := r)).measurableSet] with z hz
      exact (Real.norm_of_nonneg (integral_nonneg fun x => sq_nonneg (u (x+z)-u x))).le.trans (bound z hz)
  refine ⟨hI.integral_prod_left,?_⟩
  change (∫ x, ∫ z, F x z ∂ν ∂μ) ≤ _
  rw [integral_integral_swap hI]
  have H := integral_mono_ae hI.integral_prod_right (integrableOn_const (μ := μ) (s := ball (0:E) r) (C := C) measure_ball_lt_top.ne)
    ((ae_restrict_mem (μ := μ) (isOpen_ball (x := (0:E)) (ε := r)).measurableSet).mono bound)
  simpa only [ν,Function.uncurry_apply_pair,setIntegral_const,smul_eq_mul] using H

/-- A finite list of linear integral tests detects a real Dirichlet
eigenfunction of a fixed bounded open set. -/
theorem finite_tests (U : Set E) (hU : Bornology.IsBounded U) (k : ℝ) :
    ∃ r > 0, ∃ centers : Finset E, ∀ u : E → ℝ, Field k U u →
      (∀ z ∈ centers, (∫ x in ball z r, u x ∂μ) = 0) → u = 0 := by
  classical
  let d := (2:ℝ)^Module.finrank ℝ E
  have : ContinuousAt (fun t : ℝ => d*(2*t)^2*k^2) 0 := by fun_prop
  have ht : ∀ᶠ t in 𝓝[>] (0:ℝ), 0 < t := self_mem_nhdsWithin
  obtain ⟨r, hr, hsmall⟩ := (ht.and
    ((this.eventually_lt_const (show d*(2*0)^2*k^2 < 1 by simp)).filter_mono nhdsWithin_le_nhds)).exists
  have hr' : 0 < r := hr
  obtain ⟨Z,_,hZ,hcover⟩ := hU.isCompact_closure.finite_cover_balls hr'
  refine ⟨r,hr',hZ.toFinset,?_⟩
  intro u hu hzero
  have hcu : HasCompactSupport u := HasCompactSupport.of_support_subset_isCompact hU.isCompact_closure (fun x hx =>
    subset_closure (by by_contra h; exact hx (hu.exterior x h)))
  have hmassI : HasCompactSupport (fun x => u x^2) := by simpa only [sq] using hcu.mul_right (f' := u)
  have hrad : 0 < 2*r := by linarith
  have he (a : E) (s : ℝ) (hs : 0 < s) : μ.real (ball a s) = s^Module.finrank ℝ E * μ.real (ball (0:E) 1) := by
    simp only [Measure.real_def,μ.addHaar_ball_of_pos a hs, ENNReal.toReal_mul,ENNReal.toReal_ofReal (pow_nonneg hs.le _)]
  have hpoint (x : E) : μ.real (ball (0:E) r)*u x^2 ≤ ∫ z in ball (0:E) (2*r), (u (x+z)-u x)^2 ∂μ := by
    by_cases hx : x ∈ closure U
    · obtain ⟨z,hz,hx'⟩ := mem_iUnion₂.mp (hcover hx)
      have sub : ball z r ⊆ ball x (2*r) := ball_subset_ball' (by rw [dist_comm]; linarith [mem_ball.mp hx'])
      rw [← ball_shift μ x (2*r),he 0 r hr',← he z r hr']
      refine (variance μ hu.continuous x z r (hzero z (hZ.mem_toFinset.mpr hz))).trans
        (setIntegral_mono_set ?_ (ae_of_all _ fun y => sq_nonneg (u y-u x)) sub.eventuallyLE)
      exact (((hu.continuous.sub continuous_const).pow 2).continuousOn.integrableOn_compact
        (isCompact_closedBall _ _)).mono_set ball_subset_closedBall
    · rw [hu.exterior x (fun h => hx (subset_closure h))]
      simp only [zero_pow (by decide : 2 ≠ 0),mul_zero,sub_zero]
      exact integral_nonneg fun _ => sq_nonneg _
  have h : μ.real (ball (0:E) r)*(∫ x, u x^2 ∂μ) ≤ μ.real (ball (0:E) (2*r))*((2*r)^2*(k^2*∫ x, u x^2 ∂μ)) := by
    rw [← integral_const_mul]
    obtain ⟨hint, hbound⟩ := averaged_translation μ hu hcu hrad
    apply le_trans _ hbound
    exact integral_mono_of_nonneg (ae_of_all _ fun x => mul_nonneg measureReal_nonneg (sq_nonneg (u x)))
      hint (ae_of_all _ hpoint)
  have hV : 0 < μ.real (ball (0:E) r) := ENNReal.toReal_pos (measure_ball_pos μ _ hr').ne' measure_ball_lt_top.ne
  have hscale : μ.real (ball (0:E) (2*r)) = d * μ.real (ball (0:E) r) := by rw [he _ _ hrad,he _ _ hr',mul_pow]; dsimp [d]; ring
  rw [hscale] at h
  by_contra hn
  obtain ⟨x,hx⟩ := Function.ne_iff.mp hn
  have hpos := (hu.continuous.pow 2).integral_pos_of_hasCompactSupport_nonneg_nonzero (μ := μ)
    hmassI (fun _ => sq_nonneg _) (pow_ne_zero 2 hx)
  have hlt := mul_lt_mul_of_pos_right hsmall (mul_pos hV hpos)
  nlinarith only [h, hlt]

end Schiffer.Rank
