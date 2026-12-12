import OneWaveRegularRead
import Mathlib.Analysis.Calculus.ParametricIntegral

/-! # Radial differentiation of circular Fourier coefficients -/

open Set Filter Metric Topology MeasureTheory Real AddCircle
open scoped Classical
noncomputable section

namespace OneWave.Regular

attribute [local instance] period_positive

abbrev Angular := AddCircle (2*π)

def unitRay (θ : Angular) : ℂ := fourier (T:=2*π) 1 θ

@[simp] theorem norm_unitRay (θ : Angular) : ‖unitRay θ‖=1 := Circle.norm_coe _

theorem continuous_unitRay : Continuous unitRay := (fourier _).continuous

/-- Circular Fourier coefficient for an ambient field with arbitrary center. -/
def moment (u : ℂ → ℂ) (c : ℂ) (m : ℤ) (r : ℝ) :=
  fourierCoeff (fun θ : Angular ↦ u (c+r • unitRay θ)) m

private theorem parameter_integral {G : Set ℝ} (hG : IsOpen G)
    {f d : ℝ → Angular → ℂ} (hf : ContinuousOn (Function.uncurry f) (G ×ˢ univ))
    (hd : ContinuousOn (Function.uncurry d) (G ×ˢ univ))
    (hder : ∀ r ∈ G, ∀ θ, HasDerivAt (fun t ↦ f t θ) (d r θ) r)
    {r : ℝ} (hr : r ∈ G) :
    HasDerivAt (fun t ↦ ∫ θ : Angular, f t θ ∂haarAddCircle) (∫ θ : Angular, d r θ ∂haarAddCircle) r := by
  have slice {F : ℝ → Angular → ℂ} (Fh : ContinuousOn (Function.uncurry F) (G ×ˢ univ))
      {s : ℝ} (hs : s ∈ G) : Continuous (F s) :=
    Fh.comp_continuous (.prodMk_right s) (fun _ ↦ ⟨hs,trivial⟩)
  obtain ⟨δ,hδ,hsub⟩ := Metric.nhds_basis_closedBall.mem_iff.mp (hG.mem_nhds hr)
  have sub : closedBall r δ ×ˢ (univ : Set Angular) ⊆ G ×ˢ univ := Set.prod_mono hsub Subset.rfl
  obtain ⟨M,hM⟩ := ((isCompact_closedBall r δ).prod (isCompact_univ (X:=Angular))).bddAbove_image (hd.norm.mono sub)
  apply (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ:=haarAddCircle) (bound:=fun _ ↦ M)
    (F:=f) (F':=d) hδ ?_ ?_ ?_ ?_ (integrable_const M) ?_).2
  · filter_upwards [hG.mem_nhds hr] with s hs
    exact (slice hf hs).aestronglyMeasurable
  · exact (slice hf hr).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  · exact (slice hd hr).aestronglyMeasurable
  · exact Eventually.of_forall fun θ s hs ↦ hM ⟨(s,θ),⟨ball_subset_closedBall hs,trivial⟩,rfl⟩
  · exact Eventually.of_forall fun θ s hs ↦ hder s (hsub (ball_subset_closedBall hs)) θ

variable {A : Type*} [NormedAddCommGroup A] [NormedSpace ℝ A]

private def applyMoment (L : Angular → A →L[ℝ] ℂ) (u : ℂ → A) (c : ℂ) (r : ℝ) :=
  ∫ θ : Angular, L θ (u (c+r • unitRay θ)) ∂haarAddCircle

private def radialRead (L : Angular → A →L[ℝ] ℂ) (θ : Angular) : (ℂ →L[ℝ] A) →L[ℝ] ℂ :=
  (L θ).comp ((ContinuousLinearMap.apply ℝ A) (unitRay θ))

private theorem radialRead_continuous {L : Angular → A →L[ℝ] ℂ} (h : Continuous L) : Continuous (radialRead L) :=
  h.clm_comp ((ContinuousLinearMap.apply ℝ A).continuous.comp continuous_unitRay)

private theorem applyMoment_deriv {L : Angular → A →L[ℝ] ℂ} (hL : Continuous L)
    {c : ℂ} {R : ℝ} {u : ℂ → A} (hu : ContDiffOn ℝ 1 u (ball c R)) {r : ℝ} (hr : |r|<R) :
    HasDerivAt (applyMoment L u c) (applyMoment (radialRead L) (fderiv ℝ u) c r) r := by
  let G := {s : ℝ | |s|<R}
  have hG : IsOpen G := isOpen_lt continuous_abs continuous_const
  let p (t : ℝ × Angular) := c+t.1 • unitRay t.2
  have pc : Continuous p := continuous_const.add (continuous_fst.smul (continuous_unitRay.comp continuous_snd))
  have hp : MapsTo p (G ×ˢ univ) (ball c R) := by
    intro x hx
    simpa [p,mem_ball,dist_eq_norm,norm_smul,Real.norm_eq_abs] using hx.1
  have c₁ := (hL.comp continuous_snd).continuousOn.clm_apply (hu.continuousOn.comp pc.continuousOn hp)
  have c₂ := ((radialRead_continuous hL).comp continuous_snd).continuousOn.clm_apply
    ((hu.continuousOn_fderiv_of_isOpen isOpen_ball le_rfl).comp pc.continuousOn hp)
  apply parameter_integral (f:=fun r θ ↦ L θ (u (c+r • unitRay θ)))
    (d:=fun r θ ↦ radialRead L θ (fderiv ℝ u (c+r • unitRay θ))) hG c₁ c₂ _ hr
  intro s hs θ
  have hux := (hu (p (s,θ)) (hp ⟨hs,trivial⟩)).contDiffAt (isOpen_ball.mem_nhds (hp ⟨hs,trivial⟩))
  have hrad : HasDerivAt (fun t : ℝ ↦ c+t • unitRay θ) (unitRay θ) s := by
    simpa only [one_smul] using (((hasDerivAt_id' s).smul_const (unitRay θ)).const_add c)
  exact (L θ).hasFDerivAt.comp_hasDerivAt s ((hux.differentiableAt le_rfl).hasFDerivAt.comp_hasDerivAt s hrad)

private def weight (m : ℤ) (θ : Angular) : ℂ →L[ℝ] ℂ := (ContinuousLinearMap.mul ℝ ℂ) (fourier (-m) θ)

private theorem continuous_weight (m : ℤ) : Continuous (weight m) :=
  (ContinuousLinearMap.mul ℝ ℂ).continuous.comp (fourier _).continuous

def firstMoment (u : ℂ → ℂ) (c : ℂ) (m : ℤ) (r : ℝ) :=
  fourierCoeff (fun θ : Angular ↦ fderiv ℝ u (c+r • unitRay θ) (unitRay θ)) m

def secondMoment (u : ℂ → ℂ) (c : ℂ) (m : ℤ) (r : ℝ) :=
  fourierCoeff (fun θ : Angular ↦ fderiv ℝ (fderiv ℝ u) (c+r • unitRay θ) (unitRay θ) (unitRay θ)) m

theorem moment_deriv {u : ℂ → ℂ} {c : ℂ} {R r : ℝ} (hu : ContDiffOn ℝ 1 u (ball c R))
    (m : ℤ) (hr : |r|<R) : HasDerivAt (moment u c m) (firstMoment u c m r) r :=
  applyMoment_deriv (continuous_weight m) hu hr

theorem firstMoment_deriv {u : ℂ → ℂ} {c : ℂ} {R r : ℝ} (hu : ContDiffOn ℝ 2 u (ball c R))
    (m : ℤ) (hr : |r|<R) : HasDerivAt (firstMoment u c m) (secondMoment u c m r) r :=
  applyMoment_deriv (radialRead_continuous (continuous_weight m)) (hu.fderiv_of_isOpen isOpen_ball (by decide)) hr

end OneWave.Regular
