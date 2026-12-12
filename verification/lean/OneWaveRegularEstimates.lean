import OneWaveRegularInterior
import OneWaveLevelParameter

/-! # Interior derivative estimates and smooth angular traces of regular waves -/

open Set Metric Filter Topology InnerProductSpace Real AddCircle
noncomputable section

namespace OneWave.Regular

private def valueLinear (L : ℝ) : Regular L →ₗ[ℝ] (ℂ → ℂ) :=
  LinearMap.pi fun z ↦ ((eval L z).restrictScalars ℝ).toLinearMap

theorem derivative_bound {L : ℝ} {K : Set ℂ} (hK : IsCompact K) (sub : K ⊆ ball 0 L) (n : ℕ) :
    ∃ C ≥ (0:ℝ), ∀ z ∈ K, ∀ F : Regular L, ‖iteratedFDeriv ℝ n (value F) z‖ ≤ C*‖F‖ :=
  OneWaveLevel.uniform_derivative_bound (U:=valueLinear L) isOpen_ball
    (fun F z hz ↦ (interior_equation F hz).1) (fun z _ ↦ ⟨1,fun F ↦ by simpa using norm_value_le F z⟩) hK sub n

/-- Oscillation on every circle of radius at most half the local disk
radius, uniformly in both the angular variable and the incident field. -/
theorem oscillation {L : ℝ} (hL : 0<L) :
    ∃ A ≥ (0:ℝ), ∀ t ∈ Icc 0 (L/2), ∀ F : Regular L, ∀ θ : Angular,
      ‖value F (polar t θ) - value F 0‖ ≤ (A*‖F‖)*t := by
  let K := closedBall (0:ℂ) (L/2)
  have sub : K ⊆ ball 0 L := closedBall_subset_ball (half_lt_self hL)
  obtain ⟨A,hA,h⟩ := derivative_bound (isCompact_closedBall (0:ℂ) (L/2)) sub 1
  refine ⟨A,hA,fun t ht F θ ↦ ?_⟩
  have hb (z : ℂ) (hz : z ∈ K) : ‖fderiv ℝ (value F) z‖≤A*‖F‖ := by
    simpa only [← norm_iteratedFDeriv_fderiv,norm_iteratedFDeriv_zero] using h z hz F
  have h0 : (0:ℂ) ∈ K := mem_closedBall_self (half_pos hL).le
  have htK : polar t θ ∈ K := mem_closedBall_zero_iff.mpr (by simpa [abs_of_nonneg ht.1] using ht.2)
  simpa [abs_of_nonneg ht.1] using (convex_closedBall (0:ℂ) (L/2)).norm_image_sub_le_of_norm_fderiv_le
    (fun z hz ↦ (interior_equation F (sub hz)).1.differentiableAt) hb h0 htK

set_option maxHeartbeats 600000 in
/-- Both angular derivatives descend through the period to continuous
functions on the angle circle. -/
theorem trace_derivatives {L r : ℝ} (F : Regular L) (hr : |r|<L) :
    ∃ v w : C(Angle,ℂ),
      (∀ t : ℝ, HasDerivAt (fun s : ℝ ↦ trace F r hr.le (s:Angle)) (v (t:Angle)) t) ∧
      (∀ t : ℝ, HasDerivAt (fun s : ℝ ↦ v (s:Angle)) (w (t:Angle)) t) := by
  let p := polar r
  let a (θ : Angular) := r • (unitRay θ*Complex.I)
  have hp (θ : Angular) : p θ ∈ ball 0 L := mem_ball_zero_iff.mpr ((norm_polar _ _).trans_lt hr)
  have sm : ContDiffOn ℝ 2 (value F) (ball 0 L) := fun x hx ↦ (interior_equation F hx).1.contDiffAt.contDiffWithinAt
  let d (θ : Angular) := fderiv ℝ (value F) (p θ)
  let d₂ (θ : Angular) := fderiv ℝ (fderiv ℝ (value F)) (p θ)
  have cd : Continuous d := (sm.continuousOn_fderiv_of_isOpen isOpen_ball (by decide)).comp_continuous (polar_continuous r) hp
  have cd₂ : Continuous d₂ := ((sm.fderiv_of_isOpen isOpen_ball (by decide : (1:WithTop ℕ∞)+1≤2)).continuousOn_fderiv_of_isOpen
    isOpen_ball le_rfl).comp_continuous (polar_continuous r) hp
  have ca : Continuous a := continuous_const.smul (continuous_unitRay.mul continuous_const)
  let v : C(Angle,ℂ) := ⟨fun θ ↦ d θ (a θ),cd.clm_apply ca⟩
  let w : C(Angle,ℂ) := ⟨fun θ ↦ d₂ θ (a θ) (a θ)+d θ (-(p θ)),
    ((cd₂.clm_apply ca).clm_apply ca).add (cd.clm_apply (polar_continuous r).neg)⟩
  have dRay (t : ℝ) : HasDerivAt (fun s : ℝ ↦ unitRay (s:Angular)) (unitRay (t:Angular)*Complex.I) t := by
    simpa only [unitRay,Int.cast_one,one_mul,mul_comm Complex.I] using character_deriv 1 t
  have dp (t : ℝ) : HasDerivAt (fun s : ℝ ↦ p (s:Angular)) (a (t:Angular)) t := (dRay t).const_smul r
  have da (t : ℝ) : HasDerivAt (fun s : ℝ ↦ a (s:Angular)) (-(p (t:Angular))) t := by
    simpa [p,polar,a,unitRay,mul_assoc,Complex.I_sq] using ((dRay t).mul_const Complex.I).const_smul r
  have reg (θ : Angular) := (interior_equation F (hp θ)).1
  refine ⟨v,w,?_,?_⟩
  · intro t
    change HasDerivAt ((value F) ∘ fun s : ℝ ↦ p (s:Angular)) (d (t:Angular) (a (t:Angular))) t
    exact (reg (t:Angular)).differentiableAt.hasFDerivAt.comp_hasDerivAt t (dp t)
  · intro t
    have h := (((reg (t:Angular)).contDiffAt (n:=2)).fderiv_right (by decide : (1:WithTop ℕ∞)+1≤2)).differentiableAt le_rfl
    have hd : HasDerivAt (fun s : ℝ ↦ d (s:Angular)) (d₂ (t:Angular) (a (t:Angular))) t :=
      h.hasFDerivAt.comp_hasDerivAt t (dp t)
    exact hd.clm_apply (da t)

end OneWave.Regular
