import OneWaveRegularMoment
import Mathlib.Analysis.Complex.Isometry
import Mathlib.MeasureTheory.Integral.CircleIntegral
import Mathlib.MeasureTheory.Integral.IntervalIntegral.IntegrationByParts

/-! # The radial Bessel equation for each physical Fourier coefficient -/

open Set Filter Metric Topology MeasureTheory InnerProductSpace AddCircle Real
open scoped Classical
noncomputable section

namespace OneWave.Regular

attribute [local instance] period_positive

theorem character_coe (m : ℤ) (t : ℝ) :
    fourier m (t : Angular) = Complex.exp ((m:ℂ)*Complex.I*(t:ℂ)) := by
  rw [fourier_coe_apply]
  congr 1
  push_cast
  have hπ : (π:ℂ)≠0 := by exact_mod_cast Real.pi_ne_zero
  field_simp

theorem character_deriv (m : ℤ) (t : ℝ) :
    HasDerivAt (fun s : ℝ ↦ fourier m (s : Angular)) ((m:ℂ)*Complex.I*fourier m (t:Angular)) t := by
  simp_rw [character_coe]
  have H := (Complex.ofRealCLM.hasDerivAt (x:=t)).const_mul ((m:ℂ)*Complex.I) |>.cexp
  simpa only [Complex.ofRealCLM_apply,Complex.ofReal_one,mul_one,mul_comm (Complex.exp _)] using H

private theorem ray_deriv (t : ℝ) :
    HasDerivAt (fun s : ℝ ↦ unitRay (s : Angular)) (unitRay (t:Angular)*Complex.I) t := by
  simpa only [unitRay,Int.cast_one,one_mul,mul_comm Complex.I] using character_deriv 1 t

private theorem laplace_rotated (u : ℂ → ℂ) (x v : ℂ) (hv : ‖v‖=1) :
    laplacian u x = fderiv ℝ (fderiv ℝ u) x v v+
      fderiv ℝ (fderiv ℝ u) x (v*Complex.I) (v*Complex.I) := by
  let a : Circle := ⟨v,mem_sphere_zero_iff_norm.mpr hv⟩
  have H := congrFun (laplacian_eq_iteratedFDeriv_orthonormalBasis u
    (Complex.orthonormalBasisOneI.map (rotation a))) x
  simpa [Fin.sum_univ_two,iteratedFDeriv_two_apply,a] using H

/-- Integration by parts twice on the angular circle. The endpoint terms
agree because all traces are single-valued functions of the angle. -/
private theorem fourier_second {F D H : Angular → ℂ} (m : ℤ)
    (hF : ∀ t : ℝ, HasDerivAt (fun s : ℝ ↦ F (s:Angular)) (D (t:Angular)) t)
    (hD : ∀ t : ℝ, HasDerivAt (fun s : ℝ ↦ D (s:Angular)) (H (t:Angular)) t)
    (cH : Continuous H) (cF : Continuous F) :
    fourierCoeff H m = -((m:ℂ)^2)*fourierCoeff F m := by
  let d := ((-m:ℤ):ℂ)*Complex.I
  let w (t : ℝ) := fourier (T:=2*π) (-m) (t:Angular)
  let g (t : ℝ) := w t*D (t:Angular)-d*w t*F (t:Angular)
  let h (t : ℝ) := w t*H (t:Angular)+(m:ℂ)^2*(w t*F (t:Angular))
  have hw (t : ℝ) : HasDerivAt w (d*w t) t := character_deriv (-m) t
  have de (t : ℝ) : HasDerivAt g (h t) t := by
    have e := ((hw t).fun_mul (hD t)).sub (((hw t).const_mul d).fun_mul (hF t))
    convert e using 1
    dsimp [h,d]
    push_cast
    linear_combination (w t*F (t:Angular)*(m:ℂ)^2)*Complex.I_sq
  have hco : Continuous (fun t : ℝ ↦ (t:Angular)) := continuous_quotient_mk'
  have cw : Continuous w := (fourier _).continuous.comp hco
  have ch : Continuous h := (cw.mul (cH.comp hco)).add (continuous_const.mul (cw.mul (cF.comp hco)))
  have hi := intervalIntegral.integral_eq_sub_of_hasDerivAt (a:=0) (b:=2*π) (fun t _ ↦ de t) (ch.intervalIntegrable _ _)
  have ht : ((2*π:ℝ):Angular)=0 := AddCircle.coe_period _
  have hz : (∫ t in (0:ℝ)..2*π, h t)=0 := by simpa only [g,w,ht,AddCircle.coe_zero,sub_self] using hi
  have decomp : (∫ t in (0:ℝ)..2*π, h t)=(∫ t in (0:ℝ)..2*π, w t*H (t:Angular))+
      (m:ℂ)^2*(∫ t in (0:ℝ)..2*π, w t*F (t:Angular)) := by
    rw [← intervalIntegral.integral_const_mul]
    exact intervalIntegral.integral_add (f:=fun t : ℝ ↦ w t*H (t:Angular))
      (g:=fun t : ℝ ↦ (m:ℂ)^2*(w t*F (t:Angular))) ((cw.mul (cH.comp hco)).intervalIntegrable _ _)
      ((continuous_const (y:=(m:ℂ)^2) |>.mul (cw.mul (cF.comp hco))).intervalIntegrable _ _)
  rw [decomp] at hz
  rw [fourierCoeff_eq_intervalIntegral _ _ 0,fourierCoeff_eq_intervalIntegral _ _ 0]
  simp only [zero_add,Complex.real_smul,smul_eq_mul]
  dsimp only [w] at hz
  linear_combination (↑(1/(2*π):ℝ):ℂ)*hz

set_option maxHeartbeats 1000000 in
theorem radial_equation {u : ℂ → ℂ} {c : ℂ} {R r : ℝ}
    (hu : ContDiffOn ℝ 2 u (ball c R)) (hpde : ∀ x ∈ ball c R, laplacian u x = -u x)
    (m : ℤ) (hr : |r|<R) :
    (r:ℂ)^2*secondMoment u c m r + (r:ℂ)*firstMoment u c m r+
      ((r:ℂ)^2-(m:ℂ)^2)*moment u c m r = 0 := by
  let v := unitRay
  let p (θ : Angular) := c+r • v θ
  let a (θ : Angular) := r • (v θ*Complex.I)
  let d (θ : Angular) := fderiv ℝ u (p θ)
  let d₂ (θ : Angular) := fderiv ℝ (fderiv ℝ u) (p θ)
  let F (θ : Angular) := u (p θ)
  let D (θ : Angular) := d θ (a θ)
  let H (θ : Angular) := d₂ θ (a θ) (a θ)+d θ (-(r • v θ))
  let Z (θ : Angular) := d₂ θ (v θ) (v θ)
  let Y (θ : Angular) := d θ (v θ)
  have mp : MapsTo p univ (ball c R) := fun θ _ ↦ by simpa [p,v,mem_ball,dist_eq_norm,norm_smul,Real.norm_eq_abs] using hr
  have cp : Continuous p := continuous_const.add (continuous_const.smul continuous_unitRay)
  have cd : Continuous d := (hu.continuousOn_fderiv_of_isOpen isOpen_ball (by decide)).comp_continuous cp (fun θ ↦ mp trivial)
  have cd₂ : Continuous d₂ := ((hu.fderiv_of_isOpen isOpen_ball (by decide : (1:WithTop ℕ∞)+1≤2)).continuousOn_fderiv_of_isOpen
    isOpen_ball le_rfl).comp_continuous cp (fun θ ↦ mp trivial)
  have ca : Continuous a := continuous_const.smul (continuous_unitRay.mul continuous_const)
  have cF : Continuous F := hu.continuousOn.comp_continuous cp (fun θ ↦ mp trivial)
  have cY : Continuous Y := cd.clm_apply continuous_unitRay
  have cZ : Continuous Z := (cd₂.clm_apply continuous_unitRay).clm_apply continuous_unitRay
  have cH : Continuous H := ((cd₂.clm_apply ca).clm_apply ca).add (cd.clm_apply (continuous_const.smul continuous_unitRay).neg)
  have dp (t : ℝ) : HasDerivAt (fun s : ℝ ↦ p (s:Angular)) (a (t:Angular)) t :=
    ((ray_deriv t).const_smul r).const_add c
  have da (t : ℝ) : HasDerivAt (fun s : ℝ ↦ a (s:Angular)) (-(r • v (t:Angular))) t := by
    simpa [a,v,mul_assoc,Complex.I_sq] using ((ray_deriv t).mul_const Complex.I).const_smul r
  have reg (θ : Angular) := (hu _ (mp (x:=θ) trivial)).contDiffAt (isOpen_ball.mem_nhds (mp trivial))
  have eqn := fourier_second (F:=F) (D:=D) (H:=H) m
    (fun t ↦ ((reg _).differentiableAt (by decide)).hasFDerivAt.comp_hasDerivAt t (dp t))
    (fun t ↦ (((reg _).fderiv_right (by decide : (1:WithTop ℕ∞)+1≤2)).differentiableAt le_rfl).hasFDerivAt.comp_hasDerivAt t
      (dp t) |>.clm_apply (da t)) cH cF
  have point (θ : Angular) : H θ = -((r:ℂ)^2)*F θ-(r:ℂ)^2*Z θ-(r:ℂ)*Y θ := by
    have e := (laplace_rotated u (p θ) (v θ) (norm_unitRay θ)).symm.trans (hpde _ (mp trivial))
    change d₂ θ (r • (v θ*Complex.I)) (r • (v θ*Complex.I)) + d θ (-(r • v θ)) =
      -((r:ℂ)^2)*u (p θ)-(r:ℂ)^2*d₂ θ (v θ) (v θ)-(r:ℂ)*d θ (v θ)
    simp only [map_neg,map_smul,ContinuousLinearMap.smul_apply]
    simp only [Complex.real_smul]
    change d₂ θ (v θ) (v θ)+d₂ θ (v θ*Complex.I) (v θ*Complex.I) = -u (p θ) at e
    linear_combination (r:ℂ)^2*e
  let σ := @haarAddCircle (2*π) period_positive
  let w := (fourier (T:=2*π) (-m) : C(Angular,ℂ))
  have int {g : Angular → ℂ} (hg : Continuous g) : Integrable g σ :=
    hg.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have rhs : fourierCoeff H m = -((r:ℂ)^2)*fourierCoeff F m-(r:ℂ)^2*fourierCoeff Z m-(r:ℂ)*fourierCoeff Y m := by
    change (∫ θ : Angular, w θ * H θ ∂σ) = _
    have rep (θ : Angular) : w θ*H θ = -((r:ℂ)^2)*(w θ*F θ)-(r:ℂ)^2*(w θ*Z θ)-(r:ℂ)*(w θ*Y θ) := by rw [point]; ring
    simp_rw [rep]
    have iF := int ((continuous_const (y := -((r:ℂ)^2))).mul (w.continuous.mul cF))
    have iZ := int ((continuous_const (y := (r:ℂ)^2)).mul (w.continuous.mul cZ))
    have iY := int ((continuous_const (y := (r:ℂ))).mul (w.continuous.mul cY))
    let f (θ : Angular) := -((r:ℂ)^2)*(w θ*F θ)
    let z (θ : Angular) := (r:ℂ)^2*(w θ*Z θ)
    let y (θ : Angular) := (r:ℂ)*(w θ*Y θ)
    calc
      _ = (∫ θ, f θ-z θ ∂σ)-(∫ θ, y θ ∂σ) :=
        integral_sub (f:=fun θ ↦ f θ-z θ) (g:=y) (iF.sub iZ) iY
      _ = (∫ θ, f θ ∂σ)-(∫ θ, z θ ∂σ)-(∫ θ, y θ ∂σ) := by rw [integral_sub (f:=f) (g:=z) iF iZ]
      _ = _ := by dsimp only [f,z,y]; simp only [integral_const_mul]; rfl
  change (r:ℂ)^2*fourierCoeff Z m+(r:ℂ)*fourierCoeff Y m+((r:ℂ)^2-(m:ℂ)^2)*fourierCoeff F m=0
  linear_combination rhs-eqn

end OneWave.Regular
