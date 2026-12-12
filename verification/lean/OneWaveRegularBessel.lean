import OneWaveRegularODE
import Mathlib.Analysis.Complex.RealDeriv

/-! # The Bessel equation at every integral order -/

open Set Metric Filter Topology
noncomputable section

namespace OneWave.RegularBessel

private theorem euler_scaled {P h : ℂ → ℂ} (n : ℕ) (hP : ∀ z, AnalyticAt ℂ P z)
    (hh : ∀ z, AnalyticAt ℂ h z) (eP : ∀ z, z*deriv P z=(n:ℂ)*P z)
    (eh : ∀ z, 4*z*deriv (deriv h) z+4*((n:ℂ)+1)*deriv h z+h z=0) (z : ℂ) :
    let f := fun w ↦ P w*h (w^2)
    z^2*deriv (deriv f) z+z*deriv f z+(z^2-(n:ℂ)^2)*f z=0 := by
  let f := fun w ↦ P w*h (w^2)
  have p₁ (w) := (hP w).differentiableAt.hasDerivAt
  have p₂ (w) := (hP w).deriv.differentiableAt.hasDerivAt
  have q₁ (w) := (hh w).differentiableAt.hasDerivAt
  have q₂ (w) := (hh w).deriv.differentiableAt.hasDerivAt
  have ds (w : ℂ) : HasDerivAt (fun y ↦ y^2) (2*w) w := by simpa using hasDerivAt_pow 2 w
  have eP' : deriv P z+z*deriv (deriv P) z=(n:ℂ)*deriv P z := by
    have E : (fun w ↦ w*deriv P w) = (fun w ↦ (n:ℂ)*P w) := funext eP
    have D := congrFun (congrArg deriv E) z
    simpa only [((hasDerivAt_id' z).fun_mul (p₂ z)).deriv,one_mul,
      ((p₁ z).const_mul (n:ℂ)).deriv] using D
  have f' (w : ℂ) : deriv f w = deriv P w*h (w^2) + P w*(deriv h (w^2)*(2*w)) :=
    ((p₁ w).fun_mul ((q₁ _).comp w (ds w))).deriv
  have df' := ((p₂ z).fun_mul ((q₁ _).comp z (ds z))).add
    ((p₁ z).fun_mul (((q₂ _).comp z (ds z)).fun_mul ((hasDerivAt_id' z).const_mul 2)))
  have f'' : deriv (deriv f) z = deriv (deriv P) z*h (z^2)+deriv P z*(deriv h (z^2)*(2*z))+
      (deriv P z*(deriv h (z^2)*(2*z))+P z*(deriv (deriv h) (z^2)*(2*z)*(2*z)+deriv h (z^2)*(2*1))) := by
    rw [funext f']
    exact df'.deriv
  change z^2*deriv (deriv f) z+z*deriv f z+(z^2-(n:ℂ)^2)*(P z*h (z^2))=0
  rw [f'',f']
  simp only [mul_one]
  linear_combination z^2*P z*eh (z^2) + z*h (z^2)*eP' + ((n:ℂ)*h (z^2)+4*z^2*deriv h (z^2))*eP z

theorem Jc_ode (n : ℕ) (z : ℂ) :
    z^2*deriv (deriv (Jc n)) z+z*deriv (Jc n) z+(z^2-(n:ℂ)^2)*Jc n z=0 := by
  let c := (2^n*(n.factorial:ℂ))⁻¹
  let P (w : ℂ) := c*w^n
  have eqn : Jc n = fun w ↦ P w*profile n (w^2) := by
    funext w
    simp only [Jc,P,c,div_eq_mul_inv,mul_inv_rev,mul_pow,inv_pow]
    ring
  rw [eqn]
  refine euler_scaled n (fun w ↦ analyticAt_const.mul (analyticAt_id.pow n)) (profile_analytic n) ?_ (profile_ode n) z
  intro w
  change w*deriv P w = (n:ℂ)*P w
  rw [show deriv P w = c*((n:ℂ)*w^(n-1)) from ((hasDerivAt_pow n w).const_mul c).deriv]
  cases n with
  | zero => simp
  | succ n => simp [P,pow_succ]; ring

theorem J_real_deriv (n : ℕ) (r : ℝ) : ((deriv (J n) r:ℝ):ℂ)=deriv (Jc n) (r:ℂ) := by
  have h₁ := ((J_analytic n r).differentiableAt.hasDerivAt).ofReal_comp
  have h₂ := ((Jc_analytic n _).differentiableAt.hasDerivAt).comp_ofReal (z:=r)
  exact h₁.unique (h₂.congr_of_eventuallyEq (Eventually.of_forall (fun t ↦ Jc_ofReal n t)))

theorem J_real_secondDeriv (n : ℕ) (r : ℝ) : ((deriv (deriv (J n)) r:ℝ):ℂ)=deriv (deriv (Jc n)) (r:ℂ) := by
  have h₁ := ((J_analytic n r).deriv.differentiableAt.hasDerivAt).ofReal_comp
  have h₂ := ((Jc_analytic n _).deriv.differentiableAt.hasDerivAt).comp_ofReal (z:=r)
  exact h₁.unique (h₂.congr_of_eventuallyEq (Eventually.of_forall (fun t ↦ J_real_deriv n t)))

theorem J_ode (n : ℕ) (r : ℝ) :
    r^2*deriv (deriv (J n)) r+r*deriv (J n) r+(r^2-(n:ℝ)^2)*J n r=0 := by
  apply Complex.ofReal_injective
  push_cast
  simpa only [J_real_deriv,J_real_secondDeriv,Jc_ofReal] using Jc_ode n (r:ℂ)

end OneWave.RegularBessel
