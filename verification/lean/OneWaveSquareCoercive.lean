import OneWaveSquareProjection

/-! # A two-dimensional energy bound from three sine moments

Apply the one-dimensional gap in both coordinate directions. In the
limit the two first-mode correction terms cancel. All tests are built
from the limiting field, independently of the smooth approximation.
-/

open Set MeasureTheory Real
noncomputable section

namespace Schiffer.Square

def axis (f u : ℂ → ℝ) : ℝ :=
  4*mass2 f - 3*weight (transpose f) (transpose f) + 6*weight f u - 3*weight u u

variable {u f : ℂ → ℝ}

private theorem line_gap (hf : Continuous f) (hu : Continuous u)
    (hd : ∀ y : ℝ, ContDiff ℝ 1 (fun x : ℝ => f ⟨x,y⟩))
    (out : ∀ z ∉ box, f z = 0)
    (h₁ : moment u 1 1 = 0) (h₂ : moment u 2 1 = 0)
    {d : ℝ → ℝ → ℝ} (dc : Continuous (Function.uncurry d))
    (df : ∀ y x, deriv (fun t : ℝ => f ⟨t,y⟩) x = d y x) :
    axis f u ≤ ∫ y in edge, ∫ x in edge, d y x ^ 2 := by
  let M (y : ℝ) := ∫ x in edge, (f ⟨x,y⟩)^2
  let A (y : ℝ) := (row (transpose f) y)^2
  let P (y : ℝ) := ∫ x in edge, f ⟨x,y⟩ * test u y x
  let T (y : ℝ) := ∫ x in edge, (test u y x)^2
  let D (y : ℝ) := ∫ x in edge, d y x ^ 2
  have cf := (transpose_cont hf).comp mk_cont
  have im : IntegrableOn M edge := ContinuousOn.integrableOn_compact isCompact_Icc
    (continuous_parametric_integral_of_continuous
      (f:=fun y x => f ⟨x,y⟩ ^ 2) (cf.pow 2) isCompact_Icc).continuousOn
  have ia : IntegrableOn A edge := ContinuousOn.integrableOn_compact isCompact_Icc
    ((row_cont (transpose_cont hf)).pow 2).continuousOn
  have ip : IntegrableOn P edge := ContinuousOn.integrableOn_compact isCompact_Icc
    (continuous_parametric_integral_of_continuous (f:=fun y x => f ⟨x,y⟩ * test u y x)
      (cf.mul (test_cont hu)) isCompact_Icc).continuousOn
  have it : IntegrableOn T edge := ContinuousOn.integrableOn_compact isCompact_Icc
    (continuous_parametric_integral_of_continuous (f:=fun y x => test u y x ^ 2)
      ((test_cont hu).pow 2) isCompact_Icc).continuousOn
  have id : IntegrableOn D edge := ContinuousOn.integrableOn_compact isCompact_Icc
    (continuous_parametric_integral_of_continuous (f:=fun y x => d y x ^ 2)
      (dc.pow 2) isCompact_Icc).continuousOn
  have bound (y : ℝ) : 4*M y - 3*(2/π)*A y + 6*P y - 3*T y ≤ D y := by
    have ht : Continuous (test u y) :=
      continuous_const.mul (continuous_const.mul (row_cont hu))
    have h := sine_gap (hd y) (out ⟨0,y⟩ (fun z => lt_irrefl _ z.1.1))
      (out ⟨π,y⟩ (fun z => lt_irrefl _ z.1.2)) ht
      (by simpa only [one_mul] using test_zero h₁ y) (test_zero h₂ y)
    simp_rw [df] at h
    exact h
  have im' := im.const_mul (4:ℝ)
  have ia' := ia.const_mul (3*(2/π))
  have ip' := ip.const_mul (6:ℝ)
  have it' := it.const_mul (3:ℝ)
  have integrated : (∫ y in edge, 4*M y - 3*(2/π)*A y + 6*P y - 3*T y) ≤ ∫ y in edge, D y :=
    integral_mono (((im'.sub ia').add ip').sub it') id bound
  have ih : Integrable (fun y => 4*M y - 3*(2/π)*A y) (volume.restrict edge) := im'.sub ia'
  have ih' : Integrable (fun y => 4*M y - 3*(2/π)*A y + 6*P y) (volume.restrict edge) := ih.add ip'
  rw [integral_sub ih' it', integral_add ih ip',
    integral_sub im' ia'] at integrated
  simp only [integral_const_mul] at integrated
  have mEq : (∫ y in edge, M y) = mass2 f := mass2_transpose hf
  have aEq : 2/π * (∫ y in edge, A y) = weight (transpose f) (transpose f) := by
    simp only [A,sq,weight]
  have pEq : (∫ y in edge, P y) = weight f u := test_pair hf hu
  have tEq : (∫ y in edge, T y) = weight u u := test_mass hu
  rw [mEq, mul_assoc 3, aEq, pEq,tEq] at integrated
  exact integrated

private theorem horizontal (hf : ContDiff ℝ 1 f) (hu : Continuous u)
    (out : ∀ z ∉ box, f z = 0) (h₁ : moment u 1 1 = 0) (h₂ : moment u 2 1 = 0) :
    axis f u ≤ ∫ y in edge, ∫ x in edge, (fderiv ℝ f ⟨x,y⟩ 1)^2 := by
  refine line_gap hf.continuous hu ?_ out h₁ h₂ (d:=fun y x => fderiv ℝ f ⟨x,y⟩ 1) ?_ ?_
  · intro y
    simp_rw [Complex.mk_eq_add_mul_I]
    exact hf.comp (Complex.ofRealCLM.contDiff.add contDiff_const)
  · exact ((hf.continuous_fderiv le_rfl).comp (mk_cont.comp continuous_swap)).clm_apply
      continuous_const
  · intro y x
    have h : HasDerivAt (fun t : ℝ => (⟨t,y⟩:ℂ)) 1 x := by
      simpa only [Complex.ofRealCLM_apply,Complex.mk_eq_add_mul_I,Complex.ofReal_one] using
        (Complex.ofRealCLM.hasDerivAt (x:=x)).add_const ((y:ℂ) * Complex.I)
    exact (((hf.differentiable le_rfl _).hasFDerivAt).comp_hasDerivAt x h).deriv

private theorem vertical (hf : ContDiff ℝ 1 f) (hu : Continuous u)
    (out : ∀ z ∉ box, f z = 0) (h₁ : moment u 1 1 = 0) (h₂ : moment u 1 2 = 0) :
    axis (transpose f) (transpose u) ≤
      ∫ x in edge, ∫ y in edge, (fderiv ℝ f ⟨x,y⟩ Complex.I)^2 := by
  have zero (z : ℂ) (hz : z ∉ box) : transpose f z = 0 := out _ (fun h => hz ⟨h.2,h.1⟩)
  have m₁ : moment (transpose u) 1 1 = 0 := (moment_swap u hu 1 1).symm.trans h₁
  have m₂ : moment (transpose u) 2 1 = 0 := (moment_swap u hu 1 2).symm.trans h₂
  refine line_gap (transpose_cont hf.continuous) (transpose_cont hu) ?_ zero m₁ m₂
    (d:=fun x y => fderiv ℝ f ⟨x,y⟩ Complex.I) ?_ ?_
  · intro x
    change ContDiff ℝ 1 (fun y : ℝ => f ⟨x,y⟩)
    simp_rw [Complex.mk_eq_add_mul_I]
    exact hf.comp (contDiff_const.add (Complex.ofRealCLM.contDiff.mul contDiff_const))
  · exact ((hf.continuous_fderiv le_rfl).comp mk_cont).clm_apply continuous_const
  · intro x y
    have h : HasDerivAt (fun t : ℝ => (⟨x,t⟩:ℂ)) Complex.I y := by
      simpa only [Complex.ofRealCLM_apply,Complex.mk_eq_add_mul_I,Complex.ofReal_one,one_mul] using
        ((Complex.ofRealCLM.hasDerivAt (x:=y)).mul_const Complex.I).const_add (x:ℂ)
    exact (((hf.differentiable le_rfl _).hasFDerivAt).comp_hasDerivAt y h).deriv

/-- Both lower bounds use the same approximation. Only the sum of the two
directional energies will need to converge. -/
theorem two_axes (hf : ContDiff ℝ 1 f) (hu : Continuous u)
    (out : ∀ z ∉ box, f z = 0) (m₁ : moment u 1 1 = 0) (m₂ : moment u 1 2 = 0)
    (m₃ : moment u 2 1 = 0) :
    axis f u + axis (transpose f) (transpose u) ≤ ∫ z, ‖fderiv ℝ f z‖^2 := by
  rw [energy_square hf out]
  exact add_le_add (horizontal hf hu out m₁ m₃) (vertical hf hu out m₁ m₂)

end Schiffer.Square
