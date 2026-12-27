import OneWaveSineGap
import OneWaveSquareMoments
import OneWaveSquareIntegral

/-! # The first-sine projections of a real field on the square

The three moments (1,1), (2,1), (1,2) are used to build one test
function on each line. The tests are formed from the limiting field,
so the smooth approximants need not have exactly zero moments.
-/

open Set MeasureTheory Real
noncomputable section

namespace Schiffer.Square

abbrev edge := Icc (0 : ℝ) π

def transpose (u : ℂ → ℝ) (z : ℂ) := u ⟨z.im,z.re⟩

def row (u : ℂ → ℝ) (x : ℝ) : ℝ := ∫ y in edge, u ⟨x,y⟩ * sin y

def weight (u v : ℂ → ℝ) : ℝ := (2/π) * ∫ x in edge, row u x * row v x

def mass2 (u : ℂ → ℝ) : ℝ := ∫ x in edge, ∫ y in edge, u ⟨x,y⟩ ^ 2

def test (u : ℂ → ℝ) (y x : ℝ) := sin y * ((2/π) * row u x)

variable {u f : ℂ → ℝ}

@[simp] theorem transpose_twice (u : ℂ → ℝ) : transpose (transpose u) = u := rfl

theorem transpose_cont (hu : Continuous u) : Continuous (transpose u) :=
  hu.comp (Complex.equivRealProdCLM.symm.continuous.comp
    (Complex.continuous_im.prodMk Complex.continuous_re))

theorem mk_cont : Continuous (fun z : ℝ × ℝ => (⟨z.1,z.2⟩ : ℂ)) :=
  Complex.equivRealProdCLM.symm.continuous

theorem row_cont (hu : Continuous u) : Continuous (row u) := by
  exact continuous_parametric_integral_of_continuous (f:=fun x y => u ⟨x,y⟩ * sin y)
    ((hu.comp mk_cont).mul (continuous_sin.comp continuous_snd)) isCompact_Icc

theorem edge_swap {F : ℝ → ℝ → ℝ} (cont : Continuous (Function.uncurry F)) :
    (∫ x in edge, ∫ y in edge, F x y) = ∫ y in edge, ∫ x in edge, F x y := by
  apply integral_integral_swap
  rw [Measure.prod_restrict]
  exact ContinuousOn.integrableOn_compact (isCompact_Icc.prod isCompact_Icc) cont.continuousOn

theorem mass2_transpose (hu : Continuous u) : mass2 (transpose u) = mass2 u :=
  (edge_swap (F:=fun x y => u ⟨x,y⟩ ^ 2) ((hu.comp mk_cont).pow 2)).symm

theorem test_cont (hu : Continuous u) :
    Continuous (Function.uncurry (test u)) :=
  (continuous_sin.comp continuous_fst).mul
    (continuous_const.mul ((row_cont hu).comp continuous_snd))

theorem test_zero {n : ℝ} (h : moment u n 1 = 0) (y : ℝ) :
    (∫ x in edge, test u y x * sin (n*x)) = 0 := by
  have hz : (∫ x in edge, row u x * sin (n*x)) = 0 := by
    simpa only [moment,one_mul,row,edge] using h
  simp only [test,mul_assoc,integral_const_mul,hz,mul_zero]

theorem test_pair (hf : Continuous f) (hu : Continuous u) :
    (∫ y in edge, ∫ x in edge, f ⟨x,y⟩ * test u y x) = weight f u := by
  have hc : Continuous (Function.uncurry (fun y x => f ⟨x,y⟩ * test u y x)) :=
    ((transpose_cont hf).comp mk_cont).mul (test_cont hu)
  rw [edge_swap hc,weight,← integral_const_mul]
  apply integral_congr_ae
  filter_upwards with x
  simp only [test,← mul_assoc _ (sin _) _,integral_mul_const]
  change row f x * (2/π * row u x) = _
  ring

theorem test_mass (hu : Continuous u) :
    (∫ y in edge, ∫ x in edge, (test u y x)^2) = weight u u := by
  have hsin : (∫ y in edge, sin y ^ 2) = π/2 := by
    rw [edge,integral_Icc_eq_integral_Ioc,← intervalIntegral.integral_of_le pi_pos.le]
    simp [integral_sin_sq]
  rw [edge_swap (F:=fun y x => (test u y x)^2) ((test_cont hu).pow 2)]
  unfold weight
  rw [←integral_const_mul]
  apply integral_congr_ae
  filter_upwards with x
  simp only [test,mul_pow,integral_mul_const,hsin]
  field_simp [pi_ne_zero]

end Schiffer.Square
