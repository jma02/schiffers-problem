import FiniteWeakEnergy
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

/-! # Sine moments on the square -/

open Set MeasureTheory Real
noncomputable section

namespace Schiffer.Square

/-- The sine moment in the real and imaginary coordinates of the square. -/
def moment (u : ℂ → ℝ) (m n : ℝ) : ℝ :=
  ∫ x in Icc (0:ℝ) π, (∫ y in Icc (0:ℝ) π, u ⟨x,y⟩ * sin (n*y)) * sin (m*x)

private abbrev side := (volume : Measure ℝ).restrict (Icc 0 π)

private def integrand (u : ℂ → ℝ) (m n : ℝ) (z : ℝ × ℝ) :=
  u ⟨z.1,z.2⟩ * sin (n*z.2) * sin (m*z.1)

private theorem integrable_integrand {u : ℂ → ℝ} (hu : Continuous u) (m n : ℝ) :
    Integrable (integrand u m n) (side.prod side) := by
  rw [side,Measure.prod_restrict]
  apply ContinuousOn.integrableOn_compact (isCompact_Icc.prod isCompact_Icc)
  apply Continuous.continuousOn
  have mk : Continuous (fun z : ℝ × ℝ => (⟨z.1,z.2⟩ : ℂ)) := Complex.equivRealProdCLM.symm.continuous
  exact ((hu.comp mk).mul (Real.continuous_sin.comp (continuous_const.mul continuous_snd))).mul (Real.continuous_sin.comp (continuous_const.mul continuous_fst))

private theorem moment_eq_product {u : ℂ → ℝ} (hu : Continuous u) (m n : ℝ) :
    moment u m n = ∫ z, integrand u m n z ∂side.prod side := by
  rw [integral_prod _ (integrable_integrand hu m n)]
  apply integral_congr_ae (ae_of_all _ (fun x ↦ ?_))
  exact (integral_mul_const (μ := side) (sin (m*x)) (fun y ↦ u ⟨x,y⟩ * sin (n*y))).symm

/-- Reflection in the diagonal exchanges the two mode numbers. -/
theorem moment_swap (u : ℂ → ℝ) (hu : Continuous u) (m n : ℝ) :
    moment u m n = moment (fun z : ℂ => u ⟨z.im,z.re⟩) n m := by
  have flip : Continuous (fun z : ℂ => u ⟨z.im,z.re⟩) := hu.comp
    (Complex.equivRealProdCLM.symm.continuous.comp (Complex.continuous_im.prodMk Complex.continuous_re))
  rw [moment_eq_product hu, moment_eq_product flip,
    ← integral_prod_swap (μ := side) (ν := side) (integrand u m n)]
  apply integral_congr_ae (ae_of_all _ (fun z ↦ ?_))
  simp only [integrand,Prod.fst_swap,Prod.snd_swap]
  ring

/-- A four-dimensional space of real fields contains a nonzero field
annihilated by the first three sine moments. -/
theorem annihilate {k : ℝ} {U : Set ℂ} (g : (Fin 4 → ℝ) →ₗ[ℝ] (ℂ → ℝ))
    (inj : Function.Injective g) (fields : ∀ a, WeakEnergy.Field k U (g a)) :
    ∃ u : ℂ → ℝ, u ≠ 0 ∧ WeakEnergy.Field k U u ∧
      moment u 1 1 = 0 ∧ moment u 1 2 = 0 ∧ moment u 2 1 = 0 := by
  let coord (m n : ℝ) : (Fin 4 → ℝ) →ₗ[ℝ] ℝ := {
    toFun := fun a => moment (g a) m n
    map_add' := by
      intro a b
      rw [moment_eq_product (fields _).continuous, moment_eq_product (fields a).continuous,
        moment_eq_product (fields b).continuous,←integral_add (integrable_integrand (fields a).continuous m n)
          (integrable_integrand (fields b).continuous m n)]
      apply integral_congr_ae (ae_of_all _ (fun z ↦ ?_))
      simp [integrand,map_add,add_mul]
    map_smul' := by
      intro t a
      rw [moment_eq_product (fields _).continuous,moment_eq_product (fields a).continuous]
      change _ = t * _
      rw [← integral_const_mul]
      apply integral_congr_ae (ae_of_all _ (fun z ↦ ?_))
      simp [integrand,map_smul,mul_assoc] }
  let L : (Fin 4 → ℝ) →ₗ[ℝ] (Fin 3 → ℝ) := LinearMap.pi ![coord 1 1,coord 1 2,coord 2 1]
  have kernel : LinearMap.ker L ≠ ⊥ := LinearMap.ker_ne_bot_of_finrank_lt (by simp only [Module.finrank_fin_fun]; decide)
  obtain ⟨a,ha,hne⟩ := Submodule.exists_mem_ne_zero_of_ne_bot kernel
  have zero : L a = 0 := LinearMap.mem_ker.mp ha
  exact ⟨g a,fun h ↦ hne (inj (h.trans g.map_zero.symm)),fields a,
    congrFun zero 0,congrFun zero 1,congrFun zero 2⟩

end Schiffer.Square
