import OneWaveRegular
import Mathlib.Analysis.Fourier.AddCircle

/-! # Angular Fourier readout for the regular-wave Banach space -/

open Set Filter Topology Metric MeasureTheory Real AddCircle
noncomputable section

namespace OneWave.Regular

variable {R r : ℝ}
local instance period_positive : Fact (0<2*π) := ⟨by positivity⟩

/-- Physical point at the given signed radius and angular coordinate. -/
def polar (r : ℝ) (θ : Angle) : ℂ := r • fourier (T:=2*π) 1 θ

@[simp] theorem norm_polar (r : ℝ) (θ : Angle) : ‖polar r θ‖=|r| := by
  simp only [polar,norm_smul,Real.norm_eq_abs,show ‖fourier (T:=2*π) 1 θ‖=1 from Circle.norm_coe _,mul_one]

theorem polar_continuous (r : ℝ) : Continuous (polar r) := continuous_const.smul (fourier _).continuous

/-- For a negative radius the angular circle is shifted through half a turn. -/
def trace (F : Regular R) (r : ℝ) (hr : |r|≤R) : C(Angle,ℂ) where
  toFun θ := value F (polar r θ)
  continuous_toFun := F.continuousOn_value.comp_continuous (polar_continuous r)
    (fun θ ↦ mem_closedBall_zero_iff.mpr ((norm_polar r θ).trans_le hr))

/-- The unnormalized Fourier coefficient of the trace on radius r, with
respect to probability Haar measure on the angle circle. -/
def read (R r : ℝ) (hr : |r|≤R) (m : ℤ) : Regular R →L[ℂ] ℂ := by
  let h (F : Regular R) : Integrable (fun θ : Angle ↦ fourier (-m) θ * (trace F r hr) θ) haarAddCircle :=
    (((fourier (-m)).continuous.mul (trace F r hr).continuous).integrable_of_hasCompactSupport
      (HasCompactSupport.of_compactSpace _))
  let A : Regular R →ₗ[ℂ] ℂ :=
    { toFun := fun F ↦ fourierCoeff (trace F r hr) m
      map_add' := fun F G ↦ by
        change (∫ θ : Angle, fourier (-m) θ * value (F+G) (polar r θ) ∂haarAddCircle) = _
        simp_rw [show ∀ θ : Angle, value (F+G) (polar r θ) = value F (polar r θ)+value G (polar r θ) from
          fun θ ↦ (eval R (polar r θ)).map_add F G,mul_add]
        exact integral_add (h F) (h G)
      map_smul' := fun c F ↦ by
        refine Eq.trans ?_ (fourierCoeff.const_mul (trace F r hr) c m)
        congr 1
        funext θ
        exact (eval R (polar r θ)).map_smul c F }
  exact A.mkContinuous 1 (fun F ↦ by
    change ‖∫ θ : Angle, fourier (-m) θ • value F (polar r θ) ∂haarAddCircle‖ ≤ 1*‖F‖
    simpa only [one_mul,measureReal_univ_eq_one,mul_one] using norm_integral_le_of_norm_le_const (μ:=haarAddCircle (T:=2*π)) (C:=‖F‖)
      (ae_of_all _ fun θ ↦ by
        rw [norm_smul,show ‖fourier (-m) θ‖=1 from Circle.norm_coe _,one_mul]
        exact norm_value_le F _))

@[simp] theorem read_apply (F : Regular R) (hr : |r|≤R) (m : ℤ) :
    read R r hr m F = fourierCoeff (trace F r hr) m := rfl

theorem norm_read_le (hr : |r|≤R) (m : ℤ) : ‖read R r hr m‖≤1 := by
  unfold read
  apply LinearMap.mkContinuous_norm_le _ zero_le_one

end OneWave.Regular
