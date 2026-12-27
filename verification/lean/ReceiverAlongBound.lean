import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-! # A uniform lower bound for increments along one receiver curve -/

open Set MeasureTheory
noncomputable section

namespace Schiffer.Receiver

local notation "I" => Icc (-Real.pi) Real.pi

/-- On a compact interval, an immersed curve with no collisions over the
allowed steps separates its values by at least a constant times the step. -/
theorem along_bound (f : ℝ → ℝ × ℝ × ℝ) (smooth : ContDiff ℝ 1 f)
    (nonzero : ∀ t ∈ I, deriv f t ≠ 0)
    (inj : ∀ t ∈ I, ∀ s ∈ I, f (t+s) = f t → s = 0) :
    ∃ c : ℝ, 0 < c ∧ ∀ t ∈ I, ∀ s ∈ I, c * |s| ≤ ‖f (t+s) - f t‖ := by
  let avg (z : ℝ × ℝ) := ∫ a in (0:ℝ)..1, deriv f (z.1 + a*z.2)
  have dc := smooth.continuous_deriv le_rfl
  have ac : Continuous avg := by
    simp only [avg, intervalIntegral.integral_of_le zero_le_one, ← integral_Icc_eq_integral_Ioc]
    exact continuous_parametric_integral_of_continuous
      (f := fun (z : ℝ × ℝ) a => deriv f (z.1 + a*z.2))
      (dc.comp ((continuous_fst.comp continuous_fst).add
        (continuous_snd.mul (continuous_snd.comp continuous_fst)))) isCompact_Icc
  have increment (t s : ℝ) : s • avg (t,s) = f (t+s) - f t := by
    have chain (a : ℝ) : HasDerivAt (fun b => f (t+b*s)) (s • deriv f (t+a*s)) a :=
      ((smooth.differentiable le_rfl _).hasDerivAt).scomp a
        (by simpa using ((hasDerivAt_id a).mul_const s).const_add t)
    have integrable : Continuous (fun a : ℝ => s • deriv f (t+a*s)) :=
      continuous_const.smul (dc.comp (continuous_const.add (continuous_id.mul continuous_const)))
    have eq := intervalIntegral.integral_eq_sub_of_hasDerivAt (fun a _ => chain a)
      (integrable.intervalIntegrable (μ := volume) 0 1)
    simpa [avg,intervalIntegral.integral_smul] using eq
  have pos (z : ℝ × ℝ) (hz : z ∈ I ×ˢ I) : 0 < ‖avg z‖ := by
    apply norm_pos_iff.mpr
    rcases z with ⟨t,s⟩
    by_cases h : s = 0
    · subst s
      simpa [avg] using nonzero t hz.1
    · intro vanishes
      have eq := increment t s
      rw [vanishes,smul_zero] at eq
      exact h (inj t hz.1 s hz.2 (sub_eq_zero.mp eq.symm))
  have zero_mem : (0 : ℝ) ∈ I := ⟨neg_nonpos.mpr Real.pi_pos.le,Real.pi_pos.le⟩
  obtain ⟨z,hz,hmin⟩ := (isCompact_Icc.prod isCompact_Icc).exists_isMinOn
    (show (I ×ˢ I).Nonempty from ⟨(0,0),zero_mem,zero_mem⟩) ac.norm.continuousOn
  refine ⟨‖avg z‖,pos z hz,?_⟩
  intro t ht s hs
  rw [← increment, norm_smul, Real.norm_eq_abs, mul_comm |s|]
  exact mul_le_mul_of_nonneg_right (hmin (show (t,s) ∈ I ×ˢ I from ⟨ht,hs⟩)) (abs_nonneg _)

end Schiffer.Receiver
