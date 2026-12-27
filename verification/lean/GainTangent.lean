import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # The transverse tangent estimate at a three-dimensional wall crossing

The four scalar derivatives below are the axial first derivatives and the
second derivatives in one transverse tangent direction. The constants
`p` and `q` are the positive leading coefficients of the two kernels.
-/

namespace Schiffer.Gain

/-- The four uniform derivative estimates and the tangent identity give an
explicit upper bound for the axial Newtonian moment at a crossing. -/
theorem crossing_moment_le {p q C t A a₁ b₁ a₂ b₂ : ℝ}
    (hp : 0 < p) (hq : 0 < q) (hC : 0 ≤ C) (ht : 0 < t) (ht₁ : t ≤ 1)
    (ha₁ : |a₁ - p * A| ≤ C) (hb₁ : |b₁| ≤ C * t)
    (ha₂ : |a₂| ≤ C * (1 + A / t)) (hb₂ : |b₂ + q * A| ≤ C)
    (htangent : a₁ * b₂ = b₁ * a₂) :
    A ≤ max (max 1 (2 * C / p)) ((C + 4 * C ^ 2 / p) / q) := by
  by_cases hsmall : A ≤ max 1 (2 * C / p)
  · exact hsmall.trans (le_max_left _ _)
  have hlarge := lt_of_not_ge hsmall
  have hA : 1 < A := lt_of_le_of_lt (le_max_left _ _) hlarge
  have hlead : 2 * C < A * p :=
    (div_lt_iff₀ hp).mp (lt_of_le_of_lt (le_max_right _ _) hlarge)
  have hfirst : p * A / 2 ≤ a₁ := by
    linarith [(abs_le.mp ha₁).1]
  have hproduct : |a₁| * |b₂| ≤ 2 * C ^ 2 * A := by
    calc
      |a₁| * |b₂| = |b₁| * |a₂| := by simpa only [abs_mul] using congrArg abs htangent
      _ ≤ (C * t) * (C * (1 + A / t)) :=
        mul_le_mul hb₁ ha₂ (abs_nonneg _) (mul_nonneg hC ht.le)
      _ = C ^ 2 * (t + A) := by field_simp
      _ ≤ C ^ 2 * (A + A) := by gcongr; linarith
      _ = 2 * C ^ 2 * A := by ring
  have hsecond : |b₂| ≤ 4 * C ^ 2 / p := by
    apply (le_div_iff₀ hp).mpr
    apply le_of_mul_le_mul_right (a := A) _ (by linarith : 0 < A)
    have h := mul_le_mul_of_nonneg_right (hfirst.trans (le_abs_self a₁)) (abs_nonneg b₂)
    nlinarith only [h, hproduct]
  apply le_trans _ (le_max_right _ _)
  apply (le_div_iff₀ hq).mpr
  linarith [(abs_le.mp hb₂).2, (abs_le.mp hsecond).1]

/-- For the physical coefficients there is one bound at every crossing
with the given error constant and with distance at most one. -/
theorem uniform_crossing_moment_bound (k C : ℝ) (hk : 0 < k) (hC : 0 ≤ C) :
    ∃ M : ℝ, ∀ t A a₁ b₁ a₂ b₂ : ℝ, 0 < t → t ≤ 1 →
      |a₁ - (1 / (4 * Real.pi)) * A| ≤ C → |b₁| ≤ C * t →
      |a₂| ≤ C * (1 + A / t) → |b₂ + (k / (4 * Real.pi)) * A| ≤ C →
      a₁ * b₂ = b₁ * a₂ → A ≤ M := by
  let p := 1 / (4 * Real.pi)
  let q := k / (4 * Real.pi)
  refine ⟨max (max 1 (2 * C / p)) ((C + 4 * C ^ 2 / p) / q), ?_⟩
  intro t A a₁ b₁ a₂ b₂ ht ht₁ ha₁ hb₁ ha₂ hb₂ htan
  exact crossing_moment_le (by positivity) (by positivity) hC ht ht₁ ha₁ hb₁ ha₂ hb₂ htan

end Schiffer.Gain
