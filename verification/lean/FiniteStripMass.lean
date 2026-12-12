import FiniteContactChart
import Mathlib.MeasureTheory.Integral.Bochner.Set

/-! # Local mass in the part of a second solid reached by a field -/

open Set Metric MeasureTheory
noncomputable section

namespace Schiffer.FiniteList

variable {X : Type*} [PseudoMetricSpace X] [MeasurableSpace X]

/-- Squared mass of the zero-extended field in a ball cut by the second solid. -/
def layerMass (μ : Measure X) (w : X → ℝ) (J : Set X) (p : X) (r : ℝ) : ℝ :=
  ∫ x in ball p r ∩ J, (w x)^2 ∂μ

/-- Uniform local doubling at physical wall points, including strict
positivity of their centered masses. -/
def BoundaryDoubling (μ : Measure X) (w : X → ℝ) (D : Set X) (q : X) : Prop :=
  ∃ δ > 0, ∃ K : ℝ, 1 ≤ K ∧ ∀ p ∈ frontier D ∩ ball q δ,
    ∀ r > 0, r ≤ δ → 0 < (∫ x in ball p r, (w x)^2 ∂μ) ∧
      (∫ x in ball p (2*r), (w x)^2 ∂μ) ≤ K * ∫ x in ball p r, (w x)^2 ∂μ

/-- Mass in the part of `J` occupied by the zero-extended lower field
contracts if the separation in the testing ball is at most `ε*s`. -/
def LayerContraction {Y : Type*} [NormedAddCommGroup Y] (μ : Measure X) (w : X → ℝ)
    {q : X} {D J : Set X} (c : GraphCylinder Y q D J) : Prop :=
  ∀ M : ℝ, 1 < M → ∃ ε > 0, ∃ δ > 0, ∀ b ∈ c.base,
    let P := c.coord (b,c.f b)
    dist P q < δ → ∀ s > 0, s < δ →
    (∀ x ∈ ball P (2*s) ∩ (Dᶜ ∩ J), (c.coord.symm x).2 - c.f (c.coord.symm x).1 ≤ ε*s) →
    M * layerMass μ w J P s ≤ layerMass μ w J P (2*s)

end Schiffer.FiniteList

namespace Schiffer.FiniteList

/-- A layer whose mass grows faster than the ambient mass on a dyadic
chain cannot contain the whole innermost ball. The first `m` scales allow
the strip width to become small compared with the testing radius. -/
theorem dyadic_layer_contradiction {F L : ℝ → ℝ} {D t : ℝ} (hD : 1 ≤ D) (ht : 0 < F t)
    (m n : ℕ) (hn : D^m < (2:ℝ)^n)
    (seed : F t ≤ L ((2:ℝ)^m * t))
    (dom : L ((2:ℝ)^(m+n)*t) ≤ F ((2:ℝ)^(m+n)*t))
    (double : ∀ i < m+n, F ((2:ℝ)^(i+1)*t) ≤ D*F ((2:ℝ)^i*t))
    (contract : ∀ i < n, (2*D)*L ((2:ℝ)^(m+i)*t) ≤ L ((2:ℝ)^(m+i+1)*t)) : False := by
  have hD' : 0 < D := zero_lt_one.trans_le hD
  have h₁ (i : ℕ) (hi : i ≤ m+n) : F ((2:ℝ)^i*t) ≤ D^i*F t := by
    induction i with
    | zero => simp
    | succ i ih =>
      apply (double i hi).trans
      simpa [pow_succ,mul_left_comm,mul_comm,mul_assoc] using
        mul_le_mul_of_nonneg_left (ih (by omega)) hD'.le
  have h₂ (i : ℕ) (hi : i ≤ n) : (2*D)^i*F t ≤ L ((2:ℝ)^(m+i)*t) := by
    induction i with
    | zero => simpa using seed
    | succ i ih =>
      apply le_trans _ (contract i hi)
      simpa [pow_succ,mul_comm,mul_left_comm,mul_assoc] using
        mul_le_mul_of_nonneg_left (ih (by omega)) (show 0 ≤ 2*D by positivity)
  have h := (mul_le_mul_iff_left₀ ht).mp ((h₂ n le_rfl).trans (dom.trans (h₁ (m+n) le_rfl)))
  rw [mul_pow,pow_add] at h
  exact hn.not_ge ((mul_le_mul_iff_left₀ (pow_pos hD' n)).mp h)

end Schiffer.FiniteList
