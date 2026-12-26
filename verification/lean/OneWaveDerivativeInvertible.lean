import OneWaveDerivative

/-! # Bijectivity of the two-wall partial derivative

Separation of the radial ratios rules out a zero determinant at every paired
order. At the exceptional order the gauge fixes the imaginary part and the
inner constant fixes the real part of the normalized coefficient.
-/

namespace OneWave.Derivative

open OneWaveModes Filter
open scoped Topology

private theorem fourier_det_ne {H : ℕ → ℝ → ℂ} {h a b : ℝ}
    (hh : 0 < h) (ha : 0 < a) (hb : 0 < b)
    (hnz : ∀ m r, 0 < r → H m r ≠ 0) (k : ℕ)
    (sep : ‖H (k+2) a‖ / ‖H k a‖ ≠ ‖H (k+2) b‖ / ‖H k b‖) :
    (fourierBlock H h a b k).det ≠ 0 := by
  have hrow (j : ℝ) (hj : 0 < j) : ‖rowScale h j k‖ ≠ 0 := by
    apply norm_ne_zero_iff.mpr
    unfold rowScale
    exact div_ne_zero (pow_ne_zero _ (div_ne_zero (Complex.ofReal_ne_zero.mpr hj.ne')
      (Complex.ofReal_ne_zero.mpr hh.ne'))) (Complex.ofReal_ne_zero.mpr hj.ne')
  apply Block.det_ne_of_norm_products_ne
  intro he
  simp only [fourierBlock, norm_mul, norm_div, norm_neg, Complex.norm_conj] at he
  apply sep
  apply (div_eq_div_iff (norm_ne_zero_iff.mpr (hnz k a ha))
    (norm_ne_zero_iff.mpr (hnz k b hb))).2
  field_simp [hrow a ha, hrow b hb, norm_ne_zero_iff.mpr (hnz k h hh),
    norm_ne_zero_iff.mpr (hnz (k+2) h hh)] at he
  linear_combination -he

/-- The projected rows, inner constant and imaginary gauge determine a unique
signed coefficient sequence for every residual. -/
theorem partial_bijective_of_mode_inputs {P : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P]
    {L : Coefficients × P →L[ℝ] Residual} {H : ℕ → ℝ → ℂ} {h a b β : ℝ}
    (formula : PartialFormula L H h a b) (hh : 0 < h) (ha : 0 < a) (hab : a < b)
    (hnz : ∀ m r, 0 < r → H m r ≠ 0)
    (sep : ∀ k, ‖H (k+2) a‖ / ‖H k a‖ ≠ ‖H (k+2) b‖ / ‖H k b‖)
    (lim_a : Tendsto (normalizedRatio H h a) atTop (𝓝 1))
    (lim_b : Tendsto (normalizedRatio H h b) atTop (𝓝 1))
    (root : (H 1 a).re + β * (H 1 a).im = 0) :
    Function.Bijective (fun C : Coefficients ↦ L (C, 0)) := by
  refine ⟨?_, partial_surjective_of_mode_inputs formula hh ha hab hnz sep lim_a lim_b root⟩
  intro C D hCD
  change L (C, 0) = L (D, 0) at hCD
  have pairs : pairedCoefficients C = pairedCoefficients D := by
    funext k
    let M := fourierBlock H h a b k
    have hd : M.det ≠ 0 := fourier_det_ne hh ha (ha.trans hab) hnz k (sep k)
    have hr : M.act (pairedCoefficients C k) = M.act (pairedCoefficients D k) := by
      rw [formula.rows, formula.rows, hCD]
    rw [← M.inv_act hd (pairedCoefficients C k), hr, M.inv_act hd]
  have him : (H 1 a).im ≠ 0 := by
    intro hi
    exact hnz 1 a ha (Complex.ext (by simpa [hi] using root) hi)
  have gauge : (C 1 / H 1 h).im = (D 1 / H 1 h).im := by
    rw [← formula.gauge, ← formula.gauge, hCD]
  have wall : (C 1 / H 1 h * H 1 a).im = (D 1 / H 1 h * H 1 a).im := by
    apply (div_left_inj' ha.ne').mp
    rw [← formula.constant, ← formula.constant, hCD]
  rw [Complex.mul_im, Complex.mul_im, gauge] at wall
  have exceptional : C 1 = D 1 :=
    (div_left_inj' (hnz 1 h hh)).mp
      (Complex.ext (mul_right_cancel₀ him (add_right_cancel wall)) gauge)
  apply lp.ext
  calc
    _ = assembleCoefficients (C 1) (pairedCoefficients C) := (assemble_paired C).symm
    _ = assembleCoefficients (D 1) (pairedCoefficients D) := by rw [exceptional, pairs]
    _ = _ := assemble_paired D

end OneWave.Derivative
