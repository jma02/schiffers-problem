import ProjectiveForm

/-! # Spectral form bounds for a normal operator -/

open scoped InnerProductSpace ComplexOrder ComplexConjugate ComplexStarModule
noncomputable section

namespace Schiffer.Projective

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]

private abbrev Op (H : Type*) [NormedAddCommGroup H] [InnerProductSpace ℂ H] := H →L[ℂ] H

private def q (A : Op H) (x : H) := ⟪x, A x⟫_ℂ

private lemma q_selfAdjoint {A : Op H} (h : IsSelfAdjoint A) (x : H) : (q A x).im = 0 := by
  apply Complex.conj_eq_iff_im.mp
  change conj ⟪x,A x⟫_ℂ = ⟪x,A x⟫_ℂ
  rw [inner_conj_symm]
  conv_lhs => lhs; rw [← h.adjoint_eq]
  exact A.adjoint_inner_left x x

private lemma q_mono {A B : Op H} (h : A ≤ B) (x : H) : (q A x).re ≤ (q B x).re := by
  have v := ((ContinuousLinearMap.le_def _ _).mp h).re_inner_nonneg_right x
  simpa only [q, ContinuousLinearMap.sub_apply, inner_sub_right, RCLike.re_to_complex,
    Complex.sub_re, sub_nonneg] using v

/-- Evaluation on a vector commutes with taking the real and imaginary operator parts. -/
theorem inner_realPart_imaginaryPart (B : H →L[ℂ] H) (x : H) :
    (⟪x,B x⟫_ℂ).re = (⟪x,(ℜ B : H →L[ℂ] H) x⟫_ℂ).re ∧
      (⟪x,B x⟫_ℂ).im = (⟪x,(ℑ B : H →L[ℂ] H) x⟫_ℂ).re := by
  have split : q B x = q (ℜ B : Op H) x + Complex.I * q (ℑ B : Op H) x := by
    conv_lhs => rw [← realPart_add_I_smul_imaginaryPart B]
    simp only [q, ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, inner_add_right,
      inner_smul_right]
  change (q B x).re = _ ∧ (q B x).im = _
  rw [split, Complex.add_re, Complex.add_im, Complex.I_mul_re, Complex.I_mul_im,
    q_selfAdjoint (ℜ B).property x, q_selfAdjoint (ℑ B).property x, neg_zero, add_zero, zero_add]
  exact ⟨rfl,rfl⟩

set_option maxHeartbeats 1200000 in
/-- The spectral modulus dominates the real part. If the imaginary form is
nonpositive, the modulus is bounded by the modulus of the real part minus the
imaginary part. -/
theorem normal_modulus_order (B : H →L[ℂ] H) [hn : IsStarNormal B] :
    (ℜ B : H →L[ℂ] H) ≤ CFC.sqrt (B * star B) ∧
      ((∀ x, (⟪x,B x⟫_ℂ).im ≤ 0) → CFC.sqrt (B * star B) ≤
        CFC.sqrt ((ℜ B : H →L[ℂ] H) * star (ℜ B : H →L[ℂ] H)) - (ℑ B : H →L[ℂ] H)) := by
  let X := spectrum ℂ B
  let φ := cfcHom hn (R := ℂ)
  let Z : C(X,ℂ) := (ContinuousMap.id ℂ).restrict X
  let realFn (f : ℂ → ℝ) (hf : Continuous f) : C(X,ℂ) :=
    ⟨fun z => ↑(f z), Complex.continuous_ofReal.comp (hf.comp continuous_subtype_val)⟩
  let r := realFn Complex.re Complex.continuous_re
  let j := realFn Complex.im Complex.continuous_im
  let absR := realFn (fun z => |z.re|) Complex.continuous_re.abs
  let m := realFn (fun z => ‖z‖) continuous_norm
  have sa (f : ℂ → ℝ) (hf : Continuous f) : IsSelfAdjoint (φ (realFn f hf)) := by
    apply IsSelfAdjoint.map _ φ
    ext z
    change conj (↑(f z) : ℂ) = _
    simp [realFn]
  have hz : φ Z = B := cfcHom_id hn
  have hzero : φ (0 : C(X,ℂ)) = 0 := map_zero _
  have realNonneg (f : ℂ → ℝ) (hf : Continuous f) (h : ∀ z, 0 ≤ f z) : 0 ≤ φ (realFn f hf) := by
    rw [← hzero]
    apply cfcHom_mono hn
    intro z
    exact Complex.real_le_real.mpr (h z)
  have square : φ m = CFC.sqrt (B * star B) := by
    symm
    apply CFC.sqrt_unique _ (realNonneg _ continuous_norm norm_nonneg)
    have e : m * m = Z * star Z := by
      ext z
      change (‖(z : ℂ)‖ : ℂ) * ↑‖(z : ℂ)‖ = (z : ℂ) * conj ↑z
      rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, pow_two, Complex.ofReal_mul]
    simpa only [map_mul, map_star, hz] using congrArg φ e
  have identify : B = φ r + Complex.I • φ j := by
    have e : Z = r + Complex.I • j := by
      ext z
      change (z : ℂ) = ↑(z : ℂ).re + Complex.I * ↑(z : ℂ).im
      rw [mul_comm, Complex.re_add_im]
    simpa only [map_smul, map_add, hz] using congrArg φ e
  have sr := sa _ Complex.continuous_re
  have sj := sa _ Complex.continuous_im
  have r_eq : (ℜ B : Op H) = φ r := by
    conv_lhs => rw [identify, map_add, realPart_I_smul, sj.imaginaryPart, neg_zero, add_zero]
    exact sr.coe_realPart
  have j_eq : (ℑ B : Op H) = φ j := by
    conv_lhs => rw [identify, map_add, sr.imaginaryPart, zero_add, imaginaryPart_I_smul]
    exact sj.coe_realPart
  have abs_eq : φ absR = CFC.sqrt (φ r * star (φ r)) := by
    symm
    apply CFC.sqrt_unique _ (realNonneg _ Complex.continuous_re.abs (fun z => abs_nonneg z.re))
    rw [sr.star_eq, ← map_mul, ← map_mul]
    congr 1
    ext z
    change (↑|(z : ℂ).re| : ℂ) * ↑|(z : ℂ).re| = ↑(z : ℂ).re * ↑(z : ℂ).re
    norm_cast
    rw [← sq, sq_abs, sq]
  rw [r_eq, j_eq, ← square, ← abs_eq]
  constructor
  · apply cfcHom_mono hn
    intro z
    exact Complex.real_le_real.mpr ((le_abs_self _).trans (Complex.abs_re_le_norm z))
  · intro him
    have negJ : 0 ≤ -(φ j) := by
      apply (ContinuousLinearMap.nonneg_iff_isPositive _).mpr
      refine ⟨(sa _ Complex.continuous_im).neg, fun x => ?_⟩
      change 0 ≤ (⟪-(φ j x),x⟫_ℂ).re
      rw [inner_neg_left, Complex.neg_re, neg_nonneg]
      change RCLike.re ⟪φ j x,x⟫_ℂ ≤ 0
      rw [inner_re_symm]
      change (q (φ j) x).re ≤ 0
      rw [← j_eq]
      exact (inner_realPart_imaginaryPart B x).2.ge.trans (him x)
    have pre : 0 ≤ -j := (cfcHom_nonneg_iff hn).mp (by simpa only [map_neg] using negJ)
    rw [← map_sub]
    apply cfcHom_mono hn
    intro z
    have hi : (z : ℂ).im ≤ 0 := by
      have v := pre z
      change (0 : ℂ) ≤ -(↑(z : ℂ).im : ℂ) at v
      exact neg_nonneg.mp (Complex.real_le_real.mp (by simpa using v : (0 : ℂ) ≤ ↑(-(z : ℂ).im)))
    change (↑‖(z : ℂ)‖ : ℂ) ≤ ↑|(z : ℂ).re| - ↑(z : ℂ).im
    norm_cast
    simpa only [abs_of_nonpos hi, sub_eq_add_neg] using Complex.norm_le_abs_re_add_abs_im (z : ℂ)

/-- The real part of a normal operator's quadratic form is bounded by its modulus form. -/
theorem re_inner_le_modulusForm (B : H →L[ℂ] H) [IsStarNormal B] (x : H) :
    (⟪x,B x⟫_ℂ).re ≤ modulusForm B x :=
  ((inner_realPart_imaginaryPart B x).1).trans_le (q_mono (normal_modulus_order B).1 x)

/-- The optical identity bounds the modulus form by the modulus form of the real
operator part and the scattered energy. -/
theorem modulusForm_le_realPart_add_energy {B : H →L[ℂ] H} [IsStarNormal B] {γ : ℝ}
    (hγ : 0 ≤ γ) (optical : ∀ x, (⟪x,B x⟫_ℂ).im = -γ * ‖B x‖ ^ 2) (x : H) :
    modulusForm B x ≤ modulusForm (ℜ B : H →L[ℂ] H) x + γ * ‖B x‖ ^ 2 := by
  have order := (normal_modulus_order B).2 (fun y => (optical y).trans_le
    (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hγ) (sq_nonneg _)))
  have bound := q_mono order x
  simp only [q, ContinuousLinearMap.sub_apply, inner_sub_right, Complex.sub_re] at bound
  rw [← (inner_realPart_imaginaryPart B x).2, optical, neg_mul, sub_neg_eq_add] at bound
  exact bound

end Schiffer.Projective
