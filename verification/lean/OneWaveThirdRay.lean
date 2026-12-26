import OneWaveThirdSeparation

/-! # One angular readout for all later reference circles

Eliminating the two matched rows expresses each residual as an oriented area
times the conjugate first mode. On every zero of the same reference profile
the latter has a common complex direction up to a nonzero real multiplier.
-/

open Set Filter Topology
open scoped ComplexConjugate
noncomputable section

namespace OneWave.Hankel

open Reference
open private root_direction from OneWaveThirdBlock

private theorem root_im_ne {β r : ℝ} (hr : 0 < r) (zr : profile (realH 1) β r = 0) :
    (realH 1 r).im ≠ 0 := by
  intro him
  have h := root_direction zr
  rw [him, Complex.ofReal_zero, mul_zero] at h
  exact nonzero 1 hr h

/-- Exact signed residual, including the degenerate case of a zero chord. -/
theorem thirdBlock_area_identity {a b c β : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (za : profile (realH 1) β a = 0) (zb : profile (realH 1) β b = 0)
    (zc : profile (realH 1) β c = 0) (A B : ℂ)
    (wa : thirdBlock A B a = 0) (wb : thirdBlock A B b = 0) :
    (thirdRatio a - thirdRatio b) * thirdBlock A B c =
      -Complex.I * conj (realH 1 c) * (thirdArea a b c : ℂ) := by
  let d := Complex.I - (β : ℂ)
  let X := thirdRatio
  let row := fun r ↦ ((1 + 2*A) * d) * X r + conj d * conj (X r) - 2 * conj B * conj d
  have factor {r : ℝ} (hr : 0 < r) (zr : profile (realH 1) β r = 0) :
      2 * thirdBlock A B r = row r * ((realH 1 r).im : ℂ) := by
    have hp : X r * realH 1 r = realH 3 r := div_mul_cancel₀ _ (nonzero 1 hr)
    conv_lhs =>
      rw [thirdBlock, ← regular 3 hr, Complex.re_eq_add_conj, ← hp, root_direction zr]
      simp only [map_mul, Complex.conj_ofReal]
    dsimp only [row, d]
    ring
  have zero_row {r : ℝ} (hr : 0 < r) (zr : profile (realH 1) β r = 0)
      (wr : thirdBlock A B r = 0) : row r = 0 := by
    have h := factor hr zr
    rw [wr, mul_zero] at h
    exact (mul_eq_zero.mp h.symm).resolve_right (Complex.ofReal_ne_zero.mpr (root_im_ne hr zr))
  have ra := zero_row ha za wa
  have rb := zero_row hb zb wb
  let Δ := X a - X b
  let v := X c - X b
  have elim : Δ * row c = -conj d * ((conj Δ * v) - conj (conj Δ * v)) := by
    dsimp only [row, Δ, v] at *
    simp only [map_mul, map_sub, starRingEnd_self_apply]
    linear_combination (X a - X b) * rb + (X c - X b) * (ra - rb)
  rw [Complex.sub_conj, Complex.ofReal_mul, Complex.ofReal_ofNat] at elim
  have conjC : conj (realH 1 c) = conj d * ((realH 1 c).im : ℂ) := by
    conv_lhs => rw [root_direction zc, map_mul, Complex.conj_ofReal]
  change Δ * thirdBlock A B c = -Complex.I * conj (realH 1 c) * ((conj Δ * v).im : ℂ)
  apply mul_left_cancel₀ (show (2 : ℂ) ≠ 0 by norm_num)
  calc
    2 * (Δ * thirdBlock A B c) = Δ * (2 * thirdBlock A B c) := by ring
    _ = (Δ * row c) * ((realH 1 c).im : ℂ) := by rw [factor hc zc, mul_assoc]
    _ = _ := by rw [elim, conjC]; ring

/-- One of the two readout angles works for every matching pair of coefficients
and every third root with nonzero oriented area. -/
theorem exists_common_thirdBlock_angle {a b β : ℝ} (ha : 0 < a) (hb : 0 < b)
    (za : profile (realH 1) β a = 0) (zb : profile (realH 1) β b = 0)
    (hne : thirdRatio a - thirdRatio b ≠ 0) :
    ∃ θ ∈ ({0, Real.pi / 4} : Set ℝ), ∀ A B : ℂ, thirdBlock A B a = 0 →
      thirdBlock A B b = 0 → ∀ c > 0, profile (realH 1) β c = 0 → thirdArea a b c ≠ 0 →
        (Complex.exp (((2*θ : ℝ) : ℂ) * Complex.I) * thirdBlock A B c).im ≠ 0 := by
  let d := Complex.I - (β : ℂ)
  have hd : d ≠ 0 := by
    intro h
    have him := congrArg Complex.im h
    simp [d] at him
  let w := -Complex.I * conj d / (thirdRatio a - thirdRatio b)
  have hw : w ≠ 0 := div_ne_zero (mul_ne_zero (neg_ne_zero.mpr Complex.I_ne_zero)
    ((map_ne_zero _).mpr hd)) hne
  obtain ⟨θ, hθ, hread⟩ := exists_angle_thirdBlock hw
  refine ⟨θ, hθ, ?_⟩
  intro A B wa wb c hc zc harea
  have eq := thirdBlock_area_identity ha hb hc za zb zc A B wa wb
  rw [root_direction zc, map_mul, Complex.conj_ofReal] at eq
  have hscalar : thirdBlock A B c = w * (((realH 1 c).im * thirdArea a b c : ℝ) : ℂ) := by
    apply mul_left_cancel₀ hne
    rw [eq, Complex.ofReal_mul]
    dsimp only [w, d]
    field_simp
  rw [hscalar, ← mul_assoc, Complex.im_mul_ofReal]
  exact mul_ne_zero hread (mul_ne_zero (root_im_ne hc zc) harea)

/-- In the two-wall regime one angle reads all later third-order residuals. -/
theorem eventually_all_third_blocks_common_angle :
    ∀ᶠ a : ℝ in 𝓝[>] 0,
      let Z := profile (realH 1) (-(realH 1 a).re / (realH 1 a).im)
      Z a = 0 ∧ ∃ b ∈ Icc (2:ℝ) 10, a < b ∧ Z b = 0 ∧ (∀ t ∈ Ioo a b, 0 < Z t) ∧
        ∃ θ ∈ ({0, Real.pi / 4} : Set ℝ), ∀ A B : ℂ, thirdBlock A B a = 0 →
          thirdBlock A B b = 0 → ∀ c > b, Z c = 0 →
            (Complex.exp (((2*θ : ℝ) : ℂ) * Complex.I) * thirdBlock A B c).im ≠ 0 := by
  filter_upwards [roots_consecutive_separated, eventually_thirdArea_pos zero_lt_two 10] with a h sep
  obtain ⟨ha, _, _, _, za, _, _, b, hb, _, ab, zb, _, between, _⟩ := h
  have hne : thirdRatio a - thirdRatio b ≠ 0 :=
    sub_ne_zero.mpr (fun he ↦ (thirdRatio_im_strict ha ab za zb).ne (congrArg Complex.im he))
  obtain ⟨θ, hθ, read⟩ := exists_common_thirdBlock_angle ha (ha.trans ab) za zb hne
  exact ⟨za, b, hb, ab, zb, between, θ, hθ, fun A B wa wb c bc zc ↦
    read A B wa wb c ((ha.trans ab).trans bc) zc (sep b hb zb c bc zc).ne'⟩

end OneWave.Hankel
