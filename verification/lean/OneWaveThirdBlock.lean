import OneWaveThirdOrder
import OneWaveHankelSeed
import OneWaveReferenceZeros

/-! # A third angular residual on three reference circles -/

open scoped ComplexConjugate
noncomputable section

namespace OneWave.Hankel

/-- The projected third-order variation for two complex control coefficients. -/
def thirdBlock (hA hB : ℂ) (r : ℝ) : ℂ :=
  (RegularBessel.J 3 r : ℂ) + hA * realH 3 r - conj (hB * realH 1 r)

/-- On a zero of the real reference profile, the first outgoing mode is a
real multiple of the fixed complex direction `I - β`. -/
private theorem root_direction {β r : ℝ} (hr : Reference.profile (realH 1) β r = 0) :
    realH 1 r = (Complex.I - (β : ℂ)) * ((realH 1 r).im : ℂ) := by
  change (realH 1 r).re + β * (realH 1 r).im = 0 at hr
  apply Complex.ext
  · simp only [Complex.re_mul_ofReal, Complex.sub_re, Complex.I_re, Complex.ofReal_re]
    linarith
  · simp

/-- Differences of two zero equations remove the common constant. Two
independent differences force the coefficient of the conjugate term to vanish. -/
private theorem collinear_of_affine_conjugate {A ρ k x y z : ℂ} (hρ : ρ ≠ 0)
    (hx : A*x + ρ*conj x = k) (hy : A*y + ρ*conj y = k) (hz : A*z + ρ*conj z = k) :
    (conj (x - y) * (z - y)).im = 0 := by
  have eq : ρ * (conj (x-y) * (z-y) - conj (z-y) * (x-y)) = 0 := by
    simp only [map_sub]
    linear_combination (z-y) * (hx - hy) - (x-y) * (hz - hy)
  have conjEq : conj (x-y) * (z-y) = conj (conj (x-y) * (z-y)) := by
    rw [map_mul, starRingEnd_self_apply, mul_comm (x-y)]
    exact sub_eq_zero.mp ((mul_eq_zero.mp eq).resolve_left hρ)
  have him := congrArg Complex.im conjEq
  rw [Complex.conj_im] at him
  linarith

/-- For noncollinear third-to-first ratios, satisfying the first two zero
equations forces a nonzero residual on the third reference circle. -/
theorem thirdBlock_ne_of_noncollinear {a b c β : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (za : Reference.profile (realH 1) β a = 0) (zb : Reference.profile (realH 1) β b = 0)
    (zc : Reference.profile (realH 1) β c = 0)
    (hne : (conj (thirdRatio a - thirdRatio b) * (thirdRatio c - thirdRatio b)).im ≠ 0)
    (hA hB : ℂ) (wa : thirdBlock hA hB a = 0) (wb : thirdBlock hA hB b = 0) :
    thirdBlock hA hB c ≠ 0 := by
  let dir := Complex.I - (β : ℂ)
  have hdir : dir ≠ 0 := by
    intro h
    have him := congrArg Complex.im h
    simp [dir] at him
  let ρ := conj dir / dir
  have hρ : ρ ≠ 0 := div_ne_zero ((map_ne_zero _).mpr hdir) hdir
  have fixed {r : ℝ} (zr : Reference.profile (realH 1) β r = 0) :
      conj (realH 1 r) = ρ * realH 1 r := by
    conv_lhs => rw [root_direction zr, map_mul, Complex.conj_ofReal]
    conv_rhs => rw [root_direction zr]
    dsimp only [ρ, dir]
    rw [← mul_assoc, div_mul_cancel₀ _ hdir]
  have row {r : ℝ} (hr : 0 < r) (zr : Reference.profile (realH 1) β r = 0)
      (wr : thirdBlock hA hB r = 0) :
      (1 + 2*hA) * thirdRatio r + ρ * conj (thirdRatio r) = 2 * conj hB * ρ := by
    have h₁ : realH 1 r ≠ 0 := nonzero 1 hr
    have pair : thirdRatio r * realH 1 r = realH 3 r := div_mul_cancel₀ _ h₁
    rw [thirdBlock, ← regular 3 hr, Complex.re_eq_add_conj, ← pair, map_mul, map_mul,
      fixed zr] at wr
    apply mul_right_cancel₀ h₁
    linear_combination 2 * wr
  intro wc
  exact hne (collinear_of_affine_conjugate hρ (row ha za wa) (row hb zb wb) (row hc zc wc))

/-- The two angles zero and π/4 read the imaginary and real parts of a
nonzero second angular harmonic. -/
theorem exists_angle_thirdBlock {w : ℂ} (hw : w ≠ 0) :
    ∃ θ ∈ ({0, Real.pi / 4} : Set ℝ), (Complex.exp (((2*θ : ℝ) : ℂ)*Complex.I)*w).im ≠ 0 := by
  by_cases hi : w.im = 0
  · have hr : w.re ≠ 0 := fun h ↦ hw (Complex.ext h hi)
    refine ⟨Real.pi / 4, by simp, ?_⟩
    rw [show 2*(Real.pi/4) = Real.pi/2 by ring, Complex.ofReal_div, Complex.ofReal_ofNat,
      Complex.exp_pi_div_two_mul_I, Complex.I_mul_im]
    exact hr
  · exact ⟨0, by simp, by simpa using hi⟩

end OneWave.Hankel
