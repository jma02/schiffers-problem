import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Complex.Arg
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Neumann wall equations and Fourier blocks

The derivatives in the pointwise wall equations are complex numbers. The
pointwise arguments apply to both ordinary and covariant derivatives.
The modal comparison below uses real Bessel equation and Wronskian data as
hypotheses. No construction of special functions or of a moving wall is used.
-/

namespace OneWave.Hard

noncomputable section

open scoped ComplexConjugate
open Set

/-- Oriented area of two complex numbers viewed as real vectors. -/
def area (z w : ℂ) : ℝ := (conj z * w).im

private theorem area_coords (z w : ℂ) :
    area z w = z.re * w.im - z.im * w.re := by
  simp [area, Complex.mul_im, sub_eq_add_neg]

/-- The two scalar residuals reconstruct the complex normal derivative after
multiplication by the angular current. -/
theorem reconstruct_normal (u t n : ℂ) :
    (area u t : ℂ) * n = (area n t : ℂ) * u + (area u n : ℂ) * t := by
  apply Complex.ext <;> simp [area_coords, Complex.mul_re, Complex.mul_im] <;> ring

/-- If the angular current is bounded away from zero, the two scalar
residuals control the size of the normal derivative. The denominator
exhibits the loss of control as the angular current tends to zero. -/
theorem normal_residual_bound (u t n : ℂ) (h : area u t ≠ 0) :
    ‖n‖ ≤ (|area n t| * ‖u‖ + |area u n| * ‖t‖) / |area u t| := by
  apply (le_div_iff₀ (abs_pos.mpr h)).mpr
  calc
    ‖n‖ * |area u t| = ‖(area u t : ℂ) * n‖ := by simp [mul_comm]
    _ = ‖(area n t : ℂ) * u + (area u n : ℂ) * t‖ := congrArg norm (reconstruct_normal u t n)
    _ ≤ ‖(area n t : ℂ) * u‖ + ‖(area u n : ℂ) * t‖ := norm_add_le ..
    _ = _ := by simp

/-- On a streamline the normal derivative vanishes when the determinant
vanishes and the angular current is nonzero. The coefficients include the
polar metric and any real normalization of the normal. -/
theorem normal_eq_zero {u dr dt : ℂ} {v w : ℝ}
    (angular : area u dt ≠ 0) (determinant : area dr dt = 0)
    (streamline : area u ((v : ℂ) * dr + (w : ℂ) * dt) = 0) :
    (v : ℂ) * dr + (w : ℂ) * dt = 0 := by
  let n := (v : ℂ) * dr + (w : ℂ) * dt
  have hdet : area n dt = v * area dr dt := by
    simp [n, area_coords, Complex.mul_re, Complex.mul_im]
    ring
  have h := reconstruct_normal u dt n
  rw [hdet, determinant, mul_zero, show area u n = 0 from streamline] at h
  simpa [angular] using h

/-- If all directions have the same phase the two residuals can vanish with
a nonzero normal derivative, even at nonzero field value. -/
theorem degenerate_current_example :
    ∃ u t n : ℂ, u ≠ 0 ∧ t ≠ 0 ∧ n ≠ 0 ∧
      area u t = 0 ∧ area u n = 0 ∧ area n t = 0 := by
  exact ⟨1, 1, 1, by simp [area]⟩

/-- A real gauge connection contributes no imaginary current. -/
theorem covariant_current (u d : ℂ) (c : ℝ) :
    area u (d - (c : ℂ) * u) = area u d := by
  simp [area_coords, Complex.mul_re, Complex.mul_im]
  ring

/-- Under the pointwise gauge derivative identities the determinant and
current of the gauged field give the physical Neumann condition. Here
`scale` is the real nonzero gauge factor, and `vr, vt` form the normal in
the chosen coordinates. -/
theorem physical_neumann_of_gauge {u dr dt ur ut : ℂ}
    {scale cr ct vr vt : ℝ} (hs : scale ≠ 0)
    (hr : dr - (cr : ℂ) * u = (scale : ℂ) * ur)
    (ht : dt - (ct : ℂ) * u = (scale : ℂ) * ut)
    (angular : area u dt ≠ 0)
    (determinant : area (dr - (cr : ℂ) * u) (dt - (ct : ℂ) * u) = 0)
    (streamline : area u ((vr : ℂ) * dr + (vt : ℂ) * dt) = 0) :
    (vr : ℂ) * ur + (vt : ℂ) * ut = 0 := by
  have hcorr : (vr : ℂ) * (dr - (cr : ℂ) * u) + (vt : ℂ) * (dt - (ct : ℂ) * u) =
      (vr : ℂ) * dr + (vt : ℂ) * dt - ((vr * cr + vt * ct : ℝ) : ℂ) * u := by
    push_cast
    ring
  have h := normal_eq_zero (v := vr) (w := vt) (u := u)
    (by rwa [covariant_current] : area u (dt - (ct : ℂ) * u) ≠ 0) determinant
    (by rwa [hcorr, covariant_current])
  rw [hr, ht] at h
  have he : (scale : ℂ) * ((vr : ℂ) * ur + (vt : ℂ) * ut) = 0 := by
    linear_combination h
  exact (mul_eq_zero.mp he).resolve_left (Complex.ofReal_ne_zero.mpr hs)

/-- The derivative of the graph primitive is evaluated along the real graph
`r(θ)`. The tangent level equation gives zero current for the unnormalized
normal derivative `uᵣ - r'(θ) uθ / r²`. -/
theorem neumann_on_radial_graph {u dr dt : ℂ} {r slope : ℝ}
    (hr : r ≠ 0) (angular : area u dt ≠ 0) (determinant : area dr dt = 0)
    (level : -(area u dt) / r * slope + r * area u dr = 0) :
    dr + ((-slope / r ^ 2 : ℝ) : ℂ) * dt = 0 := by
  have h : area u ((1 : ℂ) * dr + ((-slope / r ^ 2 : ℝ) : ℂ) * dt) =
      area u dr + (-slope / r ^ 2) * area u dt := by
    generalize -slope / r ^ 2 = w
    simp [area_coords, Complex.mul_re, Complex.mul_im]
    ring
  have he : area u dr + (-slope / r ^ 2) * area u dt = 0 := by
    field_simp [hr] at level ⊢
    linear_combination level
  simpa using normal_eq_zero (v := 1) (w := -slope / r ^ 2) angular determinant (h.trans he)

/-- At two radii, common nonzero column factors and radius-dependent nonzero
row factors have no effect on the row-ratio test. -/
theorem row_det_ne_iff {A B C D L R s t : ℂ}
    (hB : B ≠ 0) (hD : D ≠ 0) (hL : L ≠ 0) (hR : R ≠ 0)
    (hs : s ≠ 0) (ht : t ≠ 0) :
    (s * A / L) * (t * D / R) - (s * B / R) * (t * C / L) ≠ 0 ↔
      A / B ≠ C / D := by
  apply not_congr
  rw [div_eq_div_iff hB hD]
  have he : (s * A / L) * (t * D / R) - (s * B / R) * (t * C / L) =
      s * t / (L * R) * (A * D - C * B) := by ring
  rw [he, mul_eq_zero, or_iff_right (div_ne_zero (mul_ne_zero hs ht) (mul_ne_zero hL hR)),
    sub_eq_zero]

/-- In the open right half-plane no wrapping occurs when the two derivative
phases are added. Conjugation is in the denominator in the Neumann blocks. -/
theorem arg_conjugate_quotient {x y : ℂ} {k : ℝ}
    (hx : 0 < x.re) (hy : 0 < y.re) (hk : 0 < k) :
    Complex.arg ((k : ℂ) * (x / conj y)) = x.arg + y.arg := by
  have hx' : x ≠ 0 := by intro e; simp [e] at hx
  have hy' : y ≠ 0 := by intro e; simp [e] at hy
  have h₁ := abs_lt.mp (Complex.abs_arg_lt_pi_div_two_iff.mpr (Or.inl hx))
  have h₂ := abs_lt.mp (Complex.abs_arg_lt_pi_div_two_iff.mpr (Or.inl hy))
  rw [Complex.arg_real_mul _ hk, div_eq_mul_inv, Complex.inv_def, Complex.conj_conj,
    ← mul_assoc, Complex.arg_mul_real, Complex.arg_mul hx' hy']
  · constructor <;> linarith
  · exact inv_pos.mpr (Complex.normSq_pos.mpr (by simpa using hy'))

/-- Real Bessel ODE data for one derivative mode on the open interval.
The sign of the coefficient `q = m²/r² - 1` and of the Wronskian enter
explicitly. The functions `Jp` and `Yp` denote the first derivatives. -/
theorem bessel_derivative_phase_strictAnti {J Y Jp Yp q : ℝ → ℝ}
    (hJ : ∀ r ∈ Ioo (0 : ℝ) 2,
      HasDerivAt Jp (-Jp r / r + q r * J r) r)
    (hY : ∀ r ∈ Ioo (0 : ℝ) 2,
      HasDerivAt Yp (-Yp r / r + q r * Y r) r)
    (hq : ∀ r ∈ Ioo (0 : ℝ) 2, 0 < q r)
    (hW : ∀ r ∈ Ioo (0 : ℝ) 2, 0 < J r * Yp r - Jp r * Y r)
    (hpos : ∀ r ∈ Ioo (0 : ℝ) 2, 0 < Jp r) :
    StrictAntiOn (fun r ↦ (Complex.mk (Jp r) (Yp r)).arg) (Ioo 0 2) := by
  have hslope (r) (hr : r ∈ Ioo (0 : ℝ) 2) :
      HasDerivAt (fun x ↦ Yp x / Jp x)
        (-(q r * (J r * Yp r - Jp r * Y r)) / Jp r ^ 2) r := by
    convert (hY r hr).div (hJ r hr) (hpos r hr).ne' using 1
    ring
  have hanti : StrictAntiOn (fun x ↦ Yp x / Jp x) (Ioo (0 : ℝ) 2) := by
    apply strictAntiOn_of_deriv_neg (convex_Ioo ..) (fun r hr ↦ (hslope r hr).continuousAt.continuousWithinAt)
    intro r hr
    have hr' := interior_subset hr
    rw [(hslope r hr').deriv]
    exact div_neg_of_neg_of_pos (neg_neg_of_pos (mul_pos (hq r hr') (hW r hr')))
      (sq_pos_of_pos (hpos r hr'))
  have phase (r) (hr : r ∈ Ioo (0 : ℝ) 2) :
      (Complex.mk (Jp r) (Yp r)).arg = Real.arctan (Yp r / Jp r) := by
    let z := Complex.mk (Jp r) (Yp r)
    have h := abs_lt.mp ((Complex.abs_arg_lt_pi_div_two_iff (z := z)).mpr (Or.inl (hpos r hr)))
    exact ((congrArg Real.arctan (Complex.tan_arg z)).symm.trans (Real.arctan_tan h.1 h.2)).symm
  intro a ha b hb hab
  dsimp only
  rw [phase a ha, phase b hb]
  exact Real.arctan_strictMono (hanti ha hb hab)

/-- The two numerator and denominator prefactors multiply the derivatives
in the normalized row ratios of the paper. -/
def modalRatio (n : ℕ) (r : ℝ) (x y : ℂ) : ℂ :=
  (((n : ℝ) + 1 - r ^ 2 : ℝ) : ℂ) * x / ((((n : ℝ) - 1 + r ^ 2 : ℝ) : ℂ) * conj y)

/-- For every order at least three, the Bessel phase comparison excludes
proportional rows on the entire interval, simultaneously in both radii. -/
theorem high_mode_ratios_ne {n : ℕ} (hn : 3 ≤ n) {x y : ℝ → ℂ}
    (hx : ∀ r ∈ Ioo (0 : ℝ) 2, 0 < (x r).re)
    (hy : ∀ r ∈ Ioo (0 : ℝ) 2, 0 < (y r).re)
    (h₁ : StrictAntiOn (fun r ↦ (x r).arg) (Ioo 0 2))
    (h₂ : StrictAntiOn (fun r ↦ (y r).arg) (Ioo 0 2))
    {a b : ℝ} (ha : a ∈ Ioo 0 2) (hb : b ∈ Ioo 0 2) (hab : a < b) :
    modalRatio n a (x a) (y a) ≠ modalRatio n b (x b) (y b) := by
  have hn' : (3 : ℝ) ≤ n := by exact_mod_cast hn
  have phase (r) (hr : r ∈ Ioo (0 : ℝ) 2) :
      (modalRatio n r (x r) (y r)).arg = (x r).arg + (y r).arg := by
    let k := ((n : ℝ) + 1 - r ^ 2) / ((n : ℝ) - 1 + r ^ 2)
    have hk : 0 < k := by
      apply div_pos
      · nlinarith only [hn', hr.1, hr.2, mul_pos (sub_pos.mpr hr.2) (show 0 < 2 + r by linarith [hr.1])]
      · nlinarith only [hn', sq_nonneg r]
    have e : modalRatio n r (x r) (y r) = (k : ℂ) * (x r / conj (y r)) := by
      dsimp [modalRatio, k]
      push_cast
      simp only [div_eq_mul_inv, mul_inv_rev]
      ring
    rw [e, arg_conjugate_quotient (hx r hr) (hy r hr) hk]
  intro he
  have he' := congrArg Complex.arg he
  rw [phase a ha, phase b hb] at he'
  exact (add_lt_add (h₁ ha hb hab) (h₂ ha hb hab)).ne he'.symm

/-- A row of the actual Neumann Fourier matrix. The inputs are the two
derivatives at the wall and the two column denominators, with conjugation
on the upper-order column. -/
def modalRow (n : ℕ) (h r : ℝ) (x y L R : ℂ) : ℂ × ℂ :=
  let s : ℂ := ((r / h : ℝ) ^ n / 2 : ℝ)
  let α : ℝ := r ^ 2 - 1
  (s * ((1 - α / n : ℝ) : ℂ) * x / L, s * ((1 + α / n : ℝ) : ℂ) * conj y / conj R)

/-- Exact row/column normalization, including the nonzero Hankel values at
the auxiliary radius. This equivalence applies also to the first two modes. -/
theorem modalRow_det_ne_iff {n : ℕ} (hn : 0 < n) {h a b : ℝ}
    (hh : 0 < h) (ha : 0 < a) (hb : 0 < b)
    {xa ya xb yb L R : ℂ} (hya : ya ≠ 0) (hyb : yb ≠ 0) (hL : L ≠ 0) (hR : R ≠ 0) :
    (modalRow n h a xa ya L R).1 * (modalRow n h b xb yb L R).2 -
      (modalRow n h a xa ya L R).2 * (modalRow n h b xb yb L R).1 ≠ 0 ↔
      modalRatio n a xa ya ≠ modalRatio n b xb yb := by
  let scale (r : ℝ) : ℝ := (r / h) ^ n / 2 / n
  let low (r : ℝ) : ℝ := n + 1 - r ^ 2
  let up (r : ℝ) : ℝ := n - 1 + r ^ 2
  have hn' : 0 < (n : ℝ) := by exact_mod_cast hn
  have one_le : (1 : ℝ) ≤ n := by exact_mod_cast hn
  have hscale (r : ℝ) (hr : 0 < r) : (scale r : ℂ) ≠ 0 := by
    apply Complex.ofReal_ne_zero.mpr
    exact (div_pos (div_pos (pow_pos (div_pos hr hh) n) (by norm_num)) hn').ne'
  have hup (r : ℝ) (hr : 0 < r) : (up r : ℂ) ≠ 0 := by
    apply Complex.ofReal_ne_zero.mpr
    apply ne_of_gt
    dsimp [up]
    linarith [sq_pos_of_pos hr]
  have row (r : ℝ) (x y : ℂ) :
      modalRow n h r x y L R =
        ((scale r : ℂ) * ((low r : ℂ) * x) / L, (scale r : ℂ) * ((up r : ℂ) * conj y) / conj R) := by
    have f₁ : (r / h) ^ n / 2 * (1 - (r ^ 2 - 1) / n) = scale r * low r := by
      dsimp [scale, low]; field_simp; ring
    have f₂ : (r / h) ^ n / 2 * (1 + (r ^ 2 - 1) / n) = scale r * up r := by
      dsimp [scale, up]; field_simp; ring
    unfold modalRow
    dsimp only
    simp only [← mul_assoc, ← Complex.ofReal_mul, f₁, f₂]
  rw [row, row]
  apply row_det_ne_iff (mul_ne_zero (hup a ha) (show conj ya ≠ 0 by simpa using hya))
    (mul_ne_zero (hup b hb) (show conj yb ≠ 0 by simpa using hyb)) hL (show conj R ≠ 0 by simpa using hR)
    (hscale a ha) (hscale b hb)

/-- The exceptional first-mode ratio at the outer limiting radius cannot
equal its inner limit when numerator and denominator have the same nonzero
real part. -/
theorem first_mode_ratio_ne {z w : ℂ} (same : z.re = w.re) (hn : w.re ≠ 0) :
    z / w ≠ -(1 / 2 : ℂ) := by
  have hw : w ≠ 0 := by intro h; simp [h] at hn
  intro he
  have h := congrArg Complex.re ((div_eq_iff hw).mp he)
  norm_num [Complex.mul_re] at h
  exact hn (by linarith)

/-- At the outer limiting radius, the order-two derivative recurrence and
the zero of the real first derivative provide the first-mode separation. -/
theorem first_mode_at_critical_radius {c : ℝ} (hc : c ≠ 0) (hsq : c ^ 2 ≠ 2)
    {H Hp D₀ D₂ : ℂ} (hH : H.re ≠ 0) (hcrit : Hp.re = 0)
    (d₀ : D₀ = -H) (d₂ : D₂ = ((1 - 2/c^2 : ℝ) : ℂ) * H + ((2/c : ℝ) : ℂ) * Hp) :
    modalRatio 1 c D₀ D₂ ≠ -(1/2 : ℂ) := by
  let z := ((2 - c^2 : ℝ) : ℂ) * D₀
  let w := ((c^2 : ℝ) : ℂ) * conj D₂
  have hz : z.re = (c^2 - 2) * H.re := by
    simp only [z, d₀, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, Complex.neg_re, zero_mul, sub_zero]
    ring
  have hw : w.re = (c^2 - 2) * H.re := by
    simp only [w, d₂, Complex.mul_re, Complex.add_re, Complex.conj_re, Complex.ofReal_re,
      Complex.ofReal_im, zero_mul, mul_zero, sub_zero, hcrit, add_zero]
    field_simp
  have he : modalRatio 1 c D₀ D₂ = z / w := by
    norm_num [modalRatio, z, w]
  rw [he]
  exact first_mode_ratio_ne (hz.trans hw.symm) (hw ▸ mul_ne_zero (sub_ne_zero.mpr hsq) hH)

/-- The outer second-mode ratio is nonzero as soon as c² exceeds three
and the two radial Hankel derivatives are nonzero. -/
theorem second_mode_at_critical_radius {c : ℝ} (hc : 3 < c ^ 2)
    {x y : ℂ} (hx : x ≠ 0) (hy : y ≠ 0) : modalRatio 2 c x y ≠ 0 := by
  have hl : (2 : ℝ) + 1 - c ^ 2 ≠ 0 := by linarith
  have hu : (2 : ℝ) - 1 + c ^ 2 ≠ 0 := by linarith
  exact div_ne_zero (mul_ne_zero (Complex.ofReal_ne_zero.mpr hl) hx)
    (mul_ne_zero (Complex.ofReal_ne_zero.mpr hu) (by simpa using hy))

open Filter Topology

/-- One parameter neighborhood works for every Fourier order. The two
exceptional inner and outer limits are inputs. All higher orders use the
phase comparison on the fixed radial interval. -/
theorem all_modes_eventually_separated {P : Type*} {l : Filter P} {a b : P → ℝ}
    {x y : ℕ → ℝ → ℂ} {v₁ v₂ : ℂ}
    (hr : ∀ᶠ p in l, a p ∈ Ioo 0 2 ∧ b p ∈ Ioo 0 2 ∧ a p < b p)
    (hx : ∀ n, 3 ≤ n → ∀ r ∈ Ioo (0 : ℝ) 2, 0 < (x n r).re)
    (hy : ∀ n, 3 ≤ n → ∀ r ∈ Ioo (0 : ℝ) 2, 0 < (y n r).re)
    (h₁ : ∀ n, 3 ≤ n → StrictAntiOn (fun r ↦ (x n r).arg) (Ioo 0 2))
    (h₂ : ∀ n, 3 ≤ n → StrictAntiOn (fun r ↦ (y n r).arg) (Ioo 0 2))
    (ia₁ : Tendsto (fun p ↦ modalRatio 1 (a p) (x 1 (a p)) (y 1 (a p))) l (𝓝 (-(1/2 : ℂ))))
    (ib₁ : Tendsto (fun p ↦ modalRatio 1 (b p) (x 1 (b p)) (y 1 (b p))) l (𝓝 v₁))
    (ia₂ : Tendsto (fun p ↦ modalRatio 2 (a p) (x 2 (a p)) (y 2 (a p))) l (𝓝 0))
    (ib₂ : Tendsto (fun p ↦ modalRatio 2 (b p) (x 2 (b p)) (y 2 (b p))) l (𝓝 v₂))
    (hv₁ : v₁ ≠ -(1/2 : ℂ)) (hv₂ : v₂ ≠ 0) :
    ∀ᶠ p in l, ∀ n, 1 ≤ n →
      modalRatio n (a p) (x n (a p)) (y n (a p)) ≠
      modalRatio n (b p) (x n (b p)) (y n (b p)) := by
  filter_upwards [hr, (ia₁.sub ib₁).eventually_ne (sub_ne_zero.mpr hv₁.symm),
    (ia₂.sub ib₂).eventually_ne (sub_ne_zero.mpr hv₂.symm)] with p hp low₁ low₂
  intro n hn
  rcases lt_or_ge n 3 with h | h
  · obtain rfl | rfl : n = 1 ∨ n = 2 := by omega
    · exact sub_ne_zero.mp low₁
    · exact sub_ne_zero.mp low₂
  · exact high_mode_ratios_ne h (hx n h) (hy n h) (h₁ n h) (h₂ n h) hp.1 hp.2.1 hp.2.2

end

end OneWave.Hard
