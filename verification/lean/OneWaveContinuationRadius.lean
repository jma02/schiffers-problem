import OneWaveContinuationBounds

/-! # The square-root coordinate near a positive reference radius -/

noncomputable section
open Filter Set Metric Topology
open scoped NNReal
namespace OneWave.Angular
open Wiener Graph

/-- Principal branch near s=0 of the radius on ζ=j²(1+s)/z. -/
def radius (j : ℝ) (s : ℂ) : ℂ := (j:ℂ) * (1+s)^(2⁻¹:ℂ)

@[simp] theorem radius_zero (j : ℝ) : radius j 0 = (j:ℂ) := by simp [radius]

theorem radius_real (j t : ℝ) (ht : 0 ≤ 1+t) : radius j t = (j*Real.sqrt (1+t) : ℝ) := by
  rw [radius,Real.sqrt_eq_rpow,Complex.ofReal_mul,Complex.ofReal_cpow ht]
  push_cast
  simp [one_div]

theorem radius_physical {j : ℝ} (hj : 0 < j) (z : ℂ) : radius j (displacement j z) = (‖z‖:ℂ) := by
  have h : 1 + (‖z‖^2 / j^2 - 1) = ‖z‖^2 / j^2 := by ring
  rw [displacement,radius_real _ _ (by rw [h]; exact div_nonneg (sq_nonneg _) (sq_nonneg _)),h,
    Real.sqrt_div (sq_nonneg _),Real.sqrt_sq (norm_nonneg _),Real.sqrt_sq hj.le]
  field_simp

theorem radius_differentiableAt (j : ℝ) {s : ℂ} (hs : ‖s‖ < 1) : DifferentiableAt ℂ (radius j) s := by
  have hre : 0 < (1+s).re := by
    have h := (abs_le.mp (Complex.abs_re_le_norm s)).1
    simp only [Complex.add_re,Complex.one_re]
    linarith
  exact ((differentiableAt_const (1:ℂ)).add differentiableAt_id |>.cpow_const
    (Complex.mem_slitPlane_iff.mpr (.inl hre))).const_mul (j:ℂ)

/-- A single closed complex disk realizes both strict radial inequalities and
can be taken inside any previously fixed disk of scalar analyticity. -/
theorem exists_radius_bounds (r : Radii) {j L ε : ℝ} (hj : 0 < j) (hε : 0 < ε)
    (hl : r.outer < L) (h₁ : r.inner*r.outer < j^2) (h₂ : j^2 < r.inner*L) :
    ∃ δ : ℝ≥0, 0 < δ ∧ (δ:ℝ) < ε ∧ DiffContOnCl ℂ (radius j) (ball 0 (δ:ℝ)) ∧
      ∃ b : Bounds r δ (radius j), b.L = L := by
  have hL := (r.positive.trans r.lt_outer).trans hl
  have hpos := mul_pos r.positive hL
  let q := (max (r.outer/L) (j^2/(r.inner*L)) + 1)/2
  have hq : max (r.outer/L) (j^2/(r.inner*L)) < 1 :=
    max_lt ((div_lt_one hL).mpr hl) ((div_lt_one hpos).mpr h₂)
  have hq₁ : r.outer/L < q := by dsimp [q]; linarith [le_max_left (r.outer/L) (j^2/(r.inner*L))]
  have hq₂ : j^2/(r.inner*L) < q := by dsimp [q]; linarith [le_max_right (r.outer/L) (j^2/(r.inner*L))]
  have ha := (radius_differentiableAt j (s := 0) (by norm_num)).continuousAt.norm
  have hn : ‖radius j 0‖ = j := by simp [abs_of_pos hj]
  have H₁ : ∀ᶠ s in 𝓝 (0:ℂ), r.inner*r.outer < ‖radius j s‖^2 :=
    continuousAt_const.eventually_lt (ha.pow 2) (by simpa [hn] using h₁)
  have H₂ : ∀ᶠ s in 𝓝 (0:ℂ), ‖radius j s‖^2/(r.inner*L) < q :=
    ((ha.pow 2).div_const _).eventually_lt continuousAt_const (by simpa [hn] using hq₂)
  obtain ⟨d,hd,hd'⟩ := (nhds_basis_closedBall (x := (0:ℂ))).eventually_iff.mp (H₁.and H₂)
  let e := min d (min (ε/2) (1/2))
  have he : 0 < e := lt_min hd (lt_min (by positivity) (by norm_num))
  have hes : e < ε := (min_le_of_right_le (min_le_left ..)).trans_lt (by linarith)
  have he1 : e < 1 := (min_le_of_right_le (min_le_right ..)).trans_lt (by norm_num)
  let δ : ℝ≥0 := ⟨e,he.le⟩
  have hx (s : ℂ) (hs : s ∈ closedBall 0 (δ:ℝ)) := hd' (x := s) (closedBall_subset_closedBall (min_le_left ..) hs)
  refine ⟨δ,he,hes,DiffContOnCl.mk_ball (fun s hs => ?_) (fun s hs => ?_),⟨{
    L := L
    q := q
    positive := hL
    ratio := ?_
    outer := hq₁.le
    nonzero := ?_
    lower := ?_
    upper := ?_ },rfl⟩⟩
  · exact (radius_differentiableAt _ ((mem_ball_zero_iff.mp hs).trans he1)).differentiableWithinAt
  · exact (radius_differentiableAt _ ((mem_closedBall_zero_iff.mp hs).trans_lt he1)).continuousAt.continuousWithinAt
  · dsimp [q]; linarith
  · intro s hs
    have := (hx s hs).1
    have hm := mul_pos r.positive (r.positive.trans r.lt_outer)
    exact lt_of_le_of_ne (norm_nonneg _) fun h => by rw [← h] at this; linarith
  · exact fun s hs => (hx s hs).1.le
  · exact fun s hs => (hx s hs).2.le

/-- The reference derivative in the scalar chart is exactly Z'(j)/2. -/
theorem reference_derivative {j d : ℝ} (hj : 0 < j) {Z : ℝ → ℝ}
    (hd : HasDerivAt Z d j) (hZ : Z j = 0) :
    HasDerivAt (fun t : ℝ => Z (j*Real.sqrt (1+t)) / (j*Real.sqrt (1+t))) (d/2) 0 := by
  let R := fun t : ℝ => j * Real.sqrt (1+t)
  have h0 : R 0 = j := by simp [R]
  have hR : HasDerivAt R (j/2) 0 := by
    have h := (Real.hasDerivAt_sqrt (by norm_num : (1:ℝ)+0 ≠ 0)).comp 0
      ((hasDerivAt_id' (0:ℝ)).const_add 1)
    convert h.const_mul j using 1
    norm_num [R]
    ring
  have h := ((h0 ▸ hd).comp 0 hR).div hR (h0 ▸ hj.ne')
  convert h using 1
  simp only [Function.comp_apply,h0,hZ]
  field_simp
  ring

end OneWave.Angular
