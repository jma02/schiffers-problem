import OneWaveContinuationRatios
import OneWaveDiskInputs

/-! # Constructing the continuations from separate fixed-radius expansions -/

noncomputable section
open Filter Set Metric Topology
open scoped NNReal ComplexConjugate
namespace OneWave.Angular
open Wiener Derivative Graph DiskGeometry

variable {P : Type} [NormedAddCommGroup P] [NormedSpace ℝ P]
local notation "V" => Coefficients × P

/-- The signed outgoing correction, normalized on the inner circle. -/
def outgoingValue (H : ℕ → ℂ → ℂ) (h : ℝ) (C : Coefficients) (z : ℂ) : ℂ :=
  ∑' m : ℤ, (H m.natAbs ‖z‖/H m.natAbs h)*C m * (z/(‖z‖:ℂ))^m

theorem outgoing_sum {H : ℕ → ℂ → ℂ} (hH : HankelAnalytic H) {h : ℝ} (hh : 0 < h)
    {z : ℂ} (hz : h ≤ ‖z‖) (C : Coefficients) :
    HasSum (fun m : ℤ => (H m.natAbs ‖z‖/H m.natAbs h)*C m*(z/(‖z‖:ℂ))^m)
      (outgoingValue H h C z) := by
  have hp := hh.trans_le hz
  obtain ⟨K,hK,hb⟩ := hH.compact_ratio ({(‖z‖:ℂ)}:Set ℂ) isCompact_singleton
    (singleton_subset_iff.mpr (show 0 < (‖z‖:ℂ).re from hp)) h hh
  have hs : Summable (fun m => ‖C m‖) := by
    simpa using (lp.memℓp C).summable (by norm_num : 0 < (1:ENNReal).toReal)
  apply Summable.hasSum
  refine Summable.of_norm_bounded (hs.mul_left K) fun m => ?_
  have ha : ‖z/(‖z‖:ℂ)‖ = 1 := by simp [hp.ne']
  rw [norm_mul,norm_mul,norm_zpow,ha,one_zpow,mul_one]
  apply mul_le_mul_of_nonneg_right _ (norm_nonneg _)
  have h := hb m.natAbs _ (mem_singleton _)
  rw [Complex.norm_real,Real.norm_of_nonneg (norm_nonneg _)] at h
  exact h.trans (mul_le_of_le_one_right hK (pow_le_one₀ (div_nonneg hh.le hp.le) ((div_le_one hp).mpr hz)))

/-- The original regular and outgoing Fourier expansions and the scalar compact
ratio bounds imply the input required by the fixed-expansions theorem. -/
noncomputable def radialData_of_expansions (r : Radii) {j L : ℝ}
    (hj : 0 < j) (hl : r.outer < L) (h₁ : r.inner*r.outer < j^2) (h₂ : j^2 < r.inner*L)
    {H J : ℕ → ℂ → ℂ} (hH : HankelAnalytic H)
    (hJ : ∀ n z, AnalyticAt ℂ (J n) z)
    (hratio : ∀ S : Set ℂ, IsCompact S → ∃ K ≥ 0, ∀ n w, w ∈ S →
      ‖J n w / J n L‖ ≤ K*(‖w‖/L)^n)
    (read : ℤ → P →L[ℝ] ℂ) (hread : ∀ m p, ‖read m p‖ ≤ ‖p‖)
    (inc : P → ℂ → ℂ) (hexp : ∀ p z, r.inner ≤ ‖z‖ ∧ ‖z‖ ≤ r.outer →
      HasSum (fun m : ℤ => (J m.natAbs ‖z‖/J m.natAbs L)*read m p*(z/(‖z‖:ℂ))^m) (inc p z))
    (u : V → ℂ → ℂ) (hu : ∀ v z, r.inner ≤ ‖z‖ ∧ ‖z‖ ≤ r.outer →
      u v z = outgoingValue H r.inner v.1 z + inc v.2 z)
    (v₀ : V) {Z : ℝ → ℝ} {d : ℝ} (hd : d ≠ 0) (hZ : Z j = 0) (hdZ : HasDerivAt Z d j)
    (href : ∀ᶠ x : ℝ in 𝓝 j, ∀ m : ℤ, (H m.natAbs x/H m.natAbs r.inner)*v₀.1 m +
      (J m.natAbs x/J m.natAbs L)*read m v₀.2 = if m=1 then (Z x:ℂ) else 0) :
    RadialData r j (fun n x => H n x) u v₀ := by
  classical
  apply Classical.choice
  let S := closedBall (j:ℂ) (j/2)
  have hpos : S ⊆ {z : ℂ | 0 < z.re} := by
    intro z hz
    have h := (abs_le.mp (Complex.abs_re_le_norm (z-(j:ℂ)))).1
    rw [Complex.sub_re,Complex.ofReal_re] at h
    change dist z (j:ℂ) ≤ j/2 at hz
    rw [dist_eq_norm] at hz
    change 0 < z.re
    linarith
  have hK := isCompact_closedBall (j:ℂ) (j/2)
  obtain ⟨A₀,ha,ho⟩ := hH.compact_ratio S hK hpos r.inner r.positive
  obtain ⟨B₀,hb,hr⟩ := hratio S hK
  let D : Ratios r j L (fun n x => H n x) u v₀ := {
    out := fun n w => H n w / H n r.inner
    reg := fun n w => J n w / J n L
    read := read
    read_bound := hread
    ε := j/2
    positive := by positivity
    hol_out := fun n w hw => ((hH.analytic n w (hpos (ball_subset_closedBall hw))).differentiableAt.div_const _).differentiableWithinAt
    hol_reg := fun n w _ => ((hJ n w).differentiableAt.div_const _).differentiableWithinAt
    bound := by
      refine ⟨max A₀ B₀,ha.trans (le_max_left ..),fun n w hw => ?_⟩
      obtain hw' := ball_subset_closedBall hw
      refine ⟨(ho n w hw').trans (mul_le_mul_of_nonneg_right (le_max_left ..)
        (pow_nonneg (div_nonneg r.positive.le (norm_nonneg _)) _)),?_⟩
      exact (hr n w hw').trans (mul_le_mul_of_nonneg_right (le_max_right ..)
        (pow_nonneg (div_nonneg (norm_nonneg _) ((r.positive.trans r.lt_outer).trans hl).le) _))
    outgoing_at_j := fun _ => rfl
    field := fun z hz _ v => by
      rw [hu v z hz]
      exact ((outgoing_sum hH r.positive hz.1 v.1).add (hexp v.2 z hz)).congr_fun fun m => by
        rw [radialMode_apply,add_mul]
    reference := ⟨Z,d,hd,hZ,hdZ,href⟩ }
  exact ⟨D.radialData hj hl h₁ h₂⟩

/-- The order-one reference data cancel the imaginary part of the radial wave. -/
theorem reference_mode {H J : ℕ → ℂ → ℂ} {h L β x : ℝ}
    {C : Coefficients} {p : P} {read : ℤ → P →L[ℝ] ℂ}
    (hh : H 1 h ≠ 0) (hL : J 1 L ≠ 0) (hx : J 1 x = ((H 1 x).re:ℂ))
    (hc : ∀ m, C m = if m = 1 then -Complex.I*(β:ℂ)*H 1 h else 0)
    (hr : ∀ m, read m p = if m = 1 then (1+Complex.I*(β:ℂ))*J 1 L else 0) (m : ℤ) :
    (H m.natAbs x/H m.natAbs h)*C m +
      (J m.natAbs x/J m.natAbs L)*read m p =
        if m=1 then (((H 1 x).re+β*(H 1 x).im:ℝ):ℂ) else 0 := by
  rw [hc,hr]
  split_ifs with hm
  · subst m
    simp only [Int.natAbs_one,hx]
    field_simp [hh,hL]
    apply Complex.ext <;> simp [Complex.add_re,Complex.add_im,Complex.mul_re,Complex.mul_im]
    ring
  · simp

end OneWave.Angular
