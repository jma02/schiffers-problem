import OneWaveDensity
import Mathlib.Analysis.SpecialFunctions.Complex.Arg
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Analysis.SpecificLimits.Basic

/-!
# Phase choice and the single-ring limit

A phase shift of bounded size suffices at every active angular site. The
leading fields are equiangular Riemann sums with values in a Banach space.
For fixed compact observation regions their norms can be the uniform norms
on the entire region, including the unit disks of a previously chosen ring.
-/

namespace OneWave.SingleRing

open Set Metric MeasureTheory Filter
open scoped Topology BigOperators

/-- A radial shift realizes a complex coefficient of prescribed modulus. The
upper bound depends on the phase speed q, and is independent of the original
radius N and target phase. -/
theorem tune_phase {lead target : ℂ} (h : ‖target‖ = ‖lead‖) (hlead : lead ≠ 0)
    (N : ℝ) {q : ℝ} (hq : 0 < q) :
    ∃ s : ℝ, 0 ≤ s ∧ s < 2 * Real.pi / q ∧
      lead * Complex.exp (((N + s) * q : ℝ) * Complex.I) = target := by
  let z := target / lead
  have hz : ‖z‖ = 1 := by simp [z, h, hlead]
  obtain ⟨θ, hθ⟩ := (Complex.norm_eq_one_iff z).mp hz
  let θ' := toIcoMod Real.two_pi_pos (N * q) θ
  have hθ' := toIcoMod_mem_Ico Real.two_pi_pos (N * q) θ
  let s := (θ' - N * q) / q
  refine ⟨s, div_nonneg (sub_nonneg.mpr hθ'.1) hq.le,
    (div_lt_div_iff_of_pos_right hq).2 (by linarith only [hθ'.2]), ?_⟩
  have e : (N + s) * q = θ' := by dsimp [s]; field_simp; ring
  rw [e, show Complex.exp ((θ' : ℂ) * Complex.I) = Complex.exp ((θ : ℂ) * Complex.I) by
    simp only [θ', toIcoMod, Complex.ofReal_sub, Complex.ofReal_zsmul, Complex.ofReal_mul,
      Complex.ofReal_ofNat, Complex.exp_mul_I_periodic.sub_zsmul_eq]]
  rw [hθ]
  dsimp [z]
  field_simp

/-- With the cut placed at the direction opposite to incidence, the phase
speed is 1-cos(θ-a). It has a positive lower bound on all active sites. -/
theorem supported_speed {a : ℝ} {g : ℝ → ℂ}
    (hg : OneWave.Density.SupportedInside a (a + 2 * Real.pi) g) :
    ∃ c : ℝ, 0 < c ∧ ∀ θ, g θ ≠ 0 → c ≤ 1 - Real.cos (θ - a) := by
  let q (θ : ℝ) := 1 - Real.cos (θ - a)
  have pos {θ : ℝ} (ht : θ ∈ tsupport g) : 0 < q θ := by
    obtain ⟨h₁, h₂⟩ := hg.2 ht
    have h := Real.cos_eq_one_iff_of_lt_of_lt (x := θ - a) (by linarith [Real.pi_pos])
      (by linarith only [h₂])
    exact sub_pos.mpr ((Real.cos_le_one _).lt_of_ne (fun he => (sub_ne_zero.mpr h₁.ne') (h.mp he)))
  by_cases h : (tsupport g).Nonempty
  · have hc : Continuous q := by dsimp [q]; fun_prop
    obtain ⟨θ, ht, hmin⟩ := hg.compact.exists_isMinOn h hc.continuousOn
    exact ⟨q θ, pos ht, fun s hs => hmin (subset_tsupport g hs)⟩
  · exact ⟨1, zero_lt_one, fun θ ht => (h ⟨θ, subset_tsupport g ht⟩).elim⟩

/-- The manuscript's coefficient -i κα and its radial shift, with one common
bound on the shifts of all occupied sites across all ring sizes. -/
theorem supported_phase_tuning {a : ℝ} {g : ℝ → ℂ}
    (hg : OneWave.Density.SupportedInside a (a + 2 * Real.pi) g)
    {κ : ℂ} (hκ : κ ≠ 0) :
    ∃ C : ℝ, ∀ (N θ : ℝ), g θ ≠ 0 → ∃ s, 0 ≤ s ∧ s ≤ C ∧
      (-Complex.I * κ * (‖g θ‖ / ‖κ‖ : ℝ)) *
        Complex.exp (((N + s) * (1 - Real.cos (θ - a)) : ℝ) * Complex.I) = g θ := by
  obtain ⟨c, hc, hl⟩ := supported_speed hg
  refine ⟨2 * Real.pi / c, ?_⟩
  intro N θ hθ
  let α := ‖g θ‖ / ‖κ‖
  have hn : ‖g θ‖ = ‖-Complex.I * κ * (α : ℂ)‖ := by
    simp [Complex.norm_real, α]
    field_simp [(norm_pos_iff.mpr hκ).ne']
  obtain ⟨s, hs, hsc, eq⟩ := tune_phase hn (by exact norm_ne_zero_iff.mp (hn ▸ norm_ne_zero_iff.mpr hθ))
    N (hc.trans_le (hl θ hθ))
  exact ⟨s, hs, hsc.le.trans (div_le_div_of_nonneg_left Real.two_pi_pos.le hc (hl θ hθ)), eq⟩

/-- The exponential choice of disk radius gives the exact leading logarithmic
coefficient. Its squared radius is already O(1/N), so the higher-mode
remainder O(t²/sqrt N) fits the single-site error budget. -/
theorem disk_radius_scaling {α m N : ℝ} (hα : 0 < α) (hm : 0 < m) (hN : 0 < N) :
    let t := Real.exp (-(Real.pi * m * Real.sqrt N / (2 * α)))
    0 < t ∧ t < 1 ∧ Real.pi / (2 * Real.log (1 / t)) = α / (m * Real.sqrt N) ∧
      t ^ 2 ≤ (2 * α / (Real.pi * m)) ^ 2 / N := by
  let v := Real.pi * m * Real.sqrt N / (2 * α)
  have hv : 0 < v := by dsimp [v]; positivity
  have hroot : 0 < Real.sqrt N := Real.sqrt_pos.mpr hN
  refine ⟨Real.exp_pos _, Real.exp_lt_one_iff.mpr (neg_neg_of_pos hv), ?_, ?_⟩
  · rw [one_div, Real.log_inv, Real.log_exp, neg_neg]
    field_simp
  · have hexp : v ≤ Real.exp v := by linarith only [Real.add_one_le_exp v]
    have ht : Real.exp (-v) ≤ v⁻¹ := by
      rw [Real.exp_neg]
      exact inv_anti₀ hv hexp
    calc
      Real.exp (-v) ^ 2 ≤ v⁻¹ ^ 2 := pow_le_pow_left₀ (Real.exp_pos _).le ht 2
      _ = _ := by dsimp [v]; field_simp; rw [Real.sq_sqrt hN.le]

/-- Multiplying the isolated-disk monopole, the incident phase at its center,
and the leading translated Hankel factor gives g/(mN). -/
theorem leading_coefficient {α m N R dω : ℝ} (hm : 0 < m) (hN : 0 < N) {κ g : ℂ}
    (tuned : (-Complex.I * κ * α) * Complex.exp ((R * (1 + dω) : ℝ) * Complex.I) = g) :
    ((-Complex.I * α) / (m * Real.sqrt N) * Complex.exp ((R * dω : ℝ) * Complex.I)) *
      ((κ / Real.sqrt N) * Complex.exp ((R : ℂ) * Complex.I)) = g / (m * N) := by
  have root : (Real.sqrt N : ℂ) ^ 2 = N := by exact_mod_cast Real.sq_sqrt hN.le
  have hm' : (m : ℂ) ≠ 0 := by exact_mod_cast hm.ne'
  have hn' : (N : ℂ) ≠ 0 := by exact_mod_cast hN.ne'
  have hr' : (Real.sqrt N : ℂ) ≠ 0 := by exact_mod_cast (Real.sqrt_pos.mpr hN).ne'
  have phase : Complex.exp ((R * dω : ℝ) * Complex.I) * Complex.exp ((R : ℂ) * Complex.I) =
      Complex.exp ((R * (1 + dω) : ℝ) * Complex.I) := by
    rw [← Complex.exp_add]
    congr 1
    push_cast
    ring
  rw [← tuned, ← phase]
  field_simp
  ring_nf
  rw [root]

/-- Single-site error from a monopole expansion and a translated propagation
expansion on a fixed compact set. Here z contains the incident phase at the
site, G is the outgoing kernel, and S is the full isolated scattered field. -/
theorem disk_product_remainder {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
    {z z₀ : ℂ} {G G₀ S : E} {A B C Q R N : ℝ}
    (hmode : ‖S - z • G‖ ≤ R / (N * Real.sqrt N)) (hz : ‖z - z₀‖ ≤ A / N)
    (hG : ‖G‖ ≤ B / Real.sqrt N) (hz₀ : ‖z₀‖ ≤ Q)
    (hprop : ‖G - G₀‖ ≤ C / (N * Real.sqrt N)) :
    ‖S - z₀ • G₀‖ ≤ (R + A * B + Q * C) / (N * Real.sqrt N) := by
  have decomp : S - z₀ • G₀ = (S - z • G) + ((z - z₀) • G + z₀ • (G - G₀)) := by
    rw [sub_smul, smul_sub]
    abel
  rw [decomp]
  calc
    _ ≤ ‖S - z • G‖ + (‖(z - z₀) • G‖ + ‖z₀ • (G - G₀)‖) :=
      (norm_add_le ..).trans (add_le_add_left (norm_add_le ..) _)
    _ ≤ R / (N * Real.sqrt N) + ((A / N) * (B / Real.sqrt N) + Q * (C / (N * Real.sqrt N))) := by
      rw [norm_smul, norm_smul]
      exact add_le_add hmode (add_le_add (mul_le_mul hz hG (norm_nonneg _) ((norm_nonneg _).trans hz))
        (mul_le_mul hz₀ hprop (norm_nonneg _) ((norm_nonneg _).trans hz₀)))
    _ = _ := by ring

section Quadrature

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]

noncomputable def angle (a b : ℝ) (n j : ℕ) := a + j * ((b - a) / n)

noncomputable def angularMean (f : ℝ → E) (a b : ℝ) (n : ℕ) :=
  (1 / (n : ℝ)) • ∑ j ∈ Finset.range n, f (angle a b n j)

/-- Endpoint quadrature costs at most the maximum oscillation across one
cell, independent of the number of sites. -/
theorem quadrature_bound {f : ℝ → E} (hf : Continuous f) {a b : ℝ} (hab : a < b)
    {n : ℕ} (hn : 0 < n) {ω : ℝ}
    (hω : ∀ x ∈ Icc a b, ∀ y ∈ Icc a b, dist x y ≤ (b - a) / n → dist (f x) (f y) ≤ ω) :
    ‖angularMean f a b n - (⨍ x in Icc a b, f x)‖ ≤ ω := by
  let d := (b - a) / (n : ℝ)
  let t := angle a b n
  have hn' : 0 < (n : ℝ) := by exact_mod_cast hn
  have hlen := sub_pos.mpr hab
  have hd : 0 < d := div_pos hlen hn'
  have t₀ : t 0 = a := by simp [t, angle]
  have tn : t n = b := by dsimp [t, angle]; field_simp; ring
  have gap (k : ℕ) : t (k + 1) - t k = d := by simp [t, angle, d]; ring
  have mono : Monotone t := by
    intro k j h
    dsimp [t, angle]
    gcongr
  have inCell {k : ℕ} (hk : k ≤ n) : t k ∈ Icc a b :=
    ⟨t₀ ▸ mono (Nat.zero_le k), tn ▸ mono hk⟩
  let I (k : ℕ) := ∫ x in t k..t (k + 1), f x
  have cell {k : ℕ} (hk : k < n) : ‖d • f (t k) - I k‖ ≤ ω * d := by
    have hconst : (∫ _x in t k..t (k + 1), f (t k)) = d • f (t k) := by
      rw [intervalIntegral.integral_const, gap]
    rw [← hconst, show I k = ∫ x in t k..t (k + 1), f x from rfl,
      ← intervalIntegral.integral_sub intervalIntegrable_const (hf.intervalIntegrable ..)]
    have hi := intervalIntegral.norm_integral_le_of_norm_le_const (a := t k) (b := t (k+1))
      (f := fun x => f (t k) - f x) (C := ω) (by
        intro x hx
        rw [uIoc_of_le (mono (Nat.le_succ k))] at hx
        rw [← dist_eq_norm]
        apply hω _ (inCell hk.le) _ ⟨(inCell hk.le).1.trans hx.1.le,
          hx.2.trans (inCell hk).2⟩
        rw [Real.dist_eq, abs_of_nonpos (sub_nonpos.mpr hx.1.le)]
        linarith only [gap k, hx.2])
    simpa only [gap, abs_of_pos hd] using hi
  have sumI : (∑ k ∈ Finset.range n, I k) = ∫ x in a..b, f x := by
    rw [show (∑ k ∈ Finset.range n, I k) = ∫ x in t 0..t n, f x from
      intervalIntegral.sum_integral_adjacent_intervals (fun _ _ => hf.intervalIntegrable ..), t₀, tn]
  have total : ‖∑ k ∈ Finset.range n, (d • f (t k) - I k)‖ ≤ (n : ℝ) * (ω * d) := by
    simpa using norm_sum_le_of_le (Finset.range n) (fun k hk => cell (Finset.mem_range.mp hk))
  have normeq : angularMean f a b n - (⨍ x in Icc a b, f x) =
      (b-a)⁻¹ • ∑ k ∈ Finset.range n, (d • f (t k) - I k) := by
    rw [setAverage_eq, measureReal_def, Real.volume_Icc, ENNReal.toReal_ofReal hlen.le,
      integral_Icc_eq_integral_Ioc, ← intervalIntegral.integral_of_le hab.le, Finset.sum_sub_distrib,
      sumI, ← Finset.smul_sum, smul_sub, smul_smul]
    congr 2
    dsimp [d]
    field_simp
    rfl
  rw [normeq, norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hlen)]
  calc
    _ ≤ (b-a)⁻¹ * ((n : ℝ) * (ω * d)) := mul_le_mul_of_nonneg_left total (inv_pos.mpr hlen).le
    _ = ω := by dsimp [d]; field_simp

/-- Uniform convergence on a fixed compact region is ordinary Banach-space
convergence when E is the corresponding supremum-norm space of fields. -/
theorem angularMean_tendsto {f : ℝ → E} (hf : Continuous f) {a b : ℝ} (hab : a < b) :
    Tendsto (angularMean f a b) atTop (𝓝 (⨍ x in Icc a b, f x)) := by
  apply Metric.tendsto_nhds.2
  intro ε hε
  obtain ⟨δ, hδ, hclose⟩ := Metric.uniformContinuousOn_iff_le.1
    (isCompact_Icc.uniformContinuousOn_of_continuous hf.continuousOn) (ε/2) (half_pos hε)
  filter_upwards [eventually_gt_atTop 0,
    (tendsto_const_div_atTop_nhds_zero_nat (b-a)).eventually_lt_const hδ] with n hn hmesh
  rw [dist_eq_norm]
  exact (quadrature_bound hf hab hn (fun x hx y hy hxy =>
    hclose x hx y hy (hxy.trans hmesh.le))).trans_lt (half_lt_self hε)

omit [CompleteSpace E] in
/-- On every active site the one-disk calculation gives the leading
incident plane-wave contribution plus a uniform remainder bounded by
C/(N sqrt N). Summing sites costs at most C/sqrt N. -/
theorem summed_remainder {a b η C : ℝ} {n : ℕ} (hn : 0 < n)
    (f : ℝ → E) (scatter : ℕ → E)
    (herr : ∀ j < n, ‖scatter j - (η * (1 / (n : ℝ))) • f (angle a b n j)‖ ≤
      C / ((n : ℝ) * Real.sqrt n)) :
    ‖(∑ j ∈ Finset.range n, scatter j) - η • angularMean f a b n‖ ≤ C / Real.sqrt n := by
  have hn' : 0 < (n : ℝ) := by exact_mod_cast hn
  rw [angularMean, smul_smul, Finset.smul_sum, ← Finset.sum_sub_distrib]
  calc
    _ ≤ ∑ _j ∈ Finset.range n, C / ((n : ℝ) * Real.sqrt n) :=
      norm_sum_le_of_le _ fun j hj => herr j (Finset.mem_range.mp hj)
    _ = C / Real.sqrt n := by simp; field_simp

/-- For one fixed observation space, the actual sum has the Herglotz limit
whenever the uniform isolated-disk asymptotic holds there. No uniformity in
the observation space or in the ring weight η is required. -/
theorem single_ring_limit {a b η C : ℝ} {f : ℝ → E} (hf : Continuous f) (hab : a < b)
    (scatter : ℕ → ℕ → E)
    (herr : ∀ᶠ n in atTop, ∀ j < n,
      ‖scatter n j - (η * (1 / (n : ℝ))) • f (angle a b n j)‖ ≤ C / ((n : ℝ) * Real.sqrt n)) :
    Tendsto (fun n => ∑ j ∈ Finset.range n, scatter n j) atTop (𝓝 (η • (⨍ t in Icc a b, f t))) := by
  have hscale : Tendsto (fun n : ℕ => C / Real.sqrt n) atTop (𝓝 0) := by
    have h := ((Real.continuous_sqrt.tendsto 0).comp tendsto_one_div_atTop_nhds_zero_nat).const_mul C
    simpa [Function.comp_def, Real.sqrt_div zero_le_one, div_eq_mul_inv] using h
  have diff : Tendsto (fun n => (∑ j ∈ Finset.range n, scatter n j) - η • angularMean f a b n)
      atTop (𝓝 0) := by
    apply tendsto_zero_iff_norm_tendsto_zero.2
    apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) _ hscale
    filter_upwards [eventually_gt_atTop 0, herr] with n hn he
    exact summed_remainder hn f _ he
  simpa using diff.add ((angularMean_tendsto hf hab).const_smul η)

/-- The angular sites where g vanishes are genuinely omitted in the array.
For the remaining sites it suffices to bound the one-disk remainder on the
chosen compact readout region. Taking E to be the sup-norm space on that region
covers the central and earlier-ring limits separately. -/
theorem herglotz_ring_limit [NormedSpace ℂ E] {a b C : ℝ} {g : ℝ → ℂ}
    (hg : Continuous g) {K : ℝ → E} (hK : Continuous K) (hab : a < b)
    (m : ℕ) (scatter : ℕ → ℕ → E)
    (hC : 0 ≤ C)
    (herr : ∀ᶠ n in atTop, ∀ j < n, g (angle a b n j) ≠ 0 →
      ‖scatter n j - ((1 / (m : ℝ)) * (1 / (n : ℝ))) •
        (g (angle a b n j) • K (angle a b n j))‖ ≤ C / ((n : ℝ) * Real.sqrt n)) :
    Tendsto (fun n => ∑ j ∈ (Finset.range n).filter (fun j => g (angle a b n j) ≠ 0), scatter n j)
      atTop (𝓝 ((1 / (m : ℝ)) • (⨍ t in Icc a b, g t • K t))) := by
  let actual n j := if g (angle a b n j) ≠ 0 then scatter n j else 0
  simp only [Finset.sum_filter]
  apply single_ring_limit (hg.smul hK) hab actual
  filter_upwards [herr] with n he j hj
  by_cases hz : g (angle a b n j) = 0
  · simpa [actual, hz] using (div_nonneg hC (by positivity : 0 ≤ (n : ℝ) * Real.sqrt n))
  · simpa [actual, hz] using he j hj hz

end Quadrature

end OneWave.SingleRing
