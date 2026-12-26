import OneWaveHard
import Mathlib.Analysis.Analytic.IsolatedZeros
import Mathlib.Topology.UniformSpace.UniformApproximation

/-!
# Clearing zeros on an analytic path by a first variation

A complex-valued path can meet zero with arbitrary finite order. Near such
a crossing write the path as a real scalar times a continuous direction.
The signed area against this moving direction annihilates the path exactly.
Uniform convergence of difference quotients and compactness then give one
positive perturbation threshold for the entire path.
-/

namespace OneWave.CrossingClear

open Filter Set Topology
open OneWave.Hard
open scoped ComplexConjugate

private lemma area_smul_self (z : ℂ) (r : ℝ) : area z (r • z) = 0 := by
  simp [area, Complex.mul_im]
  ring

/-- On a compact parameter set, a transverse uniform first variation clears
all zeros admitting a continuous local direction. The real scalar multiplying
that direction may change sign or vanish to arbitrary order. -/
theorem eventually_nonzero_of_local_direction {K : Set ℝ} (hK : IsCompact K)
    {f V : ℝ → ℂ} {F : ℝ → ℝ → ℂ} (hf : ContinuousOn f K) (hV : ContinuousOn V K)
    (hfirst : TendstoUniformlyOn (fun t y ↦ t⁻¹ • (F t y - f y)) V (𝓝[>] 0) K)
    (hdirection : ∀ x ∈ K, f x = 0 → ∃ g : ℝ → ℂ, ContinuousWithinAt g K x ∧
      area (g x) (V x) ≠ 0 ∧ ∀ᶠ y in 𝓝[K] x, ∃ r : ℝ, f y = r • g y) :
    ∀ᶠ t in 𝓝[>] 0, ∀ y ∈ K, F t y ≠ 0 := by
  classical
  by_contra h
  have bad : ∃ᶠ t in 𝓝[>] 0, ∃ y ∈ K, F t y = 0 := by
    refine (not_eventually.mp h).mono ?_
    intro t ht
    by_contra hnone
    exact ht fun y hy hzero ↦ hnone ⟨y, hy, hzero⟩
  obtain ⟨t, ht, hzeros⟩ := exists_seq_forall_of_frequently bad
  choose y hy hzero using hzeros
  obtain ⟨x, hx, φ, hφ, hyx⟩ := hK.tendsto_subseq hy
  let s := t ∘ φ
  let z := y ∘ φ
  have hs : Tendsto s atTop (𝓝[>] 0) := ht.comp hφ.tendsto_atTop
  have hz : Tendsto z atTop (𝓝[K] x) :=
    tendsto_nhdsWithin_iff.mpr ⟨hyx, Eventually.of_forall fun n ↦ hy (φ n)⟩
  let q (n : ℕ) := (s n)⁻¹ • (F (s n) (z n) - f (z n))
  have hq : Tendsto q atTop (𝓝 (V x)) :=
    (hfirst.seq_tendstoUniformlyOn s hs).tendsto_comp (hV x hx) hz
  have zero : ∀ n, F (s n) (z n) = 0 := fun n ↦ hzero (φ n)
  have hspos : ∀ᶠ n in atTop, 0 < s n := hs.eventually self_mem_nhdsWithin
  have hfx : f x = 0 := by
    have hprod := ((hs.mono_right nhdsWithin_le_nhds).smul hq).neg
    have heq : (fun n ↦ -(s n • q n)) =ᶠ[atTop] fun n ↦ f (z n) := by
      filter_upwards [hspos] with n hn
      simp [q, zero, hn.ne']
    exact tendsto_nhds_unique ((hf x hx).tendsto.comp hz) (by simpa using hprod.congr' heq)
  obtain ⟨g, hg, harea, hparallel⟩ := hdirection x hx hfx
  have hgz := hg.tendsto.comp hz
  have hlim : Tendsto (fun n ↦ area (g (z n)) (q n)) atTop (𝓝 (area (g x) (V x))) :=
    Complex.continuous_im.continuousAt.tendsto.comp
      ((continuous_star.continuousAt.tendsto.comp hgz).mul hq)
  have hvanish : ∀ᶠ n in atTop, area (g (z n)) (q n) = 0 := by
    filter_upwards [hz.eventually hparallel] with n hn
    obtain ⟨r, hr⟩ := hn
    simp only [q, zero, zero_sub, hr, smul_neg, smul_smul, ← neg_smul]
    exact area_smul_self _ _
  exact harea (tendsto_nhds_unique hlim (tendsto_const_nhds.congr' (hvanish.mono fun _ h ↦ h.symm)))

/-- Coefficient of the first nonzero term in the real Taylor series. Used
only at points where the analytic germ is not identically zero. -/
noncomputable def leadingCoefficient {f : ℝ → ℂ} {x : ℝ} (h : AnalyticAt ℝ f x) : ℂ :=
  h.choose.coeff h.choose.order

/-- An analytic germ on a connected path with a nonzero value has a
finite-order real monomial factor. Its analytic cofactor at the base point
is exactly the leading Taylor coefficient. -/
theorem exists_analytic_factor {K : Set ℝ} (hc : IsPreconnected K) {f : ℝ → ℂ}
    (hf : AnalyticOnNhd ℝ f K) {a : ℝ} (ha : a ∈ K) (ha₀ : f a ≠ 0)
    {x : ℝ} (hx : x ∈ K) :
    ∃ (m : ℕ) (g : ℝ → ℂ), AnalyticAt ℝ g x ∧
      g x = leadingCoefficient (hf x hx) ∧ g x ≠ 0 ∧
      ∀ᶠ y in 𝓝 x, f y = (y - x) ^ m • g y := by
  let p := (hf x hx).choose
  have hp : HasFPowerSeriesAt f p x := (hf x hx).choose_spec
  have hpn : p ≠ 0 := fun h ↦ ha₀ (hf.eqOn_zero_of_preconnected_of_eventuallyEq_zero hc hx
    (hp.locally_zero_iff.mpr h) ha)
  let g := (Function.swap dslope x)^[p.order] f
  have hg := hp.has_fpower_series_iterate_dslope_fslope p.order
  refine ⟨p.order, g, hg.analyticAt, ?_, hp.iterate_dslope_fslope_ne_zero hpn,
    hp.eq_pow_order_mul_iterate_dslope⟩
  have he : (FormalMultilinearSeries.fslope^[p.order] p).coeff 0 = g x := hg.coeff_zero 1
  simpa [FormalMultilinearSeries.coeff_iterate_fslope, leadingCoefficient, p] using he.symm

/-- A compact connected real parameter set with a nonzero analytic value
contains only finitely many zeros. -/
theorem finite_zeros {K : Set ℝ} (hK : IsCompact K) (hc : IsPreconnected K) {f : ℝ → ℂ}
    (hf : AnalyticOnNhd ℝ f K) {a : ℝ} (ha : a ∈ K) (ha₀ : f a ≠ 0) :
    {x ∈ K | f x = 0}.Finite := by
  by_contra hinf
  obtain ⟨x, hx, hacc⟩ := Set.Infinite.exists_accPt_of_subset_isCompact hinf hK
    (show {x ∈ K | f x = 0} ⊆ K from fun _ hy ↦ hy.1)
  have hfreq : ∃ᶠ y in 𝓝[≠] x, f y = 0 := by
    rw [frequently_nhdsWithin_iff]
    exact (accPt_iff_frequently.mp hacc).mono fun _ hy ↦ ⟨hy.2.2, hy.1⟩
  exact ha₀ (hf.eqOn_zero_of_preconnected_of_eventuallyEq_zero hc hx
    ((hf x hx).frequently_zero_iff_eventually_zero.mp hfreq) ha)

/-- For an analytic segment with nonzero endpoints, check the signed area
against the leading Taylor coefficient at each interior zero. Every sufficiently
small positive parameter then clears the whole closed segment. -/
theorem eventually_nonzero_on_segment {f V : ℝ → ℂ} {F : ℝ → ℝ → ℂ}
    (hf : AnalyticOnNhd ℝ f (Icc 0 1)) (h₀ : f 0 ≠ 0) (h₁ : f 1 ≠ 0)
    (hV : ContinuousOn V (Icc 0 1))
    (hfirst : TendstoUniformlyOn (fun t y ↦ t⁻¹ • (F t y - f y)) V (𝓝[>] 0) (Icc 0 1))
    (htrans : ∀ x, (hx : x ∈ Ioo 0 1) → f x = 0 →
      area (leadingCoefficient (hf x (Ioo_subset_Icc_self hx))) (V x) ≠ 0) :
    ∀ᶠ t in 𝓝[>] 0, ∀ y ∈ Icc 0 1, F t y ≠ 0 := by
  apply eventually_nonzero_of_local_direction isCompact_Icc hf.continuousOn hV hfirst
  intro x hx hzero
  have hi : x ∈ Ioo 0 1 :=
    ⟨lt_of_le_of_ne hx.1 (fun h ↦ h₀ (h ▸ hzero)),
     lt_of_le_of_ne hx.2 (fun h ↦ h₁ (h ▸ hzero))⟩
  obtain ⟨m, g, hg, hlead, _, hfactor⟩ := exists_analytic_factor isPreconnected_Icc hf
    (left_mem_Icc.mpr zero_le_one) h₀ hx
  refine ⟨g, hg.continuousAt.continuousWithinAt, hlead ▸ htrans x hi hzero, ?_⟩
  exact (hfactor.filter_mono nhdsWithin_le_nhds).mono fun y he ↦ ⟨(y - x) ^ m, he⟩

end OneWave.CrossingClear
