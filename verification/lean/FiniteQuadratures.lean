import FiniteChamberCost
import Mathlib.Analysis.Analytic.Uniqueness
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# Independent quadratures on a native chamber

The periodic incident wave gives limits 1 and i at two sequences of points
on its forward ray. The identity principle transports any linear relation
on an open chamber to the connected exterior. A real projection then takes
opposite signs at two points in the chamber. Each sign set pays the volume
cost proved in `FiniteChamberCost`.

Interior real analyticity of the Helmholtz field is an explicit hypothesis.
-/

namespace Schiffer.Quadratures

open Filter Set MeasureTheory InnerProductSpace
open scoped Topology Real ENNReal
open Schiffer.ChamberCost

section Ray
variable {E : Type*}

/-- Sample a ray at successive complete turns with a fixed phase offset. -/
theorem incident_phase_in_closure {u : E → ℂ} {Ω : Set E} {ray : ℝ → E} {k : ℝ}
    (hk : 0 < k) (hray : ∀ᶠ t in atTop, ray t ∈ Ω)
    (hdecay : Tendsto (fun t : ℝ => u (ray t) - Complex.exp ((k*t : ℝ) * Complex.I))
      atTop (𝓝 0)) (θ : ℝ) : Complex.exp ((θ:ℂ)*Complex.I) ∈ closure (u '' Ω) := by
  let t (j : ℕ) := ((j : ℝ)*(2*π) + θ)/k
  have ht : Tendsto t atTop atTop :=
    (tendsto_atTop_add_const_right atTop θ (tendsto_natCast_atTop_atTop.atTop_mul_const
      (show 0 < 2 * π by positivity))).atTop_div_const hk
  have hphase (j : ℕ) :
      Complex.exp ((k*t j : ℝ) * Complex.I) = Complex.exp ((θ:ℂ)*Complex.I) := by
    have hcancel : k*t j = (j : ℝ)*(2*π) + θ := by dsimp [t]; field_simp
    rw [hcancel]
    push_cast
    rw [add_mul, mul_assoc, Complex.exp_add, Complex.exp_nat_mul_two_pi_mul_I]
    simp
  have h := (hdecay.comp ht).add (tendsto_const_nhds (x := Complex.exp ((θ:ℂ)*Complex.I)))
  have hlim : Tendsto (fun j => u (ray (t j))) atTop (𝓝 (Complex.exp ((θ:ℂ)*Complex.I))) := by
    simpa only [Function.comp_def, hphase, sub_add_cancel, zero_add] using h
  exact mem_closure_of_tendsto hlim ((ht.eventually hray).mono fun _ hy => mem_image_of_mem _ hy)

theorem plane_ray_phases {u : E → ℂ} {Ω : Set E} {ray : ℝ → E} {k : ℝ}
    (hk : 0 < k) (hray : ∀ᶠ t in atTop, ray t ∈ Ω)
    (hdecay : Tendsto (fun t : ℝ => u (ray t) - Complex.exp ((k*t : ℝ) * Complex.I))
      atTop (𝓝 0)) : (1:ℂ) ∈ closure (u '' Ω) ∧ Complex.I ∈ closure (u '' Ω) := by
  constructor
  · simpa using incident_phase_in_closure hk hray hdecay 0
  · simpa [Complex.exp_pi_div_two_mul_I] using incident_phase_in_closure hk hray hdecay (π/2)

end Ray

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- The real and imaginary quadratures are linearly independent as functions
on every nonempty open subset of the connected analytic exterior. -/
theorem quadrature_independence {u : E → ℂ} {Ω B : Set E} (ha : AnalyticOnNhd ℝ u Ω)
    (hΩ : IsPreconnected Ω) (hsub : B ⊆ Ω) (hB : IsOpen B) (hne : B.Nonempty)
    (hp : (1:ℂ) ∈ closure (u '' Ω) ∧ Complex.I ∈ closure (u '' Ω))
    {a b : ℝ} (hrel : ∀ x ∈ B, a*(u x).re + b*(u x).im = 0) : a = 0 ∧ b = 0 := by
  let L : ℂ →L[ℝ] ℝ := a • Complex.reCLM + b • Complex.imCLM
  obtain ⟨x, hx⟩ := hne
  have hL : AnalyticOnNhd ℝ (L ∘ u) Ω := fun y hy => (L.analyticAt _).comp (ha y hy)
  have hz : (L ∘ u) =ᶠ[𝓝 x] 0 := by
    filter_upwards [hB.mem_nhds hx] with y hy using hrel y hy
  have hzero := hL.eqOn_zero_of_preconnected_of_eventuallyEq_zero hΩ (hsub hx) hz
  have himg : u '' Ω ⊆ {z | L z = 0} := by
    rintro _ ⟨y, hy, rfl⟩
    exact hzero hy
  have hcl := closure_minimal himg (isClosed_eq L.continuous continuous_const)
  have h1 : L 1 = 0 := hcl hp.1
  have hi : L Complex.I = 0 := hcl hp.2
  simpa [L] using And.intro h1 hi

theorem chamber_opposite_signs {u : E → ℂ} (hu : Continuous u) {Ω B : Set E}
    (ha : AnalyticOnNhd ℝ u Ω) (hΩ : IsPreconnected Ω) (hsub : B ⊆ Ω)
    (hb : IsChamber u B)
    (hp : (1:ℂ) ∈ closure (u '' Ω) ∧ Complex.I ∈ closure (u '' Ω)) :
    ∃ (L : ℂ →L[ℝ] ℝ) (x y : E), x ∈ B ∧ y ∈ B ∧ 0 < L (u x) ∧ L (u y) < 0 := by
  obtain ⟨x, hx, he⟩ := hb
  have hxin : x ∈ B := he ▸ mem_connectedComponentIn (F := {y | u y ≠ 0}) hx
  have hopen := (show IsChamber u B from ⟨x,hx,he⟩).isOpen hu
  have hex : ∃ y ∈ B, -(u x).im * (u y).re + (u x).re * (u y).im ≠ 0 := by
    by_contra! hline
    obtain ⟨hi, hr⟩ := quadrature_independence ha hΩ hsub hopen ⟨x,hxin⟩ hp hline
    exact hx (Complex.ext hr (neg_eq_zero.mp hi))
  obtain ⟨y, hy, hdet⟩ := hex
  let L : ℂ →L[ℝ] ℝ :=
    ((u x).im + (u y).im) • Complex.reCLM - ((u x).re + (u y).re) • Complex.imCLM
  have hL (z : ℂ) : L z = ((u x).im + (u y).im)*z.re - ((u x).re + (u y).re)*z.im := rfl
  have hx0 : L (u x) ≠ 0 := by rw [hL]; intro hz; apply hdet; linarith only [hz]
  have hyx : L (u y) = -L (u x) := by simp only [hL]; ring
  rcases lt_or_gt_of_ne hx0 with hneg | hpos
  · exact ⟨L, y, x, hy, hxin, by linarith, hneg⟩
  · exact ⟨L, x, y, hxin, hy, hpos, by linarith⟩


section Volume
variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [MeasurableSpace V] [BorelSpace V] (μ : Measure V) [μ.IsAddHaarMeasure]

omit [FiniteDimensional ℝ V] in
private theorem sum_two_sign_costs {u : V → ℂ} (hu : Continuous u) {Ω B : Set V}
    (ha : AnalyticOnNhd ℝ u Ω) (hΩ : IsPreconnected Ω) (hsub : B ⊆ Ω)
    (hb : IsChamber u B) (hc : IsCompact (closure B))
    (hp : (1:ℂ) ∈ closure (u '' Ω) ∧ Complex.I ∈ closure (u '' Ω))
    {v : ℝ} (hcost : ∀ (L : ℂ →L[ℝ] ℝ) {x : V}, x ∈ B → 0 < L (u x) →
      v ≤ μ.real {z ∈ B | 0 < L (u z)}) : 2*v ≤ μ.real B := by
  obtain ⟨L, x, y, hx, hy, hxp, hyn⟩ := chamber_opposite_signs hu ha hΩ hsub hb hp
  let P := {z ∈ B | 0 < L (u z)}
  let N := {z ∈ B | 0 < (-L) (u z)}
  have hP : v ≤ μ.real P := hcost L hx hxp
  have hN : v ≤ μ.real N := hcost (-L) hy (by simpa using hyn)
  have hd : Disjoint P N := Set.disjoint_left.mpr fun z hz hnz =>
    hz.2.not_gt (by simpa using hnz.2)
  have hm : MeasurableSet N := ((hb.isOpen hu).inter
    (isOpen_lt continuous_const ((-L).continuous.comp hu))).measurableSet
  have hBfin : μ B ≠ ⊤ := measure_ne_top_of_subset subset_closure hc.measure_lt_top.ne
  have hPN : P ∪ N ⊆ B := union_subset (fun _ h => h.1) (fun _ h => h.1)
  calc
    2 * v ≤ μ.real P + μ.real N := by linarith
    _ = μ.real (P ∪ N) := (measureReal_union hd hm
      (measure_ne_top_of_subset (fun _ h => h.1) hBfin)
      (measure_ne_top_of_subset (fun _ h => h.1) hBfin)).symm
    _ ≤ μ.real B := measureReal_mono hPN hBfin

/-- The two open sign sets are disjoint and each pays the one-sided cost.
This doubles the Sobolev lower bound without any assumption on the Dirichlet spectrum. -/
theorem two_sign_volume {u : V → ℂ} (hu : Continuous u)
    (hreg : ContDiffOn ℝ 2 u {x | u x ≠ 0}) {k : ℝ} (hk : 0 < k)
    (hpde : ∀ x, u x ≠ 0 → laplacian u x = -(k^2) • u x)
    (hn : 2 ≤ Module.finrank ℝ V) {Ω B : Set V} (ha : AnalyticOnNhd ℝ u Ω)
    (hΩ : IsPreconnected Ω) (hsub : B ⊆ Ω) (hb : IsChamber u B)
    (hc : IsCompact (closure B))
    (hp : (1:ℂ) ∈ closure (u '' Ω) ∧ Complex.I ∈ closure (u '' Ω)) :
    2 * rayleighVolume μ (2*k) ≤ μ.real B := by
  exact sum_two_sign_costs μ hu ha hΩ hsub hb hc hp fun L _ hx hxp =>
    projected_positive_cost μ hu hreg hk hpde hn hb hc L hx hxp

/-- Send K down to k in the Sobolev cost on both sign sets. -/
theorem two_sign_at_frequency {u : V → ℂ} (hu : Continuous u)
    (hreg : ContDiffOn ℝ 2 u {x | u x ≠ 0}) {k : ℝ} (hk : 0 < k)
    (hpde : ∀ x, u x ≠ 0 → laplacian u x = -(k^2) • u x)
    (hn : 2 ≤ Module.finrank ℝ V) {Ω B : Set V} (ha : AnalyticOnNhd ℝ u Ω)
    (hΩ : IsPreconnected Ω) (hsub : B ⊆ Ω) (hb : IsChamber u B)
    (hc : IsCompact (closure B))
    (hp : (1:ℂ) ∈ closure (u '' Ω) ∧ Complex.I ∈ closure (u '' Ω)) :
    2 * rayleighVolume μ k ≤ μ.real B := by
  apply sum_two_sign_costs μ hu ha hΩ hsub hb hc hp
  intro L x hx hpos
  apply le_of_tendsto ((continuousAt_rayleighVolume μ hk).continuousWithinAt (s := Ioi k))
  filter_upwards [self_mem_nhdsWithin] with K hK
  exact rayleigh_volume_le μ (measure_ne_top_of_subset (fun _ hy => subset_closure hy.1) hc.measure_lt_top.ne)
    hn (hk.trans hK) (projected_positive_tests μ hu hreg hk hpde hb hc L hx hpos hK)

/-- A variational Faber–Krahn comparison at unit frequency. With ordinary
Lebesgue measure the sharp c is the unit ball volume times the n-th power
of its first Bessel zero. The comparison is stated for arbitrary bounded
open sets and concrete compact C¹ tests. -/
def DirichletVolumeComparison (c : ℝ) : Prop :=
  ∀ (U : Set V), IsOpen U → IsCompact (closure U) → ∀ K : ℝ, 0 < K →
    HasRayleighTest μ U K → c ≤ μ.real U * K ^ Module.finrank ℝ V

/-- The sharp chamber-volume implication from the variational comparison.
Each sign admits tests with Rayleigh quotient arbitrarily close to k². -/
theorem two_sign_volume_of_FaberKrahn {u : V → ℂ} (hu : Continuous u)
    (hreg : ContDiffOn ℝ 2 u {x | u x ≠ 0}) {k : ℝ} (hk : 0 < k)
    (hpde : ∀ x, u x ≠ 0 → laplacian u x = -(k^2) • u x)
    {Ω B : Set V} (ha : AnalyticOnNhd ℝ u Ω) (hΩ : IsPreconnected Ω) (hsub : B ⊆ Ω)
    (hb : IsChamber u B) (hc : IsCompact (closure B))
    (hp : (1:ℂ) ∈ closure (u '' Ω) ∧ Complex.I ∈ closure (u '' Ω))
    {c : ℝ} (hFK : DirichletVolumeComparison μ c) :
    2 * (c / k ^ Module.finrank ℝ V) ≤ μ.real B := by
  apply sum_two_sign_costs μ hu ha hΩ hsub hb hc hp
  intro L x hx hpos
  let P := {z ∈ B | 0 < L (u z)}
  have ho : IsOpen P := (hb.isOpen hu).inter (isOpen_lt continuous_const (L.continuous.comp hu))
  have hcomp : IsCompact (closure P) := hc.of_isClosed_subset isClosed_closure
    (closure_mono (fun _ hy => hy.1))
  apply (div_le_iff₀ (pow_pos hk _)).mpr
  change c ≤ μ.real P * k ^ Module.finrank ℝ V
  have lim : Tendsto (fun t : ℝ => μ.real P * t ^ Module.finrank ℝ V) (𝓝[>] k)
      (𝓝 (μ.real P * k ^ Module.finrank ℝ V)) :=
    (continuous_const.mul (continuous_id.pow _)).continuousWithinAt
  apply ge_of_tendsto lim
  filter_upwards [self_mem_nhdsWithin] with K hK
  exact hFK P ho hcomp K (hk.trans hK)
    (projected_positive_tests μ hu hreg hk hpde hb hc L hx hpos hK)

end Volume
end Schiffer.Quadratures
