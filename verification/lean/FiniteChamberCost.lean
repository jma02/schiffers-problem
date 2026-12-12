import Mathlib.Analysis.Calculus.LineDeriv.IntegrationByParts
import Mathlib.Analysis.InnerProductSpace.Dual
import Mathlib.Analysis.InnerProductSpace.Laplacian
import Mathlib.Analysis.FunctionalSpaces.SobolevInequality
import Mathlib.Tactic.Linarith
import Mathlib.Analysis.Complex.Basic
import Mathlib.Topology.Connected.LocallyConnected
import Mathlib.MeasureTheory.Constructions.BorelSpace.Basic
import Mathlib.MeasureTheory.Measure.Real

/-!
# Bounded chambers of a single total field

A chamber is a connected component of the nonzero set of the continuous zero
extension of the total field. Distinct chambers are disjoint. Finite packing
uses the measure of their actual union, including when the family is empty.

The positive volume cost in `classical_chamber_cost` uses a real projection
of this field, oriented to take a positive value at a chamber point. If q
is the projection restricted to the chamber and extended by zero, its
quadratic and cubic positive parts at two small levels give a C¹ test f
with compact support and a C¹ companion whose derivative in q equals
the square of the derivative of f. Integration by parts proves that the
Rayleigh quotient of f is at most K² for every chosen K > k.
Gagliardo–Nirenberg–Sobolev and Hölder give a volume lower bound of order
k⁻ⁿ. This suffices for finiteness. The sharp Faber–Krahn constant and the
three-mode spectral count in the manuscript are separate results.
-/

namespace Schiffer.ChamberCost

open Set MeasureTheory
open scoped ENNReal

variable {X : Type*} [TopologicalSpace X]

def IsChamber (u : X → ℂ) (B : Set X) : Prop :=
  ∃ x, u x ≠ 0 ∧ connectedComponentIn {y | u y ≠ 0} x = B

theorem IsChamber.nonempty {u : X → ℂ} {B : Set X} (h : IsChamber u B) :
    B.Nonempty := by
  obtain ⟨x, hx, rfl⟩ := h
  exact ⟨x, mem_connectedComponentIn hx⟩

theorem IsChamber.disjoint {u : X → ℂ} {B T : Set X}
    (hb : IsChamber u B) (ht : IsChamber u T) (hne : B ≠ T) : Disjoint B T := by
  obtain ⟨x, _, rfl⟩ := hb
  obtain ⟨y, _, rfl⟩ := ht
  exact Set.disjoint_left.mpr fun z hz hz' =>
    hne ((connectedComponentIn_eq hz).trans (connectedComponentIn_eq hz').symm)

theorem IsChamber.isOpen [LocallyConnectedSpace X] {u : X → ℂ} (hu : Continuous u)
    {B : Set X} (hb : IsChamber u B) : IsOpen B := by
  obtain ⟨_, _, rfl⟩ := hb
  exact (isOpen_ne_fun hu continuous_const).connectedComponentIn

/-- A nonvanishing point in the closure belongs to the chamber. -/
theorem IsChamber.mem_of_mem_closure [LocallyConnectedSpace X] {u : X → ℂ}
    (hu : Continuous u) {B : Set X} (hb : IsChamber u B) {x : X}
    (hx : x ∈ closure B) (hx' : u x ≠ 0) : x ∈ B := by
  let T := connectedComponentIn {y | u y ≠ 0} x
  have ht : IsChamber u T := ⟨x, hx', rfl⟩
  have hxT : x ∈ T := mem_connectedComponentIn hx'
  obtain ⟨z, hzT, hzB⟩ := (mem_closure_iff.mp hx) T (ht.isOpen hu) hxT
  by_contra hxB
  have hne : B ≠ T := fun e => hxB (e ▸ hxT)
  exact Set.disjoint_left.mp (hb.disjoint ht hne) hzB hzT

theorem IsChamber.zero_on_frontier [LocallyConnectedSpace X] {u : X → ℂ}
    (hu : Continuous u) {B : Set X} (hb : IsChamber u B) {x : X}
    (hx : x ∈ frontier B) : u x = 0 := by
  by_contra h
  exact hx.2 ((hb.isOpen hu).interior_eq.symm ▸ hb.mem_of_mem_closure hu hx.1 h)

/-- A quadrature of the very same complex field is nonzero at a chamber point. -/
theorem IsChamber.nonzero_quadrature {u : X → ℂ} {B : Set X} (h : IsChamber u B) :
    ∃ x ∈ B, (u x).re ≠ 0 ∨ (u x).im ≠ 0 := by
  obtain ⟨x, hx, rfl⟩ := h
  refine ⟨x, mem_connectedComponentIn hx, ?_⟩
  by_contra! bad
  exact hx (Complex.ext bad.1 bad.2)

variable [LocallyConnectedSpace X] [MeasurableSpace X] [OpensMeasurableSpace X]

private theorem pack_of_subset (μ : Measure X) {u : X → ℂ} (hu : Continuous u)
    {H : Set X} (hH : μ H ≠ ∞) (s : Finset (Set X))
    (hs : ∀ B ∈ s, IsChamber u B) (hsub : ∀ B ∈ s, B ⊆ H) {v : ℝ}
    (hv : ∀ B ∈ s, v ≤ μ.real B) :
    (s.card : ℝ) * v ≤ μ.real H := by
  have hd : (↑s : Set (Set X)).PairwiseDisjoint id := by
    intro B hB T hT hne
    exact (hs B hB).disjoint (hs T hT) hne
  calc
    (s.card : ℝ) * v = ∑ _B ∈ s, v := by simp
    _ ≤ ∑ B ∈ s, μ.real B := Finset.sum_le_sum hv
    _ = μ.real (⋃ B ∈ s, B) := (measureReal_biUnion_finset (μ := μ) hd
      (fun B hB => ((hs B hB).isOpen hu).measurableSet)
      (fun B hB => measure_ne_top_of_subset (hsub B hB) hH)).symm
    _ ≤ μ.real H := measureReal_mono (iUnion₂_subset hsub) hH

/-- Add the costs inside one field. The containing set may have exactly the
total volume of the selected chambers. -/
theorem pack_chambers (μ : Measure X) {u : X → ℂ} (hu : Continuous u)
    {H : Set X} (hH : μ H ≠ ∞) (s : Finset (Set X))
    (hs : ∀ B ∈ s, IsChamber u B ∧ closure B ⊆ H) {v : ℝ}
    (hv : ∀ B ∈ s, v ≤ μ.real B) :
    (s.card : ℝ) * v ≤ μ.real H :=
  pack_of_subset μ hu hH s (fun B hB => (hs B hB).1)
    (fun B hB => subset_closure.trans (hs B hB).2) hv

/-- Positive-volume material disjoint from the chambers yields the strict
ceiling bound, even at an integral value of the available volume divided by v. -/
theorem card_le_ceiling_sub_one (μ : Measure X) {u : X → ℂ} (hu : Continuous u)
    {H D : Set X} (hH : μ H ≠ ∞) (hDH : D ⊆ H) (hD : MeasurableSet D)
    (hDpos : 0 < μ.real D) (hzero : ∀ x ∈ D, u x = 0)
    (s : Finset (Set X)) (hs : ∀ B ∈ s, IsChamber u B ∧ closure B ⊆ H)
    {v : ℝ} (hv : 0 < v) (hcost : ∀ B ∈ s, v ≤ μ.real B) :
    s.card ≤ ⌈μ.real H / v⌉₊ - 1 := by
  have hsub (B) (hB : B ∈ s) : B ⊆ H \ D := by
    obtain ⟨⟨x, _, he⟩, h⟩ := hs B hB
    intro y hy
    refine ⟨h (subset_closure hy), fun hd => ?_⟩
    exact (connectedComponentIn_subset {y | u y ≠ 0} x (he ▸ hy)) (hzero y hd)
  have hle := pack_of_subset μ hu (measure_ne_top_of_subset diff_subset hH) s
    (fun B hB => (hs B hB).1) hsub hcost
  rw [measureReal_diff hDH hD hH] at hle
  have hlt : (s.card : ℝ) * v < μ.real H := by linarith
  have := Nat.lt_ceil.mpr ((lt_div_iff₀ hv).mpr hlt)
  omega

theorem card_le_chamber_capacity (μ : Measure X) {u : X → ℂ} (hu : Continuous u)
    {H : Set X} (hH : μ H ≠ ∞) (s : Finset (Set X))
    (hs : ∀ B ∈ s, IsChamber u B ∧ closure B ⊆ H) {v : ℝ} (hv : 0 < v)
    (hcost : ∀ B ∈ s, v ≤ μ.real B) :
    s.card ≤ ⌊μ.real H / v⌋₊ :=
  Nat.le_floor <| (le_div_iff₀ hv).mpr (pack_chambers μ hu hH s hs hcost)

open MeasureTheory MeasureTheory.Measure Set Module
open scoped ENNReal NNReal
section Sobolev
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [IsAddHaarMeasure μ]

private noncomputable def testExponent (n : ℕ) : ℝ≥0 :=
  ((2 : ℝ≥0)⁻¹ + (n : ℝ≥0)⁻¹)⁻¹

/-- Positive volume cost at derivative-to-function norm ratio at most K. -/
noncomputable def rayleighVolume (K : ℝ) : ℝ :=
  (1 / (((SNormLESNormFDerivOfEqConst ℝ μ (testExponent (finrank ℝ E)) : ℝ) + 1) * K)) ^
    (finrank ℝ E)

theorem rayleighVolume_pos {K : ℝ} (hK : 0 < K) : 0 < rayleighVolume μ K := by
  unfold rayleighVolume
  positivity

theorem continuousAt_rayleighVolume {k : ℝ} (hk : 0 < k) :
    ContinuousAt (rayleighVolume μ) k := by
  unfold rayleighVolume
  fun_prop (disch := positivity)

/-- A test of the Dirichlet Rayleigh quotient supported compactly inside B. -/
def HasRayleighTest (B : Set E) (K : ℝ) : Prop :=
  ∃ f : E → ℝ, ContDiff ℝ 1 f ∧ HasCompactSupport f ∧ tsupport f ⊆ B ∧ f ≠ 0 ∧
    (eLpNorm (fderiv ℝ f) 2 μ).toReal ≤ K * (eLpNorm f 2 μ).toReal

theorem rayleigh_volume_le {B : Set E} (hB : μ B ≠ ∞) (hn : 2 ≤ finrank ℝ E)
    {K : ℝ} (hK : 0 < K) (h : HasRayleighTest μ B K) : rayleighVolume μ K ≤ μ.real B := by
  obtain ⟨f, hf, hc, hs, hne, hKf⟩ := h
  let n := finrank ℝ E
  let p := testExponent n
  let C : ℝ≥0 := SNormLESNormFDerivOfEqConst ℝ μ p
  have hn2 : (2 : ℝ) ≤ n := by exact_mod_cast hn
  have hn0 : (0 : ℝ) < n := by linarith
  have hpval : (p : ℝ) = ((2 : ℝ)⁻¹ + (n : ℝ)⁻¹)⁻¹ := by simp [p, testExponent]
  have hinv : (p : ℝ)⁻¹ = (2 : ℝ)⁻¹ + (n : ℝ)⁻¹ := by simp [hpval]
  have hp1 : 1 ≤ p := by
    change (1 : ℝ≥0) ≤ p
    rw [← NNReal.coe_le_coe, hpval, NNReal.coe_one]
    apply (le_inv_comm₀ (by norm_num) (by positivity)).mpr
    have hle := (inv_le_inv₀ hn0 (by norm_num : (0:ℝ) < 2)).mpr hn2
    linarith
  have hp2 : p ≤ 2 := by
    rw [← NNReal.coe_le_coe, hpval]
    apply (inv_le_comm₀ (by positivity) (by norm_num)).mpr
    simp
  have hab := eLpNorm_le_eLpNorm_fderiv_of_eq μ hf hc (p' := 2) hp1
    (by omega : 0 < finrank ℝ E) (by rw [NNReal.coe_inv, hinv]; simp [n])
  have hdcont := hf.continuous_fderiv (by decide : (1 : WithTop ℕ∞) ≤ 1)
  have hdsub : Function.support (fderiv ℝ f) ⊆ B := (support_fderiv_subset ℝ).trans hs
  have hinter := eLpNorm_le_eLpNorm_mul_rpow_measure_univ
    (μ := μ.restrict B) (f := fderiv ℝ f) (p := (p : ℝ≥0∞)) (q := 2)
    (by exact_mod_cast hp2) hdcont.aestronglyMeasurable
  simp only [eLpNorm_restrict_eq_of_support_subset (μ := μ) (f := fderiv ℝ f) hdsub,
      Measure.restrict_apply_univ] at hinter
  have hpower : 1 / (p : ℝ≥0∞).toReal - 1 / (2 : ℝ≥0∞).toReal = (n : ℝ)⁻¹ := by
    simp [one_div, hinv]
  rw [hpower] at hinter
  have hfull : eLpNorm f 2 μ ≤ (C : ℝ≥0∞) * (eLpNorm (fderiv ℝ f) 2 μ * μ B ^ (n : ℝ)⁻¹) :=
    hab.trans (mul_le_mul_left' hinter _)
  have hdfin : eLpNorm (fderiv ℝ f) 2 μ ≠ ∞ :=
    (hdcont.memLp_of_hasCompactSupport (hc.fderiv ℝ)).eLpNorm_lt_top.ne
  have hfinite : (C : ℝ≥0∞) * (eLpNorm (fderiv ℝ f) 2 μ * μ B ^ (n : ℝ)⁻¹) ≠ ∞ := by
    finiteness
  have hreal := ENNReal.toReal_mono hfinite hfull
  simp only [ENNReal.toReal_mul, ENNReal.coe_toReal, ← ENNReal.toReal_rpow] at hreal
  have hfpos : 0 < (eLpNorm f 2 μ).toReal := by
    apply ENNReal.toReal_pos _ (hf.continuous.memLp_of_hasCompactSupport hc).eLpNorm_lt_top.ne
    intro hz
    exact hne (eq_of_ae_eq ((eLpNorm_eq_zero_iff hf.continuous.aestronglyMeasurable (by norm_num)).mp hz)
      hf.continuous continuous_zero)
  have hvol : 0 ≤ (μ B).toReal ^ (n : ℝ)⁻¹ := by positivity
  have hprod : (eLpNorm f 2 μ).toReal ≤ ((C : ℝ) + 1) *
      (K * (eLpNorm f 2 μ).toReal * (μ B).toReal ^ (n : ℝ)⁻¹) := by
    apply hreal.trans
    gcongr
    · linarith
  have hscale : 1 / (((C : ℝ) + 1) * K) ≤ (μ B).toReal ^ (n : ℝ)⁻¹ := by
    apply (div_le_iff₀ (by positivity)).mpr
    apply (le_of_mul_le_mul_right (a := (eLpNorm f 2 μ).toReal) _ hfpos)
    simpa only [one_mul, mul_one, mul_assoc, mul_left_comm, mul_comm] using hprod
  change (1 / (((C : ℝ) + 1) * K)) ^ n ≤ (μ B).toReal
  rw [← Real.rpow_natCast]
  exact (Real.le_rpow_inv_iff_of_pos (by positivity) ENNReal.toReal_nonneg hn0).mp hscale

end Sobolev
open Set MeasureTheory Filter
open scoped Topology
private def posPow (m : ℕ) (r : ℝ) : ℝ := max r 0 ^ (m + 2)

private theorem hasDerivAt_posPow (m : ℕ) (r : ℝ) :
    HasDerivAt (posPow m) (((m : ℝ) + 2) * max r 0 ^ (m + 1)) r := by
  have hp (x : ℝ) : HasDerivAt (fun y : ℝ => y ^ (m + 2)) (((m:ℝ) + 2) * x ^ (m + 1)) x := by
    simpa using hasDerivAt_pow (m + 2) x
  rcases lt_trichotomy r 0 with hr | rfl | hr
  · simp only [max_eq_right hr.le, zero_pow (Nat.succ_ne_zero _), mul_zero]
    apply (hasDerivAt_const r (0:ℝ)).congr_of_eventuallyEq
    filter_upwards [gt_mem_nhds hr] with y hy
    simp [posPow, max_eq_right hy.le]
  · simp only [max_self, zero_pow (Nat.succ_ne_zero _), mul_zero]
    have hp0 : HasDerivWithinAt (posPow m) 0 (Ici 0) 0 := by
      apply (show HasDerivWithinAt (fun y : ℝ => y ^ (m+2)) 0 (Ici 0) 0 by simpa using (hp 0).hasDerivWithinAt).congr
      · intro y hy
        simp [posPow, max_eq_left (mem_Ici.mp hy)]
      · simp [posPow]
    have hm0 : HasDerivWithinAt (posPow m) 0 (Iic 0) 0 := by
      apply (hasDerivWithinAt_const 0 (Iic 0) (0:ℝ)).congr
      · intro y hy
        simp [posPow, max_eq_right (mem_Iic.mp hy)]
      · simp [posPow]
    simpa using hm0.union hp0
  · rw [max_eq_left hr.le]
    apply (hp r).congr_of_eventuallyEq
    filter_upwards [lt_mem_nhds hr] with y hy
    simp [posPow, max_eq_left hy.le]

/-- The scaled difference of two squared positive parts agrees with a linear
function above the second threshold. Its companion has derivative equal to
the square of its derivative. -/
private noncomputable def taper (t r : ℝ) : ℝ :=
  (max (r-t) 0 ^ 2 - max (r-2*t) 0 ^ 2) / (2*t)

private noncomputable def testTaper (t r : ℝ) : ℝ :=
  (max (r-t) 0 ^ 3 - max (r-2*t) 0 ^ 3) / (3*t^2) - max (r-2*t) 0 ^ 2 / t

private noncomputable def taperSlope (t r : ℝ) : ℝ := (max (r-t) 0 - max (r-2*t) 0) / t

private theorem taper_bounds {t : ℝ} (ht : 0 < t) (r : ℝ) :
    0 ≤ taper t r ∧ taper t r ≤ max r 0 ∧ max r 0 - 2*t ≤ taper t r ∧
    r * testTaper t r ≤ (max r 0)^2 := by
  by_cases h1 : r ≤ t
  · have h2 : r - 2*t ≤ 0 := by linarith
    simp [taper, testTaper, max_eq_right (sub_nonpos.mpr h1), max_eq_right h2]
    constructor <;> linarith
  have hr : 0 ≤ r := by linarith
  have hrt : 0 ≤ r - t := by linarith
  by_cases h2 : r ≤ 2*t
  · have hrt' : r - t ≤ t := by linarith
    simp only [taper, testTaper, max_eq_left hr, max_eq_left hrt, max_eq_right (sub_nonpos.mpr h2),
      zero_pow (by decide : 2 ≠ 0), zero_pow (by decide : 3 ≠ 0), sub_zero, zero_div]
    have hs : (r-t)^2 ≤ t^2 := by gcongr
    have h3 : (r-t)^3 ≤ t^2*r := calc
      (r-t)^3 = (r-t)^2 * (r-t) := by ring
      _ ≤ t^2 * r := by gcongr; linarith
    refine ⟨by positivity, (div_le_iff₀ (by positivity)).mpr (by nlinarith), ?_, ?_⟩
    · exact (sub_nonpos.mpr h2).trans (by positivity)
    · have hm : (r-t)^3/(3*t^2) ≤ r := (div_le_iff₀ (by positivity)).mpr (by nlinarith [mul_nonneg hr (sq_nonneg t)])
      simpa [sq] using mul_le_mul_of_nonneg_left hm hr
  · have h2' : 0 ≤ r - 2*t := by linarith
    have hf : taper t r = r - 3*t/2 := by
      simp only [taper, max_eq_left hrt, max_eq_left h2']
      field_simp
      ring
    have hg : testTaper t r = r - 5*t/3 := by
      simp only [testTaper, max_eq_left hrt, max_eq_left h2']
      field_simp
      ring
    rw [hf, hg, max_eq_left hr]
    constructor
    · linarith
    exact ⟨by linarith, by linarith, by nlinarith [mul_nonneg hr ht.le]⟩

private theorem taper_derivatives {t : ℝ} (ht : 0 < t) (r : ℝ) :
    HasDerivAt (taper t) (taperSlope t r) r ∧
    HasDerivAt (testTaper t) (taperSlope t r ^ 2) r := by
  have hd (m : ℕ) (a : ℝ) : HasDerivAt (fun y : ℝ => posPow m (y-a))
      (((m:ℝ)+2)*max (r-a) 0 ^ (m+1)) r := by
    simpa using (hasDerivAt_posPow m (r-a)).comp r ((hasDerivAt_id r).sub_const a)
  constructor
  · convert (((hd 0 t).sub (hd 0 (2*t))).div_const (2*t)) using 1
    unfold taperSlope
    simp
    ring
  · convert ((((hd 1 t).sub (hd 1 (2*t))).div_const (3*t^2)).sub ((hd 0 (2*t)).div_const t)) using 1
    unfold taperSlope
    by_cases h : r ≤ 2*t
    · simp [max_eq_right (sub_nonpos.mpr h)]
      field_simp
      ring
    · have h' : 0 ≤ r - t := by linarith
      simp [max_eq_left (sub_nonneg.mpr (le_of_not_ge h)), max_eq_left h']
      field_simp
      ring

private theorem taper_smooth {t : ℝ} (ht : 0 < t) :
    ContDiff ℝ 1 (taper t) ∧ ContDiff ℝ 1 (testTaper t) := by
  have hs : Continuous (taperSlope t) := by unfold taperSlope; fun_prop
  constructor
  · apply contDiff_one_iff_deriv.mpr
    exact ⟨fun r => (taper_derivatives ht r).1.differentiableAt, by
      simpa only [funext (fun r => (taper_derivatives ht r).1.deriv)] using hs⟩
  · apply contDiff_one_iff_deriv.mpr
    exact ⟨fun r => (taper_derivatives ht r).2.differentiableAt, by
      simpa only [funext (fun r => (taper_derivatives ht r).2.deriv)] using hs.pow 2⟩

private theorem taper_off {r t : ℝ} (ht : 0 < t) (hr : r < t) : taper t r = 0 ∧ testTaper t r = 0 := by
  have h2 : r - 2*t ≤ 0 := by linarith
  simp [taper, testTaper, max_eq_right (sub_nonpos.mpr hr.le), max_eq_right h2]

section Energy
open InnerProductSpace
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

private noncomputable def gradPair (q f : E → ℝ) (x : E) : ℝ :=
  fderiv ℝ q x ((toDual ℝ E).symm (fderiv ℝ f x))

omit [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [BorelSpace E] [μ.IsAddHaarMeasure] in
private theorem lp_two_sq {F : Type*} [NormedAddCommGroup F] {f : E → F} (hf : MemLp f 2 μ) :
    (eLpNorm f 2 μ).toReal ^ 2 = ∫ x, ‖f x‖ ^ 2 ∂μ := by
  rw [hf.eLpNorm_eq_integral_rpow_norm (by norm_num) (by norm_num)]
  simp only [ENNReal.toReal_ofNat, Real.rpow_two]
  rw [ENNReal.toReal_ofReal (by positivity), ← one_div (2:ℝ), ← Real.sqrt_eq_rpow, Real.sq_sqrt]
  positivity

/-- Near-minimizing compact tests for one sign, at every frequency bound
strictly above k. No boundary regularity for the sign set is used. -/
private theorem test_of_weak_mode {B : Set E} (hB : IsOpen B) {q : E → ℝ}
    (hq : Continuous q) (hc : HasCompactSupport q) (hq' : ContDiffOn ℝ 1 q B)
    (hz : ∀ x ∉ B, q x = 0) (hpos : ∃ x, 0 < q x) {k K : ℝ} (hk : 0 < k) (hK : k < K)
    (weak : ∀ g : E → ℝ, ContDiff ℝ 1 g → HasCompactSupport g → tsupport g ⊆ B →
      (∫ x, gradPair q g x ∂μ) = k^2 * ∫ x, q x * g x ∂μ) :
    HasRayleighTest μ {y ∈ B | 0 < q y} K := by
  obtain ⟨x, hx⟩ := hpos
  let P := fun y => max (q y) 0
  have hP : Continuous P := hq.max continuous_const
  have hPc : HasCompactSupport P := hc.comp_left (g := fun r : ℝ => max r 0) (by simp)
  have hPx : 0 < P x := hx.trans_le (le_max_left _ _)
  have hiP := hP.integrable_of_hasCompactSupport (μ := μ) hPc
  have hiP2 := (hP.pow 2).integrable_of_hasCompactSupport (μ := μ)
    (hPc.comp_left (g := fun r : ℝ => r^2) (by simp))
  let I := ∫ y, P y ^ 2 ∂μ
  let J := ∫ y, P y ∂μ
  have hI : 0 < I := integral_pos_of_integrable_nonneg_nonzero (hP.pow 2) hiP2
    (fun y => sq_nonneg _) (x := x) (pow_ne_zero 2 hPx.ne')
  have hJ : 0 < J := integral_pos_of_integrable_nonneg_nonzero hP hiP
    (fun y => le_max_right _ _) hPx.ne'
  have hk2 : 0 < K^2 - k^2 := by nlinarith [mul_pos (sub_pos.mpr hK) (show 0 < K+k by linarith)]
  have hKpos := hk.trans hK
  let t := min (q x / 4) (((K^2-k^2)*I)/(4*K^2*J))
  have ht : 0 < t := lt_min (by positivity) (by positivity)
  have htx : t ≤ q x / 4 := min_le_left ..
  have htJ : t * (4*K^2*J) ≤ (K^2-k^2)*I := (le_div_iff₀ (by positivity)).mp (min_le_right ..)
  let f := taper t ∘ q
  let g := testTaper t ∘ q
  have regular {p : ℝ → ℝ} (hp : ContDiff ℝ 1 p) (hv : ∀ r < t, p r = 0) :
      ContDiff ℝ 1 (p ∘ q) ∧ HasCompactSupport (p ∘ q) ∧
      tsupport (p ∘ q) ⊆ {y ∈ B | 0 < q y} := by
    have hlevel : tsupport (p ∘ q) ⊆ {y | t ≤ q y} := by
      apply closure_minimal _ (isClosed_le continuous_const hq)
      intro y hy
      by_contra h
      exact hy (hv _ (lt_of_not_ge h))
    have hs : tsupport (p ∘ q) ⊆ {y ∈ B | 0 < q y} := by
      intro y hy
      have hp' : 0 < q y := ht.trans_le (hlevel hy)
      exact ⟨by by_contra bad; exact hp'.ne' (hz y bad), hp'⟩
    refine ⟨contDiff_iff_contDiffAt.mpr ?_, hc.comp_left (hv 0 ht), hs⟩
    intro y
    by_cases hy : y ∈ B
    · exact hp.contDiffAt.comp _ ((hq' y hy).contDiffAt (hB.mem_nhds hy))
    · exact (contDiffAt_const (c := (0:ℝ))).congr_of_eventuallyEq <|
        notMem_tsupport_iff_eventuallyEq.mp (fun h => hy (hs h).1)
  obtain ⟨hf, hfc, hfs⟩ := regular (taper_smooth ht).1 (fun _ hr => (taper_off ht hr).1)
  obtain ⟨hg, hgc, hgs⟩ := regular (taper_smooth ht).2 (fun _ hr => (taper_off ht hr).2)
  have heq (y : E) : ‖fderiv ℝ f y‖ ^ 2 = gradPair q g y := by
    by_cases hy : y ∈ B
    · have hd := (((hq' y hy).contDiffAt (hB.mem_nhds hy)).differentiableAt le_rfl).hasFDerivAt
      unfold gradPair
      rw [((taper_derivatives ht (q y)).1.comp_hasFDerivAt y hd).fderiv,
        ((taper_derivatives ht (q y)).2.comp_hasFDerivAt y hd).fderiv, norm_smul]
      simp only [map_smul, smul_eq_mul]
      rw [← toDual_symm_apply, real_inner_self_eq_norm_sq, LinearIsometryEquiv.norm_map]
      simp [Real.norm_eq_abs, mul_pow]
    · have hhf : y ∉ tsupport f := fun h => hy (hfs h).1
      have hhg : y ∉ tsupport g := fun h => hy (hgs h).1
      simp [gradPair, fderiv_of_notMem_tsupport ℝ hhf, fderiv_of_notMem_tsupport ℝ hhg]
  have hweak := weak g hg hgc (fun _ hy => (hgs hy).1)
  have henergy : (∫ y, ‖fderiv ℝ f y‖^2 ∂μ) ≤ k^2 * I := by
    simp_rw [heq]
    rw [hweak]
    gcongr
    exact integral_mono ((hq.mul hg.continuous).integrable_of_hasCompactSupport hgc.mul_left)
      hiP2 (fun y => (taper_bounds ht (q y)).2.2.2)
  have hf2 : Integrable (fun y => f y^2) μ := (hf.continuous.pow 2).integrable_of_hasCompactSupport
    (hfc.comp_left (g := fun r : ℝ => r^2) (by simp))
  have hlow : I - (4*t)*J ≤ ∫ y, f y^2 ∂μ := by
    dsimp only [I, J]
    rw [← integral_const_mul, ← integral_sub hiP2 (hiP.const_mul _)]
    apply integral_mono (hiP2.sub (hiP.const_mul _)) hf2
    intro y
    obtain ⟨h0,h1,h2,_⟩ := taper_bounds ht (q y)
    change 0 ≤ f y at h0
    change f y ≤ P y at h1
    change P y - 2*t ≤ f y at h2
    have hprod : (P y - f y)*(P y + f y) ≤ (2*t)*(2*P y) := by
      apply mul_le_mul (by linarith) (by linarith) (by linarith) (by positivity)
    dsimp
    nlinarith only [hprod]
  have hbound : (∫ y, ‖fderiv ℝ f y‖^2 ∂μ) ≤ K^2 * ∫ y, ‖f y‖^2 ∂μ := by
    simp_rw [Real.norm_eq_abs, sq_abs]
    nlinarith only [henergy, htJ, mul_le_mul_of_nonneg_left hlow (sq_nonneg K)]
  refine ⟨f, hf, hfc, hfs, ?_, ?_⟩
  · intro h
    obtain ⟨_,_,hpos',_⟩ := taper_bounds ht (q x)
    have hfx : f x = 0 := congrFun h x
    change taper t (q x) = 0 at hfx
    rw [max_eq_left hx.le, hfx] at hpos'
    linarith
  · rw [← lp_two_sq μ ((hf.continuous_fderiv le_rfl).memLp_of_hasCompactSupport (hfc.fderiv ℝ)),
      ← lp_two_sq μ (hf.continuous.memLp_of_hasCompactSupport hfc), ← mul_pow] at hbound
    exact le_of_sq_le_sq hbound (by positivity)

/-- Integrate a directional derivative over the whole space. -/
private theorem integral_fderiv_compact {w : E → ℝ} (hw : ContDiff ℝ 1 w)
    (hc : HasCompactSupport w) (v : E) : (∫ x, fderiv ℝ w x v ∂μ) = 0 := by
  have hi : Integrable (fun x => fderiv ℝ w x v) μ :=
    ((hw.continuous_fderiv le_rfl).clm_apply continuous_const).integrable_of_hasCompactSupport
      (hc.fderiv_apply ℝ v)
  have h := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := μ)
    (f := fun _ : E => (1:ℝ)) (g := w) (v := v)
    (by simp) (by simpa using hi)
    (by simpa using hw.continuous.integrable_of_hasCompactSupport hc)
    (differentiable_const _) (hw.differentiable le_rfl)
  simpa using h

/-- Classical Helmholtz in B implies the weak identity for compact interior tests. -/
private theorem weak_of_classical {B : Set E} (hB : IsOpen B) {q : E → ℝ}
    (hq : Continuous q) (hreg : ContDiffOn ℝ 2 q B) {k : ℝ}
    (hpde : ∀ x ∈ B, laplacian q x = -(k^2) * q x)
    {g : E → ℝ} (hg : ContDiff ℝ 1 g) (hc : HasCompactSupport g) (hs : tsupport g ⊆ B) :
    (∫ x, gradPair q g x ∂μ) = k^2 * ∫ x, q x * g x ∂μ := by
  let b := stdOrthonormalBasis ℝ E
  let D (i : Fin (Module.finrank ℝ E)) (x : E) := fderiv ℝ q x (b i)
  let J (i : Fin (Module.finrank ℝ E)) (x : E) := D i x * g x
  have hD (i) {x : E} (hx : x ∈ B) : ContDiffAt ℝ 1 (D i) x :=
    (((hreg x hx).contDiffAt (hB.mem_nhds hx)).fderiv_right (by decide)).clm_apply contDiffAt_const
  have hJ (i) : ContDiff ℝ 1 (J i) := by
    apply contDiff_iff_contDiffAt.mpr
    intro x
    by_cases hx : x ∈ B
    · exact (hD i hx).mul hg.contDiffAt
    · apply (contDiffAt_const (c := (0:ℝ))).congr_of_eventuallyEq
      filter_upwards [notMem_tsupport_iff_eventuallyEq.mp (fun h => hx (hs h))] with y hy
      simp [J, hy]
  have hcJ (i) : HasCompactSupport (J i) := hc.mul_left
  let dJ (i : Fin (Module.finrank ℝ E)) (x : E) := fderiv ℝ (J i) x (b i)
  have hiJ (i) : Integrable (dJ i) μ :=
    (((hJ i).continuous_fderiv le_rfl).clm_apply continuous_const).integrable_of_hasCompactSupport
      ((hcJ i).fderiv_apply ℝ _)
  have hidentity (x : E) : gradPair q g x = (∑ i, dJ i x) + k^2 * (q x * g x) := by
    by_cases hx : x ∈ B
    · have hqx := (hreg x hx).contDiffAt (hB.mem_nhds hx)
      have hdq := (hqx.fderiv_right (by decide : (1:WithTop ℕ∞)+1 ≤ 2)).differentiableAt le_rfl
      have htrace : ∑ i, fderiv ℝ (D i) x (b i) = -(k^2) * q x := by
        rw [← hpde x hx, laplacian_eq_iteratedFDeriv_stdOrthonormalBasis]
        apply Finset.sum_congr rfl
        intro i _
        dsimp only [D]
        rw [fderiv_clm_apply hdq (differentiableAt_const (b i)), iteratedFDeriv_two_apply]
        simp [b]
      have hparseval : ∑ i, D i x * fderiv ℝ g x (b i) = gradPair q g x := by
        rw [gradPair, ← b.sum_repr ((toDual ℝ E).symm (fderiv ℝ g x)), _root_.map_sum]
        apply Finset.sum_congr rfl
        intro i _
        rw [OrthonormalBasis.repr_apply_apply, ← real_inner_comm (b i), toDual_symm_apply]
        simp [D, mul_comm]
      have hprod (i) : dJ i x = fderiv ℝ (D i) x (b i) * g x + D i x * fderiv ℝ g x (b i) := by
        dsimp only [dJ, J]
        rw [fderiv_fun_mul ((hD i hx).differentiableAt le_rfl) (hg.differentiable le_rfl x)]
        simp [mul_comm, add_comm]
      simp_rw [hprod, Finset.sum_add_distrib, ← Finset.sum_mul, htrace, hparseval]
      ring
    · have hxg : x ∉ tsupport g := fun h => hx (hs h)
      have hg0 : g x = 0 := (notMem_tsupport_iff_eventuallyEq.mp hxg).self_of_nhds
      have hJ0 (i) : dJ i x = 0 := by
        have heq : J i =ᶠ[𝓝 x] 0 := by
          filter_upwards [notMem_tsupport_iff_eventuallyEq.mp hxg] with y hy
          simp [J, hy]
        simp [dJ, heq.fderiv_eq]
      simp [gradPair, hJ0, hg0, fderiv_of_notMem_tsupport ℝ hxg]
  simp_rw [hidentity]
  rw [integral_add (integrable_finset_sum _ fun i _ => hiJ i)
    (((hq.mul hg.continuous).integrable_of_hasCompactSupport hc.mul_left).const_mul _),
    integral_const_mul, integral_finset_sum _ (fun i _ => hiJ i)]
  simp [dJ, integral_fderiv_compact μ (hJ _) (hcJ _)]


/-- The variational bottom on a nonempty positive quadrature set is at most k².
For every K > k there is an actual nonzero C¹ test, compactly supported
inside that sign set, with Rayleigh quotient at most K². -/
theorem projected_positive_tests {u : E → ℂ} (hu : Continuous u)
    (hreg : ContDiffOn ℝ 2 u {x | u x ≠ 0}) {k : ℝ} (hk : 0 < k)
    (hpde : ∀ x, u x ≠ 0 → laplacian u x = -(k^2) • u x)
    {B : Set E} (hb : IsChamber u B)
    (hc : IsCompact (closure B)) (L : ℂ →L[ℝ] ℝ) {x : E} (hxin : x ∈ B)
    (hx : 0 < L (u x)) {K : ℝ} (hK : k < K) :
    HasRayleighTest μ {y ∈ B | 0 < L (u y)} K := by
  have hB := hb.isOpen hu
  have hsub : B ⊆ {y | u y ≠ 0} := by
    obtain ⟨_, _, rfl⟩ := hb
    exact connectedComponentIn_subset _ _
  let q := B.indicator (L ∘ u)
  have heq {y : E} (hy : y ∈ B) : q =ᶠ[𝓝 y] L ∘ u := by
    filter_upwards [hB.mem_nhds hy] with z hz using Set.indicator_of_mem hz _
  have huc {y : E} (hy : y ∈ B) : ContDiffAt ℝ 2 u y :=
    ((hreg.mono hsub) y hy).contDiffAt (hB.mem_nhds hy)
  have hqc {y : E} (hy : y ∈ B) : ContDiffAt ℝ 2 q y :=
    ((L.contDiff.contDiffAt).comp y (huc hy)).congr_of_eventuallyEq (heq hy)
  have hq : Continuous q := continuous_indicator (fun y hy => by
    simp [hb.zero_on_frontier hu hy])
    (L.continuous.comp hu).continuousOn
  have hqcomp : HasCompactSupport q := HasCompactSupport.of_support_subset_isCompact hc
    ((Set.support_indicator_subset ..).trans subset_closure)
  have hqpos : 0 < q x := by
    rw [(heq hxin).self_of_nhds]
    exact hx
  have hpdeq {y : E} (hy : y ∈ B) : laplacian q y = -(k^2) * q y := by
    have hloc : laplacian q y = laplacian (L ∘ u) y := by
      simp only [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis, ((heq hy).iteratedFDeriv ℝ 2).self_of_nhds]
    rw [hloc, (huc hy).laplacian_CLM_comp_left, (heq hy).self_of_nhds]
    dsimp only [Function.comp_apply]
    rw [hpde y (hsub hy), map_smul, smul_eq_mul]
  have hset : {y ∈ B | 0 < L (u y)} = {y ∈ B | 0 < q y} := by
    ext y
    by_cases hy : y ∈ B <;> simp [q, hy]
  rw [hset]
  apply test_of_weak_mode μ hB hq hqcomp (fun y hy => ((hqc hy).of_le (by decide)).contDiffWithinAt)
    (fun y hy => Set.indicator_of_notMem hy _) ⟨x, hqpos⟩ hk hK
  intro g hg hgc hgs
  exact weak_of_classical μ hB hq (fun y hy => (hqc hy).contDiffWithinAt)
    (fun y hy => hpdeq hy) hg hgc hgs

/-- The positive sign set of any quadrature that takes a positive value
pays the same uniform Sobolev volume cost. -/
theorem projected_positive_cost {u : E → ℂ} (hu : Continuous u)
    (hreg : ContDiffOn ℝ 2 u {x | u x ≠ 0}) {k : ℝ} (hk : 0 < k)
    (hpde : ∀ x, u x ≠ 0 → laplacian u x = -(k^2) • u x)
    (hn : 2 ≤ Module.finrank ℝ E) {B : Set E} (hb : IsChamber u B)
    (hc : IsCompact (closure B)) (L : ℂ →L[ℝ] ℝ) {x : E} (hxin : x ∈ B)
    (hx : 0 < L (u x)) : rayleighVolume μ (2*k) ≤ μ.real {y ∈ B | 0 < L (u y)} := by
  apply rayleigh_volume_le μ (measure_ne_top_of_subset
    (fun _ hy => subset_closure hy.1) hc.measure_lt_top.ne) hn (by positivity)
  exact projected_positive_tests μ hu hreg hk hpde hb hc L hxin hx (by linarith)

/-- Every relatively compact chamber of a classical complex Helmholtz field
pays a positive cost depending only on the ambient Haar measure and k. -/
theorem classical_chamber_cost {u : E → ℂ} (hu : Continuous u)
    (hreg : ContDiffOn ℝ 2 u {x | u x ≠ 0}) {k : ℝ} (hk : 0 < k)
    (hpde : ∀ x, u x ≠ 0 → laplacian u x = -(k^2) • u x)
    (hn : 2 ≤ Module.finrank ℝ E) {B : Set E} (hb : IsChamber u B)
    (hc : IsCompact (closure B)) : rayleighVolume μ (2*k) ≤ μ.real B := by
  obtain ⟨x, hx, he⟩ := hb
  have hxin : x ∈ B := he ▸ mem_connectedComponentIn (F := {y | u y ≠ 0}) hx
  let L : ℂ →L[ℝ] ℝ := toDual ℝ ℂ (u x)
  have hpos : 0 < L (u x) := by
    simp only [L, toDual_apply, real_inner_self_eq_norm_sq]
    positivity
  exact (projected_positive_cost μ hu hreg hk hpde hn ⟨x,hx,he⟩ hc L hxin hpos).trans
    (measureReal_mono (fun _ hy => hy.1) (measure_ne_top_of_subset subset_closure hc.measure_lt_top.ne))

/-- Uniform counting capacity for every finite family of distinct chambers of one field.
All field dependence is confined to the hypotheses. -/
theorem classical_chamber_capacity {u : E → ℂ} (hu : Continuous u)
    (hreg : ContDiffOn ℝ 2 u {x | u x ≠ 0}) {k : ℝ} (hk : 0 < k)
    (hpde : ∀ x, u x ≠ 0 → laplacian u x = -(k^2) • u x)
    (hn : 2 ≤ Module.finrank ℝ E) {H : Set E} (hH : IsCompact H)
    (s : Finset (Set E)) (hs : ∀ B ∈ s, IsChamber u B ∧ closure B ⊆ H) :
    s.card ≤ ⌊μ.real H / rayleighVolume μ (2*k)⌋₊ :=
  card_le_chamber_capacity μ hu hH.measure_lt_top.ne s hs (rayleighVolume_pos μ (by positivity))
    fun B hB => classical_chamber_cost μ hu hreg hk hpde hn (hs B hB).1
      (hH.of_isClosed_subset isClosed_closure (hs B hB).2)

include μ in
/-- The whole set of chambers whose closures lie in H is finite. -/
theorem classical_chambers_finite {u : E → ℂ} (hu : Continuous u)
    (hreg : ContDiffOn ℝ 2 u {x | u x ≠ 0}) {k : ℝ} (hk : 0 < k)
    (hpde : ∀ x, u x ≠ 0 → laplacian u x = -(k^2) • u x)
    (hn : 2 ≤ Module.finrank ℝ E) {H : Set E} (hH : IsCompact H) :
    {B | IsChamber u B ∧ closure B ⊆ H}.Finite := by
  by_contra hinf
  let M := ⌊μ.real H / rayleighVolume μ (2*k)⌋₊
  obtain ⟨s, hs, he⟩ := Set.Infinite.exists_subset_card_eq hinf (M+1)
  have hcard : s.card ≤ M := classical_chamber_capacity μ hu hreg hk hpde hn hH s
    fun B hB => hs hB
  omega

end Energy
end Schiffer.ChamberCost
