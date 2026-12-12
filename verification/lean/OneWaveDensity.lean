import Mathlib.Analysis.Calculus.BumpFunction.InnerProduct
import Mathlib.Analysis.Calculus.BumpFunction.Normed
import Mathlib.Analysis.Convex.Integral
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# Angular densities away from one direction

Parametrize one turn by [a,b], starting and ending at the forbidden direction.
The integrals take values in the field Banach space, so approximation is in
its norm. For the manuscript one uses the space of regular fields on the
central closed disk and the angular family of plane waves.
-/

namespace OneWave.Density

open MeasureTheory Set Metric Filter
open scoped Topology ContDiff

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [NormedSpace ℝ E]
  [IsScalarTower ℝ ℂ E] [CompleteSpace E]

/-- This density extends smoothly by zero across both ends of the cut. -/
def SupportedInside (a b : ℝ) (g : ℝ → ℂ) : Prop :=
  ContDiff ℝ ∞ g ∧ tsupport g ⊆ Ioo a b

theorem SupportedInside.compact {a b : ℝ} {g : ℝ → ℂ} (h : SupportedInside a b g) :
    HasCompactSupport g :=
  isCompact_Icc.of_isClosed_subset (isClosed_tsupport g) (h.2.trans Ioo_subset_Icc_self)

omit [NormedSpace ℝ E] [IsScalarTower ℝ ℂ E] [CompleteSpace E] in
private theorem SupportedInside.integrable {a b : ℝ} {g : ℝ → ℂ} (h : SupportedInside a b g)
    {K : ℝ → E} (hc : Continuous K) : Integrable (fun t => g t • K t) :=
  (h.1.continuous.smul hc).integrable_of_hasCompactSupport h.compact.smul_right

private theorem SupportedInside.smul {a b : ℝ} {g : ℝ → ℂ} (h : SupportedInside a b g)
    (z : ℂ) : SupportedInside a b (fun t => z * g t) :=
  ⟨contDiff_const.mul h.1, tsupport_mul_subset_right.trans h.2⟩

/-- Take all integrals with smooth density supported strictly inside the cut. -/
noncomputable def attainable {K : ℝ → E} (hc : Continuous K) (a b : ℝ) : Submodule ℂ E where
  carrier := {x | ∃ g, SupportedInside a b g ∧ (∫ t, g t • K t) = x}
  zero_mem' := ⟨0, ⟨contDiff_const, by rw [tsupport_eq_empty_iff.mpr rfl]; exact empty_subset _⟩, by simp⟩
  add_mem' := by
    rintro _ _ ⟨g, hg, rfl⟩ ⟨k, hk, rfl⟩
    refine ⟨fun t => g t + k t, ⟨hg.1.add hk.1, tsupport_add.trans (union_subset hg.2 hk.2)⟩, ?_⟩
    simp only [add_smul, integral_add (hg.integrable hc) (hk.integrable hc)]
  smul_mem' := by
    rintro z _ ⟨g, hg, rfl⟩
    exact ⟨fun t => z * g t, hg.smul z, by simp only [mul_smul, integral_smul]⟩

/-- A norm-one-mass smooth bump near an allowed direction approximates its
kernel value in field norm. -/
theorem kernel_mem_closure_of_interior {a b t : ℝ} {K : ℝ → E} (hc : Continuous K)
    (ht : t ∈ Ioo a b) : K t ∈ (attainable hc a b).topologicalClosure := by
  apply Metric.mem_closure_iff.2
  intro ε hε
  have U : Ioo a b ∩ K ⁻¹' ball (K t) (ε / 2) ∈ 𝓝 t :=
    inter_mem (isOpen_Ioo.mem_nhds ht)
      (hc.continuousAt (ball_mem_nhds _ (half_pos hε)))
  obtain ⟨r, hr, hsub⟩ := Metric.nhds_basis_closedBall.mem_iff.mp U
  let φ : ContDiffBump t := ⟨r / 2, r, half_pos hr, half_lt_self hr⟩
  let w := φ.normed volume
  let g (s : ℝ) : ℂ := w s
  have hsup : tsupport w ⊆ Ioo a b ∩ K ⁻¹' ball (K t) (ε / 2) := by
    rw [show tsupport w = closedBall t r from φ.tsupport_normed_eq]
    exact hsub
  have hg : SupportedInside a b g := by
    refine ⟨Complex.ofRealCLM.contDiff.comp φ.contDiff_normed, ?_⟩
    apply Subset.trans (closure_mono (s := Function.support g) (t := Function.support w) ?_)
      (hsup.trans inter_subset_left)
    exact fun s hs hz => hs (by simp [g, hz])
  refine ⟨∫ s, g s • K s, ⟨g, hg, rfl⟩, ?_⟩
  have hscalar (s : ℝ) (v : E) : g s • v = w s • v := IsScalarTower.algebraMap_smul ℂ (w s) v
  have hi : Integrable (fun s => w s • K s) := by
    simpa only [hscalar] using hg.integrable hc
  have hic : Integrable (fun s => w s • K t) :=
    (φ.continuous_normed.smul continuous_const).integrable_of_hasCompactSupport
      φ.hasCompactSupport_normed.smul_right
  have hweight := φ.integrable_normed (μ := volume)
  have bound : ‖∫ s, w s • (K s - K t)‖ ≤ ε / 2 := by
    calc
      _ ≤ ∫ s, w s * (ε / 2) := norm_integral_le_of_norm_le
        (hweight.mul_const _) (Eventually.of_forall fun s => by
          by_cases hs : w s = 0
          · simp [hs]
          · have hd := (hsup (subset_tsupport _ hs)).2
            rw [mem_preimage, mem_ball, dist_eq_norm] at hd
            rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (φ.nonneg_normed _)]
            exact mul_le_mul_of_nonneg_left hd.le (φ.nonneg_normed _))
      _ = ε / 2 := by rw [integral_mul_const, show (∫ s, w s) = 1 from φ.integral_normed, one_mul]
  rw [dist_comm, dist_eq_norm]
  simp only [hscalar]
  rw [← φ.integral_normed_smul volume (K t), ← integral_sub hi hic]
  simpa only [← smul_sub] using bound.trans_lt (half_lt_self hε)

/-- Continuity includes the missing direction, represented by either endpoint. -/
theorem kernel_mem_closure {a b t : ℝ} {K : ℝ → E} (hc : Continuous K)
    (hab : a < b) (ht : t ∈ Icc a b) : K t ∈ (attainable hc a b).topologicalClosure := by
  have h : Ioo a b ⊆ K ⁻¹' ((attainable hc a b).topologicalClosure : Set E) :=
    fun _ hs => kernel_mem_closure_of_interior hc hs
  apply closure_minimal h ((attainable hc a b).isClosed_topologicalClosure.preimage hc)
  simpa only [closure_Ioo hab.ne] using ht

/-- Every field in the closed complex span of the angular kernel family has a
smooth compactly supported approximating density avoiding the cut. -/
theorem approximate_closed_span {a b : ℝ} {K : ℝ → E} (hc : Continuous K) (hab : a < b)
    {v : E} (hv : v ∈ (Submodule.span ℂ (K '' Icc a b)).topologicalClosure)
    {ε : ℝ} (hε : 0 < ε) :
    ∃ g, SupportedInside a b g ∧ ‖(∫ t, g t • K t) - v‖ < ε := by
  have incl : Submodule.span ℂ (K '' Icc a b) ≤ (attainable hc a b).topologicalClosure :=
    Submodule.span_le.2 (by rintro _ ⟨t, ht, rfl⟩; exact kernel_mem_closure hc hab ht)
  have hw := (Submodule.topologicalClosure_minimal _ incl
    (attainable hc a b).isClosed_topologicalClosure) hv
  obtain ⟨w, ⟨g, hg, eq⟩, hdist⟩ := Metric.mem_closure_iff.1 hw ε hε
  exact ⟨g, hg, by simpa only [eq, ← dist_eq_norm, dist_comm w v] using hdist⟩

/-- The normalized angular average of a continuous modal density, minus the
incident plane at the cut, has an approximation of the same normalized form
by a smooth density supported away from the forbidden direction. -/
theorem approximate_modal_minus_plane {a b : ℝ} {K : ℝ → E} (hc : Continuous K)
    (hab : a < b) {mode : ℝ → ℂ} (hm : Continuous mode) {p : E}
    (hp : p = ⨍ t in Icc a b, mode t • K t) {ε : ℝ} (hε : 0 < ε) :
    ∃ g, SupportedInside a b g ∧ ‖K a + (⨍ t in Icc a b, g t • K t) - p‖ < ε := by
  let S := (Submodule.span ℂ (K '' Icc a b)).topologicalClosure
  have hk {t} (ht : t ∈ Icc a b) : K t ∈ S :=
    Submodule.le_topologicalClosure _ (Submodule.subset_span ⟨t, ht, rfl⟩)
  have hvol : volume (Icc a b) ≠ 0 := by
    rw [Real.volume_Icc]
    exact (ENNReal.ofReal_pos.mpr (sub_pos.mpr hab)).ne'
  have hmem : p ∈ S := by
    rw [hp]
    refine (S.restrictScalars ℝ).convex.set_average_mem (Submodule.isClosed_topologicalClosure _)
      hvol isCompact_Icc.measure_lt_top.ne ?_ (hm.smul hc).integrableOn_Icc
    filter_upwards [ae_restrict_mem measurableSet_Icc] with t ht
    exact S.smul_mem (mode t) (hk ht)
  have hcut := hk (left_mem_Icc.mpr hab.le)
  obtain ⟨q, hq, he⟩ := approximate_closed_span hc hab (S.sub_mem hmem hcut) hε
  let r := volume.real (Icc a b)
  have hr : r ≠ 0 := (ENNReal.toReal_pos hvol isCompact_Icc.measure_lt_top.ne).ne'
  let g (t : ℝ) := (r : ℂ) * q t
  have hnorm : (⨍ t in Icc a b, g t • K t) = ∫ t, q t • K t := by
    rw [setAverage_eq, setIntegral_eq_integral_of_forall_compl_eq_zero (fun t ht => by
      have ht' : t ∉ tsupport q := fun hs => ht (Ioo_subset_Icc_self (hq.2 hs))
      simp [g, image_eq_zero_of_notMem_tsupport ht'])]
    simp only [g, mul_smul, integral_smul]
    change r⁻¹ • ((r : ℂ) • _) = _
    rw [show ∀ z : E, (r : ℂ) • z = r • z from fun z => IsScalarTower.algebraMap_smul ℂ r z,
      inv_smul_smul₀ hr]
  refine ⟨g, hq.smul _, ?_⟩
  rw [hnorm, show K a + (∫ t, q t • K t) - p = (∫ t, q t • K t) - (p - K a) by abel]
  exact he

/-- Plane waves in the sup norm on a compact observation region, described by
its two real coordinate functions. Joint continuity in angle and position yields
continuity in angle with values in the space of fields. -/
noncomputable def planeWaves {Ω : Type*} [TopologicalSpace Ω] [CompactSpace Ω]
    (x y : C(Ω, ℝ)) : C(ℝ, C(Ω, ℂ)) :=
  (⟨fun v : ℝ × Ω => Complex.exp (-Complex.I *
    ((Real.cos v.1 * x v.2 + Real.sin v.1 * y v.2 : ℝ) : ℂ)), by fun_prop⟩ :
      C(ℝ × Ω, ℂ)).curry

/-- The weight representing the reference incident field in the manuscript's
angular Bessel identity. -/
noncomputable def modeOne (β θ : ℝ) : ℂ :=
  (1 + Complex.I * β) * Complex.I * ((Real.cos θ : ℂ) + Complex.I * Real.sin θ)

/-- The concrete central approximation for one turn of plane-wave directions.
The pointwise Bessel integral for the reference field is the analytic input.
With the cut at the direction opposite to incidence, the endpoint plane is
the physical incident wave. -/
theorem circular_illumination {Ω : Type*} [TopologicalSpace Ω] [CompactSpace Ω]
    (x y : C(Ω, ℝ)) (a β : ℝ) (p : C(Ω, ℂ))
    (hp : ∀ z, p z = ⨍ t in Icc a (a + 2 * Real.pi), modeOne β t * planeWaves x y t z)
    {ε : ℝ} (hε : 0 < ε) :
    ∃ g, SupportedInside a (a + 2 * Real.pi) g ∧
      ‖planeWaves x y a + (⨍ t in Icc a (a + 2 * Real.pi), g t • planeWaves x y t) - p‖ < ε := by
  let K := planeWaves x y
  have hm : Continuous (modeOne β) := by unfold modeOne; fun_prop
  apply approximate_modal_minus_plane K.continuous (by linarith [Real.pi_pos]) hm _ hε
  ext z
  rw [hp z, setAverage_eq, setAverage_eq]
  simp only [ContinuousMap.smul_apply, ContinuousMap.integral_apply
    (μ := volume.restrict (Icc a (a + 2 * Real.pi))) ((hm.smul K.continuous).integrableOn_Icc),
    smul_eq_mul, K]

end OneWave.Density
