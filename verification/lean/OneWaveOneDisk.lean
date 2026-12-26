import OneWaveAccessPlan
import OneWaveAccessAfter
import OneWaveClearPaths
import OneWaveMask

/-!
# A conditional one-center criterion for exact one-wave counts

The paths and the cores are chosen for the old field before the center is
selected. The new family may change *all* the walls. Its first variation
is needed only on one fixed compact set, and its logarithmic response only
at the zeros on the finitely many paths.
-/

open Set Metric Topology Filter MeasureTheory Schiffer
open scoped Classical ENNReal
noncomputable section

namespace OneWave.Many
open Wave ChamberCost

/-- The paths may also form closed barriers. Their narrow interiors can
be left out of the old fluid used to prepare the cores. This definition
is purely geometric and refers to no chamber or unknown candidate. -/
def guarded (paths : Finset (ℂ × ℂ)) (a : ℂ) (k : ℝ) : Set ℂ :=
  {x | ∃ (W : Set ℂ) (z : ℂ) (r : ℝ), IsOpen W ∧ x ∈ W ∧
    0 < r ∧ k * r < Real.pi / 2 ∧ W ⊆ closedBall z r ∧
    ∀ G : Set ℂ, a ∈ G → (∀ e ∈ paths, segment ℝ e.1 e.2 ⊆ G) →
      frontier W ⊆ connectedComponentIn G a}

theorem avoid_guarded {p : Wave ℂ} {T : Set ℂ} {u : ℂ → ℂ} {a : ℂ} {P : Finset (ℂ × ℂ)}
    (field : p.ClassicalField (closure T) u) (obs : OpenObstacle T)
    (anchor : a ∈ exteriorNonzero T u)
    (far : ¬ Bornology.IsBounded (connectedComponentIn (exteriorNonzero T u) a))
    (seg : ∀ e ∈ P, segment ℝ e.1 e.2 ⊆ exteriorNonzero T u) :
    ∀ H ∈ boundedChambers (closure T) u, ∀ x ∈ H, x ∉ guarded P a p.k := by
  rintro H hH x hx ⟨W,z,r,op,hw,hr,hk,sub,hf⟩
  have miss := boundedChamber_outside hH far
  obtain ⟨_,_,eq⟩ := hH.1
  have pre : IsPreconnected H := eq ▸ isPreconnected_connectedComponentIn
  have enter : H ⊆ W := FiniteList.no_cross pre op ⟨x,hx,hw⟩
    (fun y hy h => (miss h).2 (hf _ anchor seg hy))
  have trapped := enter.trans sub
  have impossible := field.boundedChamber_avoid_disk obs hH hr hk isClosed_empty
    (by simp) (trapped.trans subset_union_right)
  exact impossible hx

/-- The geometric and physical inputs at a positive parameter. The omitted
reporting disk has radius ρ. This need not be the physical disk radius. -/
structure DiskStage (Ω K : Set ℂ) (paths : Finset (ℂ × ℂ)) (a y : ℂ) (R ρ ε : ℝ)
    (p : Wave ℂ) (T : Set ℂ) (v : ℂ → ℂ) : Prop where
  obstacle : OpenObstacle T
  field : p.ClassicalField (closure T) v
  reserve : K ⊆ (closure T)ᶜ
  growth : volume (((closure T)ᶜ \ guarded paths a p.k) \ Ω) < ENNReal.ofReal ε
  anchor : a ∈ (closedBall (0:ℂ) R ∪ closedBall y ρ)ᶜ
  exterior : (closedBall (0:ℂ) R ∪ closedBall y ρ)ᶜ ⊆ exteriorNonzero T v
  narrow : p.k * ρ < Real.pi / 2
  budget : ε ≤ rayleighVolume (volume : Measure ℂ) p.k

/-- Uniform convergence of the first difference quotients on a compact set
implies uniform convergence of the fields themselves there. -/
theorem fields_of_first {u V : ℂ → ℂ} {v : ℝ → ℂ → ℂ} {K : Set ℂ}
    (hK : IsCompact K) (hV : ContinuousOn V K)
    (hfirst : TendstoUniformlyOn (fun s x => s⁻¹ • (v s x - u x)) V (𝓝[>] 0) K) :
    TendstoUniformlyOn v u (𝓝[>] 0) K := by
  obtain ⟨C, bound⟩ := hK.exists_bound_of_continuousOn hV
  refine Metric.tendstoUniformlyOn_iff.mpr fun ε hε => ?_
  have pos : 0 < |C| + 1 := by positivity
  have small : ∀ᶠ s in 𝓝[>] (0:ℝ), s < ε / (|C| + 1) :=
    (eventually_lt_nhds (div_pos hε pos)).filter_mono nhdsWithin_le_nhds
  filter_upwards [self_mem_nhdsWithin, small, Metric.tendstoUniformlyOn_iff.mp hfirst 1 one_pos]
    with s hs hsmall hclose x hx
  have hs' : 0 < s := hs
  let Q := s⁻¹ • (v s x - u x)
  have hb : ‖Q‖ ≤ |C| + 1 := by
    have h : dist (V x) Q < 1 := hclose x hx
    rw [dist_comm, dist_eq_norm] at h
    exact (norm_le_norm_sub_add Q (V x)).trans (by linarith [bound x hx, le_abs_self C])
  calc
    dist (u x) (v s x) = ‖s • Q‖ := by rw [dist_comm,dist_eq_norm]; simp [Q, hs'.ne']
    _ = s * ‖Q‖ := by rw [norm_smul, Real.norm_eq_abs, abs_of_pos hs']
    _ ≤ s * (|C| + 1) := mul_le_mul_of_nonneg_left hb hs'.le
    _ < ε := (lt_div_iff₀ pos).mp hsmall

variable {Ω O Y : Set ℂ} {u : ℂ → ℂ} {a d : ℂ} {R ε : ℝ}

/-- The old field and a family of stages indexed by a center and a small
positive parameter. No uniformity of the threshold in the center is required. -/
structure DiskFamily (A : AccessPlan Ω O u a R ε) (Y : Set ℂ)
    (p : ℂ → ℝ → Wave ℂ) (T : ℂ → ℝ → Set ℂ) (v : ℂ → ℝ → ℂ → ℂ)
    (V : ℂ → ℂ → ℂ) : Prop where
  openSources : IsOpen Y
  connectedSources : IsConnected Y
  sources : Y ⊆ O
  disjoint : Disjoint Y A.K
  continuous : ∀ y ∈ Y, ContinuousOn (V y) A.K
  first : ∀ y ∈ Y, TendstoUniformlyOn
    (fun s x ↦ s⁻¹ • (v y s x - u x)) (V y) (𝓝[>] 0) A.K
  response : ∀ e ∈ A.paths, ∀ x ∈ segment ℝ e.1 e.2, u x = 0 → DiskResponseAt O u V x
  stages : ∀ y ∈ Y, ∃ ρ > 0, R + ρ < dist (0:ℂ) y ∧
    ∀ᶠ s in 𝓝[>] 0, DiskStage Ω A.K A.paths a y R ρ ε (p y s) (T y s) (v y s)

variable {p : ℂ → ℝ → Wave ℂ} {T : ℂ → ℝ → Set ℂ}
    {v : ℂ → ℝ → ℂ → ℂ} {V : ℂ → ℂ → ℂ} {A : AccessPlan Ω O u a R ε}

/-- A single generic center suffices for every path. This conclusion
concerns all matching obstacles in the full open class. -/
theorem DiskFamily.open_dense_greatest (fam : DiskFamily A Y p T v V)
    (hu : AnalyticOnNhd ℝ u Ω) (inc : O ⊆ Ω) (op : IsOpen O) (conn : IsPreconnected O)
    (punct : ∀ z ∈ O, IsPreconnected (O \ {z}))
    (ray : ∀ᶠ t : ℝ in atTop, t • d ∈ O)
    (far : Tendsto (fun t : ℝ ↦ u (t • d) - Complex.exp (t * Complex.I)) atTop (𝓝 0))
    (hR : 0 < R) (he : 0 < ε) :
    ∃ G : Set Y, IsOpen G ∧ Dense G ∧ G.Nonempty ∧
      ∀ y ∈ G, ∀ᶠ s in 𝓝[>] 0,
        boundedChambers (closure (T y s)) (v y s) = ∅ ∧ IsGreatest (p y s).openList (T y s) := by
  obtain ⟨G, ho, hd, hn, clear⟩ := open_dense_clear_paths hu inc op conn punct
    fam.openSources fam.connectedSources fam.sources A.ends
    (fun e h => (A.segments e h).trans A.inside) A.zeros
    (fun e h => fam.disjoint.mono_right (A.segments e h))
    (fun y hy e h => (fam.continuous y hy).mono (A.segments e h))
    (fun y hy e h => (fam.first y hy).mono (A.segments e h)) fam.response ray far
  refine ⟨G, ho, hd, hn, fun y hy => ?_⟩
  obtain ⟨ρ, hr, apart, stages⟩ := fam.stages y y.property
  obtain ⟨pre, unbounded, _⟩ := far_region_two_disks hR hr apart
  have tend := fields_of_first A.compact (fam.continuous y y.property) (fam.first y y.property)
  have cores := eventually_compact_access_cores (Ω := A.K) (Ω' := fun s => (closure (T y s))ᶜ)
    (hu.continuousOn.mono A.inside) (fun _ h _ => tend.mono h)
    (fun _ h _ => stages.mono fun _ H => h.trans H.reserve) A.cores
    (fun C h => (A.core C h).2.1) (fun C h => (A.core C h).2.2)
  filter_upwards [stages,clear y hy,cores] with s stage edges inside
  have seg : ∀ e ∈ A.paths, segment ℝ e.1 e.2 ⊆ exteriorNonzero (T y s) (v y s) :=
    fun e he x hx => ⟨stage.reserve (A.segments e he hx),edges e he x hx⟩
  have ub : ¬ Bornology.IsBounded (connectedComponentIn (exteriorNonzero (T y s) (v y s)) a) :=
    fun h => unbounded (h.subset (pre.subset_connectedComponentIn stage.anchor stage.exterior))
  have avoid := avoid_guarded stage.field stage.obstacle (stage.exterior stage.anchor) ub seg
  exact stage.field.no_boundedChambers_and_greatest_of_perturbed_access stage.obstacle he
    A.cores (fun C h => (A.core C h).1) inside stage.anchor pre stage.exterior unbounded
    (A.joins _ (stage.exterior stage.anchor) seg) A.small avoid stage.growth
    stage.budget hr stage.narrow apart (Subset.refl _)

/-- If the local binary choices also persist for the recomputed family,
the full list consists of exactly those choices for each sufficiently
small positive parameter at each of these centers. -/
theorem DiskFamily.open_dense_exact (fam : DiskFamily A Y p T v V)
    (hu : AnalyticOnNhd ℝ u Ω) (inc : O ⊆ Ω) (op : IsOpen O) (conn : IsPreconnected O)
    (punct : ∀ z ∈ O, IsPreconnected (O \ {z}))
    (ray : ∀ᶠ t : ℝ in atTop, t • d ∈ O)
    (far : Tendsto (fun t : ℝ ↦ u (t • d) - Complex.exp (t * Complex.I)) atTop (𝓝 0))
    (hR : 0 < R) (he : 0 < ε) {q : ℕ}
    (U : ℂ → ℝ → (Set (Fin q) ↪o Set ℂ))
    (below : ∀ y ∈ Y, ∀ᶠ s in 𝓝[>] 0, U y s univ = T y s ∧
      (∀ t, U y s t ∈ (p y s).openList) ∧ Exhausted (p y s) (U y s) (v y s)) :
    ∃ G : Set Y, IsOpen G ∧ Dense G ∧ G.Nonempty ∧
      ∀ y ∈ G, ∀ᶠ s in 𝓝[>] 0, boundedChambers (closure (T y s)) (v y s) = ∅ ∧
        (p y s).openList = range (U y s) ∧ (p y s).openList.ncard = 2^q := by
  obtain ⟨G, ho, hd, hn, greatest⟩ := fam.open_dense_greatest hu inc op conn punct ray far hR he
  refine ⟨G, ho, hd, hn, fun y hy => ?_⟩
  filter_upwards [greatest y hy, below y y.property] with s H h
  have eq : (p y s).openList = range (U y s) := by
    refine Subset.antisymm (fun D hD => h.2.2.1 D hD ?_) (range_subset_iff.mpr h.2.1)
    rw [h.1]
    exact H.2.2 hD
  refine ⟨H.1,eq,?_⟩
  rw [eq, ← image_univ, ncard_image_of_injective _ (U y s).injective,
    ← powerset_univ, ncard_powerset, ncard_univ, Nat.card_fin]

end OneWave.Many
