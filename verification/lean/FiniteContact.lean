import Mathlib.Analysis.Analytic.Uniqueness
import Mathlib.Analysis.Calculus.LocalExtr.Rolle
import Mathlib.Analysis.Normed.Module.Convex
import Mathlib.Topology.MetricSpace.HausdorffDistance

/-!
# Continuation of a shared graph patch

The two real fields may have different orders of vanishing. The leading
vertical derivative of each field restricts to a nonzero analytic function of
the horizontal direction and the extra harmonic-lift coordinate. Both traces
are nonzero in some direction entering an exterior tangent ball. Rolle's
theorem forces a derivative zero in the lower fluid whenever the walls split.
-/

namespace FiniteContact

open Set Metric Filter
open scoped Topology

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- The lift is evaluated at a horizontal point, a lift coordinate, and a
vertical height. The limit is the secant form of the boundary gradient
expansion, restricted to heights lying between the two graph walls. -/
structure SecantExpansion (Ω : Set E) (f g : E → ℝ) (W : E → ℝ → ℝ → ℝ) (p : E) where
  order : ℕ
  trace : E × ℝ → ℝ
  analytic : AnalyticOnNhd ℝ trace univ
  nonzero : trace ≠ 0
  approximation : ∀ w : E × ℝ, ∀ ε > 0, ∃ δ > 0, ∀ h : ℝ, 0 < h → h < δ →
    ∀ w' : E × ℝ, dist w' w < δ →
      ∀ t ∈ Ioo (f (p + h • w'.1)) (g (p + h • w'.1)), p + h • w'.1 ∈ Ω →
        |deriv (W (p + h • w'.1) (h * w'.2)) t / h ^ order - trace w| < ε

/-- Boundary data on each vertical segment in the lower field's own fluid. -/
def VerticalBoundaryData (Ω : Set E) (f g : E → ℝ) (W : E → ℝ → ℝ → ℝ) : Prop :=
  ∀ y ∈ Ω, f y < g y → ∀ s, ContinuousOn (W y s) (Icc (f y) (g y)) ∧
    W y s (f y) = W y s (g y)

omit [NormedAddCommGroup E] [NormedSpace ℝ E] in
/-- Continuity of each real lift up to its own wall, its zero wall trace,
and equality in the common fluid give the boundary data for Rolle. -/
theorem verticalBoundaryData_of_common_fluid {Ω : Set E} {f g : E → ℝ}
    {W V : E → ℝ → ℝ → ℝ}
    (hW : ∀ y ∈ Ω, ∀ s, ContinuousOn (W y s) (Ici (f y)) ∧ W y s (f y) = 0)
    (hV : ∀ y ∈ Ω, ∀ s, ContinuousOn (V y s) (Ici (g y)) ∧ V y s (g y) = 0)
    (hcommon : ∀ y ∈ Ω, ∀ s t, f y < t → g y < t → W y s t = V y s t) :
    VerticalBoundaryData Ω f g W := by
  intro y hy hfg s
  obtain ⟨hcW, hzW⟩ := hW y hy s
  obtain ⟨hcV, hzV⟩ := hV y hy s
  refine ⟨hcW.mono (fun _ ht ↦ ht.1), ?_⟩
  have hWlim := (hcW (g y) hfg.le).mono (show Ioi (g y) ⊆ Ici (f y) from fun _ h ↦ hfg.le.trans h.le)
  have hVlim := (hcV (g y) (Set.mem_Ici.mpr le_rfl)).mono Ioi_subset_Ici_self
  have he : W y s (g y) = V y s (g y) := tendsto_nhds_unique_of_eventuallyEq hWlim hVlim (by
    filter_upwards [self_mem_nhdsWithin] with t ht
    exact hcommon y hy s t (hfg.trans ht) ht)
  rw [hzW, he, hzV]

/-- A homogeneous model with a little-o remainder converges after rescaling,
uniformly for directions in a sufficiently small ball about any fixed one. -/
private theorem scaled_model {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
    (A P : X → ℝ) (D : Set X) (k : ℕ) (hc : Continuous P)
    (hP : ∀ h : ℝ, 0 < h → ∀ x, P (h • x) = h ^ k * P x)
    (hR : ∀ ε > 0, ∀ᶠ x in 𝓝 (0 : X), x ∈ D → |A x - P x| ≤ ε * ‖x‖ ^ k)
    (v : X) (ε : ℝ) (hε : 0 < ε) :
    ∃ δ > 0, ∀ h : ℝ, 0 < h → h < δ → ∀ v', dist v' v < δ → h • v' ∈ D →
      |A (h • v') / h ^ k - P v| < ε := by
  let M := ‖v‖ + 1
  have hM : 0 < M := by dsimp [M]; positivity
  have hMk := pow_pos hM k
  let c := (ε / 2) / M ^ k
  have hc' : 0 < c := by dsimp [c]; positivity
  obtain ⟨η, hη, hr⟩ := Metric.eventually_nhds_iff.mp (hR c hc')
  obtain ⟨η', hη', hcont⟩ := Metric.continuousAt_iff.mp (hc.continuousAt (x := v)) (ε / 2) (by positivity)
  refine ⟨min 1 (min (η / M) η'), lt_min zero_lt_one (lt_min (div_pos hη hM) hη'), ?_⟩
  intro h hh hh' v' hv hD
  have hv1 := (lt_min_iff.mp hv).1
  have hvM : ‖v'‖ ≤ M := by
    have h := norm_sub_norm_le v' v
    rw [← dist_eq_norm] at h
    dsimp [M]
    linarith
  have hsmall : h * M < η := (lt_div_iff₀ hM).mp (lt_min_iff.mp (lt_min_iff.mp hh').2).1
  have ha := hr (show dist (h • v') 0 < η by
    rw [dist_zero_right, norm_smul, Real.norm_of_nonneg hh.le]
    exact (mul_le_mul_of_nonneg_left hvM hh.le).trans_lt hsmall) hD
  rw [hP h hh, norm_smul, Real.norm_of_nonneg hh.le, mul_pow] at ha
  have hk := pow_pos hh k
  have hfirst : |A (h • v') / h ^ k - P v'| ≤ ε / 2 := by
    rw [div_sub' hk.ne', abs_div, abs_of_pos hk, div_le_iff₀ hk]
    have hpow : ‖v'‖ ^ k ≤ M ^ k := pow_le_pow_left₀ (norm_nonneg _) hvM _
    have hcm : c * ‖v'‖ ^ k ≤ ε / 2 :=
      (mul_le_mul_of_nonneg_left hpow hc'.le).trans_eq (div_mul_cancel₀ _ hMk.ne')
    calc
      |A (h • v') - h ^ k * P v'| ≤ c * (h ^ k * ‖v'‖ ^ k) := ha
      _ = (c * ‖v'‖ ^ k) * h ^ k := by ring
      _ ≤ (ε / 2) * h ^ k := mul_le_mul_of_nonneg_right hcm hk.le
  have hsecond := hcont (lt_min_iff.mp (lt_min_iff.mp hv).2).2
  rw [Real.dist_eq] at hsecond
  calc
    |A (h • v') / h ^ k - P v| ≤ |A (h • v') / h ^ k - P v'| + |P v' - P v| := abs_sub_le _ _ _
    _ < ε := by linarith

/-- First derivatives give uniform control of the rescaled graph height in a
small cone about a fixed horizontal direction. -/
private theorem scaled_height {f : E → ℝ} {p : E} {T : E →L[ℝ] ℝ} (hf : HasFDerivAt f T p)
    (v : E) {ε : ℝ} (hε : 0 < ε) :
    ∃ δ > 0, ∀ h : ℝ, 0 < h → h < δ → ∀ v', dist v' v < δ →
      |(f (p + h • v') - f p) / h - T v| < ε := by
  have hR := (hasFDerivAt_iff_isLittleO_nhds_zero.mp hf)
  obtain ⟨δ, hδ, hlim⟩ := scaled_model (fun x ↦ f (p + x) - f p) T univ 1 T.continuous
    (fun h _ x ↦ by simp) (fun c hc ↦ by
      filter_upwards [hR.bound hc] with x hx
      simpa [Real.norm_eq_abs] using hx) v ε hε
  exact ⟨δ, hδ, fun h hh hh' v' hv ↦ by simpa using hlim h hh hh' v' hv trivial⟩

/-- The little-o gradient estimate in the lower fluid and the common first
derivative of the graph heights give the secant expansion used in the
continuation argument. Here `P` denotes the vertical derivative of the
leading homogeneous polynomial in horizontal, lift, and vertical coordinates.
Its degree is the order of the field minus one. -/
noncomputable def SecantExpansion.of_gradient_expansion {Ω : Set E} {f g : E → ℝ}
    {W : E → ℝ → ℝ → ℝ} {p : E} {T : E →L[ℝ] ℝ} (hf : HasFDerivAt f T p)
    (hg : HasFDerivAt g T p) (he : f p = g p) (k : ℕ)
    (P : (E × ℝ) × ℝ → ℝ) (hc : Continuous P)
    (hh : ∀ h : ℝ, 0 < h → ∀ x, P (h • x) = h ^ k * P x)
    (ha : AnalyticOnNhd ℝ (fun w : E × ℝ ↦ P (w, T w.1)) univ)
    (hn : (fun w : E × ℝ ↦ P (w, T w.1)) ≠ 0)
    (hR : ∀ ε > 0, ∀ᶠ x : (E × ℝ) × ℝ in 𝓝 0, p + x.1.1 ∈ Ω → f (p + x.1.1) < f p + x.2 →
      |deriv (W (p + x.1.1) x.1.2) (f p + x.2) - P x| ≤ ε * ‖x‖ ^ k) :
    SecantExpansion Ω f g W p where
  order := k
  trace w := P (w, T w.1)
  analytic := ha
  nonzero := hn
  approximation := by
    intro w ε hε
    let A := fun x : (E × ℝ) × ℝ ↦ deriv (W (p + x.1.1) x.1.2) (f p + x.2)
    let D := {x : (E × ℝ) × ℝ | p + x.1.1 ∈ Ω ∧ f (p + x.1.1) < f p + x.2}
    obtain ⟨η, hη, hlim⟩ := scaled_model A P D k hc hh (fun c hc' ↦ by
      filter_upwards [hR c hc'] with x hx
      exact fun h ↦ hx h.1 h.2) (w, T w.1) ε hε
    obtain ⟨δ₁, hd₁, hj₁⟩ := scaled_height hf w.1 hη
    obtain ⟨δ₂, hd₂, hj₂⟩ := scaled_height hg w.1 hη
    refine ⟨min η (min δ₁ δ₂), lt_min hη (lt_min hd₁ hd₂), ?_⟩
    intro h hh₀ hhδ w' hwδ t ht hΩ
    obtain ⟨hhη, hhδ₁, hhδ₂⟩ := (and_congr_right fun _ ↦ lt_min_iff).mp (lt_min_iff.mp hhδ)
    obtain ⟨hwη, hwδ₁, hwδ₂⟩ := (and_congr_right fun _ ↦ lt_min_iff).mp (lt_min_iff.mp hwδ)
    have hf' := hj₁ h hh₀ hhδ₁ w'.1 ((le_max_left _ _).trans_lt hwδ₁)
    have hg' := hj₂ h hh₀ hhδ₂ w'.1 ((le_max_left _ _).trans_lt hwδ₂)
    let u := (t - f p) / h
    have hu : f p + h * u = t := by dsimp [u]; field_simp; ring
    have huη : |u - T w.1| < η := by
      rw [abs_lt] at hf' hg' ⊢
      rw [← he] at hg'
      have hlow := div_lt_div_of_pos_right (sub_lt_sub_right ht.1 (f p)) hh₀
      have hhigh := div_lt_div_of_pos_right (sub_lt_sub_right ht.2 (f p)) hh₀
      dsimp [u]
      exact ⟨by linarith, by linarith⟩
    have hdist : dist (w', u) (w, T w.1) < η :=
      max_lt hwη (show dist u (T w.1) < η from huη)
    have hD : h • (w', u) ∈ D := by
      change p + h • w'.1 ∈ Ω ∧ f (p + h • w'.1) < f p + h * u
      rw [hu]
      exact ⟨hΩ, ht.1⟩
    have hest := hlim h hh₀ hhη (w', u) hdist hD
    change |deriv (W (p + h • w'.1) (h * w'.2)) (f p + h * u) / h ^ k - P (w, T w.1)| < ε at hest
    rwa [hu] at hest

private theorem dense_nonzero {F : E → ℝ} (ha : AnalyticOnNhd ℝ F univ) (hn : F ≠ 0) :
    Dense {v | F v ≠ 0} := by
  apply dense_iff_inter_open.mpr
  rintro U hU ⟨u, hu⟩
  by_contra he
  apply hn
  apply ha.eq_of_eventuallyEq (analyticOnNhd_const (v := (0 : ℝ))) (z₀ := u)
  filter_upwards [hU.mem_nhds hu] with v hv
  by_contra h
  exact he ⟨v, hv, h⟩

private theorem derivative_nonzero_near {Ω : Set E} {f g : E → ℝ} {W : E → ℝ → ℝ → ℝ} {p : E}
    (A : SecantExpansion Ω f g W p) {w : E × ℝ} (hw : A.trace w ≠ 0) :
    ∃ δ > 0, ∀ h : ℝ, 0 < h → h < δ → ∀ w' : E × ℝ, dist w' w < δ →
      ∀ t ∈ Ioo (f (p + h • w'.1)) (g (p + h • w'.1)), p + h • w'.1 ∈ Ω →
        deriv (W (p + h • w'.1) (h * w'.2)) t ≠ 0 := by
  obtain ⟨δ, hδ, hA⟩ := A.approximation w |A.trace w| (abs_pos.mpr hw)
  refine ⟨δ, hδ, fun h hh hδ' w' hw' t ht hΩ he ↦ ?_⟩
  simpa [he] using hA h hh hδ' w' hw' t ht hΩ

private theorem inward {a p v : E} {r h : ℝ} (hr : 0 < r) (hp : dist p a = r)
    (hv : p + v ∈ ball a r) (hh : h ∈ Ioo (0 : ℝ) 1) : p + h • v ∈ ball a r := by
  have hpc : p ∈ closure (ball a r) := by simp [closure_ball a hr.ne', mem_closedBall, hp]
  have hvc : p + v ∈ interior (ball a r) := by rwa [isOpen_ball.interior_eq]
  have hs := (convex_ball a r).openSegment_closure_interior_subset_interior hpc hvc
  rw [isOpen_ball.interior_eq, openSegment_eq_image_lineMap] at hs
  apply hs
  exact ⟨h, hh, by simp [AffineMap.lineMap_apply_module', add_comm]⟩

/-- A ball tangent to the closed patch always contains an open set of graph
agreement. Its proof uses both vertical derivatives only on their own sides. -/
private theorem tangent_ball {Ω : Set E} {f g : E → ℝ} {W₁ W₂ : E → ℝ → ℝ → ℝ}
    {a p : E} {r : ℝ} (hr : 0 < r) (hp : dist p a = r) (hB : ball a r ⊆ Ω)
    (b₁ : VerticalBoundaryData Ω f g W₁) (b₂ : VerticalBoundaryData Ω g f W₂)
    (A₁ : SecantExpansion Ω f g W₁ p) (A₂ : SecantExpansion Ω g f W₂ p) :
    (ball a r ∩ interior {y | f y = g y}).Nonempty := by
  let V : Set (E × ℝ) := {w | p + w.1 ∈ ball a r}
  have hV : IsOpen V := isOpen_ball.preimage (continuous_const.add continuous_fst)
  have hnV : V.Nonempty := ⟨(a - p, 0), by simp [V, hr]⟩
  have ho₁ : IsOpen {w | A₁.trace w ≠ 0} := isOpen_ne_fun
    (continuousOn_univ.mp A₁.analytic.continuousOn) continuous_const
  obtain ⟨w, hw, hw₁, hw₂⟩ := ((dense_nonzero A₁.analytic A₁.nonzero).inter_of_isOpen_left
    (dense_nonzero A₂.analytic A₂.nonzero) ho₁).inter_open_nonempty V hV hnV
  obtain ⟨δ₁, hd₁, h₁⟩ := derivative_nonzero_near A₁ hw₁
  obtain ⟨δ₂, hd₂, h₂⟩ := derivative_nonzero_near A₂ hw₂
  let δ := min δ₁ δ₂
  have hd : 0 < δ := lt_min hd₁ hd₂
  obtain ⟨h, hh, hsmall⟩ := exists_between (lt_min hd zero_lt_one)
  obtain ⟨hhδ, hh1⟩ := lt_min_iff.mp hsmall
  let L : E × ℝ → E := fun z ↦ p + h • z.1
  have hL : IsOpenMap L :=
    (Homeomorph.addLeft p).isOpenMap.comp ((isOpenMap_smul₀ hh.ne').comp isOpenMap_fst)
  let G := V ∩ ball w δ
  have hG : IsOpen G := hV.inter isOpen_ball
  have hwG : w ∈ G := ⟨hw, mem_ball_self hd⟩
  have hInside {z : E × ℝ} (hz : z ∈ G) : L z ∈ ball a r :=
    inward hr hp hz.1 ⟨hh, hh1⟩
  refine ⟨L w, hInside hwG, (hL G hG).subset_interior_iff.mpr ?_ ⟨w, hwG, rfl⟩⟩
  rintro _ ⟨z, hz, rfl⟩
  have hzΩ := hB (hInside hz)
  have hzδ : dist z w < δ := hz.2
  rcases lt_trichotomy (f (L z)) (g (L z)) with hfg | heq | hgf
  · obtain ⟨hcont, hend⟩ := b₁ _ hzΩ hfg (h * z.2)
    obtain ⟨t, ht, he⟩ := exists_deriv_eq_zero hfg hcont hend
    exact False.elim (h₁ h hh (hhδ.trans_le (min_le_left ..)) z
      (hzδ.trans_le (min_le_left ..)) t ht hzΩ he)
  · exact heq
  · obtain ⟨hcont, hend⟩ := b₂ _ hzΩ hgf (h * z.2)
    obtain ⟨t, ht, he⟩ := exists_deriv_eq_zero hgf hcont hend
    exact False.elim (h₂ h hh (hhδ.trans_le (min_le_right ..)) z
      (hzδ.trans_le (min_le_right ..)) t ht hzΩ he)

/-- A shared graph patch continues across each of its limit points in the
open chart. The leading normal traces and their orders are independent for
the two fields. -/
theorem shared_graph_continues [ProperSpace E] {Ω : Set E} (hΩ : IsOpen Ω)
    {f g : E → ℝ} (hf : ContinuousOn f Ω) (hg : ContinuousOn g Ω)
    {W₁ W₂ : E → ℝ → ℝ → ℝ}
    (b₁ : VerticalBoundaryData Ω f g W₁) (b₂ : VerticalBoundaryData Ω g f W₂)
    (h₁ : ∀ p ∈ Ω ∩ closure (interior {y | f y = g y}), Nonempty (SecantExpansion Ω f g W₁ p))
    (h₂ : ∀ p ∈ Ω ∩ closure (interior {y | f y = g y}), Nonempty (SecantExpansion Ω g f W₂ p)) :
    Ω ∩ closure (interior {y | f y = g y}) ⊆ interior {y | f y = g y} := by
  let S : Set E := {y | f y = g y}
  let Z := closure (interior S)
  have hZ : IsClosed Z := isClosed_closure
  have hZeq {z : E} (hz : z ∈ Z) (hzo : z ∈ Ω) : z ∈ S := by
    haveI : (𝓝[interior S] z).NeBot := mem_closure_iff_clusterPt.mp hz
    have hfz : Tendsto f (𝓝[interior S] z) (𝓝 (f z)) :=
      (hf.continuousAt (hΩ.mem_nhds hzo)).continuousWithinAt
    have hgz : Tendsto g (𝓝[interior S] z) (𝓝 (g z)) :=
      (hg.continuousAt (hΩ.mem_nhds hzo)).continuousWithinAt
    apply tendsto_nhds_unique_of_eventuallyEq hfz hgz
    filter_upwards [self_mem_nhdsWithin] with y hy
    exact (interior_subset hy : y ∈ S)
  rintro q ⟨hqΩ, hqZ⟩
  change q ∈ Z at hqZ
  change q ∈ interior S
  by_contra hq
  obtain ⟨R, hR, hRq⟩ := Metric.isOpen_iff.mp hΩ q hqΩ
  have hR₃ : 0 < R / 3 := by positivity
  have hn : ¬ ball q (R / 3) ⊆ S := fun hs ↦
    hq ((isOpen_ball.subset_interior_iff.mpr hs) (mem_ball_self hR₃))
  obtain ⟨a, haq, ha⟩ := Set.not_subset.mp hn
  have haq' : dist a q < R / 3 := haq
  have haΩ := hRq (show a ∈ ball q R by exact haq'.trans_le (by linarith))
  have haZ : a ∉ Z := fun hz ↦ ha (hZeq hz haΩ)
  let r := infDist a Z
  have hr : 0 < r := (hZ.notMem_iff_infDist_pos ⟨q, hqZ⟩).mp haZ
  have hrq : r ≤ dist a q := infDist_le_dist_of_mem hqZ
  obtain ⟨p, hpZ, hpr⟩ := hZ.exists_infDist_eq_dist ⟨q, hqZ⟩ a
  have hp : dist p a = r := (dist_comm p a).trans hpr.symm
  have hcΩ : closedBall a r ⊆ Ω := by
    intro y hy
    apply hRq
    have hya : dist y a ≤ r := hy
    have := dist_triangle y a q
    change dist y q < R
    linarith
  have hpΩ := hcΩ (show p ∈ closedBall a r from hp.le)
  obtain ⟨A₁⟩ := h₁ p ⟨hpΩ, hpZ⟩
  obtain ⟨A₂⟩ := h₂ p ⟨hpΩ, hpZ⟩
  obtain ⟨y, hy, hyS⟩ := tangent_ball hr hp (ball_subset_closedBall.trans hcΩ) b₁ b₂ A₁ A₂
  have hyZ : y ∈ Z := subset_closure hyS
  exact (show dist y a < r from hy).not_ge ((dist_comm y a).symm ▸ infDist_le_dist_of_mem hyZ)

end FiniteContact
