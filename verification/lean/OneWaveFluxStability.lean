import OneWaveFluxRadial

/-! # Stability of the scalar volume factor under moving walls -/

noncomputable section
open Set Filter Metric MeasureTheory Complex
open scoped Topology ComplexConjugate
namespace OneWave.Flux

/-- The two graph heights are evaluated along the angular ray through z. -/
def graphAnnulus (lo hi : ℂ → ℝ) := {z : ℂ | lo z < ‖z‖ ∧ ‖z‖ < hi z}

def band (a b : ℝ) := closedBall (0:ℂ) (b+1) ∩ {z : ℂ | a/2 ≤ ‖z‖}

theorem compact_band (a b : ℝ) : IsCompact (band a b) :=
  (isCompact_closedBall _ _).inter_right (isClosed_le continuous_const continuous_norm)

variable {ι : Type*} {L : Filter ι} [L.IsCountablyGenerated] {a b : ℝ} {lo hi : ι → ℂ → ℝ}

omit [L.IsCountablyGenerated] in
private theorem ae_graph_membership (μ : Measure ℂ) [μ.IsAddHaarMeasure]
    (hl : ∀ z, Tendsto (fun i => lo i z) L (𝓝 a)) (hh : ∀ z, Tendsto (fun i => hi i z) L (𝓝 b)) :
    ∀ᵐ z ∂μ, ∀ᶠ i in L, (z ∈ graphAnnulus (lo i) (hi i) ↔ z ∈ annulus a b) := by
  have hzero (r : ℝ) : ∀ᵐ z ∂μ, ‖z‖ ≠ r := by
    simpa only [ae_iff,not_not, ← mem_sphere_zero_iff_norm] using μ.addHaar_sphere 0 r
  filter_upwards [hzero a,hzero b] with z hza hzb
  rcases lt_or_gt_of_ne hza with hz | hz
  · filter_upwards [(hl z).eventually_const_lt hz] with i h
    change lo i z < ‖z‖ ∧ ‖z‖ < hi i z ↔ a < ‖z‖ ∧ ‖z‖ < b
    simp [not_lt.mpr h.le,not_lt.mpr hz.le]
  rcases lt_or_gt_of_ne hzb with hy | hy
  · filter_upwards [(hl z).eventually_lt_const hz,(hh z).eventually_const_lt hy] with i h h'
    exact iff_of_true ⟨h,h'⟩ ⟨hz,hy⟩
  · filter_upwards [(hh z).eventually_lt_const hy] with i h
    change lo i z < ‖z‖ ∧ ‖z‖ < hi i z ↔ a < ‖z‖ ∧ ‖z‖ < b
    simp [not_lt.mpr h.le,not_lt.mpr hy.le]

/-- Continuity of the volume factor for moving regions supported in one
compact band whose indicators stabilize almost everywhere. -/
theorem moving_integral_tendsto (μ : Measure ℂ) [μ.IsAddHaarMeasure] (ha : 0 < a)
    {Ω : ι → Set ℂ} (hme : ∀ i, MeasurableSet (Ω i)) (hdom : ∀ᶠ i in L, Ω i ⊆ band a b)
    (hmem₀ : ∀ᵐ z ∂μ, ∀ᶠ i in L, (z ∈ Ω i ↔ z ∈ annulus a b))
    {u : ι → ℂ → ℂ} {u₀ G : ℂ → ℂ} (hu : TendstoUniformlyOn u u₀ L (band a b))
    (hr : ∀ i, ContinuousOn (u i) (band a b)) (h₀ : ContinuousOn u₀ (band a b))
    (hG : ContinuousOn G (band a b)) :
    Tendsto (fun i => ∫ z in Ω i, (conj (u i z)*G z).re ∂μ) L
      (𝓝 (∫ z in annulus a b, (conj (u₀ z)*G z).re ∂μ)) := by
  classical
  let K := band a b
  let F := fun i z => (conj (u i z)*G z).re
  let F₀ := fun z => (conj (u₀ z)*G z).re
  have hK := compact_band a b
  have hz₀ : annulus a b ⊆ K := fun z hz => ⟨mem_closedBall_zero_iff.mpr (by linarith [hz.2]),
    (half_le_self ha.le).trans hz.1.le⟩
  have htest (i : ι) : ContinuousOn (F i) K := continuous_re.comp_continuousOn ((continuous_conj.comp_continuousOn (hr i)).mul hG)
  let ν := μ.restrict K
  have hmem := ae_restrict_of_ae (s := K) hmem₀
  have base : Tendsto (fun i => ∫ z, (Ω i).indicator (F i) z ∂ν) L
      (𝓝 (∫ z, (annulus a b).indicator F₀ z ∂ν)) := by
    obtain ⟨A,hA⟩ := hK.exists_bound_of_continuousOn h₀
    obtain ⟨B,hB⟩ := hK.exists_bound_of_continuousOn hG
    apply tendsto_integral_filter_of_dominated_convergence (fun _ => (|A|+1)*|B|)
    · exact Eventually.of_forall fun i => ((htest i).aestronglyMeasurable hK.measurableSet).indicator (hme i)
    · filter_upwards [(Metric.tendstoUniformlyOn_iff.mp hu) 1 one_pos] with i h
      filter_upwards [ae_restrict_mem (μ := μ) hK.measurableSet] with z hz
      by_cases hzi : z ∈ Ω i
      · rw [indicator_of_mem hzi]
        apply (abs_re_le_norm (conj (u i z)*G z)).trans
        rw [norm_mul, norm_conj]
        gcongr
        · have hdist := h z hz
          have hN := dist_triangle (u i z) (u₀ z) 0
          simp only [dist_zero_right,dist_comm (u i z) (u₀ z)] at hN
          linarith [hA z hz, le_abs_self A]
        · exact (hB z hz).trans (le_abs_self B)
      · simp [indicator_of_notMem hzi, mul_nonneg (show 0 ≤ |A|+1 by positivity) (abs_nonneg B)]
    · exact integrableOn_const hK.measure_lt_top.ne
    · filter_upwards [hmem,ae_restrict_mem (μ := μ) hK.measurableSet] with z hmemz hz
      by_cases hza : z ∈ annulus a b
      · rw [indicator_of_mem hza]
        have hf := continuous_re.continuousAt.tendsto.comp ((continuous_conj.continuousAt.tendsto.comp (hu.tendsto_at hz)).mul_const (G z))
        exact hf.congr' (hmemz.mono (fun i h => (indicator_of_mem (h.mpr hza) _).symm))
      · rw [indicator_of_notMem hza]
        exact tendsto_const_nhds.congr' (hmemz.mono fun i h => (indicator_of_notMem (fun hx => hza (h.mp hx)) _).symm)
  have eq (S : Set ℂ) (hm : MeasurableSet S) (hs : S ⊆ K) (f : ℂ → ℝ) :
      (∫ z, S.indicator f z ∂ν) = ∫ z in S, f z ∂μ := by
    rw [integral_indicator hm,show ν = μ.restrict K from rfl,Measure.restrict_restrict hm,inter_eq_left.mpr hs]
  rw [eq (annulus a b) (measurable_norm measurableSet_Ioo) hz₀] at base
  exact base.congr' (hdom.mono (fun i h => eq _ (hme i) h _))

/-- Uniform convergence on a fixed compact band suffices for the tested
volume factor. The two reference circles have Haar measure zero. -/
theorem graph_integral_tendsto (μ : Measure ℂ) [μ.IsAddHaarMeasure] (ha : 0 < a)
    (hl : TendstoUniformly lo (fun _ => a) L) (hh : TendstoUniformly hi (fun _ => b) L)
    (hme : ∀ i, MeasurableSet (graphAnnulus (lo i) (hi i)))
    {u : ι → ℂ → ℂ} {u₀ G : ℂ → ℂ} (hu : TendstoUniformlyOn u u₀ L (band a b))
    (hr : ∀ i, ContinuousOn (u i) (band a b)) (h₀ : ContinuousOn u₀ (band a b))
    (hG : ContinuousOn G (band a b)) :
    Tendsto (fun i => ∫ z in graphAnnulus (lo i) (hi i), (conj (u i z)*G z).re ∂μ) L
      (𝓝 (∫ z in annulus a b, (conj (u₀ z)*G z).re ∂μ)) := by
  classical
  let K := band a b
  let Ω := fun i => graphAnnulus (lo i) (hi i)
  have hdom : ∀ᶠ i in L, Ω i ⊆ K := by
    filter_upwards [(Metric.tendstoUniformly_iff.mp hl) (a/2) (half_pos ha),
      (Metric.tendstoUniformly_iff.mp hh) 1 one_pos] with i low high z hz
    have hL := abs_lt.mp (show |a-lo i z| < a/2 from low z)
    have hH := abs_lt.mp (show |b-hi i z| < 1 from high z)
    have h1 : lo i z < ‖z‖ := hz.1
    have h2 : ‖z‖ < hi i z := hz.2
    exact ⟨mem_closedBall_zero_iff.mpr (by linarith),by change a/2 ≤ ‖z‖; linarith⟩
  apply moving_integral_tendsto μ ha (Ω := Ω) hme hdom _ hu hr h₀ hG
  exact ae_graph_membership μ (fun z => hl.tendsto_at z) (fun z => hh.tendsto_at z)

/-- The tested volume factor stays nonzero for uniformly nearby fields and
wall radii. The reference amplitude has a simple outer zero. -/
theorem eventually_ne_zero_factor (μ : Measure ℂ) [μ.IsAddHaarMeasure] (ha : 0 < a) (hab : a < b)
    (hl : TendstoUniformly lo (fun _ => a) L) (hh : TendstoUniformly hi (fun _ => b) L)
    (hme : ∀ i, MeasurableSet (graphAnnulus (lo i) (hi i)))
    {A χ : ℝ → ℝ} {k : ℝ} (hA : ∀ r ∈ Icc a b, ContDiffAt ℝ 2 A r)
    (hc : ContDiff ℝ 2 χ) (hode : ∀ r ∈ Ioo a b, radialOp k A r = 0)
    (hAa : A a = 0) (hAb : A b = 0) (hca : χ a = 0) (hcb : χ b = 1) (hsimple : deriv A b ≠ 0)
    {u : ι → ℂ → ℂ} (hu : TendstoUniformlyOn u (radialMode A) L (band a b))
    (hr : ∀ i, ContinuousOn (u i) (band a b)) (h₀ : ContinuousOn (radialMode A) (band a b)) :
    ∀ᶠ i in L, (∫ z in graphAnnulus (lo i) (hi i), (conj (u i z)*
      (InnerProductSpace.laplacian (radialMode χ) z + k^2 • radialMode χ z)).re ∂μ) ≠ 0 := by
  have hreg {r : ℝ} (hr : r ≠ 0) : ContinuousAt (radialOp k χ) r := by
    have dχ : ContDiff ℝ 1 (deriv χ) := (contDiff_succ_iff_deriv.mp hc).2.2
    exact (((dχ.continuous_deriv le_rfl).continuousAt).add
      ((continuousAt_const.div continuousAt_id hr).mul dχ.continuous.continuousAt)).add
      (continuousAt_const.mul hc.continuous.continuousAt)
  have hg : ContinuousOn (fun z => InnerProductSpace.laplacian (radialMode χ) z + k^2 • radialMode χ z) (band a b) := by
    have hpos {z : ℂ} (hz : z ∈ band a b) : 0 < ‖z‖ := (half_pos ha).trans_le hz.2
    apply ContinuousOn.congr _ (fun x hx => radialMode_operator hc k (norm_pos_iff.mp (hpos hx)))
    exact fun x hx => (((hreg (hpos hx).ne').comp continuous_norm.continuousAt).smul continuousAt_id).continuousWithinAt
  have H := graph_integral_tendsto μ ha hl hh hme hu hr h₀ hg
  rw [reference_value μ ha hab hA hc hode hAa hAb hca hcb] at H
  have hv : 0 < μ.real (ball (0:ℂ) 1) := ENNReal.toReal_pos (measure_ball_pos μ _ one_pos).ne' measure_ball_lt_top.ne
  have hbp : 0 < b := ha.trans hab
  exact H.eventually_ne (neg_ne_zero.mpr (mul_ne_zero (by positivity : 2*μ.real (ball (0:ℂ) 1)*b^3 ≠ 0) hsimple))

omit [L.IsCountablyGenerated] in
/-- Once the scalar volume factor is nonzero for the perturbed fields, their
residual wall constant vanishes. -/
theorem eventually_zero_scalar (μ : Measure ℂ) [μ.IsAddHaarMeasure] {Ω : ι → Set ℂ}
    {u : ι → ℂ → ℂ} {χ : ℝ → ℝ} {k : ℝ} {c : ι → ℝ} (hc : ContDiff ℝ 2 χ)
    (hop : ∀ᶠ i in L, IsOpen (Ω i)) (hb : ∀ᶠ i in L, Bornology.IsBounded (Ω i))
    (haway : ∀ᶠ i in L, (0:ℂ) ∉ closure (Ω i))
    (hu : ∀ᶠ i in L, ∀ z ∈ closure (Ω i), ContDiffAt ℝ 2 (u i) z)
    (hpde : ∀ᶠ i in L, ∀ z ∈ Ω i, InnerProductSpace.laplacian (u i) z = -(k^2) • u i z)
    (htrace : ∀ᶠ i in L, ∀ z ∈ frontier (Ω i), u i z = I * (c i:ℂ) * radialMode χ z)
    (hne : ∀ᶠ i in L, (∫ z in Ω i, (conj (u i z)*
      (InnerProductSpace.laplacian (radialMode χ) z + k^2 • radialMode χ z)).re ∂μ) ≠ 0) :
    ∀ᶠ i in L, c i = 0 := by
  filter_upwards [hop,hb,haway,hu,hpde,htrace,hne] with i hO hB haway hU hP hT hN
  have H := volume_identity μ hO hB hU
    (fun z hz => radialMode_regular hc (fun h => haway (h ▸ hz))) hP hT (fun z _ => radial_phase hc k z)
  exact (mul_eq_zero.mp H).resolve_right hN

end OneWave.Flux
