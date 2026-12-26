import Mathlib.Analysis.Analytic.IsolatedZeros
import Mathlib.MeasureTheory.Measure.Lebesgue.Complex
import Mathlib.MeasureTheory.Topology
import Mathlib.Topology.Compactness.Lindelof

/-! # Area of the zero set of a real-analytic planar field

In each open rectangle, a nonzero value gives a horizontal line with almost
every value nonzero. Almost every vertical line therefore also has a nonzero
value, so its zero set has length zero. Fubini gives the area statement.
-/

open Filter MeasureTheory Set Topology

namespace OneWave.Many

private theorem ae_ne_zero_on_interval {f : ℝ → ℂ} {a b x : ℝ}
    (hf : AnalyticOnNhd ℝ f (Ioo a b)) (hx : x ∈ Ioo a b) (hne : f x ≠ 0) :
    ∀ᵐ t : ℝ, t ∈ Ioo a b → f t ≠ 0 := by
  apply (ae_restrict_iff' measurableSet_Ioo).1
  apply ae_restrict_le_codiscreteWithin measurableSet_Ioo
  exact (hf.eqOn_zero_or_eventually_ne_zero_of_preconnected isPreconnected_Ioo).resolve_left
    (fun h => hne (h hx))

private theorem rectangle_zero_volume {f : ℝ × ℝ → ℂ} {a b c d : ℝ}
    (hf : AnalyticOnNhd ℝ f (Ioo a b ×ˢ Ioo c d))
    (hne : ∃ p ∈ Ioo a b ×ˢ Ioo c d, f p ≠ 0) :
    volume {p ∈ Ioo a b ×ˢ Ioo c d | f p = 0} = 0 := by
  obtain ⟨⟨x₀, y₀⟩, ⟨hx₀, hy₀⟩, hxy⟩ := hne
  have hm : MeasurableSet {p ∈ Ioo a b ×ˢ Ioo c d | f p = 0} := by
    obtain ⟨k, hk, he⟩ := continuousOn_iff_isClosed.1 hf.continuousOn {0} isClosed_singleton
    change MeasurableSet ((Ioo a b ×ˢ Ioo c d) ∩ f ⁻¹' {0})
    rw [inter_comm, he]
    exact hk.measurableSet.inter (measurableSet_Ioo.prod measurableSet_Ioo)
  apply compl_mem_ae_iff.1
  apply (Measure.ae_prod_mem_iff_ae_ae_mem hm.compl).2
  have horizontal : AnalyticOnNhd ℝ (fun x => f (x, y₀)) (Ioo a b) :=
    fun x hx => (hf (x, y₀) ⟨hx, hy₀⟩).curry_left
  filter_upwards [ae_ne_zero_on_interval horizontal hx₀ hxy] with x hx
  by_cases hx' : x ∈ Ioo a b
  · have vertical : AnalyticOnNhd ℝ (fun y => f (x, y)) (Ioo c d) :=
      fun y hy => (hf (x, y) ⟨hx', hy⟩).curry_right
    filter_upwards [ae_ne_zero_on_interval vertical hy₀ (hx hx')] with y hy
    exact fun h => hy h.1.2 h.2
  · exact Eventually.of_forall fun y h => hx' h.1.1

private theorem prod_zero_volume {V : Set (ℝ × ℝ)} {f : ℝ × ℝ → ℂ}
    (ho : IsOpen V) (hc : IsPreconnected V) (hf : AnalyticOnNhd ℝ f V)
    (hne : ∃ p ∈ V, f p ≠ 0) : volume {p ∈ V | f p = 0} = 0 := by
  let Z := {p ∈ V | f p = 0}
  change volume Z = 0
  apply compl_mem_ae_iff.1
  apply (HereditarilyLindelof_LindelofSets Z).compl_mem_sets_of_nhdsWithin
  rintro ⟨x, y⟩ ⟨hp, _⟩
  obtain ⟨s, hs, t, ht, hst⟩ := mem_nhds_prod_iff.1 (ho.mem_nhds hp)
  obtain ⟨a, b, hx, hab⟩ := mem_nhds_iff_exists_Ioo_subset.1 hs
  obtain ⟨c, d, hy, hcd⟩ := mem_nhds_iff_exists_Ioo_subset.1 ht
  let R := Ioo a b ×ˢ Ioo c d
  have hRV : R ⊆ V := (Set.prod_mono hab hcd).trans hst
  have hR : R ∈ 𝓝 (x, y) := (isOpen_Ioo.prod isOpen_Ioo).mem_nhds ⟨hx, hy⟩
  have hRne : ∃ p ∈ R, f p ≠ 0 := by
    by_contra! h
    obtain ⟨q, hq, hnq⟩ := hne
    apply hnq
    apply hf.eqOn_zero_of_preconnected_of_eventuallyEq_zero hc hp _ hq
    filter_upwards [hR] with p hpr using h p hpr
  refine ⟨Z ∩ R, inter_mem_nhdsWithin Z hR, compl_mem_ae_iff.2 ?_⟩
  have hsub : Z ∩ R ⊆ {p ∈ R | f p = 0} := fun p hp => ⟨hp.2, hp.1.2⟩
  exact measure_mono_null hsub (rectangle_zero_volume (hf.mono hRV) hRne)

/-- On an open connected planar domain, the zeros of a real-analytic field
with at least one nonzero value have Lebesgue area zero. -/
theorem analytic_zero_volume {Ω : Set ℂ} {u : ℂ → ℂ}
    (ho : IsOpen Ω) (hc : IsPreconnected Ω) (hu : AnalyticOnNhd ℝ u Ω)
    (hne : ∃ z ∈ Ω, u z ≠ 0) : volume {z ∈ Ω | u z = 0} = 0 := by
  let e := Complex.equivRealProdCLM.symm
  have hV : IsOpen (e ⁻¹' Ω) := ho.preimage e.continuous
  have hcV : IsPreconnected (e ⁻¹' Ω) := e.toHomeomorph.isPreconnected_preimage.2 hc
  have hA : AnalyticOnNhd ℝ (u ∘ e) (e ⁻¹' Ω) :=
    fun p hp => (hu _ hp).comp (e.toContinuousLinearMap.analyticAt p)
  obtain ⟨z, hz, hne⟩ := hne
  have hn : ∃ p ∈ e ⁻¹' Ω, (u ∘ e) p ≠ 0 := by
    refine ⟨e.symm z, ?_, ?_⟩
    · simpa using hz
    · simpa using hne
  rw [← (Complex.volume_preserving_equiv_real_prod.symm _).measure_preimage_equiv]
  exact prod_zero_volume hV hcV hA hn

end OneWave.Many
