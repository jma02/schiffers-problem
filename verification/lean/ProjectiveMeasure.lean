import Mathlib.MeasureTheory.Measure.Hausdorff

open Set MeasureTheory
open scoped Topology NNReal ENNReal

namespace Schiffer.Projective

/-- Domination of parameter measures under curve-image inclusion, given local Lipschitz
left inverses on the first curve and a Lipschitz bound on the second. -/
theorem parameter_measure_domination {E : Type*} [MetricSpace E] [MeasurableSpace E]
    [BorelSpace E] {K : Set ℝ} (hK : IsCompact K) {f g : ℝ → E}
    (hf : Continuous f) (hg : Continuous g) {C : ℝ≥0} (hgLip : LipschitzOnWith C g K)
    (hcover : f '' K ⊆ g '' K)
    (hinv : ∀ t ∈ K, ∃ V ∈ 𝓝 t, ∃ (h : E → ℝ) (L : ℝ≥0),
      LipschitzOnWith L h (f '' V) ∧ ∀ a ∈ V, h (f a) = a) :
    ∃ c : ℝ≥0, Measure.map f (volume.restrict K) ≤
      (c : ℝ≥0∞) • Measure.map g (volume.restrict K) := by
  classical
  choose V hV h L hLip hleft using fun t : K => hinv t t.property
  obtain ⟨I, hI⟩ := hK.elim_nhds_subcover' (fun t ht => V ⟨t, ht⟩) (fun t ht => hV ⟨t, ht⟩)
  refine ⟨∑ i ∈ I, L i * C, Measure.le_iff.mpr ?_⟩
  intro B hB
  rw [Measure.smul_apply, Measure.map_apply hf.measurable hB, Measure.map_apply hg.measurable hB,
    Measure.restrict_apply (hf.measurable hB), Measure.restrict_apply (hg.measurable hB)]
  let F := f ⁻¹' B ∩ K
  let G := g ⁻¹' B ∩ K
  have hjoint : F ⊆ ⋃ i ∈ I, F ∩ V i := by
    intro a ha
    obtain ⟨i, hi, hai⟩ := mem_iUnion₂.mp (hI ha.2)
    exact mem_iUnion₂.mpr ⟨i, hi, ha, hai⟩
  have hchart (i : K) : volume (F ∩ V i) ≤ (↑(L i * C) : ℝ≥0∞) * volume G := by
    let D := G ∩ g ⁻¹' (f '' V i)
    have hcomp : LipschitzOnWith (L i * C) (h i ∘ g) D :=
      (hLip i).comp (hgLip.mono fun x hx => hx.1.2) (fun x hx => hx.2)
    have hsubset : F ∩ V i ⊆ (h i ∘ g) '' D := by
      intro a ha
      obtain ⟨b, hbK, heq⟩ := hcover ⟨a, ha.1.2, rfl⟩
      refine ⟨b, ⟨⟨?_, hbK⟩, ?_⟩, ?_⟩
      · change g b ∈ B
        rw [heq]
        exact ha.1.1
      · exact ⟨a, ha.2, heq.symm⟩
      · exact (congrArg (h i) heq).trans (hleft i a ha.2)
    calc
      volume (F ∩ V i) ≤ volume ((h i ∘ g) '' D) := measure_mono hsubset
      _ ≤ (↑(L i * C) : ℝ≥0∞) * volume D := by
        simpa only [hausdorffMeasure_real, ENNReal.rpow_one] using
          hcomp.hausdorffMeasure_image_le (d := 1) zero_le_one
      _ ≤ _ := mul_le_mul_left' (measure_mono (show D ⊆ G from inter_subset_left)) _
  calc
    volume F ≤ volume (⋃ i ∈ I, F ∩ V i) := measure_mono hjoint
    _ ≤ ∑ i ∈ I, volume (F ∩ V i) := measure_biUnion_finset_le _ _
    _ ≤ ∑ i ∈ I, (↑(L i * C) : ℝ≥0∞) * volume G := Finset.sum_le_sum fun i _ => hchart i
    _ = _ := by simp only [ENNReal.coe_finset_sum, smul_eq_mul, Finset.sum_mul, G]

end Schiffer.Projective
