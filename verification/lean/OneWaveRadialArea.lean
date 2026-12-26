import OneWaveRadialPassage
import Mathlib.MeasureTheory.Measure.Lebesgue.Complex

/-! # Area covered by good radial circles -/

open Set Metric Topology Filter MeasureTheory
open scoped Classical
noncomputable section

namespace OneWave.Many

private theorem small_sublevel_volume {A : Set ℂ} {f : ℂ → ℝ} (compact : IsCompact A)
    (cont : ContinuousOn f A) (nonneg : ∀ x ∈ A, 0 ≤ f x)
    (null : volume {x ∈ A | f x = 0} = 0) {ε : ℝ} (hε : 0 < ε) :
    ∃ δ > 0, volume {x ∈ A | f x ≤ δ} < ENNReal.ofReal ε := by
  let level (n : ℕ) : ℝ := 1 / ((n : ℝ) + 1)
  let B (n : ℕ) := {x ∈ A | f x ≤ level n}
  have closed (n : ℕ) : IsClosed (B n) := compact.isClosed.isClosed_le cont continuousOn_const
  have anti : Antitone B := by
    intro n m hnm x hx
    exact ⟨hx.1,hx.2.trans (one_div_le_one_div_of_le (by positivity) (by gcongr))⟩
  have vanishes : Tendsto level atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  have lim := tendsto_measure_iInter_atTop (μ := volume)
    (fun n ↦ (closed n).measurableSet.nullMeasurableSet) anti
    ⟨0, ne_top_of_le_ne_top compact.measure_lt_top.ne
      (measure_mono (show B 0 ⊆ A from fun _ hx ↦ hx.1))⟩
  have inter : volume (⋂ n, B n) = 0 := by
    apply measure_mono_null _ null
    intro x hx
    have all := mem_iInter.mp hx
    refine ⟨(all 0).1, le_antisymm (le_of_not_gt ?_) (nonneg x (all 0).1)⟩
    intro hpos
    obtain ⟨n,hn⟩ := (vanishes.eventually_lt_const hpos).exists
    exact hn.not_ge (all n).2
  rw [inter] at lim
  obtain ⟨n,hn⟩ := (lim.eventually_lt_const (ENNReal.ofReal_pos.mpr hε)).exists
  exact ⟨level n, by dsimp [level]; positivity, hn⟩

/-- A disk of radius just below `b` and every good circle above `R` cover all
but an arbitrarily small area of the outer disk. Both the radii and the level
bound are chosen before the covering set. -/
theorem analytic_radial_area {h b L ε : ℝ} {Z : ℝ → ℝ}
    (hh : 0 < h) (hb : h < b) (hL : b < L) (hε : 0 < ε)
    (hZ : AnalyticOnNhd ℝ Z (Ioi 0)) (zL : Z L ≠ 0) :
    ∃ r₀ ∈ Ioo h b, ∃ r ∈ Ioo b L, ∃ R ∈ Ioo r L, Z R ≠ 0 ∧
      ∃ δ > 0, ∀ η ∈ Ioc 0 δ, ∀ K : Set ℂ,
        (∀ t ∈ Icc R L, η ≤ |Z t| → sphere (0 : ℂ) t ⊆ K) →
        volume (closedBall (0 : ℂ) L \ (closedBall 0 r₀ ∪ K)) ≤ ENNReal.ofReal ε := by
  let S := {t ∈ Icc h L | Z t = 0}
  have onI : AnalyticOnNhd ℝ Z (Icc h L) := hZ.mono (fun _ ht ↦ hh.trans_le ht.1)
  have finite : S.Finite := by
    have roots := CrossingClear.finite_zeros isCompact_Icc isPreconnected_Icc
      (Complex.ofRealCLM.comp_analyticOnNhd onI) (right_mem_Icc.mpr (hb.trans hL).le)
      (Complex.ofReal_ne_zero.mpr zL)
    simpa [S, Function.comp_def] using roots
  let A := {x : ℂ | ‖x‖ ∈ Icc h L}
  have compact : IsCompact A := (isCompact_closedBall (0 : ℂ) L).of_isClosed_subset
    (isClosed_Icc.preimage continuous_norm) (fun _ hx ↦ mem_closedBall_zero_iff.mpr hx.2)
  let f (x : ℂ) := min |‖x‖ - b| |Z ‖x‖|
  have cont : ContinuousOn f A := ((continuous_norm.sub continuous_const).abs.continuousOn).inf
    (onI.continuousOn.comp continuous_norm.continuousOn (fun _ hx ↦ hx)).abs
  have null : volume {x ∈ A | f x = 0} = 0 := by
    letI : Finite S := finite.to_subtype
    apply measure_mono_null (t := sphere (0 : ℂ) b ∪ ⋃ t : S, sphere (0 : ℂ) t.val)
    · intro x hx
      rcases le_total |‖x‖ - b| |Z ‖x‖| with le | le
      · have eq : ‖x‖ = b := sub_eq_zero.mp (abs_eq_zero.mp (by simpa [f,min_eq_left le] using hx.2))
        exact Or.inl (by simpa using eq)
      · have eq : Z ‖x‖ = 0 := abs_eq_zero.mp (by simpa [f,min_eq_right le] using hx.2)
        exact Or.inr (mem_iUnion.mpr ⟨⟨‖x‖,hx.1,eq⟩,by simp⟩)
    · exact measure_union_null (Measure.addHaar_sphere volume _ _)
        (measure_iUnion_null fun _ ↦ Measure.addHaar_sphere volume _ _)
  obtain ⟨δ,hδ,small⟩ := small_sublevel_volume compact cont
    (fun _ _ ↦ le_min (abs_nonneg _) (abs_nonneg _)) null hε
  obtain ⟨r₀,hr₀,hr₀b⟩ := exists_between (max_lt hb (sub_lt_self b hδ))
  have fin' : (S \ {b}).Finite := finite.diff
  have near : (S \ {b})ᶜ ∈ 𝓝 b := fin'.isClosed.isOpen_compl.mem_nhds (by simp)
  have nearBoth : Ioo b (min L (b + δ)) ∩ (S \ {b})ᶜ ∈ 𝓝[>] b :=
    inter_mem (Ioo_mem_nhdsGT (lt_min hL (lt_add_of_pos_right b hδ))) (mem_nhdsWithin_of_mem_nhds near)
  obtain ⟨R,hR,avoid⟩ := Filter.nonempty_of_mem nearBoth
  have hRL : R < L := hR.2.trans_le (min_le_left _ _)
  have zR : Z R ≠ 0 := fun eq ↦ avoid ⟨⟨⟨(hb.trans hR.1).le,hRL.le⟩,eq⟩,hR.1.ne'⟩
  obtain ⟨r,hbr,hrR⟩ := exists_between hR.1
  refine ⟨r₀,⟨(le_max_left _ _).trans_lt hr₀,hr₀b⟩,r,⟨hbr,hrR.trans hRL⟩,
    R,⟨hrR,hRL⟩,zR,δ,hδ,?_⟩
  intro η hη K circles
  apply le_trans (measure_mono _) small.le
  intro x hx
  have hxL := mem_closedBall_zero_iff.mp hx.1
  have hlow : r₀ < ‖x‖ := lt_of_not_ge fun le ↦ hx.2 (Or.inl (mem_closedBall_zero_iff.mpr le))
  refine ⟨⟨((le_max_left _ _).trans_lt hr₀).le.trans hlow.le,hxL⟩,?_⟩
  by_cases hxR : R ≤ ‖x‖
  · have amp : |Z ‖x‖| < η := lt_of_not_ge fun ge ↦ hx.2
      (Or.inr (circles ‖x‖ ⟨hxR,hxL⟩ ge (by simp)))
    exact (min_le_right _ _).trans (amp.le.trans hη.2)
  · apply (min_le_left _ _).trans
    apply abs_le.mpr
    have left := (le_max_right _ _).trans_lt hr₀
    have right := hR.2.trans_le (min_le_right _ _)
    constructor <;> linarith

/-- When each zero neighborhood has a radial passage, a single preconnected
set contains the good circles and achieves the same area bound. -/
theorem analytic_radial_area_passage {h b L ε : ℝ} {Z : ℝ → ℝ}
    (hh : 0 < h) (hb : h < b) (hL : b < L) (hε : 0 < ε)
    (hZ : AnalyticOnNhd ℝ Z (Ioi 0)) (zL : Z L ≠ 0) :
    ∃ r₀ ∈ Ioo h b, ∃ r ∈ Ioo b L, ∃ R ∈ Ioo r L, Z R ≠ 0 ∧
      ∀ U : ℝ → Set ℝ, (∀ z ∈ Icc R L, Z z = 0 → U z ∈ 𝓝 z) →
      ∃ δ > 0, ∀ η ∈ Ioc 0 δ, η ≤ |Z R| ∧ η ≤ |Z L| ∧ ∀ G : Set ℂ,
        (∀ t ∈ Icc R L, η ≤ |Z t| → sphere (0 : ℂ) t ⊆ G) →
        (∀ z ∈ Icc R L, Z z = 0 → ∃ e : ℂ, ‖e‖ = 1 ∧ ∀ t ∈ Icc R L ∩ U z, t • e ∈ G) →
        ∃ K : Set ℂ, IsPreconnected K ∧ K ⊆ G ∧
          (∀ t ∈ Icc R L, η ≤ |Z t| → sphere (0 : ℂ) t ⊆ K) ∧
          volume (closedBall (0 : ℂ) L \ (closedBall 0 r₀ ∪ K)) ≤ ENNReal.ofReal ε := by
  obtain ⟨r₀,hr₀,r,hr,R,hR,zR,δ₁,hδ₁,area⟩ := analytic_radial_area hh hb hL hε hZ zL
  refine ⟨r₀,hr₀,r,hr,R,hR,zR,?_⟩
  intro U hU
  have pos := ((hh.trans hb).trans hr.1).trans hR.1
  obtain ⟨δ₂,hδ₂,pass⟩ := analytic_radial_passage pos hR.2.le
    (hZ.mono (fun _ ht ↦ pos.trans_le ht.1)) zR zL U hU
  refine ⟨min δ₁ δ₂,lt_min hδ₁ hδ₂,?_⟩
  intro η hη
  obtain ⟨left,right,connect⟩ := pass η ⟨hη.1,hη.2.trans (min_le_right _ _)⟩
  refine ⟨left,right,?_⟩
  intro G circles lines
  obtain ⟨K,hK,sub,good⟩ := connect G circles lines
  exact ⟨K,hK,sub,good,area η ⟨hη.1,hη.2.trans (min_le_left _ _)⟩ K good⟩

end OneWave.Many
