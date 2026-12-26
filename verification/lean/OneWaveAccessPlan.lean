import OneWaveAccessCores
import OneWaveAccessPaths
import OneWaveAnalyticNull

/-! # A finite system of access paths chosen before the source center

Only zeros in the region O will need a variation formula. Countably
many zeros elsewhere in the fluid can be avoided at the start.
-/

open Set Metric Topology Filter MeasureTheory
open scoped Classical ENNReal
noncomputable section

namespace OneWave.Many

/-- K contains the finitely many segments and the compact sets they reach. -/
structure AccessPlan (Ω O : Set ℂ) (u : ℂ → ℂ) (a : ℂ) (R ε : ℝ) where
  K : Set ℂ
  compact : IsCompact K
  inside : K ⊆ Ω
  anchor : a ∈ K
  cores : Finset (TopologicalSpace.Compacts ℂ)
  core : ∀ C ∈ cores, IsPreconnected (C : Set ℂ) ∧ (C : Set ℂ).Nonempty ∧
    (C : Set ℂ) ⊆ K ∩ {z | u z ≠ 0}
  small : volume ((closedBall (0:ℂ) R ∩ Ω) \ ⋃ C ∈ cores, (C : Set ℂ)) < ENNReal.ofReal ε
  paths : Finset (ℂ × ℂ)
  ends : ∀ e ∈ paths, u e.1 ≠ 0 ∧ u e.2 ≠ 0
  segments : ∀ e ∈ paths, segment ℝ e.1 e.2 ⊆ K
  zeros : ∀ e ∈ paths, ∀ z ∈ segment ℝ e.1 e.2, u z = 0 → z ∈ O
  joins : ∀ G : Set ℂ, a ∈ G → (∀ e ∈ paths, segment ℝ e.1 e.2 ⊆ G) →
    ∀ C ∈ cores, ∃ x ∈ C, JoinedIn G a x

theorem prepare_access {Ω O : Set ℂ} {u : ℂ → ℂ} {a : ℂ}
    (op : IsOpen Ω) (conn : IsPreconnected Ω) (hu : AnalyticOnNhd ℝ u Ω)
    (exceptions : {z ∈ Ω | u z = 0 ∧ z ∉ O}.Countable)
    (fluid : a ∈ Ω) (anchor : u a ≠ 0) (R : ℝ) {ε : ℝ} (pos : 0 < ε) :
    Nonempty (AccessPlan Ω O u a R ε) := by
  let N := Ω ∩ {z | u z ≠ 0}
  have nOpen : IsOpen N := hu.continuousOn.isOpen_inter_preimage op
    (isOpen_compl_singleton (x := (0:ℂ)))
  have cent : a ∈ N := ⟨fluid,anchor⟩
  have dense : Ω ⊆ closure N := by
    intro x hx
    by_contra h
    have localZero : u =ᶠ[𝓝 x] (fun _ => 0) := by
      filter_upwards [op.mem_nhds hx,isClosed_closure.isOpen_compl.mem_nhds h] with y hy hy'
      exact not_not.mp (fun hn => hy' (subset_closure ⟨hy,hn⟩))
    exact anchor (hu.eqOn_of_preconnected_of_eventuallyEq analyticOnNhd_const conn hx localZero fluid)
  have null : volume (Ω \ N) = 0 := by
    refine measure_mono_null ?_ (analytic_zero_volume op conn hu ⟨a,fluid,anchor⟩)
    exact fun z hz => ⟨hz.1,not_not.mp (fun h => hz.2 ⟨hz.1,h⟩)⟩
  obtain ⟨cores,good,small⟩ := exists_compact_access_cores nOpen inter_subset_left null R pos
  choose x hx using fun i : ↥cores => (good i.val i.property).2.1
  have avoids : Disjoint N {z ∈ Ω | u z = 0 ∧ z ∉ O} :=
    disjoint_left.mpr fun _ hn he => hn.2 he.2.1
  obtain ⟨paths,edge,reach⟩ := finite_access_paths x op conn nOpen inter_subset_left dense
    exceptions avoids cent (fun i => ((good _ i.property).2.2 (hx i)).1)
  let K := insert a ((⋃ C ∈ cores, (C : Set ℂ)) ∪ (⋃ e ∈ paths, segment ℝ e.1 e.2))
  have cont : IsCompact K := by
    apply IsCompact.insert
    refine (cores.isCompact_biUnion (fun C _ => C.isCompact)).union (paths.isCompact_biUnion ?_)
    intro e _
    rw [segment_eq_image_lineMap]
    exact isCompact_Icc.image (by fun_prop)
  refine ⟨⟨K, cont, ?_, mem_insert _ _, cores, ?_, small, paths,
    fun e h => ⟨(edge e h).1.2, (edge e h).2.1.2⟩, ?_, ?_, ?_⟩⟩
  · refine insert_subset fluid (union_subset ?_ ?_)
    · exact iUnion₂_subset fun C hC z hz => ((good C hC).2.2 hz).1.1
    · exact iUnion₂_subset fun e he z hz => ((edge e he).2.2 hz).1
  · intro C hC
    exact ⟨(good C hC).1, (good C hC).2.1, fun z hz =>
      ⟨Or.inr (Or.inl (mem_iUnion₂.mpr ⟨C, hC, hz⟩)), ((good C hC).2.2 hz).1.2⟩⟩
  · exact fun e he z hz => Or.inr (Or.inr (mem_iUnion₂.mpr ⟨e, he, hz⟩))
  · intro e he z hz h
    have H := (edge e he).2.2 hz
    exact not_not.mp (fun h' => H.2 ⟨H.1, h, h'⟩)
  · exact fun G ha hP C hC => ⟨x ⟨C, hC⟩, hx ⟨C, hC⟩, reach G ha hP ⟨C,hC⟩⟩

end OneWave.Many
