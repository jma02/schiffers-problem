import Mathlib.Analysis.Convex.Topology
import Mathlib.Analysis.Normed.Module.Convex
import Mathlib.MeasureTheory.Measure.Lebesgue.Complex
import Mathlib.Topology.Sets.Compacts

/-! # Compact cores in the nonzero exterior

Inside a control disk, finitely many closed balls in the nonzero exterior
cover all but an arbitrarily small area of the fluid. These cores stay in the
nonzero exterior when the domains contain each base compact eventually and
the fields converge uniformly on base compact sets.
-/

open Filter MeasureTheory Metric Set
open scoped ENNReal

namespace OneWave.Many

/-- Approximate the fluid inside a closed disk by finitely many nonempty
preconnected compact sets in its open full-measure subset. Each core lies
inside the concentric disk of radius one larger. -/
theorem exists_compact_access_cores {Ω N : Set ℂ} (hN : IsOpen N) (hNΩ : N ⊆ Ω)
    (hnull : volume (Ω \ N) = 0) (R : ℝ) {ε : ℝ} (hε : 0 < ε) :
    ∃ cores : Finset (TopologicalSpace.Compacts ℂ),
      (∀ K ∈ cores, IsPreconnected (K : Set ℂ) ∧ (K : Set ℂ).Nonempty ∧
        (K : Set ℂ) ⊆ N ∩ ball 0 (R + 1)) ∧
      volume ((closedBall (0 : ℂ) R ∩ Ω) \ ⋃ K ∈ cores, (K : Set ℂ)) < ENNReal.ofReal ε := by
  classical
  let B := closedBall (0 : ℂ) R
  have hB : IsCompact B := isCompact_closedBall _ _
  have hfin : volume (B ∩ N) ≠ ∞ :=
    ne_top_of_le_ne_top hB.measure_lt_top.ne (measure_mono inter_subset_left)
  obtain ⟨C, hCB, hC, hsmall⟩ :=
    (hB.isClosed.measurableSet.inter hN.measurableSet).exists_isCompact_diff_lt
      hfin (ENNReal.ofReal_pos.mpr hε).ne'
  have enlarge : B ⊆ ball 0 (R + 1) := closedBall_subset_ball (lt_add_one R)
  have neighborhoods (x : C) : ∃ r > 0, closedBall x.val r ⊆ N ∩ ball 0 (R + 1) :=
    nhds_basis_closedBall.mem_iff.mp ((hN.inter isOpen_ball).mem_nhds
      ⟨(hCB x.property).2, enlarge (hCB x.property).1⟩)
  choose r hr hin using neighborhoods
  let core (x : C) : TopologicalSpace.Compacts ℂ :=
    ⟨closedBall x.val (r x), isCompact_closedBall _ _⟩
  obtain ⟨s, hs⟩ := hC.elim_finite_subcover (fun x : C ↦ ball x.val (r x))
    (fun _ ↦ isOpen_ball) (fun x hx ↦ mem_iUnion.mpr ⟨⟨x, hx⟩, mem_ball_self (hr _)⟩)
  refine ⟨s.image core, ?_, ?_⟩
  · intro K hK
    obtain ⟨x, _, rfl⟩ := Finset.mem_image.mp hK
    exact ⟨(convex_closedBall x.val (r x)).isPreconnected,
      ⟨x.val, mem_closedBall_self (hr x).le⟩, hin x⟩
  · have hcover : C ⊆ ⋃ K ∈ s.image core, (K : Set ℂ) := by
      intro z hz
      obtain ⟨x, hx, hzx⟩ := mem_iUnion₂.mp (hs hz)
      exact mem_iUnion₂.mpr ⟨core x, Finset.mem_image_of_mem core hx, ball_subset_closedBall hzx⟩
    have hae : Ω =ᵐ[volume] N := (ae_le_set.mpr hnull).antisymm hNΩ.eventuallyLE
    change volume ((B ∩ Ω) \ _) < _
    rw [measure_congr (ae_eq_set_diff (ae_eq_set_inter EventuallyEq.rfl hae) EventuallyEq.rfl)]
    exact (measure_mono (diff_subset_diff_right hcover)).trans_lt hsmall

/-- All fixed cores remain in the perturbed nonzero fluid simultaneously
under uniform convergence on compact subsets and eventual inclusion of
each compact subset of the base exterior. -/
theorem eventually_compact_access_cores {ι : Type*} {l : Filter ι}
    {Ω : Set ℂ} {Ω' : ι → Set ℂ} {u : ℂ → ℂ} {v : ι → ℂ → ℂ}
    (hu : ContinuousOn u Ω)
    (hlim : ∀ K ⊆ Ω, IsCompact K → TendstoUniformlyOn v u l K)
    (hext : ∀ K ⊆ Ω, IsCompact K → ∀ᶠ i in l, K ⊆ Ω' i)
    (cores : Finset (TopologicalSpace.Compacts ℂ))
    (hne : ∀ K ∈ cores, (K : Set ℂ).Nonempty)
    (hcores : ∀ K ∈ cores, (K : Set ℂ) ⊆ Ω ∩ {z | u z ≠ 0}) :
    ∀ᶠ i in l, ∀ K ∈ cores, (K : Set ℂ) ⊆ Ω' i ∩ {z | v i z ≠ 0} := by
  apply cores.eventually_all.mpr
  intro K hK
  have hKΩ := (hcores K hK).trans inter_subset_left
  obtain ⟨a, ha, hmin⟩ :=
    K.isCompact.exists_isMinOn (hne K hK) (hu.norm.mono hKΩ)
  have hpos : 0 < ‖u a‖ := norm_pos_iff.mpr (hcores K hK ha).2
  filter_upwards [hext _ hKΩ K.isCompact,
    (Metric.tendstoUniformlyOn_iff.mp (hlim _ hKΩ K.isCompact)) _ hpos] with i hi hclose
  intro z hz
  refine ⟨hi hz, fun hzero ↦ ?_⟩
  have hlt := hclose z hz
  rw [hzero, dist_zero_right] at hlt
  exact hlt.not_ge (isMinOn_iff.mp hmin z hz)

end OneWave.Many
