import OneWaveExteriorTest
import OneWaveSmallDeletion
import Mathlib.Topology.Sets.Compacts

/-! # Certifying a greatest obstacle by the area left beyond nonzero paths

Every bounded nonzero chamber of a planar candidate costs at least twice the
Rayleigh volume. An unbounded nonzero component therefore certifies the
greatest candidate when the remaining exterior fluid has smaller area.
The path tests use outer measure, so they require no measurability
hypothesis on a collection of paths and allow arbitrary exterior zero sets.
-/

open Set Metric MeasureTheory Bornology
open scoped ENNReal
noncomputable section

namespace Schiffer.Wave
open ChamberCost FiniteList

variable {p : Wave ℂ} {T P : Set ℂ} {u : ℂ → ℂ}

/-- An unbounded nonzero component reaches the common far exterior. If
the fluid it misses has area below the two-sign cost, every candidate lies in T. -/
theorem ClassicalField.greatest_of_unbounded_component
    (field : p.ClassicalField (closure T) u) (obstacle : OpenObstacle T)
    {a : ℂ} (ha : a ∈ exteriorNonzero T u)
    (unbounded : ¬ IsBounded (connectedComponentIn (exteriorNonzero T u) a))
    (small : volume ((closure T)ᶜ \ connectedComponentIn (exteriorNonzero T u) a) <
      ENNReal.ofReal (2 * rayleighVolume (volume : Measure ℂ) p.k)) :
    IsGreatest p.openList T := by
  let N := exteriorNonzero T u
  obtain ⟨b, _, _, _, bounded⟩ := field.exterior_chamber (by simp) obstacle
  have hab : a ∈ connectedComponentIn N b := by
    by_contra outside
    exact unbounded ((bounded a ha outside).2.isBounded.subset subset_closure)
  rw [connectedComponentIn_eq hab] at bounded
  have cover : N ⊆ connectedComponentIn N a := by
    intro x hx
    by_contra outside
    have chamber := bounded x hx outside
    have sub : connectedComponentIn N x ⊆ (closure T)ᶜ \ connectedComponentIn N a := by
      intro y hy
      refine ⟨((connectedComponentIn_subset N x hy : y ∈ exteriorNonzero T u)).1, ?_⟩
      intro hy'
      apply outside
      rw [connectedComponentIn_eq hy', ← connectedComponentIn_eq hy]
      exact mem_connectedComponentIn hx
    have upper := ENNReal.toReal_lt_of_lt_ofReal ((measure_mono sub).trans_lt small)
    exact upper.not_ge (field.boundedChamber_volume obstacle chamber)
  apply field.greatest_of_exterior_preconnected (by simp) obstacle
  change IsPreconnected N
  rw [show N = connectedComponentIn N a from cover.antisymm (connectedComponentIn_subset N a)]
  exact isPreconnected_connectedComponentIn

private theorem path_to_component {N : Set ℂ} {a x : ℂ} (path : JoinedIn N a x) :
    x ∈ connectedComponentIn N a := by
  obtain ⟨γ, inside⟩ := path
  exact (isPreconnected_range γ.continuous).subset_connectedComponentIn γ.source_mem_range
    (range_subset_iff.mpr inside) γ.target_mem_range

/-- Points joined through nonzero fluid to any point of an unbounded
preconnected set count toward the accessible area. -/
theorem ClassicalField.greatest_of_preconnected_access
    (field : p.ClassicalField (closure T) u) (obstacle : OpenObstacle T)
    (pre : IsPreconnected P) (inside : P ⊆ exteriorNonzero T u) (unbounded : ¬ IsBounded P)
    (small : volume ((closure T)ᶜ \ ⋃ x ∈ P, pathComponentIn (exteriorNonzero T u) x) <
      ENNReal.ofReal (2 * rayleighVolume (volume : Measure ℂ) p.k)) :
    IsGreatest p.openList T := by
  obtain ⟨a, ha⟩ := nonempty_of_not_isBounded unbounded
  have sub := pre.subset_connectedComponentIn ha inside
  apply field.greatest_of_unbounded_component obstacle (inside ha) (fun h => unbounded (h.subset sub))
  refine lt_of_le_of_lt (measure_mono ?_) small
  rintro y ⟨fluid, outside⟩
  refine ⟨fluid, ?_⟩
  intro reachable
  obtain ⟨x, hx, path⟩ := mem_iUnion₂.mp reachable
  apply outside
  rw [connectedComponentIn_eq (sub hx)]
  exact path_to_component path

/-- It suffices to bound the whole fluid complement of an unbounded
preconnected nonzero set, without exhibiting any further paths. -/
theorem ClassicalField.greatest_of_unbounded_preconnected
    (field : p.ClassicalField (closure T) u) (obstacle : OpenObstacle T)
    (pre : IsPreconnected P) (inside : P ⊆ exteriorNonzero T u) (unbounded : ¬ IsBounded P)
    (small : volume ((closure T)ᶜ \ P) <
      ENNReal.ofReal (2 * rayleighVolume (volume : Measure ℂ) p.k)) :
    IsGreatest p.openList T := by
  obtain ⟨a, ha⟩ := nonempty_of_not_isBounded unbounded
  have sub := pre.subset_connectedComponentIn ha inside
  apply field.greatest_of_unbounded_component obstacle (inside ha) (fun h => unbounded (h.subset sub))
  refine lt_of_le_of_lt (measure_mono ?_) small
  exact fun _ hy => ⟨hy.1, fun h => hy.2 (sub h)⟩

/-- Inside a control disk, certify finitely many preconnected compact cores
by joining one point of each core to nonzero fluid outside the disk.
The remaining fluid is bounded, so its ordinary real area suffices. -/
theorem ClassicalField.greatest_of_compact_core_paths
    (field : p.ClassicalField (closure T) u) (obstacle : OpenObstacle T)
    {R : ℝ} (pos : 0 < R) (far : (closedBall (0 : ℂ) R)ᶜ ⊆ exteriorNonzero T u)
    (cores : Finset (TopologicalSpace.Compacts ℂ))
    (pre : ∀ K ∈ cores, IsPreconnected (K : Set ℂ))
    (inside : ∀ K ∈ cores, (K : Set ℂ) ⊆ exteriorNonzero T u)
    (paths : ∀ K ∈ cores, ∃ x ∈ K, ∃ b ∉ closedBall (0 : ℂ) R,
      JoinedIn (exteriorNonzero T u) b x)
    (small : volume.real ((closedBall (0 : ℂ) R \ closure T) \ ⋃ K ∈ cores, (K : Set ℂ)) <
      2 * rayleighVolume (volume : Measure ℂ) p.k) :
    IsGreatest p.openList T := by
  let B := closedBall (0 : ℂ) R
  have compact : IsCompact B := isCompact_closedBall _ _
  obtain ⟨a, ha⟩ := nonempty_compl.mpr compact.ne_univ
  have exterior := (outside_ball (by simp : 2 ≤ Module.finrank ℝ ℂ) pos).subset_connectedComponentIn
    ha far
  have unbounded : ¬ IsBounded (connectedComponentIn (exteriorNonzero T u) a) := by
    intro bounded
    apply (compact.union bounded.isCompact_closure).ne_univ
    exact eq_univ_iff_forall.mpr fun x => by
      by_cases hx : x ∈ B
      · exact Or.inl hx
      · exact Or.inr (subset_closure (exterior hx))
  have included : ⋃ K ∈ cores, (K : Set ℂ) ⊆ connectedComponentIn (exteriorNonzero T u) a := by
    refine iUnion₂_subset fun K hK => ?_
    obtain ⟨x, hx, b, hb, path⟩ := paths K hK
    rw [connectedComponentIn_eq (exterior hb), connectedComponentIn_eq (path_to_component path)]
    exact (pre K hK).subset_connectedComponentIn hx (inside K hK)
  let rest := (B \ closure T) \ ⋃ K ∈ cores, (K : Set ℂ)
  have finite : volume rest ≠ ∞ :=
    (measure_mono (show rest ⊆ B from fun _ hx => hx.1.1)).trans_lt compact.measure_lt_top |>.ne
  apply field.greatest_of_unbounded_component obstacle (far ha) unbounded
  refine lt_of_le_of_lt (measure_mono ?_) ((ENNReal.lt_ofReal_iff_toReal_lt finite).mpr small)
  rintro x ⟨fluid, outside⟩
  exact ⟨⟨by_contra fun hx => outside (exterior hx), fluid⟩, fun hx => outside (included hx)⟩

end Schiffer.Wave
