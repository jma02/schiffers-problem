import OneWaveAccess
import OneWaveAccessCores
import OneWavePieces

/-! # Exterior access after perturbing an obstacle

An unbounded nonzero region and finitely many compact cores joined to it
only need to account for fluid in the control disk, away from any
fixed regions excluded by the geometry. A separated source disk
can cost no area at all in this test.
-/

open Set Metric MeasureTheory Bornology
open scoped ENNReal RealInnerProductSpace
noncomputable section

namespace Schiffer.Wave
open ChamberCost FiniteList

open private path_to_component from OneWaveAccess
open private exteriorNonzero_eq from OneWaveExteriorTest

variable {p : Wave ℂ} {T Ω : Set ℂ} {u : ℂ → ℂ}

/-- Every bounded chamber misses every unbounded component. -/
theorem boundedChamber_outside {B : Set ℂ} (hB : B ∈ boundedChambers (closure T) u)
    {a : ℂ} (unbounded : ¬ IsBounded (connectedComponentIn (exteriorNonzero T u) a)) :
    B ⊆ (closure T)ᶜ \ connectedComponentIn (exteriorNonzero T u) a := by
  obtain ⟨x, hx, eq⟩ := hB.1
  rw [← exteriorNonzero_eq] at eq
  intro z hz
  have hxz : z ∈ connectedComponentIn (exteriorNonzero T u) x := eq.symm ▸ hz
  refine ⟨(connectedComponentIn_subset (exteriorNonzero T u) x hxz).1, ?_⟩
  intro haz
  have same := (connectedComponentIn_eq haz).trans (connectedComponentIn_eq hxz).symm
  apply unbounded
  rw [same, eq]
  exact hB.2.isBounded.subset subset_closure

/-- A separated reporting disk can be dropped from the area calculation
even if its area is large. A chamber meeting it would have to lie entirely
in that disk, contradicting the projected width bound. -/
theorem ClassicalField.boundedChamber_avoid_disk
    (field : p.ClassicalField (closure T) u) (obstacle : OpenObstacle T)
    {A : Set ℂ} (hA : A ∈ boundedChambers (closure T) u) {y : ℂ} {ρ : ℝ}
    (pos : 0 < ρ) (narrow : p.k * ρ < Real.pi / 2) {B : Set ℂ}
    (closed : IsClosed B) (apart : Disjoint B (closedBall y ρ))
    (cover : A ⊆ B ∪ closedBall y ρ) : A ⊆ B := by
  obtain ⟨_,_,eq⟩ := hA.1
  have pre : IsPreconnected A := eq ▸ isPreconnected_connectedComponentIn
  rcases isPreconnected_iff_subset_of_disjoint_closed.mp pre _ _ closed isClosed_closedBall
      cover (by simp [Set.disjoint_iff_inter_eq_empty.mp apart]) with sub | sub
  · exact sub
  · exfalso
    apply field.boundedChamber_not_in_strip obstacle hA (norm_one (α := ℂ))
      ⟪(1:ℂ), y⟫ pos narrow
    intro z hz
    rw [← inner_sub_right]
    have bound := abs_real_inner_le_norm (1:ℂ) (z-y)
    rw [norm_one,one_mul] at bound
    exact bound.trans (by simpa only [mem_closedBall,dist_eq_norm] using sub hz)

/-- Inside the control disk count only the uncovered old fluid and newly
exposed fluid. Each core needs just one path to the common anchor. -/
theorem ClassicalField.no_boundedChambers_and_greatest_of_perturbed_access
    (field : p.ClassicalField (closure T) u) (obstacle : OpenObstacle T)
    {R ε ρ : ℝ} {y : ℂ} {ignore P : Set ℂ} (hε : 0 < ε) (cores : Finset (TopologicalSpace.Compacts ℂ))
    (pre : ∀ K ∈ cores, IsPreconnected (K : Set ℂ))
    (inside : ∀ K ∈ cores, (K : Set ℂ) ⊆ exteriorNonzero T u)
    {a : ℂ} (anchor : a ∈ P) (farPre : IsPreconnected P)
    (farInside : P ⊆ exteriorNonzero T u) (farUnbounded : ¬ IsBounded P)
    (paths : ∀ K ∈ cores, ∃ x ∈ K, JoinedIn (exteriorNonzero T u) a x)
    (old : volume ((closedBall (0 : ℂ) R ∩ Ω) \ ⋃ K ∈ cores, (K : Set ℂ)) < ENNReal.ofReal ε)
    (skip : ∀ H ∈ boundedChambers (closure T) u, ∀ x ∈ H, x ∉ ignore)
    (newFluid : volume (((closure T)ᶜ \ ignore) \ Ω) < ENNReal.ofReal ε)
    (budget : ε ≤ rayleighVolume (volume : Measure ℂ) p.k)
    (pos : 0 < ρ) (narrow : p.k * ρ < Real.pi / 2) (apart : R + ρ < dist (0:ℂ) y)
    (coverFar : (closedBall (0:ℂ) R ∪ closedBall y ρ)ᶜ ⊆ P) :
    boundedChambers (closure T) u = ∅ ∧ IsGreatest p.openList T := by
  let C := connectedComponentIn (exteriorNonzero T u) a
  let B := closedBall (0 : ℂ) R
  let A := ⋃ K ∈ cores, (K : Set ℂ)
  have far : P ⊆ C := farPre.subset_connectedComponentIn anchor farInside
  have core : A ⊆ C := by
    refine iUnion₂_subset fun K hK => ?_
    obtain ⟨x, hx, path⟩ := paths K hK
    change (K : Set ℂ) ⊆ connectedComponentIn (exteriorNonzero T u) a
    rw [connectedComponentIn_eq (path_to_component path)]
    exact (pre K hK).subset_connectedComponentIn hx (inside K hK)
  have unbounded : ¬ IsBounded C := fun h => farUnbounded (h.subset far)
  have empty : boundedChambers (closure T) u = ∅ := by
    apply eq_empty_iff_forall_notMem.mpr
    intro H hH
    have non : H ⊆ (closure T)ᶜ \ C := boundedChamber_outside hH unbounded
    have loc : H ⊆ B := by
      apply field.boundedChamber_avoid_disk obstacle hH pos narrow isClosed_closedBall
        (closedBall_disjoint_closedBall apart)
      exact fun x hx => not_not.mp fun h => (non hx).2 (far (coverFar h))
    have cover : H ⊆ ((B ∩ Ω) \ A) ∪ (((closure T)ᶜ \ ignore) \ Ω) := by
      intro x hx
      by_cases hΩ : x ∈ Ω
      · exact Or.inl ⟨⟨loc hx,hΩ⟩,fun h => (non hx).2 (core h)⟩
      · exact Or.inr ⟨⟨(non hx).1,skip H hH x hx⟩,hΩ⟩
    have small : volume H < ENNReal.ofReal (2 * rayleighVolume (volume : Measure ℂ) p.k) := calc
      _ ≤ _ := (measure_mono cover).trans (measure_union_le _ _)
      _ < ENNReal.ofReal ε + ENNReal.ofReal ε := ENNReal.add_lt_add old newFluid
      _ = ENNReal.ofReal (2 * ε) := by rw [two_mul, ENNReal.ofReal_add hε.le hε.le]
      _ ≤ _ := ENNReal.ofReal_le_ofReal (mul_le_mul_of_nonneg_left budget (by norm_num))
    exact (ENNReal.toReal_lt_of_lt_ofReal small).not_ge (field.boundedChamber_volume obstacle hH)
  exact ⟨empty, field.greatest_of_no_boundedChambers (by simp) obstacle empty⟩

end Schiffer.Wave

namespace OneWave.Many
open DiskGeometry

/-- The complement of two separated closed disks is a preconnected unbounded
far region. Outside the control disk its omitted area is exactly the area
of the second disk. -/
theorem far_region_two_disks {R ρ : ℝ} {y : ℂ} (hR : 0 < R) (hρ : 0 < ρ)
    (apart : R + ρ < dist (0 : ℂ) y) :
    let B := closedBall (0 : ℂ) R
    let D := closedBall y ρ
    IsPreconnected (B ∪ D)ᶜ ∧ ¬ IsBounded (B ∪ D)ᶜ ∧
      volume (Bᶜ \ (B ∪ D)ᶜ) = volume D := by
  classical
  dsimp only
  let B := closedBall (0 : ℂ) R
  let D := closedBall y ρ
  have dis : Disjoint B D := closedBall_disjoint_closedBall apart
  let pieces : Bool → Set ℂ := fun b => cond b D B
  have union_eq : (⋃ i ∈ (Finset.univ : Finset Bool), pieces i) = B ∪ D := by
    simp only [Finset.mem_univ, iUnion_true]
    exact union_eq_iUnion.symm.trans (union_comm D B)
  have hp : ∀ i ∈ (Finset.univ : Finset Bool), Piece (pieces i) := by
    rintro (_ | _) _
    · exact Piece.closedDisk _ hR
    · exact Piece.closedDisk _ hρ
  have hd : ((Finset.univ : Finset Bool) : Set Bool).PairwiseDisjoint pieces := by
    rintro (_ | _) _ (_ | _) _ ne
    · exact (ne rfl).elim
    · exact dis
    · exact dis.symm
    · exact (ne rfl).elim
  have solid := (pieces_solid Finset.univ pieces hp hd).1
  rw [union_eq] at solid
  refine ⟨solid.exterior, ?_, ?_⟩
  · intro bounded
    have whole := solid.compact.isBounded.union bounded
    rw [union_compl_self] at whole
    exact (isCompact_iff_isClosed_bounded.mpr ⟨isClosed_univ,whole⟩).ne_univ rfl
  · congr 1
    ext x
    change (x ∉ B ∧ ¬ x ∉ B ∪ D) ↔ x ∈ D
    exact ⟨fun h => (not_not.mp h.2).resolve_left h.1,
      fun h => ⟨fun hb => Set.disjoint_left.mp dis hb h, fun hn => hn (Or.inr h)⟩⟩

end OneWave.Many
