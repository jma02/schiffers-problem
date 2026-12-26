import OneWaveManyGeometry
import Mathlib.Analysis.Convex.Measure
import Mathlib.MeasureTheory.Measure.Lebesgue.Complex

/-! # Area of fluid exposed by perturbing finitely many bodies

A fixed compact subset of the interior of each old body eventually remains
in the perturbed material. When the old boundaries have zero area, this
controls the entire area newly exposed to fluid, including for perturbations
that add new material elsewhere.
-/

open Filter MeasureTheory Set
open scoped ENNReal

noncomputable section

namespace OneWave.DiskGeometry

/-- The convexity of a physical piece gives its boundary zero planar area. -/
theorem Piece.volume_frontier {D : Set ℂ} (h : Piece D) : volume (frontier D) = 0 :=
  h.convex.convex.addHaar_frontier volume

end OneWave.DiskGeometry

namespace OneWave.Many
open DiskGeometry

/-- The same null-boundary property holds for a body made of finitely many pieces. -/
theorem Body.volume_frontier {D : Set ℂ} (body : Body D) : volume (frontier D) = 0 := by
  have closed := body.solid_walls.1.compact.isClosed
  obtain ⟨ι, inst, C, eq, pieces, _⟩ := body
  letI := inst
  apply measure_mono_null (t := ⋃ i, frontier (C i)) _ (measure_iUnion_null fun i => (pieces i).volume_frontier)
  intro x hx
  obtain ⟨i, hi⟩ := mem_iUnion.mp (eq ▸ closed.frontier_subset hx)
  refine mem_iUnion.mpr ⟨i, subset_closure hi, ?_⟩
  intro hint
  exact hx.2 (interior_mono (eq ▸ subset_iUnion C i) hint)

/-- Compact persistence bounds the missing area of a single body with null
boundary along any filter of perturbations. -/
theorem eventually_missing_material_lt {σ : Type*} {l : Filter σ}
    {D : Set ℂ} {material : σ → Set ℂ} (compact : IsCompact D)
    (null : volume (frontier D) = 0)
    (persist : ∀ K ⊆ interior D, IsCompact K → ∀ᶠ t in l, K ⊆ material t)
    {ε : ℝ} (hε : 0 < ε) :
    ∀ᶠ t in l, volume (D \ material t) < ENNReal.ofReal ε := by
  have finite : volume (interior D) ≠ ∞ :=
    ne_top_of_le_ne_top compact.measure_lt_top.ne (measure_mono interior_subset)
  obtain ⟨K, hKD, hK, small⟩ := isOpen_interior.measurableSet.exists_isCompact_diff_lt
    finite (ENNReal.ofReal_pos.mpr hε).ne'
  have eq : D =ᵐ[volume] interior D :=
    (ae_le_set.mpr (compact.isClosed.frontier_eq ▸ null)).antisymm interior_subset.eventuallyLE
  filter_upwards [persist K hKD hK] with t ht
  rw [measure_congr (ae_eq_set_diff eq EventuallyEq.rfl)]
  exact (measure_mono (diff_subset_diff_right ht)).trans_lt small

/-- For finitely many old bodies, the new fluid outside the old fluid has
arbitrarily small area. The perturbed material may contain additional bodies. -/
theorem eventually_new_fluid_volume_lt {ι σ : Type*} {l : Filter σ}
    (indices : Finset ι) (D : ι → Set ℂ) (material : σ → Set ℂ)
    (compact : ∀ i ∈ indices, IsCompact (D i))
    (null : ∀ i ∈ indices, volume (frontier (D i)) = 0)
    (persist : ∀ i ∈ indices, ∀ K ⊆ interior (D i), IsCompact K →
      ∀ᶠ t in l, K ⊆ material t)
    {ε : ℝ} (hε : 0 < ε) :
    ∀ᶠ t in l, volume ((material t)ᶜ \ (⋃ i ∈ indices, D i)ᶜ) < ENNReal.ofReal ε := by
  classical
  let δ := ε / (indices.card + 1 : ℝ)
  have hδ : 0 < δ := div_pos hε (by positivity)
  have total : (indices.card : ℝ) * δ < ε := by
    dsimp [δ]
    rw [← mul_div_assoc, div_lt_iff₀ (by positivity)]
    nlinarith
  have losses := indices.eventually_all.mpr (fun i hi =>
    eventually_missing_material_lt (compact i hi) (null i hi) (persist i hi) hδ)
  filter_upwards [losses] with t ht
  calc
    volume ((material t)ᶜ \ (⋃ i ∈ indices, D i)ᶜ) ≤
        volume (⋃ i ∈ indices, D i \ material t) := by
      apply measure_mono
      rintro x ⟨hnew,hold⟩
      obtain ⟨i,hi,hx⟩ := mem_iUnion₂.mp (not_not.mp hold)
      exact mem_iUnion₂.mpr ⟨i,hi,hx,hnew⟩
    _ ≤ ∑ i ∈ indices, volume (D i \ material t) := measure_biUnion_finset_le _ _
    _ ≤ ∑ _i ∈ indices, ENNReal.ofReal δ := Finset.sum_le_sum fun i hi => (ht i hi).le
    _ = ENNReal.ofReal ((indices.card : ℝ) * δ) := by
      rw [Finset.sum_const, nsmul_eq_mul, ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_natCast]
    _ < ENNReal.ofReal ε := (ENNReal.ofReal_lt_ofReal_iff hε).mpr total

/-- For a finite array of physical bodies, null boundary and compactness
follow from their pieces. Each old core may persist in its corresponding
perturbed body, and the conclusion uses the full union of perturbed bodies. -/
theorem eventually_new_fluid_volume_lt_of_bodies {ι σ : Type*} [Fintype ι] {l : Filter σ}
    (D : ι → Set ℂ) (D' : σ → ι → Set ℂ) (body : ∀ i, Body (D i))
    (persist : ∀ i, ∀ K ⊆ interior (D i), IsCompact K → ∀ᶠ t in l, K ⊆ D' t i)
    {ε : ℝ} (hε : 0 < ε) :
    ∀ᶠ t in l, volume ((⋃ i, D' t i)ᶜ \ (⋃ i, D i)ᶜ) < ENNReal.ofReal ε := by
  classical
  simpa only [Finset.mem_univ, iUnion_true] using
    eventually_new_fluid_volume_lt Finset.univ D (fun t => ⋃ i, D' t i)
      (fun i _ => (body i).solid_walls.1.compact) (fun i _ => (body i).volume_frontier)
      (fun i _ K hsub hc => (persist i K hsub hc).mono fun t ht =>
        ht.trans (subset_iUnion (D' t) i)) hε

end OneWave.Many
