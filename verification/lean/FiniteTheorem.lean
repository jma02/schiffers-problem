import FiniteBoundaryDoubling
import FiniteStripEstimate
import FiniteScattering

/-!
# One incident plane wave leaves a finite list

The theorems here take the wave and its measured complex pattern as data.
The analytic and geometric comparison lemmas are all proved in the imports.
The empty fiber is allowed. Existence of a solution for an arbitrarily
specified solid is a separate forward problem.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

open FiniteList
namespace Wave

/-- The two estimates at a possible separation point are incompatible. -/
theorem wallContact (p : Wave E) : p.WallContact := by
  letI : MeasurableSpace E := borel E
  letI : BorelSpace E := ⟨rfl⟩
  intro D J u v a hD hJ hu hv he
  exact contact_of_volume_estimates Measure.addHaar (volumeDoubling Measure.addHaar p)
    (stripContraction Measure.addHaar p) hD hJ hu hv he

/-- A single bound works for all candidates and witnesses both counts. -/
theorem finite_list (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    ∃ (u : Set E → E → ℂ) (m : ℕ), (∀ D ∈ p.candidates, p.Solves D (u D)) ∧
      ListResult p.candidates u m :=
  finite_list_of_contact hn p.wallContact

theorem candidates_finite (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    p.candidates.Finite := by
  obtain ⟨_,_,_,h⟩ := p.finite_list hn
  exact h.finite

/-- In every nonempty list there is an inclusion-minimal H such that
its own number of bounded nonzero components pays for the entire list.
The analogous connected bound uses a possibly different witness. -/
theorem one_wave_list (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    p.candidates.Finite ∧
    (p.candidates.Nonempty → ∃ H u, Minimal (· ∈ p.candidates) H ∧
      p.Solves H u ∧ (chambers u).Finite ∧ p.candidates.ncard ≤ 2 ^ (chambers u).ncard) ∧
    ((connectedMembers p.candidates).Nonempty → ∃ H ∈ connectedMembers p.candidates,
      ∃ u, p.Solves H u ∧ (chambers u).Finite ∧
        (connectedMembers p.candidates).ncard ≤ (chambers u).ncard + 1) := by
  obtain ⟨u,m,hu,h⟩ := p.finite_list hn
  refine ⟨h.finite,?_,?_⟩
  · intro hne
    obtain ⟨H,hH,hb⟩ := h.minimal hne
    exact ⟨H,u H,hH,hu _ hH.1,(h.capacity _ hH.1).1,hb⟩
  · intro hne
    obtain ⟨H,hH,hb⟩ := h.spine hne
    exact ⟨H,hH,u H,hu _ hH.1,(h.capacity _ hH.1).1,hb⟩

/-- An explicit volume bound in any Haar normalization. -/
theorem list_capacity [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]
    (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) (hne : p.candidates.Nonempty) :
    ∃ (K : Set E) (u : Set E → E → ℂ), IsCompact K ∧
      (∀ D ∈ p.candidates, D ⊆ K ∧ p.Solves D (u D)) ∧
      ListResult p.candidates u (physicalCapacity μ K p.k) := by
  obtain ⟨K,u,hk,hu,h,_⟩ := physical_bounds μ hn p.wallContact hne
  exact ⟨K,u,hk,hu,h⟩

/-- Restricting attention to a single obstacle and fixed data leaves just
one field, so the chamber count at a witness does not depend on choices. -/
theorem Solves.same_pattern_unique {p : Wave E} {D : Set E} {u v : E → ℂ}
    (hu : p.Solves D u) (hv : p.Solves D v) (hn : 2 ≤ Module.finrank ℝ E)
    (hD : D.Nonempty) (hd : Solid D) : u = v := by
  obtain ⟨r,_,_,h⟩ := reduction (p := p) hn ⟨D,hD,hd,u,hu⟩ (p.rellich hn) (p.freeSpace hn)
  exact ((h D u).mpr ⟨hD,hd,hu⟩).unique ((h D v).mpr ⟨hD,hd,hv⟩)

/-- Control experiment. No nonempty candidate has a pattern vanishing
everywhere on the unit sphere, regardless of the extension of the data. -/
theorem candidates_empty_of_zero (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (hz : ∀ x, ‖x‖ = 1 → p.F x = 0) : p.candidates = ∅ := by
  by_contra he
  obtain ⟨D,hD,hd,u,hu⟩ := nonempty_iff_ne_empty.mpr he
  apply hu.exclude_empty hd hD (p.rellich hn) (p.freeSpace hn) (v := p.plane)
  have hs : p.scattered p.plane = 0 := sub_self _
  refine ⟨continuous_iff_continuousAt.mpr (fun x => (p.plane_analytic x).continuousAt),
    by simp, fun x _ => p.plane_analytic x,fun x _ => p.plane_pde x,?_⟩
  have hs' : p.sommerfeld p.plane = 0 := by ext x; simp [sommerfeld,hs]
  refine ⟨hs.symm ▸ tendsto_const_nhds,hs'.symm ▸ tendsto_const_nhds,
    tendsto_const_nhds.congr' ?_⟩
  filter_upwards [(isCompact_singleton (x := (0:E))).compl_mem_cocompact] with x hx
  have ne : x ≠ 0 := hx
  have norm : ‖direction x‖ = 1 := by
    rw [direction,norm_smul,Real.norm_of_nonneg (inv_nonneg.mpr (norm_nonneg _)),
      inv_mul_cancel₀ (norm_ne_zero_iff.mpr ne)]
  simp [farError,hs,hz _ norm]

end Wave
end Schiffer
