import WaveOpenObstacle
import FiniteClassical

/-! # Where the missing information lies for a nested pair

Agreement in the far field forces agreement on the whole larger exterior.
The smaller field already has zero trace on the wall of the larger
obstacle. In the open gap there must be some nonzero field, and its
entire chamber is trapped there. The two obstacles can share components.
-/

open Set Metric Filter Topology
noncomputable section

namespace Schiffer.Wave
open FiniteList

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {p : Wave E} {D J : Set E} {u v : E → ℂ}

private theorem nested_solutions (hn : 2 ≤ Module.finrank ℝ E)
    (hD : Solid D) (hJ : Solid J) (sub : D ⊆ J)
    (hu : p.Solves D u) (hv : p.Solves J v) : EqOn u v Jᶜ := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  obtain ⟨K,hK,h⟩ := mem_cocompact.mp (p.rellich hn D J u v hD hJ hu hv)
  obtain ⟨x,hx⟩ := nonempty_compl.mpr (hK.union hJ.compact).ne_univ
  have he : u =ᶠ[𝓝 x] v := by
    filter_upwards [(hK.union hJ.compact).isClosed.isOpen_compl.mem_nhds hx] with z hz
    exact h (fun h' => hz (Or.inl h'))
  exact (hu.analytic.mono (compl_subset_compl.mpr sub)).eqOn_of_preconnected_of_eventuallyEq
    hv.analytic hJ.exterior (show x ∈ Jᶜ from fun h' => hx (Or.inr h')) he

private theorem gap_chamber (hD : OpenObstacle D) (hJ : OpenObstacle J) (sub : D ⊂ J)
    (hu : p.Solves (closure D) u) (hz : ∀ z ∈ frontier J, u z = 0) :
    ∃ A ∈ chambers u, A ⊆ J \ closure D := by
  haveI : Nontrivial E := ⟨p.d,0,by intro e; simpa [e] using p.unit⟩
  have gap : (J \ closure D).Nonempty := by
    apply diff_nonempty.mpr
    intro h
    exact sub.2 (hD.regular ▸ hJ.isOpen.subset_interior_iff.mpr h)
  have nz : ∃ x ∈ J \ closure D, u x ≠ 0 := by
    by_contra! triv
    obtain ⟨x,hx⟩ := gap
    have he : u =ᶠ[𝓝 x] fun _ => 0 := by
      filter_upwards [(hJ.isOpen.sdiff isClosed_closure).mem_nhds hx] with z hz
      exact triv z hz
    have hall := hu.analytic.eqOn_of_preconnected_of_eventuallyEq analyticOnNhd_const
      hD.exterior.2 (show x ∈ (closure D)ᶜ from hx.2) he
    obtain ⟨y,hy⟩ := hu.far.nonzero.exists
    exact hy (hall (show y ∈ (closure D)ᶜ from fun h => hy (hu.zero y h)))
  obtain ⟨x,hx,hx'⟩ := nz
  let A := connectedComponentIn {z | u z ≠ 0} x
  have nonzero : ∀ z ∈ A, u z ≠ 0 := fun _ h => connectedComponentIn_subset _ _ h
  have inside : A ⊆ J := no_cross isPreconnected_connectedComponentIn hJ.isOpen
    ⟨x,mem_connectedComponentIn hx',hx.1⟩ (fun z h h' => nonzero z h' (hz z h))
  exact ⟨A,⟨⟨x,hx',rfl⟩,hJ.solid.compact.of_isClosed_subset isClosed_closure (closure_mono inside)⟩,
    fun z h => ⟨inside h,fun h' => nonzero z h (hu.zero z h')⟩⟩

/-- The observable equality, the extra wall, and a chamber of the smaller
field. Strict inclusion of closures in the interior is unnecessary. -/
theorem ClassicalField.nested (hn : 2 ≤ Module.finrank ℝ E)
    (hD : OpenObstacle D) (hJ : OpenObstacle J) (sub : D ⊂ J)
    (hu : p.ClassicalField (closure D) u) (hv : p.ClassicalField (closure J) v) :
    EqOn u v (closure J)ᶜ ∧ (∀ z ∈ frontier J, u z = 0) ∧
      ∃ A ∈ boundedChambers (closure D) u, A ⊆ J \ closure D := by
  have a := (hu.extend hn hD.solid.compact).1
  have b := (hv.extend hn hJ.solid.compact).1
  have s := closure_mono sub.1
  have e := nested_solutions hn hD.solid hJ.solid s a b
  have hz (z : E) (h : z ∈ frontier J) : (closure D)ᶜ.indicator u z = 0 := by
    have hm : z ∈ closure (closure J)ᶜ := by
      rw [closure_compl,hJ.regular]
      exact fun h' => h.2 (hJ.isOpen.interior_eq.symm ▸ h')
    exact (e.closure a.continuous b.continuous hm).trans (b.zero z h.1)
  refine ⟨?_,?_,gap_chamber hD hJ sub a hz⟩
  · intro z h
    simpa only [indicator_of_mem h,indicator_of_mem (compl_subset_compl.mpr s h)] using e h
  · intro z h
    by_cases hi : z ∈ closure D
    · have outside : z ∉ J := fun h' => h.2 (hJ.isOpen.interior_eq.symm ▸ h')
      apply hu.zero z
      exact ⟨subset_closure hi,fun hh => outside (sub.1 (hD.regular ▸ hh))⟩
    · simpa only [indicator_of_mem (show z ∈ (closure D)ᶜ from hi)] using hz z h

end Schiffer.Wave
