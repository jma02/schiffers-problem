import FiniteWallExpansion
import FiniteGraphCharts
import FinitePhysicalCost

/-!
# Finite data fibers for one incident plane wave

This file connects the physical problem to the comparison proof. The
only analytic input to the expansion version is a boundary estimate for
one solution. Rellich uniqueness, empty-space uniqueness, the topology of
the solids, and a positive chamber cost are proved in the imported files.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

open FiniteList
namespace Wave

variable {p : Wave E}

/-- Pairwise continuation at accessible walls, quantified over solutions
of the physical problem. -/
def WallContact (p : Wave E) : Prop :=
  ∀ (D J : Set E) (u v : E → ℂ) (a : E), Solid D → Solid J →
    p.Solves D u → p.Solves J v → EqOn u v (sea a {D,J}) → Contact a D J

theorem contact_of_expansion (h : p.BoundaryExpansion) : p.WallContact := by
  intro D J u v a hD hJ hd hj he
  apply closure_eq_iff_isClosed.mp
  apply Subset.antisymm _ subset_closure
  intro q hq
  obtain ⟨H,A,c,ha,_,hf,hg⟩ := exists_simultaneous_graph_cylinder hD hJ hq
  exact ⟨closure_minimal inter_subset_left isClosed_frontier hq,
    contact_in_chart h hD hJ hd hj he hq c A ha hf hg⟩

/-- After selecting an arbitrary attainable field there is a common
compact envelope, with an exact description of every matching extension. -/
theorem physical_reduction (hn : 2 ≤ Module.finrank ℝ E) (hc : p.WallContact)
    (hne : p.candidates.Nonempty) :
    ∃ r : Data E, r.fiber = p.candidates ∧ IsCompact r.region ∧
      (∀ x ∉ r.region, r.profile x ≠ 0) ∧ Regular r ∧
      (∀ D ∈ r.fiber, D.Nonempty ∧ Solid D ∧ p.Solves D (r.field D)) := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  obtain ⟨r,hk,hfar,hmatch⟩ := reduction hn hne (p.rellich hn) (p.freeSpace hn)
  have hs (D : Set E) (hd : D ∈ r.fiber) := (hmatch D _).mp (Data.field_spec hd)
  refine ⟨r,?_,hk,hfar,⟨?_,?_⟩,hs⟩
  · ext D
    constructor
    · intro h
      exact ⟨(hs _ h).1,(hs _ h).2.1,_,(hs _ h).2.2⟩
    · rintro ⟨hD,hd,u,hu⟩
      exact ⟨u,(hmatch _ _).mpr ⟨hD,hd,hu⟩⟩
  · exact fun D hd => shape_of_solid (hs _ hd).2.1
  · intro D hd J hj
    have hm := Data.field_spec hd
    have hn' := Data.field_spec hj
    apply hc D J _ _ _ (hs _ hd).2.1 (hs _ hj).2.1 (hs _ hd).2.2 (hs _ hj).2.2
    have ha : r.anchor ∈ fluid {D,J} := by
      intro T ht
      rcases Finset.mem_insert.mp ht with rfl | ht
      · exact hm.outside
      · obtain rfl := Finset.mem_singleton.mp ht
        exact hn'.outside
    exact (hm.agree hn' sea_conn (sea_anchor ha) (fun _ hx => sea_sub hx D (by simp))
      (fun _ hx => sea_sub hx J (by simp))).mono subset_closure

/-- The compact set K is shared by all candidates. The optional sharp
comparison gives a second capacity bound for the same K and fields. -/
theorem physical_bounds [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]
    (hn : 2 ≤ Module.finrank ℝ E) (hc : p.WallContact) (hne : p.candidates.Nonempty) :
    ∃ (K : Set E) (u : Set E → E → ℂ), IsCompact K ∧
      (∀ D ∈ p.candidates, D ⊆ K ∧ p.Solves D (u D)) ∧
      ListResult p.candidates u (physicalCapacity μ K p.k) ∧
      (∀ c > 0, Quadratures.DirichletVolumeComparison μ c →
        ListResult p.candidates u (⌈μ.real K / (2 * (c / p.k ^ Module.finrank ℝ E))⌉₊ - 1)) := by
  obtain ⟨r,eq,hk,hfar,hr,h⟩ := physical_reduction hn hc hne
  rw [← eq]
  exact ⟨r.region,r.field,hk,fun _ hd => ⟨(Data.field_spec hd).confined,(h _ hd).2.2⟩,
    physical_finite_list μ hr hn hk hfar h,
    fun _ hpos hFK => physical_finite_list_of_FaberKrahn μ hr hn hk hfar h hpos hFK⟩

/-- Both candidate counts and the field witnessing the logarithmic chamber
bound. This applies to unattainable data too, with the empty list. -/
theorem finite_list_of_contact (hn : 2 ≤ Module.finrank ℝ E) (hc : p.WallContact) :
    ∃ (u : Set E → E → ℂ) (m : ℕ), (∀ D ∈ p.candidates, p.Solves D (u D)) ∧
      ListResult p.candidates u m := by
  rcases p.candidates.eq_empty_or_nonempty with he | hne
  · rw [he]
    refine ⟨0,0,by simp,?_⟩
    constructor <;> simp [connectedMembers]
  letI : MeasurableSpace E := borel E
  letI : BorelSpace E := ⟨rfl⟩
  obtain ⟨K,u,_,hu,h,_⟩ := physical_bounds Measure.addHaar hn hc hne
  exact ⟨u,_,fun _ hd => (hu _ hd).2,h⟩

/-- The one-wall gradient expansion implies the finite-list theorem with
the inclusion-minimal witness and the separate connected bound. -/
theorem finite_list_of_expansion (hn : 2 ≤ Module.finrank ℝ E) (h : p.BoundaryExpansion) :
    ∃ (u : Set E → E → ℂ) (m : ℕ), (∀ D ∈ p.candidates, p.Solves D (u D)) ∧
      ListResult p.candidates u m :=
  finite_list_of_contact hn (contact_of_expansion h)

end Wave
end Schiffer
