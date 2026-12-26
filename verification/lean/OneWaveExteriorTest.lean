import WaveOpenObstacle
import FiniteClassical
import Mathlib.Analysis.Normed.Module.Ball.Homeomorph

/-! # An exterior field test for a greatest one-wave candidate

The zero extension has a unique nonzero chamber reaching infinity. Rellich
agreement and the zero boundary condition keep this chamber outside every
competing obstacle. Unique continuation makes the exterior nonzero set
dense in the fluid. Consequently a connected nonzero set certifies a greatest
candidate, as does the absence of bounded chambers or countability of the
exterior zero set.
-/

open Set Metric Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.Wave
open FiniteList

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {p : Wave E} {D J : Set E} {u : E → ℂ}

/-- Only values in the fluid enter the test. -/
def exteriorNonzero (D : Set E) (u : E → ℂ) : Set E := {x | x ∉ closure D ∧ u x ≠ 0}

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] in
private theorem exteriorNonzero_eq : exteriorNonzero D u =
    {x | (closure D)ᶜ.indicator u x ≠ 0} := by
  ext x
  by_cases hx : x ∈ closure D <;> simp [exteriorNonzero,hx]

/-- Every exterior neighborhood contains a nonzero fluid value, including
near zeros of arbitrarily high order. -/
theorem ClassicalField.exteriorNonzero_dense (hu : p.ClassicalField (closure D) u)
    (hn : 2 ≤ Module.finrank ℝ E) (hd : OpenObstacle D) :
    (closure D)ᶜ ⊆ closure (exteriorNonzero D u) := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  let v := (closure D)ᶜ.indicator u
  have hv := (hu.extend hn hd.solid.compact).1
  rw [exteriorNonzero_eq]
  intro x hx
  by_contra h
  have germ : v =ᶠ[𝓝 x] 0 := by
    filter_upwards [isClosed_closure.isOpen_compl.mem_nhds h] with y hy
    exact not_not.mp fun h' => hy (subset_closure h')
  have eq := hv.analytic.eqOn_zero_of_preconnected_of_eventuallyEq_zero hd.exterior.2 hx germ
  obtain ⟨a,ha⟩ := hv.far.nonzero.exists
  exact ha (eq (show a ∉ closure D from fun ha' => ha (hv.zero a ha')))

/-- The exterior nonzero component containing the far fluid avoids the
whole solid closure of any competing candidate. Every other component has
compact closure. The ball and the component are chosen before the rival. -/
theorem ClassicalField.exterior_chamber (hu : p.ClassicalField (closure D) u)
    (hn : 2 ≤ Module.finrank ℝ E) (hd : OpenObstacle D) :
    ∃ a ∈ exteriorNonzero D u, let C := connectedComponentIn (exteriorNonzero D u) a
      (∀ᶠ x in cocompact E, x ∈ C) ∧ (∀ J ∈ p.openList, C ⊆ (closure J)ᶜ) ∧
      ∀ x ∈ exteriorNonzero D u, x ∉ C →
        connectedComponentIn (exteriorNonzero D u) x ∈ boundedChambers (closure D) u := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  let v := (closure D)ᶜ.indicator u
  have hv : p.Solves (closure D) v := (hu.extend hn hd.solid.compact).1
  obtain ⟨R,hR,_,hfar⟩ := hv.control_ball hd.solid.compact
  let B := closedBall (0:E) R
  obtain ⟨a,ha⟩ := nonempty_compl.mpr (isCompact_closedBall (0:E) R).ne_univ
  rw [exteriorNonzero_eq]
  let N := {x | v x ≠ 0}
  let C := connectedComponentIn N a
  have far : Bᶜ ⊆ C := (outside_ball hn hR).subset_connectedComponentIn ha (fun x hx => hfar x hx)
  have sub : C ⊆ N := connectedComponentIn_subset _ _
  have op : IsOpen C := (isOpen_ne_fun hv.continuous continuous_const).connectedComponentIn
  refine ⟨a,hfar a ha,mem_of_superset (isCompact_closedBall (0:E) R).compl_mem_cocompact far,?_,?_⟩
  · rintro J ⟨hj,w,hw⟩
    have hw' := (hw.extend hn hj.solid.compact).1
    obtain ⟨K,hK,he⟩ := mem_cocompact.mp (p.rellich hn _ _ _ _ hd.solid hj.solid hv hw')
    obtain ⟨b,hb⟩ := nonempty_compl.mpr (((isCompact_closedBall (0:E) R).union hK).union
      hj.solid.compact).ne_univ
    have germ : v =ᶠ[𝓝 b] (closure J)ᶜ.indicator w := by
      filter_upwards [hK.isClosed.isOpen_compl.mem_nhds (show b ∉ K from
        fun h => hb (Or.inl (Or.inr h)))] with y hy using he hy
    exact (hv.extend_agreement hw' isClosed_closure op isPreconnected_connectedComponentIn
      (fun x hx h => sub hx (hv.zero x h)) (fun _ hx => sub hx)
      (far (fun h => hb (Or.inl (Or.inl h)))) (fun h => hb (Or.inr h)) germ).1
  · intro x hx hout
    refine ⟨⟨x,hx,rfl⟩,(isCompact_closedBall (0:E) R).of_isClosed_subset isClosed_closure
      (closure_minimal ?_ isClosed_closedBall)⟩
    intro y hy
    by_contra hy'
    have e := (connectedComponentIn_eq hy).trans (connectedComponentIn_eq (far hy')).symm
    exact hout (e ▸ mem_connectedComponentIn hx)

/-- Any part of a rival protruding into the reference fluid is approximated
inside the rival itself by points in bounded chambers of the reference field. -/
theorem ClassicalField.protrusion_subset_chamber_closure (hu : p.ClassicalField (closure D) u)
    (hn : 2 ≤ Module.finrank ℝ E) (hd : OpenObstacle D) (hj : J ∈ p.openList) :
    J \ closure D ⊆ closure (J ∩ ⋃₀ boundedChambers (closure D) u) := by
  obtain ⟨a,_,_,avoid,bounded⟩ := hu.exterior_chamber hn hd
  have incl : J ∩ exteriorNonzero D u ⊆ J ∩ ⋃₀ boundedChambers (closure D) u := by
    rintro x ⟨hx,hxN⟩
    have hout : x ∉ connectedComponentIn (exteriorNonzero D u) a :=
      fun hc => avoid J hj hc (subset_closure hx)
    exact ⟨hx,mem_sUnion.mpr ⟨_,bounded x hxN hout,mem_connectedComponentIn hxN⟩⟩
  exact fun x hx => closure_mono incl (hj.1.isOpen.inter_closure
    ⟨hx.1,hu.exteriorNonzero_dense hn hd hx.2⟩)

/-- If the exterior nonzero set is preconnected, the reference obstacle
contains every open candidate. Density follows from the field equation. -/
theorem ClassicalField.greatest_of_exterior_preconnected (hu : p.ClassicalField (closure D) u)
    (hn : 2 ≤ Module.finrank ℝ E) (hd : OpenObstacle D)
    (hc : IsPreconnected (exteriorNonzero D u)) : IsGreatest p.openList D := by
  obtain ⟨a,ha,_,avoid,_⟩ := hu.exterior_chamber hn hd
  rw [hc.connectedComponentIn ha] at avoid
  refine ⟨⟨hd,u,hu⟩,?_⟩
  intro J hj
  rw [← hd.regular]
  apply hj.1.isOpen.subset_interior_iff.mpr
  intro x hx
  by_contra h
  obtain ⟨y,hyJ,hy⟩ := mem_closure_iff.mp (hu.exteriorNonzero_dense hn hd h) J hj.1.isOpen hx
  exact avoid J hj hy (subset_closure hyJ)

/-- Preconnectedness of the exterior nonzero set is equivalent to the
absence of bounded chambers. There is always nonzero fluid near infinity. -/
theorem ClassicalField.exterior_preconnected_iff_no_boundedChambers (hu : p.ClassicalField (closure D) u)
    (hn : 2 ≤ Module.finrank ℝ E) (hd : OpenObstacle D)
    : IsPreconnected (exteriorNonzero D u) ↔ boundedChambers (closure D) u = ∅ := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  obtain ⟨a,ha,hfar,_,bounded⟩ := hu.exterior_chamber hn hd
  constructor
  · intro hc
    apply eq_empty_iff_forall_notMem.mpr
    rintro A ⟨⟨x,hx,rfl⟩,compact⟩
    rw [← exteriorNonzero_eq] at compact
    have hxN : x ∈ exteriorNonzero D u := by rwa [exteriorNonzero_eq]
    rw [hc.connectedComponentIn hxN] at compact
    rw [hc.connectedComponentIn ha] at hfar
    obtain ⟨z,hz,hz'⟩ := (hfar.and compact.compl_mem_cocompact).exists
    exact hz' (subset_closure hz)
  intro hempty
  have eq : exteriorNonzero D u = connectedComponentIn (exteriorNonzero D u) a := by
    refine Subset.antisymm ?_ (connectedComponentIn_subset _ _)
    intro x hx
    by_contra h
    have hmem := bounded x hx h
    rw [hempty] at hmem
    exact hmem
  rw [eq]
  exact isPreconnected_connectedComponentIn

/-- A field with no bounded nonzero chambers certifies the greatest candidate. -/
theorem ClassicalField.greatest_of_no_boundedChambers (hu : p.ClassicalField (closure D) u)
    (hn : 2 ≤ Module.finrank ℝ E) (hd : OpenObstacle D)
    (hempty : boundedChambers (closure D) u = ∅) : IsGreatest p.openList D :=
  hu.greatest_of_exterior_preconnected hn hd
    ((hu.exterior_preconnected_iff_no_boundedChambers hn hd).mpr hempty)

omit [FiniteDimensional ℝ E] in
private theorem ball_sdiff_countable (hn : 2 ≤ Module.finrank ℝ E) {Z : Set E}
    (hz : Z.Countable) (x : E) {r : ℝ} (hr : 0 < r) : IsPreconnected (ball x r \ Z) := by
  let e : E ≃ₜ ball x r := Homeomorph.unitBall.trans
    (OpenPartialHomeomorph.unitBallBall x r hr).toHomeomorphSourceTarget
  let f : E → E := Subtype.val ∘ e
  have hf : Continuous f := continuous_subtype_val.comp e.continuous
  have hc := hz.preimage (Subtype.val_injective.comp e.injective : Function.Injective f)
  have pre := (hc.isConnected_compl_of_one_lt_rank
    (Module.one_lt_rank_of_one_lt_finrank hn)).2.image f hf.continuousOn
  have eq : f '' (f ⁻¹' Z)ᶜ = ball x r \ Z := by
    ext y
    constructor
    · rintro ⟨b,hb,rfl⟩
      exact ⟨(e b).property,hb⟩
    · rintro ⟨hy,hy'⟩
      obtain ⟨b,hb⟩ := e.surjective ⟨y,hy⟩
      have he : f b = y := congrArg Subtype.val hb
      exact ⟨b,fun h => hy' (he ▸ h : y ∈ Z),he⟩
  rwa [eq] at pre

/-- Removing countably many exterior zeros cannot disconnect the fluid in
real dimension at least two. A ball about each zero still has a connected,
dense set of nonzero points. -/
theorem ClassicalField.exterior_preconnected_of_countable_zeros
    (hu : p.ClassicalField (closure D) u) (hn : 2 ≤ Module.finrank ℝ E)
    (hd : OpenObstacle D) (hz : {x | x ∉ closure D ∧ u x = 0}.Countable) :
    IsPreconnected (exteriorNonzero D u) := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  let Z := {x | x ∉ closure D ∧ u x = 0}
  let N := exteriorNonzero D u
  let v := (closure D)ᶜ.indicator u
  have hv : p.Solves (closure D) v := (hu.extend hn hd.solid.compact).1
  obtain ⟨a,ha,_,_,_⟩ := hu.exterior_chamber hn hd
  let C := connectedComponentIn N a
  have hNv : N = {y | v y ≠ 0} := exteriorNonzero_eq
  have comp : ChamberCost.IsChamber v C := by
    refine ⟨a,?_,?_⟩
    · rw [← show a ∈ N ↔ v a ≠ 0 from Set.ext_iff.mp hNv a]
      exact ha
    · rw [← hNv]
  have sub : C ⊆ N := connectedComponentIn_subset _ _
  have loc {x : E} (hx : x ∈ (closure D)ᶜ) (hcl : x ∈ closure C) :
      x ∈ interior (closure C) := by
    obtain ⟨r,hr,hball⟩ := Metric.mem_nhds_iff.mp (isClosed_closure.isOpen_compl.mem_nhds hx)
    obtain ⟨z,hzB,hzC⟩ := mem_closure_iff.mp hcl _ isOpen_ball (mem_ball_self hr)
    have valid : ball x r \ Z ⊆ N := fun y hy => ⟨hball hy.1,fun h => hy.2 ⟨hball hy.1,h⟩⟩
    have hzN := sub hzC
    have hzn : z ∈ ball x r \ Z := ⟨hzB,fun h => hzN.2 h.2⟩
    have incl : ball x r \ Z ⊆ C := by
      change _ ⊆ connectedComponentIn N a
      rw [connectedComponentIn_eq hzC]
      exact (ball_sdiff_countable hn hz x hr).subset_connectedComponentIn hzn valid
    apply isOpen_ball.subset_interior_iff.mpr _ (mem_ball_self hr)
    exact fun y hy => closure_mono incl (isOpen_ball.inter_closure ⟨hy,hz.dense_compl ℝ y⟩)
  have cover : (closure D)ᶜ ⊆ interior (closure C) := by
    apply hd.exterior.2.subset_of_closure_inter_subset isOpen_interior
      ⟨a,ha.1,loc ha.1 (subset_closure (mem_connectedComponentIn ha))⟩
    exact fun x hx => loc hx.2 (closure_minimal interior_subset isClosed_closure hx.1)
  have eq : N = C := by
    apply Subset.antisymm _ sub
    intro x hx
    exact comp.mem_of_mem_closure hv.continuous (interior_subset (cover hx.1))
      ((Set.ext_iff.mp hNv x).mp hx)
  change IsPreconnected N
  rw [eq]
  exact isPreconnected_connectedComponentIn

/-- A countable exterior zero set is a sufficient one-wave upper test. -/
theorem ClassicalField.greatest_of_countable_exterior_zeros (hu : p.ClassicalField (closure D) u)
    (hn : 2 ≤ Module.finrank ℝ E) (hd : OpenObstacle D)
    (hz : {x | x ∉ closure D ∧ u x = 0}.Countable) : IsGreatest p.openList D :=
  hu.greatest_of_exterior_preconnected hn hd (hu.exterior_preconnected_of_countable_zeros hn hd hz)

/-- For a planar field it suffices to check the singular exterior zeros.
At every other exterior zero the real inverse function theorem gives an
isolating neighborhood, and second countability counts these zeros. -/
theorem ClassicalField.greatest_of_countable_singular_zeros (hu : p.ClassicalField (closure D) u)
    (hn : 2 ≤ Module.finrank ℝ E) (hd : OpenObstacle D)
    (hs : {x | x ∉ closure D ∧ u x = 0 ∧ ¬ Function.Bijective (fderiv ℝ u x)}.Countable) :
    IsGreatest p.openList D := by
  let R := {x | x ∉ closure D ∧ u x = 0 ∧ Function.Bijective (fderiv ℝ u x)}
  haveI : DiscreteTopology R := by
    apply discreteTopology_iff_singleton_mem_nhds.mpr
    intro x
    obtain ⟨hx,hzero,hreg⟩ := x.property
    let e : E ≃L[ℝ] ℂ :=
      (LinearEquiv.ofBijective (fderiv ℝ u x).toLinearMap hreg).toContinuousLinearEquiv
    have der : HasStrictFDerivAt u (e : E →L[ℝ] ℂ) x :=
      ((hu.regular x hx).contDiffAt (isClosed_closure.isOpen_compl.mem_nhds hx)).hasStrictFDerivAt
        (by decide)
    let f := der.toOpenPartialHomeomorph u
    have hx' : (x : E) ∈ f.source := der.mem_toOpenPartialHomeomorph_source
    have near : ∀ᶠ y : R in 𝓝 x, (y : E) ∈ f.source :=
      continuous_subtype_val.continuousAt (f.open_source.mem_nhds hx')
    filter_upwards [near] with y hy
    exact Subtype.ext (f.injOn hy hx' (y.property.2.1.trans hzero.symm))
  have hr : R.Countable := Set.countable_coe_iff.mp
    (TopologicalSpace.separableSpace_iff_countable.mp inferInstance)
  apply hu.greatest_of_countable_exterior_zeros hn hd
  apply (hr.union hs).mono
  rintro x ⟨hx,hzero⟩
  by_cases h : Function.Bijective (fderiv ℝ u x)
  · exact Or.inl ⟨hx,hzero,h⟩
  · exact Or.inr ⟨hx,hzero,h⟩

end Schiffer.Wave
