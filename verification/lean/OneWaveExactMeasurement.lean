import ProblemOneExact

/-! # Inclusion order and cardinality of measured forward fibers

The forward map takes a regular closed solid and returns a complex function on the
observation sphere. A classification of all matching solids gives the same inclusion
order on the actual fiber. Restricting to closures of C² open obstacles gives the
corresponding result from the open-obstacle classification alone.
-/

open Set Metric
open scoped Classical
noncomputable section

namespace Schiffer.Incidence

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- The exact-remainder measurement class and the actual forward fiber have
canonically the same solids, ordered by inclusion. -/
def measuredFiberIso (a : Incidence E) (F : E → ℂ) :
    (a.record F).measured ≃o {D : a.domain | a.farField D = (sphere (0:E) 1).restrict F} where
  toFun D := ⟨⟨D.val,F,D.property⟩,a.farField_eq _ D.property⟩
  invFun D := ⟨D.val.val,(a.mem_measured_iff D.val F).mpr D.property⟩
  left_inv _ := rfl
  right_inv _ := rfl
  map_rel_iff' := Iff.rfl

private theorem lift_closures {α : Type*} [PartialOrder α] (a : Incidence E)
    (U : α ↪o Set E) (regular : ∀ t, interior (closure (U t)) = U t)
    (S : Set a.domain) (mem : ∀ t, closure (U t) ∈ a.domain)
    (classify : ∀ D : a.domain, D ∈ S ↔ D.val ∈ closure '' range U) :
    ∃ V : α ↪o a.domain, (∀ t, (V t).val = closure (U t)) ∧ S = range V := by
  let val (t : α) : a.domain := ⟨closure (U t),mem t⟩
  have reflect (s t : α) : val s ≤ val t ↔ s ≤ t := by
    refine ⟨fun h => U.le_iff_le.mp ?_,fun h => closure_mono (U.monotone h)⟩
    change closure (U s) ⊆ closure (U t) at h
    simpa only [regular] using interior_mono h
  let V := OrderEmbedding.ofMapLEIff val reflect
  refine ⟨V,fun _ => rfl,?_⟩
  ext D
  constructor
  · intro h
    obtain ⟨_,⟨t,rfl⟩,eq⟩ := (classify D).mp h
    exact ⟨t,Subtype.ext eq⟩
  · rintro ⟨t,rfl⟩
    exact (classify _).mpr ⟨U t,⟨t,rfl⟩,rfl⟩

/-- Lift an exhaustive classification by regular open representatives to the
full domain of the forward map. Each resulting domain element is the specified
solid closure. No smoothness assumption on a competing domain element is needed. -/
theorem fiber_order_of_measured_eq {α : Type*} [PartialOrder α] (a : Incidence E)
    (F : E → ℂ) (U : α ↪o Set E) (regular : ∀ t, interior (closure (U t)) = U t)
    (list : (a.record F).measured = closure '' range U) :
    ∃ V : α ↪o a.domain, (∀ t, (V t).val = closure (U t)) ∧
      {D : a.domain | a.farField D = (sphere (0:E) 1).restrict F} = range V := by
  apply lift_closures a U regular
  · intro t
    exact ⟨F,list.symm ▸ (show closure (U t) ∈ closure '' range U from ⟨_,⟨t,rfl⟩,rfl⟩)⟩
  · intro D
    exact (a.mem_measured_iff D F).symm.trans (list ▸ Iff.rfl)

private theorem boolean_range {X : Type*} [Preorder X] {q : ℕ} (V : Set (Fin q) ↪o X)
    {S : Set X} (eq : S = range V) : S.Finite ∧ S.ncard = 2^q ∧ Nonempty (Set (Fin q) ≃o S) := by
  subst S
  refine ⟨finite_range _,?_,⟨OrderEmbedding.orderIso (f:=V)⟩⟩
  rw [ncard_range_of_injective V.injective, Nat.card_eq_fintype_card, Fintype.card_set, Fintype.card_fin]

/-- For any positive-rank construction, an exhaustive measured-solid list
yields a nonzero fiber of cardinality 2^q on the full domain. The transfer also
applies at rank zero. Both order maps use the physical subset order. -/
theorem exact_fiber_of_measured_eq (a : Incidence ℂ) {q : ℕ} (F : ℂ → ℂ)
    (U : Set (Fin q) ↪o Set ℂ) (obstacle : ∀ t, OpenObstacle (U t))
    (nz : ∃ w, ‖w‖ = 1 ∧ F w ≠ 0)
    (list : (a.record F).measured = closure '' range U) :
    let f := (sphere (0:ℂ) 1).restrict F
    let S := {D : a.domain | a.farField D = f}
    f ≠ 0 ∧ S.Finite ∧ S.ncard = 2^q ∧ Nonempty (Set (Fin q) ≃o S) ∧
      ∃ V : Set (Fin q) ↪o a.domain, (∀ t, (V t).val = closure (U t)) ∧ S = range V := by
  dsimp only
  obtain ⟨V,solid,eq⟩ := a.fiber_order_of_measured_eq F U (fun t => (obstacle t).regular) list
  obtain ⟨fin,card,iso⟩ := boolean_range V eq
  obtain ⟨w,hw,hn⟩ := nz
  exact ⟨fun h => hn (congrFun h ⟨w,mem_sphere_zero_iff_norm.mpr hw⟩),fin,card,iso,V,solid,eq⟩

/-- The closures of the open obstacles from Problem 1 inside the measured
domain. Membership uses only the geometry of the solid. -/
def openDomain (a : Incidence E) : Set a.domain := {D | OpenObstacle (interior D.val)}

private theorem regular_domain (a : Incidence E) (D : a.domain) :
    closure (interior D.val) = D.val :=
  let solid := D.property.choose_spec.2.1
  subset_antisymm (closure_minimal interior_subset solid.compact.isClosed) solid.regular

/-- Restriction to admissible open interiors commutes with taking the measured fiber. -/
theorem mem_openFiber_iff (a : Incidence E) (dim : 2 ≤ Module.finrank ℝ E)
    (D : a.domain) (F : E → ℂ) :
    D ∈ a.openDomain ∧ a.farField D = (sphere (0:E) 1).restrict F ↔
      interior D.val ∈ (a.record F).openList := by
  constructor
  · rintro ⟨op,eq⟩
    obtain ⟨_,s,u,hu,exp⟩ := (a.mem_measured_iff D F).mpr eq
    refine ⟨op,u,?_⟩
    rw [a.regular_domain D]
    exact hu.classicalField s.compact.isClosed exp
  · intro mem
    have hd := Wave.closure_mem_measured dim mem
    rw [a.regular_domain D] at hd
    exact ⟨mem.1,a.farField_eq D hd⟩

/-- The open-obstacle theorem unconditionally gives an exact fiber of the actual
observation map restricted to the C² obstacle domain. -/
theorem exact_open_fibers (a : Incidence ℂ) (q : ℕ) (hq : 0 < q) :
    ∃ f : sphere (0:ℂ) 1 → ℂ, let S := {D ∈ a.openDomain | a.farField D = f}
      f ≠ 0 ∧ S.Finite ∧ S.ncard = 2^q ∧ Nonempty (Set (Fin q) ≃o S) := by
  obtain ⟨F,u,U,fields,⟨w,hw,nz⟩,_,list,_⟩ := problem_one_exact a.k a.positive a.d a.unit q hq
  let f := (sphere (0:ℂ) 1).restrict F
  let S := {D ∈ a.openDomain | a.farField D = f}
  have member (t) : U t ∈ (a.record F).openList := ⟨(fields t).1,u,(fields t).2.1⟩
  obtain ⟨V,_,eq⟩ := lift_closures a U (fun t => (fields t).1.regular) S
    (fun t => ⟨F,Wave.closure_mem_measured (by simp) (member t)⟩) (by
      intro D
      rw [show D ∈ S ↔ interior D.val ∈ (a.record F).openList from a.mem_openFiber_iff (by simp) D F]
      constructor
      · intro h
        exact ⟨_,list ▸ h,a.regular_domain D⟩
      · rintro ⟨_,⟨t,rfl⟩,eq⟩
        rw [←eq,(fields t).1.regular]
        exact member t)
  exact ⟨f,fun h => nz (congrFun h ⟨w,mem_sphere_zero_iff_norm.mpr hw⟩),boolean_range V eq⟩

end Schiffer.Incidence
