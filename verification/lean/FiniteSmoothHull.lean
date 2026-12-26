import FiniteFields

/-!
# Whole owners on the frontier of the common exterior

If the owners of each frontier point share the same material component,
that entire component has an exterior collar in the anchored sea. Every
component of the filled union meets this frontier and hence is one of the
original owner components. These collars supply the local field donors.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

section Geometry

variable {X : Type*} [TopologicalSpace X]
  {a q : X} {S : Finset (Set X)} {D : Set X}

/-- At each frontier point all owners have one and the same material component. -/
def WholeOwners (a : X) (S : Finset (Set X)) : Prop :=
  ∀ q ∈ frontier (sea a S), ∀ D ∈ owners S q, ∀ J ∈ owners S q,
    connectedComponentIn D q = connectedComponentIn J q

/-- Local connectedness on the fluid side identifies the exterior of an owner
piece near the frontier point with the anchored sea. -/
theorem whole_owner_germ (shape : ∀ J ∈ S, Shape J) (same : WholeOwners a S)
    (hq : q ∈ frontier (sea a S)) (hd : D ∈ owners S q) :
    ∀ᶠ y in 𝓝 q, y ∈ connectedComponentIn D q ∨ y ∈ sea a S := by
  obtain ⟨hD,hqD⟩ := mem_owners.mp hd
  have near : ∀ᶠ y in 𝓝 q, ∀ J ∈ S, y ∈ J → y ∈ connectedComponentIn D q := by
    apply (eventually_all_finset S).mpr
    intro J hj
    by_cases hqJ : q ∈ J
    · rw [same q hq D hd J (mem_owners.mpr ⟨hj,hqJ⟩)]
      exact (shape J hj).pieceOpen q hqJ
    filter_upwards [(shape J hj).closed.isOpen_compl.mem_nhds hqJ] with y hy
    exact fun hyJ => (hy hyJ).elim
  have hcl := frontier_subset_closure hq
  obtain ⟨W,hw,hW,hconn⟩ := (shape D hD).localFluid q
    (wall_of_owner hD (shape D hD).closed hcl hqD) _ near
  obtain ⟨z,hzW,hz⟩ := mem_closure_iff_nhds.mp hcl _ hw
  have sub : W ∩ Dᶜ ⊆ sea a S := by
    unfold sea
    rw [connectedComponentIn_eq hz]
    apply hconn.subset_connectedComponentIn ⟨hzW,sea_sub hz D hD⟩
    rintro y ⟨hyW,hyD⟩ J hj hyJ
    exact hyD (connectedComponentIn_subset D q (hW hyW J hj hyJ))
  filter_upwards [hw] with y hy
  by_cases hyD : y ∈ D
  · exact Or.inl (hW hy D hD hyD)
  · exact Or.inr (sub ⟨hy,hyD⟩)

variable [LocallyConnectedSpace X]

/-- The collar extends around the entire connected wall, even when some
members of the family miss that wall. -/
theorem whole_owner_collar (shape : ∀ J ∈ S, Shape J) (same : WholeOwners a S)
    (hq : q ∈ frontier (sea a S)) (hd : D ∈ owners S q) :
    connectedComponentIn D q ⊆ interior (connectedComponentIn D q ∪ sea a S) := by
  let B := connectedComponentIn D q
  obtain ⟨hD,hqD⟩ := mem_owners.mp hd
  have closedB : IsClosed B := closed_piece (shape D hD).closed hqD
  have hqB : q ∈ frontier B := piece_frontier_mem (shape D hD)
    (wall_of_owner hD (shape D hD).closed (frontier_subset_closure hq) hqD)
  have side (x : X) (hx : x ∈ frontier B) :
      x ∈ interior (B ∪ sea a S) ↔ x ∈ closure (sea a S) := by
    constructor
    · intro h
      apply mem_closure_iff_nhds.mpr
      intro N hn
      rw [frontier_eq_closure_inter_closure] at hx
      obtain ⟨z,⟨hz,hz'⟩,hzB⟩ := mem_closure_iff_nhds.mp hx.2 _
        (inter_mem hn (mem_interior_iff_mem_nhds.mp h))
      exact ⟨z,hz,hz'.resolve_left hzB⟩
    · intro hcl
      have hxB := closedB.frontier_subset hx
      have hxD := connectedComponentIn_subset D q hxB
      have fx : x ∈ frontier (sea a S) := by
        rw [(sea_open _ fun J hj => (shape J hj).closed).frontier_eq]
        exact ⟨hcl,fun h => sea_sub h D hD hxD⟩
      apply mem_interior_iff_mem_nhds.mpr
      rw [show B = connectedComponentIn D x from connectedComponentIn_eq hxB]
      exact whole_owner_germ shape same fx (mem_owners.mpr ⟨hD,hxD⟩)
  have wall := propagate ((shape D hD).pieceFrontier q hqD) isOpen_interior
    isClosed_closure hqB ((side q hqB).mpr (frontier_subset_closure hq)) side
  intro x hx
  by_cases hi : x ∈ interior B
  · exact interior_mono subset_union_left hi
  · exact wall ⟨subset_closure hx,hi⟩

/-- The piece of every owner of a frontier point is a whole component of
the filled solid. -/
theorem whole_owner_component (shape : ∀ J ∈ S, Shape J) (same : WholeOwners a S)
    (hq : q ∈ frontier (sea a S)) (hd : D ∈ owners S q) :
    connectedComponentIn (sea a S)ᶜ q = connectedComponentIn D q := by
  let B := connectedComponentIn D q
  let K := (sea a S)ᶜ
  obtain ⟨hD,hqD⟩ := mem_owners.mp hd
  have subD : D ⊆ K := fun _ hx h => sea_sub h D hD hx
  have hqB := mem_connectedComponentIn hqD
  have collar := whole_owner_collar shape same hq hd
  have near (x : X) (hx : x ∈ connectedComponentIn K q) :
      x ∈ interior (B ∪ sea a S) ↔ x ∈ B :=
    ⟨fun h => (interior_subset h).resolve_right (connectedComponentIn_subset K q hx),
      fun h => collar h⟩
  have all := propagate isPreconnected_connectedComponentIn isOpen_interior
    (closed_piece (shape D hD).closed hqD) (mem_connectedComponentIn (subD hqD))
    (collar hqB) near
  exact Subset.antisymm (fun x hx => (near x hx).mp (all hx)) (connectedComponentIn_mono q subD)

variable [PreconnectedSpace X]

/-- Every component of a proper closed set in a locally connected preconnected space
meets its frontier. Interior points have connected neighborhoods in the set. -/
private theorem component_hits_frontier {K : Set X} (hc : IsClosed K) {x : X}
    (hx : x ∈ K) (ha : a ∉ K) : ∃ q ∈ connectedComponentIn K x, q ∈ frontier K := by
  let C := connectedComponentIn K x
  have hC : IsClosed C := closed_piece hc hx
  have proper : C ≠ univ := fun he => ha (connectedComponentIn_subset K x (show a ∈ C by rw [he]; exact mem_univ a))
  obtain ⟨q,hq⟩ := nonempty_frontier_iff.mpr ⟨⟨x,mem_connectedComponentIn hx⟩,proper⟩
  have hqC := hC.frontier_subset hq
  refine ⟨q,hqC,subset_closure (connectedComponentIn_subset K x hqC),?_⟩
  intro hqK
  apply hq.2 (mem_interior_iff_mem_nhds.mpr ?_)
  rw [connectedComponentIn_eq hqC]
  exact connectedComponentIn_mem_nhds (mem_interior_iff_mem_nhds.mp hqK)

/-- Each filled-solid component is an original whole component, with a witness
on the sea frontier and a donor collar covering that whole component. -/
theorem whole_owner_carrier (shape : ∀ J ∈ S, Shape J) (same : WholeOwners a S)
    (ha : a ∈ fluid S) {x : X} (hx : x ∈ (sea a S)ᶜ) :
    ∃ q ∈ frontier (sea a S), ∃ D ∈ owners S q,
      connectedComponentIn (sea a S)ᶜ x = connectedComponentIn D q ∧
      connectedComponentIn D q ⊆ interior (connectedComponentIn D q ∪ sea a S) := by
  have closedK := (sea_open a (fun J hj => (shape J hj).closed)).isClosed_compl
  obtain ⟨q,hqK,hq⟩ := component_hits_frontier closedK hx (not_not_intro (sea_anchor ha))
  rw [frontier_compl] at hq
  obtain ⟨D,hD,hqD⟩ := occupied_frontier (fun J hj => (shape J hj).closed) hq
  have hd := mem_owners.mpr (And.intro hD hqD)
  exact ⟨q,hq,D,hd,(connectedComponentIn_eq hqK).trans (whole_owner_component shape same hq hd),
    whole_owner_collar shape same hq hd⟩

/-- Any common fluid pocket outside the sea forces two distinct component owners
somewhere on the sea frontier. -/
theorem whole_owner_sea_eq_fluid (shape : ∀ J ∈ S, Shape J) (same : WholeOwners a S)
    (ha : a ∈ fluid S) : sea a S = fluid S := by
  apply Subset.antisymm sea_sub
  intro x hx
  by_contra hsea
  obtain ⟨q,_,D,hd,eq,_⟩ := whole_owner_carrier shape same ha hsea
  have hxB : x ∈ connectedComponentIn D q := eq ▸ mem_connectedComponentIn hsea
  exact hx D (mem_owners.mp hd).1 (connectedComponentIn_subset D q hxB)

end Geometry

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] {S : Finset (Set X)}

/-- A finite family with a single whole component owner at each frontier
point has a matching filled union. The field uses its common value on the
anchored sea and zero on each carrier. -/
theorem Data.whole_owner_hull {r : Data X} (valid : ∀ D ∈ S, D ∈ r.fiber)
    (shape : ∀ D ∈ S, Shape D) (ne : S.Nonempty) (same : WholeOwners r.anchor S) :
    (sea r.anchor S)ᶜ ∈ r.fiber := by
  obtain ⟨M,hm⟩ := ne
  let U := sea r.anchor S
  let K := Uᶜ
  let u := U.indicator (r.field M)
  have anchor := far_fluid valid r.remote
  have op : IsOpen U := sea_open _ (closed_family valid)
  refine ⟨u,match_of_local (fun y hy => by_contra fun h => hy (far_sea valid h))
    (by simpa only [compl_compl] using (sea_conn (a := r.anchor) (S := S))) ?_⟩
  intro x
  by_cases hx : x ∈ U
  · refine ⟨M,_,field_spec (valid M hm),?_⟩
    filter_upwards [op.mem_nhds hx] with y hy
    exact ⟨⟨fun h => (h hy).elim,fun h => (sea_sub hy M hm h).elim⟩,indicator_of_mem hy _⟩
  obtain ⟨q,hq,D,hd,eq,collar⟩ := whole_owner_carrier shape same anchor hx
  have hD := (mem_owners.mp hd).1
  have hxB : x ∈ connectedComponentIn D q := eq ▸ mem_connectedComponentIn hx
  have agree := (field_spec (valid M hm)).agree (field_spec (valid D hD)) sea_conn
    (sea_anchor anchor) (fun _ hy => sea_sub hy M hm) (fun _ hy => sea_sub hy D hD)
  refine ⟨D,_,field_spec (valid D hD),?_⟩
  filter_upwards [mem_interior_iff_mem_nhds.mp (collar hxB)] with y hy
  rcases hy with hyB | hyU
  · have hyD := connectedComponentIn_subset D q hyB
    have hyK : y ∉ U := fun h => sea_sub h D hD hyD
    exact ⟨iff_of_true hyK hyD,(indicator_of_notMem hyK _).trans ((field_spec (valid D hD)).zero y hyD).symm⟩
  · exact ⟨⟨fun h => (h hyU).elim,fun h => (sea_sub hyU D hD h).elim⟩,
      (indicator_of_mem hyU _).trans (agree (subset_closure hyU))⟩

end Schiffer.FiniteList
