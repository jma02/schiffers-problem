import FiniteGeometry

/-!
# From a local wall to an entire exposed component

The analytic input is local. At a limit of exposed agreement points the
walls cannot start to split. All propagation over a connected boundary,
identification of the material component and exposure of its outside collar
for a finite subfamily are proved here.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList
variable {X : Type*} [TopologicalSpace X] {a q : X} {D J B U C L : Set X}
  {S : Finset (Set X)}

theorem propagate (hc : IsPreconnected L) (ho : IsOpen U) (hC : IsClosed C)
    (hx : q ∈ L) (hu : q ∈ U) (he : ∀ x ∈ L, x ∈ U ↔ x ∈ C) : L ⊆ U := by
  intro x hx'
  by_contra hn
  have cover : L ⊆ U ∪ Cᶜ := by
    intro y hy
    by_cases h : y ∈ U
    · exact Or.inl h
    · exact Or.inr (mt (he y hy).mpr h)
  obtain ⟨y,hy,hyU,hyC⟩ := hc U Cᶜ ho hC.isOpen_compl cover ⟨q,hx,hu⟩
    ⟨x,hx',mt (he x hx').mpr hn⟩
  exact hyC ((he y hy).mp hyU)

/-- On an open neighborhood the two exteriors both agree with the
component from infinity. No equality in trapped common fluid is used. -/
def localSides (a : X) (D J : Set X) : Set X :=
  interior {y | (y ∉ D ↔ y ∈ sea a {D,J}) ∧ (y ∉ J ↔ y ∈ sea a {D,J})}

def Contact (a : X) (D J : Set X) : Prop :=
  IsClosed (frontier D ∩ localSides a D J)

theorem localSides_symm (a : X) (D J : Set X) : localSides a D J = localSides a J D := by
  unfold localSides
  rw [show ({D,J} : Finset (Set X)) = {J,D} by ext; simp [or_comm]]
  congr 1
  ext
  exact and_comm

theorem localSides_of_patch (hD : D ∈ S) (hJ : J ∈ S)
    (h₁ : ∀ᶠ y in 𝓝 q, y ∉ D ↔ y ∈ sea a S)
    (h₂ : ∀ᶠ y in 𝓝 q, y ∉ J ↔ y ∈ sea a S) : q ∈ localSides a D J := by
  apply mem_interior_iff_mem_nhds.mpr
  have ss : ({D,J} : Finset (Set X)) ⊆ S := by
    intro K hK
    simp only [Finset.mem_insert, Finset.mem_singleton] at hK
    rcases hK with rfl | rfl <;> assumption
  filter_upwards [h₁,h₂] with y hy hy'
  exact ⟨⟨fun h => sea_anti a ss (hy.mp h), fun h => sea_sub h D (by simp)⟩,
         ⟨fun h => sea_anti a ss (hy'.mp h), fun h => sea_sub h J (by simp)⟩⟩

theorem piece_near (hd : Shape D) {x : X} (hx : x ∈ connectedComponentIn D q) :
    ∀ᶠ y in 𝓝 x, y ∈ D → y ∈ connectedComponentIn D q := by
  rw [connectedComponentIn_eq hx]
  exact hd.pieceOpen x (connectedComponentIn_subset _ _ hx)

theorem piece_frontier_sub (hd : Shape D) (hq : q ∈ D) :
    frontier (connectedComponentIn D q) ⊆ frontier D := by
  intro x hx
  have hB := (closed_piece hd.closed hq).frontier_subset hx
  rw [hd.closed.frontier_eq]
  refine ⟨connectedComponentIn_subset _ _ hB,fun hi => hx.2 ?_⟩
  apply mem_interior_iff_mem_nhds.mpr
  filter_upwards [mem_interior_iff_mem_nhds.mp hi,piece_near hd hB] with y hy hy'
  exact hy' hy

theorem piece_frontier_mem (hd : Shape D) (h : q ∈ frontier D) :
    q ∈ frontier (connectedComponentIn D q) := by
  have hq := hd.closed.frontier_subset h
  refine ⟨subset_closure (mem_connectedComponentIn hq),?_⟩
  exact fun hi => h.2 (interior_mono (connectedComponentIn_subset D q) hi)

/-- The entire component is contained in the other solid. The last step
uses connectedness of the *other exterior*, not convexity of the component. -/
theorem piece_sub_of_contact (hd : Shape D) (hj : Shape J) (ha : a ∉ D) (ha' : a ∉ J)
    (hq : q ∈ frontier D) (hs : q ∈ localSides a D J) (hc : Contact a D J) :
    connectedComponentIn D q ⊆ J := by
  have hqd := hd.closed.frontier_subset hq
  have hC : frontier (connectedComponentIn D q) ⊆ localSides a D J := by
    apply propagate (hd.pieceFrontier q hqd) isOpen_interior hc (piece_frontier_mem hd hq) hs
    exact fun _ hx => ⟨fun h => ⟨piece_frontier_sub hd hqd hx,h⟩,fun h => h.2⟩
  have havoid : Jᶜ ⊆ (connectedComponentIn D q)ᶜ := by
    refine no_cross hj.exterior (closed_piece hd.closed hqd).isOpen_compl
      ⟨a,ha',fun h => ha (connectedComponentIn_subset D q h)⟩ ?_
    rw [frontier_compl]
    intro x hx hxJ
    have hg := (interior_subset (hC hx)).2.mp hxJ
    exact sea_sub hg D (by simp) (hd.closed.frontier_subset (piece_frontier_sub hd hqd hx))
  exact fun _ hx => by_contra fun h => havoid h hx

theorem same_piece (hd : Shape D) (hj : Shape J) (ha : a ∉ D) (ha' : a ∉ J)
    (hq : q ∈ frontier D) (hq' : q ∈ frontier J) (hs : q ∈ localSides a D J)
    (hc : Contact a D J) (hc' : Contact a J D) :
    connectedComponentIn D q = connectedComponentIn J q := by
  apply Subset.antisymm
  · exact isPreconnected_connectedComponentIn.subset_connectedComponentIn
      (mem_connectedComponentIn (hd.closed.frontier_subset hq))
      (piece_sub_of_contact hd hj ha ha' hq hs hc)
  · exact isPreconnected_connectedComponentIn.subset_connectedComponentIn
      (mem_connectedComponentIn (hj.closed.frontier_subset hq'))
      (piece_sub_of_contact hj hd ha' ha hq' ((localSides_symm a D J) ▸ hs) hc')

/-- If the family shares the component B, its joint exterior comes all the
way around B as soon as it reaches one point of its wall. -/
theorem outside_collar (h : ∀ J ∈ S, Shape J) (hd : D ∈ S)
    (hq : q ∈ frontier D) (hreach : q ∈ closure (sea a S))
    (hB : ∀ J ∈ S, connectedComponentIn J q = B) :
    B ⊆ interior (B ∪ sea a S) := by
  have shape := h D hd
  have hqD := shape.closed.frontier_subset hq
  have he := hB D hd
  have hclosed : IsClosed B := he ▸ closed_piece shape.closed hqD
  have hconn : IsPreconnected (frontier B) := he ▸ shape.pieceFrontier q hqD
  have hqB : q ∈ frontier B := he ▸ piece_frontier_mem shape hq
  have hBD : B ⊆ D := he ▸ connectedComponentIn_subset D q
  have hlocal (x : X) (hx : x ∈ frontier B) :
      x ∈ interior (B ∪ sea a S) ↔ x ∈ closure (sea a S) := by
    constructor
    · intro hx'
      rw [frontier_eq_closure_inter_closure] at hx
      apply mem_closure_iff_nhds.mpr
      intro N hN
      obtain ⟨z,⟨hz,hz'⟩,hzB⟩ := mem_closure_iff_nhds.mp hx.2 _
        (inter_mem hN (mem_interior_iff_mem_nhds.mp hx'))
      exact ⟨z,hz,hz'.resolve_left hzB⟩
    intro hcl
    have hn : ∀ᶠ y in 𝓝 x, ∀ J ∈ S, y ∈ J → y ∈ B := by
      apply (eventually_all_finset S).mpr
      intro J hj
      rw [← hB J hj]
      exact piece_near (h J hj) (by rw [hB J hj]; exact hclosed.frontier_subset hx)
    have hxD : x ∈ frontier D := piece_frontier_sub shape hqD (by rwa [he])
    obtain ⟨W,hw,hw',hpre⟩ := shape.localFluid x hxD _ hn
    obtain ⟨y,hyw,hys⟩ := mem_closure_iff_nhds.mp hcl W hw
    have sub : W ∩ Dᶜ ⊆ fluid S := by
      rintro z ⟨hz,hzD⟩ J hj hzJ
      exact hzD (hBD (hw' hz J hj hzJ))
    have sub' := hpre.subset_connectedComponentIn (show y ∈ W ∩ Dᶜ from
      ⟨hyw,sea_sub hys D hd⟩) sub
    rw [← connectedComponentIn_eq hys] at sub'
    apply mem_interior_iff_mem_nhds.mpr
    filter_upwards [hw] with z hz
    by_cases hzd : z ∈ D
    · exact Or.inl (hw' hz D hd hzd)
    · exact Or.inr (sub' ⟨hz,hzd⟩)
  have allWall := propagate hconn isOpen_interior isClosed_closure hqB
    ((hlocal q hqB).mpr hreach) hlocal
  intro x hx
  by_cases hi : x ∈ interior B
  · exact interior_mono subset_union_left hi
  · exact allWall ⟨subset_closure hx,hi⟩

end Schiffer.FiniteList
