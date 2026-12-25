import FiniteComponentCover
import WaveOpenObstacle

/-!
# The component count for bounded open C² obstacles

For arbitrary open sets, components can merge on taking the closure.
One-sided charts exclude this possibility here. Closure and interior
preserve whole material components and hence the size of a component
cover. We keep the minimal witness in the original open C² class.
-/

open Set Metric Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer
open FiniteList
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {D J C : Set E} {x : E}

namespace OpenObstacle

private theorem local_material (hd : OpenObstacle D) (hx : x ∈ closure D) :
    ∃ W ∈ 𝓝 x, IsPreconnected (W ∩ D) := by
  by_cases hi : x ∈ D
  · obtain ⟨r,hr,sub⟩ := Metric.mem_nhds_iff.mp (hd.isOpen.mem_nhds hi)
    refine ⟨ball x r,ball_mem_nhds x hr,?_⟩
    rw [inter_eq_left.mpr sub]
    exact (convex_ball x r).isPreconnected
  have wall : RegularWall Dᶜ := by
    intro y hy
    rw [frontier_compl] at hy
    obtain ⟨g,hg,hg0,hg',he⟩ := hd.wall y hy
    refine ⟨-g,(hg.of_le (by decide)).neg,
      by simp [hg0],by simp [fderiv_neg,hg'],?_⟩
    filter_upwards [he] with z hz
    simp [hz]
  have hf : x ∈ frontier Dᶜ := by
    rw [frontier_compl,hd.isOpen.frontier_eq]
    exact ⟨hx,hi⟩
  obtain ⟨W,hw,_,_,hc⟩ := wall.local_halves hf univ univ_mem
  rw [compl_compl] at hc
  exact ⟨W,hw,hc⟩

/-- A point in the closure of one open component misses the closure
of all the others together. Two balls touching at one point would
violate the local material connectivity used here. -/
private theorem separated (hd : OpenObstacle D) (hc : C ∈ materialPieces D) :
    closure C ⊆ (closure (D \ C))ᶜ := by
  obtain ⟨a,ha,rfl⟩ := hc
  intro y hy hbad
  have sub := connectedComponentIn_subset D a
  obtain ⟨W,hw,hconn⟩ := hd.local_material (closure_mono sub hy)
  obtain ⟨z,hz,hzc⟩ := mem_closure_iff_nhds.mp hy W hw
  obtain ⟨w,hwin,hwd,hout⟩ := mem_closure_iff_nhds.mp hbad W hw
  apply hout
  rw [connectedComponentIn_eq hzc]
  exact hconn.subset_connectedComponentIn ⟨hz,sub hzc⟩ inter_subset_right ⟨hwin,hwd⟩

theorem interior_closure_piece (hd : OpenObstacle D) (hc : C ∈ materialPieces D) :
    interior (closure C) = C := by
  have sub : C ⊆ D := by
    obtain ⟨x,_,rfl⟩ := hc
    exact connectedComponentIn_subset _ _
  have op : IsOpen C := by
    obtain ⟨x,_,rfl⟩ := hc
    exact hd.isOpen.connectedComponentIn
  refine Subset.antisymm ?_ (op.subset_interior_iff.mpr subset_closure)
  intro x hx
  have hxd : x ∈ D := hd.regular ▸ (show x ∈ interior (closure D) from
    interior_mono (closure_mono sub) hx)
  by_contra hn
  exact hd.separated hc (interior_subset hx) (subset_closure ⟨hxd,hn⟩)

/-- Each open component gives exactly one closed component. -/
theorem closure_piece (hd : OpenObstacle D) (hc : C ∈ materialPieces D) :
    closure C ∈ materialPieces (closure D) := by
  have sep := hd.separated hc
  obtain ⟨x,hx,rfl⟩ := hc
  let C := connectedComponentIn D x
  let U := (closure (D \ C))ᶜ
  let V := (closure C)ᶜ
  have hu : IsOpen U := isClosed_closure.isOpen_compl
  have hv : IsOpen V := isClosed_closure.isOpen_compl
  have hxC : x ∈ closure C := subset_closure (mem_connectedComponentIn hx)
  refine ⟨x,subset_closure hx,Subset.antisymm ?_
    (isPreconnected_connectedComponentIn.closure.subset_connectedComponentIn hxC
      (closure_mono (connectedComponentIn_subset _ _)))⟩
  let K := connectedComponentIn (closure D) x
  have hK : IsPreconnected K := isPreconnected_connectedComponentIn
  have cov : K ⊆ U ∪ V := by
    intro y _
    by_cases h : y ∈ closure C
    · exact Or.inl (sep h)
    · exact Or.inr h
  intro y hy
  by_contra hn
  obtain ⟨z,hz,hu',hv'⟩ := hK U V hu hv cov
    ⟨x,mem_connectedComponentIn (subset_closure hx),sep hxC⟩ ⟨y,hy,hn⟩
  have sub : U ∩ D ⊆ C := fun _ h => by_contra fun h' => h.1 (subset_closure ⟨h.2,h'⟩)
  exact hv' (closure_mono sub (hu.inter_closure ⟨hu',connectedComponentIn_subset _ _ hz⟩))

theorem pieces_closure [Nontrivial E] (hd : OpenObstacle D) :
    materialPieces (closure D) = closure '' materialPieces D := by
  refine Subset.antisymm ?_ (image_subset_iff.mpr fun _ hc => hd.closure_piece hc)
  rintro B ⟨x,hx,rfl⟩
  obtain ⟨z,hz,hzd⟩ := mem_closure_iff_nhds.mp hx _ ((shape_of_solid hd.solid).pieceOpen x hx)
  have hxz : z ∈ connectedComponentIn (closure D) x := hz (subset_closure hzd)
  let C := connectedComponentIn D z
  have hc : C ∈ materialPieces D := ⟨z,hzd,rfl⟩
  refine ⟨C,hc,?_⟩
  obtain ⟨w,_,he⟩ := hd.closure_piece hc
  have hzc : z ∈ connectedComponentIn (closure D) w :=
    he.symm ▸ (show z ∈ closure C from subset_closure (mem_connectedComponentIn hzd))
  exact he.symm.trans ((connectedComponentIn_eq hzc).trans (connectedComponentIn_eq hxz).symm)

theorem pieces_encard [Nontrivial E] (hd : OpenObstacle D) :
    (materialPieces (closure D)).encard = (materialPieces D).encard := by
  rw [hd.pieces_closure]
  refine Set.InjOn.encard_image ?_
  intro B hb C hc he
  exact (hd.interior_closure_piece hb).symm.trans
    ((congrArg interior he).trans (hd.interior_closure_piece hc))

end OpenObstacle

namespace Wave
variable {p : Wave E}

theorem closure_open_classical (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    closure '' p.openList ⊆ p.classicalList := by
  rw [p.classicalList_eq hn]
  rintro _ ⟨D,hd,rfl⟩
  exact closure_mem_measured hn hd

/-- Taking closures preserves the cutoff and the count. -/
theorem closure_open_members (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) (s : ℕ) :
    closure '' membersAtMost p.openList s = membersAtMost (closure '' p.openList) s := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  ext K
  constructor
  · rintro ⟨D,⟨hd,hs⟩,rfl⟩
    exact ⟨⟨D,hd,rfl⟩,by rwa [hd.1.pieces_encard]⟩
  · rintro ⟨⟨D,hd,rfl⟩,hs⟩
    exact ⟨D,⟨hd,by rwa [hd.1.pieces_encard] at hs⟩,rfl⟩

theorem open_component_cover (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {A : Set (Set E)} (hA : A ⊆ p.openList) (ha : A.Nonempty) :
    ∃ K ∈ A, ∃ u G, p.ClassicalField (closure K) u ∧ (boundedChambers (closure K) u).Finite ∧
      ComponentCover A G ∧ G.card ≤ (boundedChambers (closure K) u).ncard + 1 := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  have sub : closure '' A ⊆ p.classicalList :=
    (image_mono hA).trans (p.closure_open_classical hn)
  obtain ⟨_,⟨K,hk,rfl⟩,u,G,hu,hf,cov,le⟩ :=
    p.classical_component_cover hn sub (ha.image _)
  refine ⟨K,hk,u,G.image interior,hu,hf,?_,Finset.card_image_le.trans le⟩
  intro D hd
  have obj := (hA hd).1
  obtain ⟨B,hb,hm⟩ := cov (closure D) ⟨D,hd,rfl⟩
  rw [obj.pieces_closure] at hm
  obtain ⟨C,hc,rfl⟩ := hm
  exact ⟨C,Finset.mem_image.mpr ⟨_,hb,obj.interior_closure_piece hc⟩,hc⟩

/-- Restrict the replacement rule to C² walls, so the minimal witness
is itself the closure of an obstacle in the measured open list. -/
private theorem open_comparison_data (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (ha : p.openList.Nonempty) :
    ∃ r : Data E, closure '' p.openList = r.fiber ∧ Regular r ∧ IsCompact r.region ∧
      r.fiber.Finite ∧ (∀ H ∈ r.fiber, (chambers (r.field H)).Finite) ∧
      (∀ H ∈ r.fiber, p.ClassicalField H (r.field H) ∧
        boundedChambers H (r.field H) = chambers (r.field H)) := by
  have cl := p.closure_open_classical hn
  obtain ⟨r,eq,hr,hk,hf,_,hc,fields⟩ :=
    p.classical_comparison_data hn ((ha.image _).mono cl)
  have hw : IsWallRule (C2At (E := E)) := by
    rintro D J x he ⟨g,hg,hz,hnz,hu⟩
    refine ⟨g,hg,hz,hnz,?_⟩
    filter_upwards [he,hu] with y hy h
    exact (Iff.of_eq hy.symm).trans h
  let s := r.impose C2At
  have sub : s.fiber ⊆ r.fiber := by
    rintro D ⟨u,hu⟩
    exact ⟨u,((Data.match_impose hw).mp hu).1⟩
  have reg : Regular s := ⟨fun D h => hr.shape D (sub h),
    fun D hd J hj => hr.contact D (sub hd) J (sub hj)⟩
  have same (D : Set E) (hd : D ∈ s.fiber) : s.field D = r.field D :=
    ((Data.match_impose hw).mp (Data.field_spec hd)).1.unique (Data.field_spec (sub hd))
  refine ⟨s,?_,reg,hk,hf.subset sub,fun H hh => ?_,fun H hh => ?_⟩
  · ext D
    constructor
    · rintro ⟨K,hK,rfl⟩
      have hD : closure K ∈ r.fiber := eq ▸ cl ⟨K,hK,rfl⟩
      exact ⟨_,(Data.match_impose hw).mpr ⟨Data.field_spec hD,
        fun x hx => (hK.1.wall x (frontier_closure_subset hx)).closure⟩⟩
    · intro hD
      obtain ⟨hne,hcomp,hreg,hext,_,u,hu⟩ :=
        (show D ∈ p.classicalList from eq.symm ▸ sub hD)
      have he : closure (interior D) = D :=
        Subset.antisymm (closure_minimal interior_subset hcomp.isClosed) hreg
      have wall := ((Data.match_impose hw).mp (Data.field_spec hD)).2
      have obj : OpenObstacle (interior D) := by
        refine ⟨isOpen_interior,?_,hcomp.isBounded.subset interior_subset,by rwa [he],?_⟩
        · by_contra h
          rw [not_nonempty_iff_eq_empty.mp h,closure_empty] at he
          exact hne.ne_empty he.symm
        · exact fun x hx => (wall x (frontier_interior_subset hx)).interior
      exact ⟨interior D,⟨obj,u,by rwa [he]⟩,he⟩
  · rw [same H hh]
    exact hc H (sub hh)
  · rw [same H hh]
    exact fields H (sub hh)

/-- The corrected bound in the original open C² class. H is minimal
among open C² candidates, and the chamber count uses its exterior field. -/
theorem open_covered_counts (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (ha : p.openList.Nonempty) :
    ∃ H u, Minimal (· ∈ p.openList) H ∧ p.ClassicalField (closure H) u ∧
      (boundedChambers (closure H) u).Finite ∧
      ∀ s G, ComponentCover (membersAtMost p.openList s) G →
        (membersAtMost p.openList s).ncard +
          ((boundedChambers (closure H) u).ncard + 1 - G.card).choose s ≤
          binomBound (boundedChambers (closure H) u).ncard s := by
  obtain ⟨r,eq,hr,hk,hf,hc,fields⟩ := p.open_comparison_data hn ha
  have sub : closure '' p.openList ⊆ r.fiber := eq.le
  obtain ⟨K,hmin,_,bound⟩ := local_witness_bound hk hf hc sub (ha.image _)
  obtain ⟨H,hH,rfl⟩ := (show K ∈ closure '' p.openList from eq.symm ▸ hmin.1)
  have hm : Minimal (· ∈ p.openList) H := by
    refine ⟨hH,?_⟩
    intro J hj le
    have incl : closure H ⊆ closure J := hmin.2 (sub ⟨J,hj,rfl⟩) (closure_mono le)
    simpa only [hH.1.regular,hj.1.regular] using interior_mono incl
  obtain ⟨hu,he⟩ := fields (closure H) hmin.1
  refine ⟨H,r.field (closure H),hm,hu,?_⟩
  rw [he]
  refine ⟨hc _ hmin.1,?_⟩
  intro s G cov
  have cov' : ComponentCover (membersAtMost (closure '' p.openList) s) (G.image closure) := by
    rw [← p.closure_open_members hn]
    rintro _ ⟨D,hd,rfl⟩
    obtain ⟨B,hb,hm⟩ := cov D hd
    exact ⟨_,Finset.mem_image_of_mem _ hb,hd.1.1.closure_piece hm⟩
  have ans := covered_members hr hf sub bound s _ cov'
  have inj : Set.InjOn closure (membersAtMost p.openList s) :=
    fun _ hD _ hJ => hD.1.1.eq_of_closure_eq hJ.1.1
  rw [← p.closure_open_members hn,Set.ncard_image_of_injOn inj] at ans
  exact (Nat.add_le_add_left (Nat.choose_le_choose s
    (Nat.sub_le_sub_left Finset.card_image_le _)) _).trans ans

theorem open_component_list (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (ha : p.openList.Nonempty) :
    ∃ H u, Minimal (· ∈ p.openList) H ∧ p.ClassicalField (closure H) u ∧
      (boundedChambers (closure H) u).Finite ∧ ∀ s,
        (membersAtMost p.openList s).ncard ≤ binomBound (boundedChambers (closure H) u).ncard s := by
  obtain ⟨H,u,hm,hu,hf,counts⟩ := p.open_covered_counts hn ha
  obtain ⟨_,_,_,G,_,_,cov,_⟩ := p.open_component_cover hn Subset.rfl ha
  refine ⟨H,u,hm,hu,hf,?_⟩
  intro s
  exact (Nat.le_add_right _ _).trans (counts s G fun D hd => cov D hd.1)

end Wave

end Schiffer
