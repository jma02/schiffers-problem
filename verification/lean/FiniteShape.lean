import FiniteGeometry
import Scattering
import Mathlib.Topology.Homotopy.Lifting
import Mathlib.Analysis.Convex.Contractible
import Mathlib.Topology.Instances.AddCircle.Real
import Mathlib.Topology.UrysohnsLemma
import Mathlib.Topology.EMetricSpace.Paracompact
import Mathlib.Analysis.Calculus.Implicit
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Analysis.Normed.Module.Convex

/-!
# Regular level-set walls and connected solid components

The implicit function theorem straightens a wall in a neighborhood of each
point. Small coordinate balls split into convex fluid and material halves.
An exterior path component cannot be trapped by removing other components
of the material. Unicoherence applied to one component and the closure of
its exterior gives connectedness of its boundary.
-/

namespace Schiffer.FiniteList

noncomputable section

open Set Filter Topology Metric
open scoped Classical

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]

/-- Regular defining functions for the one-sided wall of a solid. -/
def RegularWall (D : Set E) : Prop :=
  ∀ x ∈ frontier D, ∃ g : E → ℝ, ContDiffAt ℝ 1 g x ∧ g x = 0 ∧
    fderiv ℝ g x ≠ 0 ∧ ∀ᶠ y in 𝓝 x, y ∈ D ↔ g y ≤ 0

/-- The material and fluid halves are both preconnected at arbitrarily small
scales, by straightening a regular level set. -/
theorem RegularWall.local_halves {D : Set E} (hd : RegularWall D) {x : E}
    (hx : x ∈ frontier D) (N : Set E) (hN : N ∈ 𝓝 x) :
    ∃ W ∈ 𝓝 x, W ⊆ N ∧ IsPreconnected (W ∩ D) ∧ IsPreconnected (W ∩ Dᶜ) := by
  obtain ⟨g, hg, hg₀, hg', hdg⟩ := hd x hx
  let T := fderiv ℝ g x
  have hT : HasStrictFDerivAt g T x := hg.hasStrictFDerivAt (by norm_num)
  have hn : ∃ z, T z ≠ 0 := by
    by_contra! h
    exact hg' (ContinuousLinearMap.ext h)
  obtain ⟨z, hz⟩ := hn
  have hsur : LinearMap.range T.toLinearMap = ⊤ := LinearMap.range_eq_top.mpr fun t ↦
    ⟨(t / T z) • z, by simp [smul_eq_mul, hz]⟩
  let e := hT.implicitToOpenPartialHomeomorph g T hsur
  have hxe : x ∈ e.source := hT.mem_implicitToOpenPartialHomeomorph_source hsur
  have hxt : e x ∈ e.target := e.map_source hxe
  let Q := {z | z ∈ N ∧ (z ∈ D ↔ g z ≤ 0)}
  have hQ : Q ∈ 𝓝 x := inter_mem hN hdg
  have hback : e.symm ⁻¹' Q ∈ 𝓝 (e x) := by
    apply (e.continuousAt_symm hxt)
    rwa [e.left_inv hxe]
  obtain ⟨r, hr, hball⟩ := Metric.mem_nhds_iff.mp (inter_mem (e.open_target.mem_nhds hxt) hback)
  let B := ball (e x) r
  have hBt : B ⊆ e.target := fun z hz ↦ (hball hz).1
  let W := e.symm '' B
  have hw : W ∈ 𝓝 x := by
    rw [← e.left_inv hxe]
    exact e.symm.image_mem_nhds hxt (ball_mem_nhds _ hr)
  have hside {z} (hz : z ∈ B) : e.symm z ∈ D ↔ z.1 ≤ 0 := by
    have he : g (e.symm z) = z.1 := congrArg Prod.fst (e.right_inv (hBt hz))
    exact he ▸ (hball hz).2.2
  have mapHalf (H : Set ℝ) (K : Set E) (hH : Convex ℝ H)
      (heq : ∀ z ∈ B, e.symm z ∈ K ↔ z.1 ∈ H) : IsPreconnected (W ∩ K) := by
    let S := B ∩ Prod.fst ⁻¹' H
    have hS : Convex ℝ S := (convex_ball _ _).inter (hH.linear_preimage (LinearMap.fst ℝ _ _))
    have hImg : e.symm '' S = W ∩ K := by
      ext y
      constructor
      · rintro ⟨z, ⟨hz,hzH⟩, rfl⟩
        exact ⟨⟨z,hz,rfl⟩, (heq z hz).mpr hzH⟩
      · rintro ⟨⟨z,hz,rfl⟩, hzK⟩
        exact ⟨z, ⟨hz, (heq z hz).mp hzK⟩, rfl⟩
    rw [← hImg]
    exact hS.isPreconnected.image _ (e.continuousOn_symm.mono (fun z hz ↦ hBt hz.1))
  refine ⟨W, hw, ?_, mapHalf (Iic 0) D (convex_Iic _) (fun _ hz ↦ hside hz),
    mapHalf (Ioi 0) Dᶜ (convex_Ioi _) (fun _ hz ↦ ?_)⟩
  · rintro _ ⟨z,hz,rfl⟩
    exact (hball hz).2.1
  · exact (not_congr (hside hz)).trans not_le

private theorem piece_open {D : Set E} (hd : RegularWall D) {x : E} (hx : x ∈ D) :
    ∀ᶠ y in 𝓝 x, y ∈ D → y ∈ connectedComponentIn D x := by
  by_cases hi : x ∈ interior D
  · obtain ⟨r,hr,hs⟩ := Metric.mem_nhds_iff.mp (mem_interior_iff_mem_nhds.mp hi)
    have hsub := (convex_ball x r).isPreconnected.subset_connectedComponentIn (mem_ball_self hr) hs
    exact Filter.Eventually.mono (ball_mem_nhds x hr) fun y hy _ ↦ hsub hy
  · obtain ⟨W,hW,-,hc,-⟩ := hd.local_halves ⟨subset_closure hx,hi⟩ univ univ_mem
    have hsub := hc.subset_connectedComponentIn ⟨mem_of_mem_nhds hW,hx⟩ inter_subset_right
    exact Filter.Eventually.mono hW fun y hy hD ↦ hsub ⟨hy,hD⟩

/-- A connected exterior stays connected when the other material components
are restored. Each restored component attaches at a boundary point in the
closure of the original fluid. -/
theorem preconnected_compl_piece {D : Set E} (hclosed : IsClosed D) (hd : RegularWall D)
    (hext : IsPreconnected Dᶜ) (ha : Dᶜ.Nonempty) (x : E) :
    IsPreconnected (connectedComponentIn D x)ᶜ := by
  let B := connectedComponentIn D x
  obtain ⟨a,ha⟩ := ha
  have hfB : Dᶜ ⊆ Bᶜ := compl_subset_compl.mpr (connectedComponentIn_subset D x)
  apply isPreconnected_of_forall a
  intro y hyB
  by_cases hy : y ∈ D
  · let K := connectedComponentIn D y
    have hyK : y ∈ K := mem_connectedComponentIn hy
    have hK : IsClosed K := closed_piece hclosed hy
    have hKB : K ⊆ Bᶜ := by
      intro z hzK hzB
      exact hyB (show y ∈ B by
        change y ∈ connectedComponentIn D x
        rw [connectedComponentIn_eq hzB, ← connectedComponentIn_eq hzK]
        exact hyK)
    have hKne : K ≠ univ := fun h ↦ ha (connectedComponentIn_subset D y (show a ∈ K by rw [h]; trivial))
    obtain ⟨z,hz⟩ := nonempty_frontier_iff.mpr ⟨⟨y,hyK⟩,hKne⟩
    have hzK := hK.frontier_subset hz
    have hzfluid : z ∈ closure Dᶜ := by
      rw [closure_compl]
      intro hzi
      apply hz.2
      apply mem_interior_iff_mem_nhds.mpr
      rw [show K = connectedComponentIn D z from connectedComponentIn_eq hzK]
      filter_upwards [piece_open hd (connectedComponentIn_subset _ _ hzK),
        mem_interior_iff_mem_nhds.mp hzi] with u hu hud
      exact hu hud
    have hs : IsPreconnected (insert z Dᶜ) :=
      hext.subset_closure (subset_insert _ _) (insert_subset hzfluid subset_closure)
    refine ⟨insert z Dᶜ ∪ K, union_subset (insert_subset (hKB hzK) hfB) hKB,
      Or.inl (mem_insert_of_mem _ ha), Or.inr hyK, ?_⟩
    exact hs.union' ⟨z,mem_insert ..,hzK⟩ isPreconnected_connectedComponentIn
  · exact ⟨Dᶜ,hfB,ha,hy,hext⟩

/-- Local sections of the period-one quotient trivialize its full inverse
image: the difference from the section is the discrete integer coordinate. -/
private theorem covering_period_one : IsCoveringMap ((↑) : ℝ → AddCircle (1 : ℝ)) := by
  let K := AddSubgroup.zmultiples (1 : ℝ)
  let π := QuotientAddGroup.mk' K
  have hc : Continuous π := AddCircle.continuous_mk' 1
  intro b
  obtain ⟨t, ht⟩ := QuotientAddGroup.mk'_surjective K b
  obtain ⟨e,hte,he⟩ := AddCircle.isLocalHomeomorph_coe (1 : ℝ) t
  have hp (x : ℝ) : π x = e x := congrFun he x
  have hbt : b ∈ e.target := by rw [← ht, hp]; exact e.map_source hte
  have hs (u : e.target) : π (e.symm u) = u := (hp _).trans (e.right_inv u.2)
  let σ : e.target → ℝ := fun u ↦ e.symm u
  have hσ : Continuous σ := continuousOn_iff_continuous_restrict.mp e.continuousOn_symm
  let base : (π ⁻¹' e.target) → e.target := fun x ↦ ⟨π x, x.2⟩
  have hbase : Continuous base := (hc.comp continuous_subtype_val).subtype_mk _
  let H : (π ⁻¹' e.target) ≃ₜ e.target × K := {
    toFun := fun x ↦ (base x, ⟨x - σ (base x), by
      apply (QuotientAddGroup.eq_zero_iff _).mp
      change π (x - σ (base x)) = 0
      rw [map_sub, hs (base x), sub_self]⟩)
    invFun := fun u ↦ ⟨σ u.1 + u.2, by
      change π (σ u.1 + u.2) ∈ e.target
      rw [map_add, hs u.1, show π u.2 = 0 from (QuotientAddGroup.eq_zero_iff _).mpr u.2.2, add_zero]
      exact u.1.2⟩
    left_inv := fun x ↦ Subtype.ext (by change σ (base x) + (x - σ (base x)) = (x : ℝ); abel)
    right_inv := by
      rintro ⟨u,k⟩
      have heq : π (σ u + k) = u := by
        rw [map_add, hs u, show π k = 0 from (QuotientAddGroup.eq_zero_iff _).mpr k.2, add_zero]
      have hu : ∀ x : π ⁻¹' e.target, (x : ℝ) = σ u + k → base x = u :=
        fun x hx ↦ Subtype.ext ((congrArg π hx).trans heq)
      apply Prod.ext
      · exact hu _ rfl
      · apply Subtype.ext
        change σ u + k - σ (base _) = (k : ℝ)
        rw [hu _ rfl]
        abel
    continuous_toFun := hbase.prodMk (continuous_induced_rng.mpr (continuous_subtype_val.sub (hσ.comp hbase)))
    continuous_invFun := continuous_induced_rng.mpr ((hσ.comp continuous_fst).add (continuous_subtype_val.comp continuous_snd)) }
  apply IsEvenlyCovered.to_isEvenlyCovered_preimage (I := K)
  exact ⟨inferInstance, e.target, hbt, e.open_target, e.open_target.preimage hc, H, fun _ ↦ rfl⟩


/-- Unicoherence of a simply connected, locally path connected normal space.
A closed separation of the overlap gives a circle-valued map on the union.
Its lift would take two different values at the same point. -/
theorem preconnected_inter_closed_cover {X : Type*} [TopologicalSpace X] [NormalSpace X]
    [SimplyConnectedSpace X] [LocPathConnectedSpace X] {U V : Set X}
    (hU : IsClosed U) (hV : IsClosed V) (hcU : IsPreconnected U) (hcV : IsPreconnected V)
    (hcover : U ∪ V = univ) : IsPreconnected (U ∩ V) := by
  rw [isPreconnected_iff_subset_of_fully_disjoint_closed (hU.inter hV)]
  intro A B hA hB hAB hdis
  by_contra! h
  obtain ⟨y, hy, hya⟩ := not_subset.mp h.1
  obtain ⟨x, hx, hxb⟩ := not_subset.mp h.2
  have hxA := (hAB hx).resolve_right hxb
  have hyB := (hAB hy).resolve_left hya
  obtain ⟨s, hsA, hsB, -⟩ := exists_continuous_zero_one_of_isClosed hA hB hdis
  let π : ℝ → AddCircle (1 : ℝ) := (↑)
  have hπ : Continuous π := AddCircle.continuous_mk' 1
  have hzero : π 0 = 0 := rfl
  have hone : π 1 = 0 := AddCircle.coe_period 1
  have hsep {z : X} (hz : z ∈ U ∩ V) : π (s z) = 0 := by
    rcases hAB hz with hz | hz
    · exact (congrArg π (hsA hz)).trans hzero
    · exact (congrArg π (hsB hz)).trans hone
  have hcomp : Uᶜ ⊆ V := fun z hz ↦
    (show z ∈ U ∪ V by rw [hcover]; trivial).resolve_left hz
  let F : X → AddCircle (1 : ℝ) := U.piecewise (π ∘ s) 0
  have hF : Continuous F := by
    apply continuous_piecewise _ (hπ.comp s.continuous).continuousOn continuousOn_const
    intro z hz
    exact hsep ⟨hU.frontier_subset hz, closure_minimal hcomp hV
      ((frontier_eq_closure_inter_closure (s := U) ▸ hz).2)⟩
  have hFU {z : X} (hz : z ∈ U) : F z = π (s z) := by simp [F, hz]
  have hFV {z : X} (hz : z ∈ V) : F z = 0 := by
    by_cases hzu : z ∈ U
    · exact (hFU hzu).trans (hsep ⟨hzu,hz⟩)
    · simp [F, hzu]
  obtain ⟨L,⟨hLx,hL⟩,-⟩ := covering_period_one.existsUnique_continuousMap_lifts
    (⟨F,hF⟩ : C(X, AddCircle (1 : ℝ))) x 0 (hzero.trans (hFV hx.2).symm)
  have heL (z : X) : π (L z) = F z := congrFun hL z
  have hLU : EqOn L s U := covering_period_one.eqOn_of_comp_eqOn hcU L.continuous.continuousOn
    s.continuous.continuousOn (fun z hz ↦ (heL z).trans (hFU hz)) hx.1 (hLx.trans (hsA hxA).symm)
  have hLV : EqOn L (fun _ ↦ 0) V := covering_period_one.eqOn_of_comp_eqOn hcV
    L.continuous.continuousOn continuousOn_const (fun z hz ↦ (heL z).trans ((hFV hz).trans hzero.symm)) hx.2 hLx
  have hsy : s y = 1 := hsB hyB
  have hLy : L y = 0 := hLV hy.2
  linarith [hLU hy.1]

/-- All topological shape conditions follow from compactness, regular closure,
connected exterior, and a regular defining function at each wall point. -/
theorem shape_of_regular_wall [Nontrivial E] {D : Set E} (hc : IsCompact D)
    (hr : D ⊆ closure (interior D)) (he : IsPreconnected Dᶜ) (hw : RegularWall D) :
    Shape D where
  closed := hc.isClosed
  regular := hr
  exterior := he
  localFluid := fun _ hx N hN ↦ by
    obtain ⟨W,hW,hsub,-,hconn⟩ := hw.local_halves hx N hN
    exact ⟨W,hW,hsub,hconn⟩
  pieceOpen := fun _ hx ↦ piece_open hw hx
  pieceFrontier := by
    intro x hx
    let B := connectedComponentIn D x
    have hB : IsClosed B := closed_piece hc.isClosed hx
    have hb : IsPreconnected Bᶜ :=
      preconnected_compl_piece hc.isClosed hw he (nonempty_compl.mpr hc.ne_univ) x
    have hcov : B ∪ closure Bᶜ = univ := by
      apply eq_univ_of_forall
      intro z
      by_cases h : z ∈ B
      · exact Or.inl h
      · exact Or.inr (subset_closure h)
    have h := preconnected_inter_closed_cover hB isClosed_closure isPreconnected_connectedComponentIn hb.closure hcov
    change IsPreconnected (frontier B)
    rwa [frontier_eq_closure_inter_closure, hB.closure_eq]

/-- The one-sided C¹,Dini solid predicate supplies the geometric hypotheses of the
finite-list propagation and counting argument. -/
theorem shape_of_solid {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    [FiniteDimensional ℝ F] [Nontrivial F] {D : Set F} (h : Schiffer.Solid D) : Shape D :=
  shape_of_regular_wall h.compact h.regular h.exterior (by
    intro q hq
    obtain ⟨g,hg,hg₀,hg',he,_⟩ := h.wall q hq
    exact ⟨g,hg,hg₀,hg',he⟩)

end

end Schiffer.FiniteList
