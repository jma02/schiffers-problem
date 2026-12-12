import FiniteContact
import FiniteWalls

/-!
# Shared graph patches in the anchored common exterior

In a graph cylinder the portion above both walls is a continuous image of
the base times an interval. If the cylinder meets an exposed common wall,
this entire upper region belongs to the component from infinity.
-/

namespace Schiffer.FiniteList

noncomputable section

open Set Filter Topology
open scoped Classical

variable {X E : Type*} [TopologicalSpace X] [NormedAddCommGroup E]

/-- A simultaneous graph chart for two solid boundaries. A rigid change of
coordinates gives the ambient homeomorphism in a Euclidean application. -/
structure GraphCylinder (E : Type*) [NormedAddCommGroup E] (q : X) (D J : Set X) where
  coord : E × ℝ ≃ₜ X
  base : Set E
  baseOpen : IsOpen base
  baseConn : IsPreconnected base
  low : ℝ
  high : ℝ
  f : E → ℝ
  g : E → ℝ
  fCont : ContinuousOn f base
  gCont : ContinuousOn g base
  fRange : MapsTo f base (Ioo low high)
  gRange : MapsTo g base (Ioo low high)
  center : coord.symm q ∈ base ×ˢ Ioo low high
  fluidD : ∀ z ∈ base ×ˢ Ioo low high, coord z ∉ D ↔ f z.1 < z.2
  fluidJ : ∀ z ∈ base ×ˢ Ioo low high, coord z ∉ J ↔ g z.1 < z.2

namespace GraphCylinder

variable {a q : X} {D J : Set X} (c : GraphCylinder E q D J)

private def cylinder := c.base ×ˢ Ioo c.low c.high

private def upper := {z : E × ℝ | z.1 ∈ c.base ∧ max (c.f z.1) (c.g z.1) < z.2 ∧ z.2 < c.high}

private theorem cylinder_open : IsOpen c.cylinder := c.baseOpen.prod isOpen_Ioo

private theorem upper_sub : c.upper ⊆ c.cylinder := by
  rintro z ⟨hy, ht, hh⟩
  exact ⟨hy, ((c.fRange hy).1.trans_le (le_max_left ..)).trans ht, hh⟩

private theorem upper_connected : IsPreconnected c.upper := by
  let F := fun z : E × ℝ ↦ max (c.f z.1) (c.g z.1)
  let Φ := fun z : E × ℝ ↦ (z.1, F z + z.2 * (c.high - F z))
  let V := c.base ×ˢ Ioo (0 : ℝ) 1
  have hfst : MapsTo Prod.fst V c.base := fun _ hz ↦ hz.1
  have hF : ContinuousOn F V :=
    (c.fCont.comp continuous_fst.continuousOn hfst).sup
      (c.gCont.comp continuous_fst.continuousOn hfst)
  have hΦ : ContinuousOn Φ V := continuous_fst.continuousOn.prodMk
    (hF.add (continuous_snd.continuousOn.mul (continuousOn_const.sub hF)))
  have hImage : Φ '' V = c.upper := by
    ext z
    constructor
    · rintro ⟨⟨y,s⟩, ⟨hy,hs,hs'⟩, rfl⟩
      have hpos : 0 < c.high - max (c.f y) (c.g y) := sub_pos.mpr
        (max_lt (c.fRange hy).2 (c.gRange hy).2)
      refine ⟨hy, ?_, ?_⟩
      · change max (c.f y) (c.g y) < max (c.f y) (c.g y) + s * _
        exact lt_add_of_pos_right _ (mul_pos hs hpos)
      · change max (c.f y) (c.g y) + s * (c.high - max (c.f y) (c.g y)) < c.high
        linarith [mul_lt_mul_of_pos_right hs' hpos]
    · rintro ⟨hy,ht,hh⟩
      have hpos : 0 < c.high - F z := sub_pos.mpr (ht.trans hh)
      refine ⟨(z.1, (z.2 - F z) / (c.high - F z)), ⟨hy, div_pos (sub_pos.mpr ht) hpos, ?_⟩, ?_⟩
      · rw [div_lt_one hpos]
        linarith
      · refine Prod.ext ?_ ?_
        · rfl
        change F z + (z.2 - F z) / (c.high - F z) * (c.high - F z) = z.2
        rw [div_mul_cancel₀ _ hpos.ne']
        abel
  rw [← hImage]
  exact (c.baseConn.prod isPreconnected_Ioo).image Φ hΦ

private theorem upper_fluid : c.coord '' c.upper ⊆ fluid {D,J} := by
  rintro _ ⟨z,hz,rfl⟩ K hK
  obtain ⟨hf,hg⟩ := max_lt_iff.mp hz.2.1
  rcases Finset.mem_insert.mp hK with rfl | hK
  · exact (c.fluidD _ (c.upper_sub hz)).mpr hf
  · obtain rfl := Finset.mem_singleton.mp hK
    exact (c.fluidJ _ (c.upper_sub hz)).mpr hg

/-- The whole upper cylinder is in the same fluid component as the exposed
wall points approaching its center. -/
theorem upper_sea (hq : q ∈ closure (frontier D ∩ localSides a D J)) :
    c.coord '' c.upper ⊆ sea a {D,J} := by
  let N := c.coord '' c.cylinder
  have hN : IsOpen N := c.coord.isOpenMap _ c.cylinder_open
  have hqN : q ∈ N := ⟨_, c.center, c.coord.apply_symm_apply q⟩
  obtain ⟨x,hxN,hxD,hxs⟩ := mem_closure_iff.mp hq _ hN hqN
  have hxf : x ∈ closure Dᶜ := (frontier_eq_closure_inter_closure (s := D) ▸ hxD).2
  obtain ⟨y,⟨hyN,hys⟩,hyD⟩ := mem_closure_iff.mp hxf (N ∩ localSides a D J)
    (hN.inter isOpen_interior) ⟨hxN,hxs⟩
  have hysea := (interior_subset hys).1.mp hyD
  obtain ⟨z,hz,rfl⟩ := hyN
  have hzJ := sea_sub hysea J (by simp)
  have hzU : z ∈ c.upper := ⟨hz.1, max_lt ((c.fluidD _ hz).mp hyD) ((c.fluidJ _ hz).mp hzJ), hz.2.2⟩
  have hsub := (c.upper_connected.image _ c.coord.continuous.continuousOn).subset_connectedComponentIn
    (mem_image_of_mem c.coord hzU) c.upper_fluid
  unfold sea
  rw [connectedComponentIn_eq hysea]
  exact hsub

theorem frontier_height {z : E × ℝ} (hz : z ∈ c.cylinder) (hs : c.coord z ∈ frontier D) :
    z.2 = c.f z.1 := by
  have hm : z ∈ frontier (c.coord ⁻¹' D) := by rwa [← c.coord.preimage_frontier]
  rw [frontier_eq_closure_inter_closure] at hm
  have hf : ContinuousAt (fun u : E × ℝ ↦ c.f u.1) z :=
    (c.fCont.continuousAt (c.baseOpen.mem_nhds hz.1)).comp continuous_fst.continuousAt
  have hn : ∀ᶠ u in 𝓝 z, u ∈ c.cylinder := c.cylinder_open.mem_nhds hz
  rcases lt_trichotomy z.2 (c.f z.1) with hlo | he | hhi
  · have hlt := continuous_snd.continuousAt.tendsto.eventually_lt hf.tendsto hlo
    obtain ⟨u,⟨hu, hut⟩,huD⟩ := mem_closure_iff_nhds.mp hm.2 _ (hn.and hlt)
    exact False.elim (hut.not_gt ((c.fluidD u hu).mp huD))
  · exact he
  · have hlt := hf.tendsto.eventually_lt continuous_snd.continuousAt.tendsto hhi
    obtain ⟨u,⟨hu,hut⟩,huD⟩ := mem_closure_iff_nhds.mp hm.1 _ (hn.and hlt)
    exact False.elim (((c.fluidD u hu).mpr hut) huD)

private theorem graph_eq {y : E} (hy : y ∈ c.base)
    (hs : c.coord (y,c.f y) ∈ localSides a D J) : c.f y = c.g y := by
  have hloc : ∀ᶠ t in 𝓝 (c.f y), c.coord (y,t) ∈ localSides a D J :=
    (c.coord.continuous.comp (continuous_const.prodMk continuous_id)).continuousAt
      (isOpen_interior.mem_nhds hs)
  have hband := isOpen_Ioo.mem_nhds (c.fRange hy)
  have he : ∀ᶠ t in 𝓝 (c.f y), c.f y < t ↔ c.g y < t := by
    filter_upwards [hloc, hband] with t hst ht
    have h := interior_subset hst
    exact ((c.fluidD (y,t) ⟨hy,ht⟩).symm.trans h.1).trans (h.2.symm.trans (c.fluidJ _ ⟨hy,ht⟩))
  have hle : c.f y ≤ c.g y := le_of_not_gt fun h ↦ (lt_irrefl _) (he.self_of_nhds.mpr h)
  by_contra hn
  have hlt := lt_of_le_of_ne hle hn
  have h₁ : ∀ᶠ t in 𝓝[>] (c.f y), c.f y < t := self_mem_nhdsWithin
  have h₂ : ∀ᶠ t in 𝓝[>] (c.f y), t < c.g y := (gt_mem_nhds hlt).filter_mono nhdsWithin_le_nhds
  obtain ⟨t, ht, he', ht'⟩ := (h₁.and ((he.filter_mono nhdsWithin_le_nhds).and h₂)).exists
  exact ht'.not_gt (he'.mp ht)

private theorem base_patch {z : E × ℝ} (hz : z ∈ c.cylinder) (hwall : c.coord z ∈ frontier D)
    (hs : c.coord z ∈ localSides a D J) : z.1 ∈ interior {y | c.f y = c.g y} := by
  have h := c.frontier_height hz hwall
  have hs' : c.coord (z.1,c.f z.1) ∈ localSides a D J := by simpa [← h] using hs
  have hgraph : ContinuousAt (fun y ↦ c.coord (y,c.f y)) z.1 :=
    c.coord.continuous.continuousAt.comp
      (continuousAt_id.prodMk (c.fCont.continuousAt (c.baseOpen.mem_nhds hz.1)))
  apply mem_interior_iff_mem_nhds.mpr
  filter_upwards [c.baseOpen.mem_nhds hz.1, hgraph (isOpen_interior.mem_nhds hs')] with y hy hsy
  exact c.graph_eq hy hsy

theorem base_limit (hq : q ∈ closure (frontier D ∩ localSides a D J)) :
    (c.coord.symm q).1 ∈ closure (interior {y | c.f y = c.g y}) := by
  apply mem_closure_iff_nhds.mpr
  intro U hU
  have hloc : ∀ᶠ x in 𝓝 q, c.coord.symm x ∈ c.cylinder ∧ (c.coord.symm x).1 ∈ U :=
    Filter.Eventually.and (c.coord.symm.continuous.continuousAt (c.cylinder_open.mem_nhds c.center))
      ((continuous_fst.comp c.coord.symm.continuous).continuousAt hU)
  obtain ⟨x,⟨hx,hxU⟩,hxD,hxS⟩ := mem_closure_iff_nhds.mp hq _ hloc
  exact ⟨_, hxU, c.base_patch hx (by simpa using hxD) (by simpa using hxS)⟩

/-- Field data on the chart. The common-field hypothesis is restricted to the
anchored fluid component, and each lift only needs continuity on its part of
the bounded vertical interval. -/
structure Fields [NormedSpace ℝ E] (a : X) (c : GraphCylinder E q D J) where
  W : E → ℝ → ℝ → ℝ
  V : E → ℝ → ℝ → ℝ
  boundaryD : ∀ y ∈ c.base, ∀ s, ContinuousOn (W y s) (Icc (c.f y) c.high) ∧ W y s (c.f y) = 0
  boundaryJ : ∀ y ∈ c.base, ∀ s, ContinuousOn (V y s) (Icc (c.g y) c.high) ∧ V y s (c.g y) = 0
  common : ∀ z ∈ c.base ×ˢ Ioo c.low c.high, c.coord z ∈ sea a {D,J} →
    ∀ s, W z.1 s z.2 = V z.1 s z.2
  expansionD : ∀ p ∈ c.base ∩ closure (interior {y | c.f y = c.g y}),
    Nonempty (FiniteContact.SecantExpansion c.base c.f c.g W p)
  expansionJ : ∀ p ∈ c.base ∩ closure (interior {y | c.f y = c.g y}),
    Nonempty (FiniteContact.SecantExpansion c.base c.g c.f V p)

omit [NormedAddCommGroup E] in
private theorem vertical_data {U : Set E} {f g : E → ℝ} {W V : E → ℝ → ℝ → ℝ} {H : ℝ}
    (hg : ∀ y ∈ U, g y < H)
    (hb : ∀ y ∈ U, ∀ s, ContinuousOn (W y s) (Icc (f y) H) ∧ W y s (f y) = 0)
    (hc : ∀ y ∈ U, ∀ s, ContinuousOn (V y s) (Icc (g y) H) ∧ V y s (g y) = 0)
    (he : ∀ y ∈ U, ∀ s t, f y < t → g y < t → t < H → W y s t = V y s t) :
    FiniteContact.VerticalBoundaryData U f g W := by
  intro y hy hfg s
  obtain ⟨hw,hzw⟩ := hb y hy s
  obtain ⟨hv,hzv⟩ := hc y hy s
  have hgH := hg y hy
  refine ⟨hw.mono (Icc_subset_Icc_right hgH.le), ?_⟩
  have h1 : ∀ᶠ t in 𝓝[>] (g y), g y < t := self_mem_nhdsWithin
  have h2 : ∀ᶠ t in 𝓝[>] (g y), t < H := (gt_mem_nhds hgH).filter_mono nhdsWithin_le_nhds
  have hw' : 𝓝[>] (g y) ≤ 𝓝[Icc (f y) H] (g y) := le_inf nhdsWithin_le_nhds
    (Filter.le_principal_iff.mpr ((h1.and h2).mono fun _ h ↦ ⟨(hfg.trans h.1).le,h.2.le⟩))
  have hv' : 𝓝[>] (g y) ≤ 𝓝[Icc (g y) H] (g y) := le_inf nhdsWithin_le_nhds
    (Filter.le_principal_iff.mpr ((h1.and h2).mono fun _ h ↦ ⟨h.1.le,h.2.le⟩))
  have he' : W y s (g y) = V y s (g y) := tendsto_nhds_unique_of_eventuallyEq
    ((hw (g y) ⟨hfg.le,hgH.le⟩).tendsto.mono_left hw') ((hv (g y) ⟨le_rfl,hgH.le⟩).tendsto.mono_left hv')
    ((h1.and h2).mono fun t h ↦ he y hy s t (hfg.trans h.1) h.1 h.2)
  rw [hzw, he', hzv]

/-- An open coincidence patch on the chart base restores the common fluid
side in the physical space. -/
theorem localSides_of_base_patch (hq : q ∈ closure (frontier D ∩ localSides a D J))
    (hc : (c.coord.symm q).1 ∈ interior {y | c.f y = c.g y}) : q ∈ localSides a D J := by
  have hsea := c.upper_sea hq
  apply mem_interior_iff_mem_nhds.mpr
  have hb : ∀ᶠ x in 𝓝 q, c.coord.symm x ∈ c.cylinder :=
    c.coord.symm.continuous.continuousAt (c.cylinder_open.mem_nhds c.center)
  have hEq : ∀ᶠ x in 𝓝 q, c.f (c.coord.symm x).1 = c.g (c.coord.symm x).1 :=
    (continuous_fst.comp c.coord.symm.continuous).continuousAt (mem_interior_iff_mem_nhds.mp hc)
  filter_upwards [hb, hEq] with x hx hxfg
  let z := c.coord.symm x
  have hf : x ∉ D ↔ c.f z.1 < z.2 := by simpa [z] using c.fluidD _ hx
  have hg : x ∉ J ↔ c.g z.1 < z.2 := by simpa [z] using c.fluidJ _ hx
  have heq : c.f z.1 = c.g z.1 := hxfg
  have hh (ht : c.f z.1 < z.2) : x ∈ sea a {D,J} := by
    have hz : z ∈ c.upper := ⟨hx.1, by simpa [← heq] using ht, hx.2.2⟩
    exact hsea ⟨z,hz,c.coord.apply_symm_apply x⟩
  exact ⟨⟨fun h ↦ hh (hf.mp h), fun h ↦ sea_sub h D (by simp)⟩,
    ⟨fun h ↦ hh (heq ▸ hg.mp h), fun h ↦ sea_sub h J (by simp)⟩⟩

/-- At a limit of exposed wall patches the analytic no-branching theorem
continues the two graph heights. The upper-cylinder lemma then identifies
their common side with the sea in an open neighborhood. -/
theorem localSides_of_fields [NormedSpace ℝ E] [ProperSpace E]
    (hq : q ∈ closure (frontier D ∩ localSides a D J)) (d : Fields a c) :
    q ∈ localSides a D J := by
  have hsea := c.upper_sea hq
  have hcommon (y : E) (hy : y ∈ c.base) (s t : ℝ) (htf : c.f y < t) (htg : c.g y < t)
      (htH : t < c.high) : d.W y s t = d.V y s t := by
    have hz : (y,t) ∈ c.upper := ⟨hy, max_lt htf htg, htH⟩
    exact d.common _ (c.upper_sub hz) (hsea (mem_image_of_mem c.coord hz)) s
  have b₁ := vertical_data (fun y hy ↦ (c.gRange hy).2) d.boundaryD d.boundaryJ hcommon
  have b₂ := vertical_data (fun y hy ↦ (c.fRange hy).2) d.boundaryJ d.boundaryD
    (fun y hy s t ht₁ ht₂ htH ↦ (hcommon y hy s t ht₂ ht₁ htH).symm)
  have hc := FiniteContact.shared_graph_continues c.baseOpen c.fCont c.gCont b₁ b₂
    d.expansionD d.expansionJ ⟨c.center.1, c.base_limit hq⟩
  exact c.localSides_of_base_patch hq hc

end GraphCylinder

/-- Simultaneous graph charts with the physical wall/sea field data and
boundary gradient expansions imply the geometric Contact predicate. -/
theorem contact_of_graph_charts (E : Type*) [NormedAddCommGroup E] [NormedSpace ℝ E]
    [ProperSpace E] {a : X} {D J : Set X}
    (charts : ∀ q ∈ closure (frontier D ∩ localSides a D J),
      ∃ c : GraphCylinder E q D J, Nonempty (GraphCylinder.Fields a c)) : Contact a D J := by
  apply closure_eq_iff_isClosed.mp
  apply Subset.antisymm _ subset_closure
  intro q hq
  obtain ⟨c, ⟨d⟩⟩ := charts q hq
  exact ⟨closure_minimal inter_subset_left isClosed_frontier hq, c.localSides_of_fields hq d⟩

end

end Schiffer.FiniteList
