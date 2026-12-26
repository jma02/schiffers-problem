import FiniteCrossingCharts

/-!
# Tangency of physical walls at a finite-family frontier

The portion above both walls of a common graph box belongs to the anchored
sea whenever that sea approaches the center. In particular, the two native
fields supply the zero traces on both sides of the intervening strip. The
boundary doubling and thin-strip estimates exclude separation at a point
of equal oriented tangents.
-/

open Set Filter Topology MeasureTheory
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.GraphCylinder

open private cylinder upper cylinder_open upper_fluid upper_connected from FiniteContactChart

variable {X V : Type*} [NormedAddCommGroup X] [NormedAddCommGroup V]
  {a q : X} {D J : Set X} (c : GraphCylinder V q D J)

/-- A common sea only has to approach the graph box. The upper region is
connected and its points avoid both solids. -/
theorem above_mem_pair_sea (hq : q ∈ closure (sea a {D,J})) {z : V × ℝ}
    (hz : z ∈ c.base ×ˢ Ioo c.low c.high) (hd : c.f z.1 < z.2) (hj : c.g z.1 < z.2) :
    c.coord z ∈ sea a {D,J} := by
  let N := c.coord '' (cylinder c)
  have hn : IsOpen N := c.coord.isOpenMap _ (cylinder_open c)
  obtain ⟨_,⟨w,hw,rfl⟩,hs⟩ := mem_closure_iff.mp hq N hn ⟨_,c.center,c.coord.apply_symm_apply q⟩
  have hw' : w ∈ upper c := ⟨hw.1,max_lt ((c.fluidD _ hw).mp (sea_sub hs D (by simp)))
    ((c.fluidJ _ hw).mp (sea_sub hs J (by simp))),hw.2.2⟩
  have incl := ((upper_connected c).image _ c.coord.continuous.continuousOn).subset_connectedComponentIn
    (mem_image_of_mem c.coord hw') (upper_fluid c)
  unfold sea
  rw [connectedComponentIn_eq hs]
  exact incl ⟨z,⟨hz.1,max_lt hd hj,hz.2.2⟩,rfl⟩

/-- A point on the upper wall is approached vertically from the pair sea,
so that its Dirichlet trace is also zero for the lower native field. -/
theorem zero_on_upper_wall {u v : X → ℂ} (hq : q ∈ closure (sea a {D,J}))
    (agree : EqOn u v (sea a {D,J})) (hu : Continuous u) (hv : Continuous v)
    (hz : ∀ x ∈ J, v x = 0) {z : V × ℝ} (hbox : z ∈ c.base ×ˢ Ioo c.low c.high)
    (hD : c.coord z ∉ D) (hJ : c.coord z ∈ frontier J) (closed : IsClosed J) :
    u (c.coord z) = 0 := by
  have ht : z.2 = c.g z.1 := c.swap.frontier_height hbox hJ
  have lower := (c.fluidD _ hbox).mp hD
  have ray : Tendsto (fun t : ℝ => c.coord (z.1,t)) (𝓝[>] z.2) (𝓝 (c.coord z)) := by
    apply Tendsto.mono_left _ nhdsWithin_le_nhds
    exact (c.coord.continuous.comp (continuous_const.prodMk continuous_id)).continuousAt
  have hc : c.coord z ∈ closure (sea a {D,J}) := by
    apply mem_closure_of_tendsto ray
    filter_upwards [self_mem_nhdsWithin,(gt_mem_nhds hbox.2.2).filter_mono nhdsWithin_le_nhds]
      with t ht' hl
    exact c.above_mem_pair_sea hq ⟨hbox.1,hbox.2.1.trans ht',hl⟩ (lower.trans ht') (ht.symm.trans_lt ht')
  exact (agree.closure hu hv hc).trans (hz _ (closed.frontier_subset hJ))

/-- Coincident graph germs give common exterior germs at a limit point of
the pair sea. -/
theorem localSides_of_same_heights (hq : q ∈ closure (sea a {D,J}))
    (he : c.f =ᶠ[𝓝 (c.coord.symm q).1] c.g) : q ∈ localSides a D J := by
  apply mem_interior_iff_mem_nhds.mpr
  have hband : ∀ᶠ x in 𝓝 q, c.coord.symm x ∈ c.base ×ˢ Ioo c.low c.high :=
    c.coord.symm.continuous.continuousAt ((c.baseOpen.prod isOpen_Ioo).mem_nhds c.center)
  have hh := ((continuous_fst.comp c.coord.symm.continuous).continuousAt (x := q)).tendsto.eventually he
  filter_upwards [hband,hh] with x hx hfg
  let z := c.coord.symm x
  have f : x ∉ D ↔ c.f z.1 < z.2 := by simpa [z] using c.fluidD _ hx
  have g : x ∉ J ↔ c.g z.1 < z.2 := by simpa [z] using c.fluidJ _ hx
  have hs (h : c.f z.1 < z.2) : x ∈ sea a {D,J} := by
    simpa [z] using c.above_mem_pair_sea hq hx h (hfg ▸ h)
  exact ⟨⟨fun h => hs (f.mp h),fun h => sea_sub h D (by simp)⟩,
    ⟨fun h => hs (hfg ▸ g.mp h),fun h => sea_sub h J (by simp)⟩⟩

end Schiffer.FiniteList.GraphCylinder

namespace Schiffer.Wave
open FiniteList

variable {X : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X] [FiniteDimensional ℝ X]
  {a q : X} {D J : Set X} {u v : X → ℂ}

/-- Two matching native Helmholtz fields have the same material component
at a contact with equal oriented graph slopes. The common exterior is
only required to approach the point. -/
theorem same_piece_of_tangent_chart (p : Wave X) (hD : Solid D) (hJ : Solid J)
    (hu : p.Solves D u) (hv : p.Solves J v) (agree : EqOn u v (sea a {D,J}))
    (haD : a ∉ D) (haJ : a ∉ J) (hq : q ∈ closure (sea a {D,J}))
    (hqD : q ∈ frontier D) (hqJ : q ∈ frontier J)
    (H : Submodule ℝ X) (A : (H × ℝ) ≃L[ℝ] X) (c : GraphCylinder H q D J)
    (aff : ∀ z, c.coord z = q + A z) (hf : ContDiffOn ℝ 1 c.f c.base)
    (hg : ContDiffOn ℝ 1 c.g c.base)
    (slopes : fderiv ℝ c.g (c.coord.symm q).1 = fderiv ℝ c.f (c.coord.symm q).1) :
    connectedComponentIn D q = connectedComponentIn J q := by
  haveI : Nontrivial X := ⟨a,q,fun he => haD (he ▸ hD.compact.isClosed.frontier_subset hqD)⟩
  letI : MeasurableSpace X := borel X
  letI : BorelSpace X := ⟨rfl⟩
  let μ := Measure.addHaar (G := X)
  have hr := c.frontier_height c.center (by simpa using hqD)
  have hr' := c.swap.frontier_height c.swap.center (by simpa using hqJ)
  have eq : c.g (c.coord.symm q).1 = c.f (c.coord.symm q).1 := hr'.symm.trans hr
  have strip {D J : Set X} {u v : X → ℂ} (d : Solid D) (j : Solid J)
      (h : p.Solves D u) (h' : p.Solves J v) (he : EqOn u v (sea a {D,J}))
      (hq' : q ∈ closure (sea a {D,J})) (C : GraphCylinder H q D J)
      (aff' : ∀ z, C.coord z = q + A z) (hf' : ContDiffOn ℝ 1 C.f C.base) :
      LayerContraction μ (fun x => (u x).re) C := by
    apply C.layerContraction_of_field μ (h.re_field d) j.compact.isClosed _ A aff' hf'
    intro x hx hbox
    by_cases hxD : x ∈ D
    · simp [h.zero x hxD]
    have tr := C.zero_on_upper_wall hq' he h.continuous h'.continuous h'.zero hbox
      (by simpa using hxD) (by simpa using hx) j.compact.isClosed
    simpa using congrArg Complex.re tr
  have swapEq : EqOn v u (sea a {J,D}) := by simpa [Finset.pair_comm] using agree.symm
  have hq' : q ∈ closure (sea a {J,D}) := by simpa [Finset.pair_comm] using hq
  have le := c.no_upper_gap_of_tangent (Complex.continuous_re.comp hu.continuous)
    (p.volumeDoubling μ D u hD hu q hqD) (strip hD hJ hu hv agree hq c aff hf) A aff hf hg hqD eq slopes
  have ge := c.swap.no_upper_gap_of_tangent (Complex.continuous_re.comp hv.continuous)
    (p.volumeDoubling μ J v hJ hv q hqJ) (strip hJ hD hv hu swapEq hq' c.swap aff hg)
    A aff hg hf hqJ eq.symm slopes.symm
  have localEq := c.localSides_of_same_heights hq
    ((ge.and le).mono fun _ h => le_antisymm h.1 h.2)
  exact same_piece (shape_of_solid hD) (shape_of_solid hJ) haD haJ hqD hqJ localEq
    (p.wallContact D J u v a hD hJ hu hv agree) (p.wallContact J D v u a hJ hD hv hu swapEq)

end Schiffer.Wave

namespace Schiffer.FiniteList.GraphCylinder
open Metric

variable {V X : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
  [NormedAddCommGroup X] [NormedSpace ℝ X] {q a : X} {D U J : Set X}
  (c : GraphCylinder V q D U)

/-- One point on the accessible vertical interval suffices to recognize
the relevant component after shrinking the interval. -/
def midBase (a : X) (J : Set X) : Set V :=
  {b | c.coord (b, c.f b + (c.g b - c.f b)/4) ∈ sea a {D,J}}

omit [NormedSpace ℝ V] [NormedSpace ℝ X] in
theorem mem_midBase {z : V × ℝ} (hz : z ∈ c.base ×ˢ Ioo c.low c.high)
    (hopp : ∀ w ∈ c.base ×ˢ Ioo c.low c.high, c.coord w ∉ J ↔ w.2 < c.g w.1)
    (hs : c.coord z ∈ sea a {D,J}) : z.1 ∈ c.midBase a J := by
  let F := fun t : ℝ => c.coord (z.1,t)
  have cont : Continuous F := c.coord.continuous.comp (continuous_const.prodMk continuous_id)
  have h₁ := (c.fluidD _ hz).mp (sea_sub hs D (by simp))
  have h₂ := (hopp _ hz).mp (sea_sub hs J (by simp))
  have hzg : z.2 ∈ Ioo (c.f z.1) (c.g z.1) := ⟨h₁,h₂⟩
  have hh : IsPreconnected (F '' Ioo (c.f z.1) (c.g z.1)) :=
    isPreconnected_Ioo.image F cont.continuousOn
  have incl : F '' Ioo (c.f z.1) (c.g z.1) ⊆ fluid {D,J} := by
    rintro _ ⟨t,⟨lo,hi⟩,rfl⟩ K hk
    have hbox : (z.1,t) ∈ c.base ×ˢ Ioo c.low c.high := ⟨hz.1,(c.fRange hz.1).1.trans lo,
      hi.trans (c.gRange hz.1).2⟩
    rcases Finset.mem_insert.mp hk with rfl | hk
    · exact (c.fluidD _ hbox).mpr lo
    · obtain rfl := Finset.mem_singleton.mp hk
      exact (hopp _ hbox).mpr hi
  have subs := hh.subset_connectedComponentIn (mem_image_of_mem F hzg) incl
  have hm : c.f z.1 + (c.g z.1-c.f z.1)/4 ∈ Ioo (c.f z.1) (c.g z.1) :=
    ⟨by linarith,by linarith⟩
  change F _ ∈ sea a {D,J}
  unfold sea
  rw [connectedComponentIn_eq hs]
  exact subs (mem_image_of_mem F hm)

/-- In flattened lower-wall coordinates, a product of a horizontal ball
and a positive vertical interval is wholly in the pair sea. It contains
the fluid portion of a physical seed ball of radius proportional to the
gap. The constant is uniform as the center approaches the tangency. -/
theorem accessible_gap_seed (A : (V × ℝ) ≃L[ℝ] X) (aff : ∀ z, c.coord z = q + A z)
    (hf : ContDiffOn ℝ 1 c.f c.base) (hg : ContDiffOn ℝ 1 c.g c.base)
    (hqD : q ∈ frontier D) (equal : c.g (c.coord.symm q).1 = c.f (c.coord.symm q).1)
    (hopp : ∀ w ∈ c.base ×ˢ Ioo c.low c.high, c.coord w ∉ J ↔ w.2 < c.g w.1) :
    ∃ C > (0:ℝ), ∀ᶠ b in 𝓝 (c.coord.symm q).1, b ∈ c.midBase a J → c.f b < c.g b →
      ball (c.coord (b,c.f b)) ((c.g b-c.f b)/C) ⊆ D ∪ closure (sea a {D,J}) := by
  let b₀ := (c.coord.symm q).1
  let gap := fun b => c.g b-c.f b
  let P := fun b => c.coord (b,c.f b)
  let B := fun x => (c.coord.symm x).1
  let height := fun x => (c.coord.symm x).2 - c.f (B x)
  have ha (x : X) : c.coord.symm x = A.symm (x-q) := by
    apply A.injective
    rw [A.apply_symm_apply,eq_sub_iff_add_eq',← aff,c.coord.apply_symm_apply]
  have coordDiff : ContDiff ℝ 1 (fun x => c.coord.symm x) := by
    simp_rw [ha]
    exact A.symm.contDiff.comp (contDiff_id.sub contDiff_const)
  have hf' := (hf _ c.center.1).contDiffAt (c.baseOpen.mem_nhds c.center.1)
  have hg' := (hg _ c.center.1).contDiffAt (c.baseOpen.mem_nhds c.center.1)
  have hb : ContDiffAt ℝ 1 B q := coordDiff.fst.contDiffAt
  have hh : ContDiffAt ℝ 1 height q := coordDiff.snd.contDiffAt.sub (hf'.comp q hb)
  have hgap : ContDiffAt ℝ 1 gap b₀ := hg'.sub hf'
  obtain ⟨L,G,hG,lg⟩ := hgap.exists_lipschitzOnWith
  obtain ⟨N,W,hW,ln⟩ := hb.exists_lipschitzOnWith
  obtain ⟨T,Z,hZ,lt⟩ := hh.exists_lipschitzOnWith
  have band : ∀ᶠ x in 𝓝 q, c.coord.symm x ∈ c.base ×ˢ Ioo c.low c.high :=
    c.coord.symm.continuous.continuousAt ((c.baseOpen.prod isOpen_Ioo).mem_nhds c.center)
  obtain ⟨δ,hδ,localX⟩ := Metric.mem_nhds_iff.mp (inter_mem hW (inter_mem hZ band))
  obtain ⟨η,hη,localV⟩ := Metric.mem_nhds_iff.mp (inter_mem hG (c.baseOpen.mem_nhds c.center.1))
  let K := 4 * ((L : ℝ) + 1)
  let C := K*((N:ℝ)+1) + 4*((T:ℝ)+1)
  have hK : 0 < K := by dsimp [K]; positivity
  have hC : 0 < C := by dsimp [C]; positivity
  have nbound : (N:ℝ)*K < C := by dsimp [C]; nlinarith [T.coe_nonneg]
  have tbound : 2*(T:ℝ) < C := by dsimp [C]; nlinarith [mul_pos hK (show 0 < (N:ℝ)+1 by positivity),T.coe_nonneg]
  have gaplim : Tendsto gap (𝓝 b₀) (𝓝 0) := by simpa [gap,b₀,equal] using hgap.continuousAt.tendsto
  have hPq : P b₀ = q := by simp [P,b₀,← c.frontier_height c.center (by simpa using hqD)]
  have Plim : Tendsto P (𝓝 b₀) (𝓝 q) := hPq ▸ c.coord.continuous.continuousAt.comp
    (continuousAt_id.prodMk hf'.continuousAt)
  refine ⟨C,hC,?_⟩
  filter_upwards [ball_mem_nhds b₀ (half_pos hη), Plim (ball_mem_nhds q (half_pos hδ)),
    gaplim (gt_mem_nhds (mul_pos (half_pos hδ) hC)),
    gaplim (gt_mem_nhds (mul_pos (half_pos hη) hK))] with b hb hP hδgap hηgap
  intro active pos x hx
  let r := gap b/K
  have gpos : 0 < gap b := sub_pos.mpr pos
  have rpos : 0 < r := div_pos gpos hK
  have hbη : dist b b₀ < η/2 := hb
  have hPδ : dist (P b) q < δ/2 := hP
  have hxP : dist x (P b) < gap b / C := hx
  have radius : gap b / C < δ/2 := (div_lt_iff₀ hC).mpr hδgap
  have rη : r < η/2 := (div_lt_iff₀ hK).mpr hηgap
  have Pnear : P b ∈ ball q δ := by change dist _ _ < δ; linarith
  have xnear : x ∈ ball q δ := by change dist _ _ < δ; linarith [dist_triangle x (P b) q]
  have baseNear {y : V} (hy : y ∈ ball b r) : y ∈ ball b₀ η := by
    have hyb : dist y b < r := hy
    change dist _ _ < η
    linarith [dist_triangle y b b₀]
  have hgnear (y : V) (hy : y ∈ ball b r) : gap b/2 < gap y := by
    have lhs := lg.dist_le_mul b (localV (baseNear (mem_ball_self rpos))).1 y (localV (baseNear hy)).1
    rw [Real.dist_eq,dist_comm b y] at lhs
    have hdist : dist y b < gap b / K := hy
    have hmul := (lt_div_iff₀ hK).mp hdist
    dsimp [K] at hmul
    nlinarith [le_abs_self (gap b-gap y), dist_nonneg (x := y) (y := b),
      mul_nonneg L.coe_nonneg (dist_nonneg (x := y) (y := b))]
  let O := ball b r ×ˢ Ioo (0:ℝ) (gap b/2)
  let Φ := fun z : V × ℝ => c.coord (z.1, c.f z.1 + z.2)
  have cont : ContinuousOn Φ O := c.coord.continuous.comp_continuousOn
    (continuous_fst.continuousOn.prodMk
      ((c.fCont.comp continuous_fst.continuousOn (fun _ h => (localV (baseNear h.1)).2)).add
          continuous_snd.continuousOn))
  have conn : IsPreconnected (Φ '' O) := ((convex_ball b r).isPreconnected.prod
    isPreconnected_Ioo).image Φ cont
  have sub : Φ '' O ⊆ fluid {D,J} := by
    rintro _ ⟨z,⟨hy,hs,hs'⟩,rfl⟩ I hi
    have hyB := (localV (baseNear hy)).2
    have up : c.f z.1 + z.2 < c.g z.1 := by have := hgnear _ hy; dsimp [gap] at *; linarith
    have lo : c.f z.1 < c.f z.1 + z.2 := lt_add_of_pos_right _ hs
    have box : (z.1,c.f z.1+z.2) ∈ c.base ×ˢ Ioo c.low c.high :=
      ⟨hyB,(c.fRange hyB).1.trans lo,up.trans (c.gRange hyB).2⟩
    rcases Finset.mem_insert.mp hi with rfl | hi
    · exact (c.fluidD _ box).mpr lo
    · obtain rfl := Finset.mem_singleton.mp hi
      exact (hopp _ box).mpr up
  have mid : (b,gap b/4) ∈ O := ⟨mem_ball_self rpos,by linarith,by linarith⟩
  have seaSub : Φ '' O ⊆ sea a {D,J} := by
    unfold sea
    rw [connectedComponentIn_eq (show Φ (b,gap b/4) ∈ sea a {D,J} from active)]
    exact conn.subset_connectedComponentIn (mem_image_of_mem Φ mid) sub
  by_cases hD : x ∈ D
  · exact Or.inl hD
  right
  apply subset_closure
  have xlocal := localX xnear
  have plocal := localX Pnear
  have inBase : B x ∈ ball b r := by
    have hn := ln.dist_le_mul x xlocal.1 (P b) plocal.1
    have hB : B (P b) = b := by simp [B,P]
    rw [hB] at hn
    change dist (B x) b < gap b/K
    apply (lt_div_iff₀ hK).mpr
    have hdist := (lt_div_iff₀ hC).mp hxP
    nlinarith [mul_le_mul_of_nonneg_right hn hK.le,
      mul_le_mul_of_nonneg_left nbound.le (dist_nonneg (x := x) (y := P b))]
  have positive : 0 < height x := sub_pos.mpr ((c.fluidD _ xlocal.2.2).mp (by simpa using hD))
  have short : height x < gap b/2 := by
    have ht := lt.dist_le_mul x xlocal.2.1 (P b) plocal.2.1
    have hp0 : height (P b) = 0 := by simp [height,B,P]
    rw [hp0, Real.dist_0_eq_abs, abs_of_pos positive] at ht
    have hdist := (lt_div_iff₀ hC).mp hxP
    nlinarith [mul_le_mul_of_nonneg_left tbound.le (dist_nonneg (x := x) (y := P b))]
  apply seaSub
  refine ⟨(B x,height x),⟨inBase,positive,short⟩,?_⟩
  simp [Φ,height,B]

end Schiffer.FiniteList.GraphCylinder

namespace Schiffer.Wave
open FiniteList

variable {X : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X] [FiniteDimensional ℝ X]
  {a q : X} {D U J : Set X} {u v : X → ℂ}

/-- Oppositely oriented tangent graphs cannot meet in the closure of the
anchored common exterior. The comparison uses only the two native
Helmholtz fields. Components of the raw fluid cut off from the sea make
no contribution to the layer mass. -/
theorem no_opposite_tangent_chart (p : Wave X) (hD : Solid D) (hJ : Solid J)
    (hu : p.Solves D u) (hv : p.Solves J v) (agree : EqOn u v (sea a {D,J}))
    (hq : q ∈ closure (sea a {D,J})) (hqD : q ∈ frontier D)
    (H : Submodule ℝ X) (A : (H × ℝ) ≃L[ℝ] X) (c : GraphCylinder H q D U)
    (aff : ∀ z, c.coord z = q + A z) (hf : ContDiffOn ℝ 1 c.f c.base)
    (hg : ContDiffOn ℝ 1 c.g c.base)
    (height : c.g (c.coord.symm q).1 = c.f (c.coord.symm q).1)
    (slopes : fderiv ℝ c.g (c.coord.symm q).1 = fderiv ℝ c.f (c.coord.symm q).1)
    (hopp : ∀ w ∈ c.base ×ˢ Ioo c.low c.high, c.coord w ∉ J ↔ w.2 < c.g w.1) : False := by
  letI : MeasurableSpace X := borel X
  letI : BorelSpace X := ⟨rfl⟩
  let μ := Measure.addHaar (G := X)
  let sea' := sea a {D,J}
  let K := D ∪ closure sea'
  have zeroSea {x : X} (hx : x ∈ frontier sea') : u x = 0 := by
    have closed : ∀ B ∈ ({D,J} : Finset _), IsClosed B := by
      intro B hb
      simp only [Finset.mem_insert,Finset.mem_singleton] at hb
      rcases hb with rfl | rfl
      · exact hD.compact.isClosed
      · exact hJ.compact.isClosed
    obtain ⟨B,hB,hxB⟩ := occupied_frontier closed hx
    simp only [Finset.mem_insert,Finset.mem_singleton] at hB
    rcases hB with rfl | rfl
    · exact hu.zero x hxB
    · exact (agree.closure hu.continuous hv.continuous (frontier_subset_closure hx)).trans (hv.zero x hxB)
  have con : c.LayerContractionOn (μ := μ) K (fun x => (u x).re) := by
    apply c.layerContractionOn_of_field μ (hu.re_field hD) (hD.compact.isClosed.union isClosed_closure) _ A aff hf
    intro x hx _
    have z : u x = 0 := by
      rcases frontier_union_subset D (closure sea') hx with h | h
      · exact hu.zero x (hD.compact.isClosed.frontier_subset h.1)
      · exact zeroSea (frontier_closure_subset h.2)
    simp [z]
  let box := c.base ×ˢ Ioo c.low c.high
  have boxOpen : IsOpen box := c.baseOpen.prod isOpen_Ioo
  have band : ∀ᶠ x in 𝓝 q, c.coord.symm x ∈ box :=
    c.coord.symm.continuous.continuousAt (boxOpen.mem_nhds c.center)
  have top : ∀ᶠ x in 𝓝 q, x ∉ D → x ∈ K → (c.coord.symm x).2 ≤ c.g (c.coord.symm x).1 := by
    filter_upwards [band] with x hx hd hxK
    have cl : x ∈ closure sea' := (show x ∈ D ∪ closure sea' from hxK).resolve_left hd
    by_contra! high
    have cont : ContinuousAt (fun y => c.g (c.coord.symm y).1) x := ((c.gCont.continuousAt (c.baseOpen.mem_nhds hx.1)).comp (x := x)
      ((continuous_fst.comp c.coord.symm.continuous).continuousAt (x := x)))
    have n := cont.tendsto.eventually_lt ((continuous_snd.comp c.coord.symm.continuous).continuousAt.tendsto) high
    have bnd : ∀ᶠ y in 𝓝 x, c.coord.symm y ∈ box :=
      c.coord.symm.continuous.continuousAt (boxOpen.mem_nhds hx)
    obtain ⟨y,⟨hy,hhi⟩,hs⟩ := mem_closure_iff_nhds.mp cl _ (bnd.and n)
    exact hhi.not_gt ((hopp _ hy).mp (by simpa using sea_sub hs J (by simp)))
  have bound := c.no_gap_on_of_tangent (Complex.continuous_re.comp hu.continuous)
    (p.volumeDoubling μ D u hD hu q hqD) con A aff hf hg hqD height slopes top
    (c.accessible_gap_seed (a := a) A aff hf hg hqD height hopp)
  have near := ((continuous_fst.comp c.coord.symm.continuous).continuousAt (x := q)).tendsto.eventually bound
  obtain ⟨x,⟨hx,ho⟩,hs⟩ := mem_closure_iff_nhds.mp hq _ (band.and near)
  have hs' : c.coord (c.coord.symm x) ∈ sea a {D,J} := by simpa using hs
  have f := (c.fluidD _ hx).mp (sea_sub hs' D (by simp))
  have g := (hopp _ hx).mp (sea_sub hs' J (by simp))
  exact (f.trans g).not_ge (ho (c.mem_midBase hx hopp hs'))

end Schiffer.Wave
