import FiniteStripMass
import FiniteThinStrip
import FiniteGraphCharts

/-!
# Continuation of matching graph walls from local volume estimates

A physical ball whose radius is proportional to a positive graph gap lies
in the upper solid. Its full mass is therefore in the layer. On larger
scales the difference of the two heights has arbitrarily small slope
near a limit point of a matching patch. Fast layer growth eventually
exceeds doubling of the full mass.
-/

open Set Filter Metric Topology MeasureTheory
open scoped NNReal Classical
noncomputable section

namespace Schiffer.FiniteList.GraphCylinder

variable {Y X : Type*} [NormedAddCommGroup Y] [NormedSpace ℝ Y]
  [NormedAddCommGroup X] [NormedSpace ℝ X] [ProperSpace X]
  [MeasurableSpace X] [BorelSpace X] {μ : Measure X} [IsLocallyFiniteMeasure μ]
  {q : X} {D J : Set X} (c : GraphCylinder Y q D J)

omit [NormedSpace ℝ Y] [NormedSpace ℝ X] [ProperSpace X] [MeasurableSpace X] [BorelSpace X] in
theorem graph_point_frontier {b : Y} (hb : b ∈ c.base) : c.coord (b,c.f b) ∈ frontier D := by
  have hr := c.fRange hb
  rw [frontier_eq_closure_inter_closure]
  refine ⟨subset_closure ?_,?_⟩
  · by_contra hn
    exact (lt_irrefl _) ((c.fluidD (b,c.f b) ⟨hb,hr⟩).mp hn)
  · apply mem_closure_iff_nhds.mpr
    intro U hU
    have hcont : ContinuousAt (fun t : ℝ ↦ c.coord (b,t)) (c.f b) := (c.coord.continuous.comp
      (continuous_const.prodMk continuous_id : Continuous (fun t : ℝ ↦ (b,t)))).continuousAt
    have hU₀ : ∀ᶠ t in 𝓝 (c.f b), c.coord (b,t) ∈ U := hcont hU
    have hU' := hU₀.filter_mono (nhdsWithin_le_nhds (s := Ioi (c.f b)))
    have hup : ∀ᶠ t in 𝓝[>] (c.f b), c.f b < t := self_mem_nhdsWithin
    have hlo : ∀ᶠ t in 𝓝[>] (c.f b), t < c.high := (gt_mem_nhds hr.2).filter_mono nhdsWithin_le_nhds
    obtain ⟨t,ht,hl,hh⟩ := (hU'.and (hup.and hlo)).exists
    exact ⟨_,ht,(c.fluidD (b,t) ⟨hb,hr.1.trans hl,hh⟩).mpr hl⟩

/-- Local mass contraction against an arbitrary closed comparison region.
The lower native wall still supplies the physical height. -/
def LayerContractionOn (K : Set X) (w : X → ℝ) : Prop :=
  ∀ M : ℝ, 1 < M → ∃ ε > 0, ∃ δ > 0, ∀ b ∈ c.base,
    let P := c.coord (b,c.f b)
    dist P q < δ → ∀ s > 0, s < δ →
    (∀ x ∈ ball P (2*s) ∩ (Dᶜ ∩ K), (c.coord.symm x).2 - c.f (c.coord.symm x).1 ≤ ε*s) →
    M * layerMass μ w K P s ≤ layerMass μ w K P (2*s)

/-- A positive gap at an eligible base point would contain the seed ball
for fast layer-mass growth. The integration set only needs an upper height
bound near contact and may include just the accessible portion of the gap. -/
theorem no_gap_on_of_tangent {w : X → ℝ} {K : Set X} {eligible : Set Y}
    (hw : Continuous w) (dbl : BoundaryDoubling μ w D q) (con : c.LayerContractionOn (μ := μ) K w)
    (A : (Y × ℝ) ≃L[ℝ] X) (aff : ∀ z, c.coord z = q + A z)
    (hf : ContDiffOn ℝ 1 c.f c.base) (hg : ContDiffOn ℝ 1 c.g c.base)
    (hqD : q ∈ frontier D)
    (hvalue : c.g (c.coord.symm q).1 = c.f (c.coord.symm q).1)
    (hslope : fderiv ℝ c.g (c.coord.symm q).1 = fderiv ℝ c.f (c.coord.symm q).1)
    (top : ∀ᶠ x in 𝓝 q, x ∉ D → x ∈ K → (c.coord.symm x).2 ≤ c.g (c.coord.symm x).1)
    (seed : ∃ C > (0:ℝ), ∀ᶠ b in 𝓝 (c.coord.symm q).1, b ∈ eligible → c.f b < c.g b →
      ball (c.coord (b,c.f b)) ((c.g b - c.f b)/C) ⊆ K) :
    ∀ᶠ b in 𝓝 (c.coord.symm q).1, b ∈ eligible → c.g b ≤ c.f b := by
  let b₀ := (c.coord.symm q).1
  let B := fun x : X ↦ (c.coord.symm x).1
  let T := fun x : X ↦ (c.coord.symm x).2
  let P := fun b : Y ↦ c.coord (b,c.f b)
  let gap := fun b ↦ c.g b - c.f b
  let G := fun x ↦ gap (B x)
  have hb₀ : b₀ ∈ c.base := c.center.1
  have htq := c.frontier_height c.center (by simpa using hqD)
  have hPq : P b₀ = q := by simp [P,b₀,← htq]
  have hf' := (hf b₀ hb₀).contDiffAt (c.baseOpen.mem_nhds hb₀)
  have hg' := (hg b₀ hb₀).contDiffAt (c.baseOpen.mem_nhds hb₀)
  have hgap : ContDiffAt ℝ 1 gap b₀ := hg'.sub hf'
  have hgap0 : gap b₀ = 0 := sub_eq_zero.mpr hvalue
  have hdgap0 : fderiv ℝ gap b₀ = 0 := by
    rw [show fderiv ℝ gap b₀ = fderiv ℝ c.g b₀ - fderiv ℝ c.f b₀ from
      ((hg'.differentiableAt (by decide)).hasFDerivAt.sub
        (hf'.differentiableAt (by decide)).hasFDerivAt).fderiv,hslope,sub_self]
  have ha (x : X) : c.coord.symm x = A.symm (x-q) := by
    apply A.injective
    rw [A.apply_symm_apply,eq_sub_iff_add_eq',← aff,c.coord.apply_symm_apply]
  have hsi : ContDiff ℝ 1 c.coord.symm := by
    change ContDiff ℝ 1 (fun x ↦ c.coord.symm x)
    simp_rw [ha]
    exact A.symm.contDiff.comp (contDiff_id.sub contDiff_const)
  have hB : ContDiff ℝ 1 B := contDiff_fst.comp hsi
  have hdG : HasStrictFDerivAt G (0 : X →L[ℝ] ℝ) q := by
    have h := (hgap.hasStrictFDerivAt (by decide)).comp q (hB.contDiffAt.hasStrictFDerivAt (by decide))
    simpa [G,b₀,B,hdgap0] using h
  obtain ⟨δd,hδd,k,hK,hd⟩ := dbl
  obtain ⟨ε,hε,δc,hδc,hc⟩ := con (2*k) (by linarith)
  let e : ℝ≥0 := ⟨ε/4,by positivity⟩
  obtain ⟨V,hV,hVlip⟩ := hdG.exists_lipschitzOnWith_of_nnnorm_lt e (by rw [nnnorm_zero]; exact_mod_cast (show 0 < ε/4 by positivity))
  obtain ⟨C,hC,seeds⟩ := seed
  obtain ⟨δg,hδg,hδgU⟩ := Metric.mem_nhds_iff.mp (inter_mem hV top)
  let δ := min δd (min δc (δg/4))
  have hδ : 0 < δ := lt_min hδd (lt_min hδc (by positivity))
  have δd' : δ ≤ δd := min_le_left ..
  have δc' : δ ≤ δc := (min_le_right ..).trans (min_le_left ..)
  have δg' : δ ≤ δg/4 := (min_le_right ..).trans (min_le_right ..)
  obtain ⟨m,hm⟩ := pow_unbounded_of_one_lt (2*C/ε) (by norm_num : 1 < (2:ℝ))
  obtain ⟨n,hn⟩ := pow_unbounded_of_one_lt (k^m) (by norm_num : 1 < (2:ℝ))
  have hPt : Tendsto P (𝓝 b₀) (𝓝 q) := hPq ▸ c.coord.continuous.continuousAt.comp
    (continuousAt_id.prodMk hf'.continuousAt)
  have hrad : Tendsto (fun b ↦ (2:ℝ)^(m+n)*(gap b/C)) (𝓝 b₀) (𝓝 0) := by
    simpa [hgap0] using (hgap.continuousAt.div_const C |>.const_mul ((2:ℝ)^(m+n)))
  filter_upwards [c.baseOpen.mem_nhds hb₀,hPt (ball_mem_nhds q hδ),
    hrad (gt_mem_nhds hδ),seeds] with b hb hPb hradius hseed
  intro eligibleB
  by_contra! hpos
  have hgapb : 0 < gap b := sub_pos.mpr hpos
  let t := gap b/C
  have ht : 0 < t := div_pos hgapb hC
  let R := fun i : ℕ ↦ (2:ℝ)^i*t
  have hR (i : ℕ) : 0 < R i := by dsimp [R]; positivity
  have hRmono {i j : ℕ} (h : i ≤ j) : R i ≤ R j :=
    mul_le_mul_of_nonneg_right (pow_le_pow_right₀ (by norm_num) h) ht.le
  have hRδ {i : ℕ} (hi : i ≤ m+n) : R i < δ := (hRmono hi).trans_lt hradius
  have htδ : t < δ := by simpa [R] using hRδ (Nat.zero_le _)
  have hPδ : dist (P b) q < δ := hPb
  have hPU : P b ∈ ball q δg := by change dist _ _ < _; linarith
  have close {x : X} {r : ℝ} (hr : r ≤ 2*δ) (hx : x ∈ ball (P b) r) : x ∈ ball q δg := by
    change dist x q < δg
    have hxp : dist x (P b) < r := hx
    linarith [dist_triangle x (P b) q]
  have hBPt : B (P b) = b := by simp [B,P]
  have hGP : G (P b) = gap b := by simp [G,hBPt]
  have hseedK : ball (P b) t ⊆ K := hseed eligibleB hpos
  let F := fun r ↦ ∫ x in ball (P b) r, (w x)^2 ∂μ
  let Z := layerMass μ w K (P b)
  have hInt (r : ℝ) : IntegrableOn (fun x ↦ (w x)^2) (ball (P b) r) μ :=
    ((hw.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall (P b) r)).mono_set ball_subset_closedBall
  have hDom (r : ℝ) : Z r ≤ F r := setIntegral_mono_set (hInt r)
    (Eventually.of_forall fun x ↦ sq_nonneg (w x)) inter_subset_left.eventuallyLE
  have hseed : F t ≤ Z (R m) := by
    apply setIntegral_mono_set ((hInt _).mono_set inter_subset_left)
      (Eventually.of_forall fun x ↦ sq_nonneg (w x))
    apply HasSubset.Subset.eventuallyLE
    apply subset_inter _ hseedK
    exact ball_subset_ball (by simpa [R] using hRmono (Nat.zero_le m))
  have hdb := hd (P b) ⟨c.graph_point_frontier hb,hPδ.trans_le δd'⟩
  have hsucc (i : ℕ) : R (i+1) = 2*R i := by dsimp [R]; ring
  apply dyadic_layer_contradiction (F := F) (L := Z) hK (hdb t ht (htδ.le.trans δd')).1 m n hn
    hseed (hDom _)
  · intro i hi
    change F (R (i+1)) ≤ k * F (R i)
    rw [hsucc]
    exact (hdb (R i) (hR i) ((hRδ hi.le).le.trans δd')).2
  · intro i hi
    let s := R (m+i)
    have hs : 0 < s := hR _
    have hsδ : s < δ := hRδ (by omega)
    change 2*k*Z s ≤ Z (R (m+i+1))
    rw [hsucc]
    apply hc b hb (hPδ.trans_le δc') s hs (hsδ.trans_le δc')
    rintro x ⟨hxp,hxD,hxK⟩
    have hxU := hδgU (close (by linarith : 2*s ≤ 2*δ) hxp)
    have hxB := hVlip.dist_le_mul x hxU.1 _ (hδgU hPU).1
    rw [Real.dist_eq,hGP] at hxB
    have hgapx := (le_abs_self _).trans hxB
    have hxP : dist x (P b) < 2*s := hxp
    have hheight : T x ≤ c.g (B x) := hxU.2 hxD hxK
    have hεdist := mul_le_mul_of_nonneg_left hxP.le (show 0 ≤ ε/4 by positivity)
    have hgapt : gap b = C*t := by dsimp [t]; field_simp
    have hcoeff := (div_lt_iff₀ hε).mp hm
    have hsmall := mul_le_mul_of_nonneg_right hcoeff.le ht.le
    have hms : R m ≤ s := hRmono (by omega)
    have hεs := mul_le_mul_of_nonneg_left hms hε.le
    change T x - c.f (B x) ≤ ε*s
    change G x - gap b ≤ (ε/4)*dist x (P b) at hgapx
    change c.g (B x)-c.f (B x)-gap b ≤ _ at hgapx
    dsimp [R] at hεs
    nlinarith only [hheight,hgapx,hεdist,hgapt,hsmall,hεs]

/-- Equal height and differential at contact suffice for the dyadic strip
argument. These first-order data also arise at a tangency of two walls
before one has obtained a shared open patch. -/
theorem no_upper_gap_of_tangent {w : X → ℝ} (hw : Continuous w)
    (dbl : BoundaryDoubling μ w D q) (con : LayerContraction μ w c)
    (A : (Y × ℝ) ≃L[ℝ] X) (aff : ∀ z, c.coord z = q + A z)
    (hf : ContDiffOn ℝ 1 c.f c.base) (hg : ContDiffOn ℝ 1 c.g c.base)
    (hqD : q ∈ frontier D)
    (hvalue : c.g (c.coord.symm q).1 = c.f (c.coord.symm q).1)
    (hslope : fderiv ℝ c.g (c.coord.symm q).1 = fderiv ℝ c.f (c.coord.symm q).1) :
    ∀ᶠ b in 𝓝 (c.coord.symm q).1, c.g b ≤ c.f b := by
  let B := fun x : X ↦ (c.coord.symm x).1
  let T := fun x : X ↦ (c.coord.symm x).2
  let F := fun x ↦ T x - c.g (B x)
  let P := fun b ↦ c.coord (b,c.f b)
  let b₀ := (c.coord.symm q).1
  have ha (x : X) : c.coord.symm x = A.symm (x-q) := by
    apply A.injective
    rw [A.apply_symm_apply,eq_sub_iff_add_eq',← aff,c.coord.apply_symm_apply]
  have hc : ContDiff ℝ 1 (fun x => c.coord.symm x) := by
    simp_rw [ha]
    exact A.symm.contDiff.comp (contDiff_id.sub contDiff_const)
  have hg' := (hg _ c.center.1).contDiffAt (c.baseOpen.mem_nhds c.center.1)
  have hF : ContDiffAt ℝ 1 F q := (hc.snd.contDiffAt.sub (hg'.comp q hc.fst.contDiffAt)).of_le (by decide)
  obtain ⟨L,W,hW,lip⟩ := hF.exists_lipschitzOnWith
  have band : ∀ᶠ x in 𝓝 q, c.coord.symm x ∈ c.base ×ˢ Ioo c.low c.high :=
    c.coord.symm.continuous.continuousAt ((c.baseOpen.prod isOpen_Ioo).mem_nhds c.center)
  obtain ⟨δ,hδ,hball⟩ := Metric.mem_nhds_iff.mp (inter_mem hW band)
  let C := (L:ℝ)+1
  have hC : 0 < C := by dsimp [C]; positivity
  have hf' := (hf _ c.center.1).contDiffAt (c.baseOpen.mem_nhds c.center.1)
  have ht := c.frontier_height c.center (by simpa using hqD)
  have hPq : P b₀ = q := by simp [P,b₀,← ht]
  have hP : Tendsto P (𝓝 b₀) (𝓝 q) := hPq ▸ c.coord.continuous.continuousAt.comp
    (continuousAt_id.prodMk hf'.continuousAt)
  have hr : Tendsto (fun b ↦ (c.g b - c.f b)/C) (𝓝 b₀) (𝓝 0) := by
    simpa [b₀,hvalue] using ((hg'.continuousAt.sub hf'.continuousAt).div_const C).tendsto
  have no := c.no_gap_on_of_tangent (eligible := univ) hw dbl con A aff hf hg hqD hvalue hslope
    (band.mono fun x hx _ hj => le_of_not_gt fun h => ((c.fluidJ _ hx).mpr h) (by simpa using hj))
  apply Filter.Eventually.mono (no ⟨C,hC,?_⟩) (fun _ h => h trivial)
  filter_upwards [hP (ball_mem_nhds q (half_pos hδ)),hr (gt_mem_nhds (half_pos hδ))] with b hb hr
  intro _ _ x hx
  change (c.g b-c.f b)/C < δ/2 at hr
  have hxP : dist x (P b) < (c.g b-c.f b)/C := hx
  have hbq : dist (P b) q < δ/2 := hb
  have hn : x ∈ ball q δ := by
    change dist x q < δ
    linarith [dist_triangle x (P b) q]
  have hb' : P b ∈ ball q δ := by change dist _ _ < δ; linarith
  have stat := (le_abs_self _).trans (show |F x - F (P b)| ≤ (L:ℝ)*dist x (P b) from
    lip.dist_le_mul x (hball hn).1 _ (hball hb').1)
  have fP : F (P b) = c.f b - c.g b := by simp [F,B,T,P]
  rw [fP] at stat
  have hd := (lt_div_iff₀ hC).mp hxP
  have hh : F x < 0 := by dsimp [C] at hd; nlinarith [dist_nonneg (x := x) (y := P b)]
  by_contra hJ
  exact (sub_pos.mpr ((c.fluidJ _ (hball hn).2).mp (by simpa using hJ))).not_gt hh

/-- Rule out the orientation in which the second wall is strictly higher. -/
theorem no_upper_gap {w : X → ℝ} (hw : Continuous w)
    (dbl : BoundaryDoubling μ w D q) (con : LayerContraction μ w c)
    (A : (Y × ℝ) ≃L[ℝ] X) (aff : ∀ z, c.coord z = q + A z)
    (hf : ContDiffOn ℝ 1 c.f c.base) (hg : ContDiffOn ℝ 1 c.g c.base)
    (hqD : q ∈ frontier D)
    (hqS : (c.coord.symm q).1 ∈ closure (interior {b | c.f b = c.g b})) :
    ∀ᶠ b in 𝓝 (c.coord.symm q).1, c.g b ≤ c.f b := by
  let b₀ := (c.coord.symm q).1
  let gap := fun b ↦ c.g b - c.f b
  have hb₀ := c.center.1
  have hf' := (hf b₀ hb₀).contDiffAt (c.baseOpen.mem_nhds hb₀)
  have hg' := (hg b₀ hb₀).contDiffAt (c.baseOpen.mem_nhds hb₀)
  have hgap : ContDiffAt ℝ 1 gap b₀ := hg'.sub hf'
  let S := interior {b | c.f b = c.g b}
  haveI : (𝓝[S] b₀).NeBot := mem_closure_iff_clusterPt.mp hqS
  have hs0 (b : Y) (hb : b ∈ S) : gap =ᶠ[𝓝 b] (fun _ ↦ 0) := by
    filter_upwards [mem_interior_iff_mem_nhds.mp hb] with x hx using sub_eq_zero.mpr (Eq.symm hx)
  have hgap0 : gap b₀ = 0 := tendsto_nhds_unique_of_eventuallyEq hgap.continuousAt.continuousWithinAt
    tendsto_const_nhds (by filter_upwards [self_mem_nhdsWithin] with b hb using (hs0 b hb).eq_of_nhds)
  have hdgap0 : fderiv ℝ gap b₀ = 0 := tendsto_nhds_unique_of_eventuallyEq
    (hgap.fderiv_right (by decide : (0 : WithTop ℕ∞)+1 ≤ 1)).continuousAt.continuousWithinAt
    tendsto_const_nhds (by filter_upwards [self_mem_nhdsWithin] with b hb
                           simpa using (hs0 b hb).fderiv_eq (𝕜 := ℝ))
  apply c.no_upper_gap_of_tangent hw dbl con A aff hf hg hqD (sub_eq_zero.mp hgap0)
  apply sub_eq_zero.mp
  rw [← hdgap0]
  exact ((hg'.differentiableAt (by decide)).hasFDerivAt.sub
    (hf'.differentiableAt (by decide)).hasFDerivAt).fderiv.symm

/-- Exchange the roles of the two solids in the same physical chart. -/
def swap : GraphCylinder Y q J D where
  coord := c.coord
  base := c.base
  baseOpen := c.baseOpen
  baseConn := c.baseConn
  low := c.low
  high := c.high
  f := c.g
  g := c.f
  fCont := c.gCont
  gCont := c.fCont
  fRange := c.gRange
  gRange := c.fRange
  center := c.center
  fluidD := c.fluidJ
  fluidJ := c.fluidD

/-- Two single-field doubling bounds and the corresponding strip energy
estimates imply local coincidence of the physical exterior sides. -/
theorem localSides_of_layer_estimates {a : X} {w v : X → ℝ}
    (hq : q ∈ closure (frontier D ∩ localSides a D J)) (hw : Continuous w) (hv : Continuous v)
    (A : (Y × ℝ) ≃L[ℝ] X) (aff : ∀ z, c.coord z = q + A z)
    (hf : ContDiffOn ℝ 1 c.f c.base) (hg : ContDiffOn ℝ 1 c.g c.base)
    (hd : BoundaryDoubling μ w D q) (hj : BoundaryDoubling μ v J q)
    (hcon : LayerContraction μ w c) (hcon' : LayerContraction μ v c.swap) :
    q ∈ localSides a D J := by
  have hqD := closure_minimal inter_subset_left isClosed_frontier hq
  have hs := c.base_limit hq
  have hb := c.center.1
  haveI : (𝓝[interior {b | c.f b = c.g b}] (c.coord.symm q).1).NeBot :=
    mem_closure_iff_clusterPt.mp hs
  have eq : c.f (c.coord.symm q).1 = c.g (c.coord.symm q).1 := tendsto_nhds_unique_of_eventuallyEq
    (c.fCont.continuousAt (c.baseOpen.mem_nhds hb)).continuousWithinAt
    (c.gCont.continuousAt (c.baseOpen.mem_nhds hb)).continuousWithinAt
    (by filter_upwards [self_mem_nhdsWithin] with y hy using
      (interior_subset hy : y ∈ {z | c.f z = c.g z}))
  have hheight := c.frontier_height c.center (by simpa using hqD)
  have hqJ := c.swap.graph_point_frontier hb
  change c.coord ((c.coord.symm q).1,c.g (c.coord.symm q).1) ∈ frontier J at hqJ
  rw [← eq,← hheight,Prod.mk.eta,c.coord.apply_symm_apply] at hqJ
  have hpos := c.no_upper_gap hw hd hcon A aff hf hg hqD hs
  have hneg := c.swap.no_upper_gap hv hj hcon' A aff hg hf hqJ (by
    change (c.coord.symm q).1 ∈ closure (interior {y | c.g y = c.f y})
    simpa only [@eq_comm ℝ (c.g _) (c.f _)] using hs)
  apply c.localSides_of_base_patch hq
  apply mem_interior_iff_mem_nhds.mpr
  exact (hneg.and hpos).mono fun _ h ↦ le_antisymm h.1 h.2

end Schiffer.FiniteList.GraphCylinder

namespace Schiffer.Wave

open FiniteList

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [IsLocallyFiniteMeasure μ]

/-- Analytic input on one field and its own solid. -/
def VolumeDoubling (p : Wave E) : Prop :=
  ∀ D u, Solid D → p.Solves D u → ∀ q ∈ frontier D, BoundaryDoubling μ (fun x ↦ (u x).re) D q

/-- Analytic input on a strip with zero boundary traces, in the affine
coordinates of the physical problem. -/
def StripContraction (p : Wave E) : Prop :=
  ∀ D J u v, Solid D → Solid J → p.Solves D u → p.Solves J v → ∀ a, EqOn u v (sea a {D,J}) →
    ∀ q ∈ closure (frontier D ∩ localSides a D J), ∀ (H : Submodule ℝ E)
      (A : (H × ℝ) ≃L[ℝ] E) (c : GraphCylinder H q D J),
      (∀ z, c.coord z = q + A z) → ContDiffOn ℝ 1 c.f c.base → ContDiffOn ℝ 1 c.g c.base →
        LayerContraction μ (fun x ↦ (u x).re) c

/-- Contact for physical solutions follows from the boundary doubling
estimate and the mass contraction on a strip. -/
theorem contact_of_volume_estimates {p : Wave E} (double : p.VolumeDoubling μ) (con : p.StripContraction μ)
    {D J : Set E} {u v : E → ℂ} {a : E} (hD : Solid D) (hJ : Solid J)
    (hu : p.Solves D u) (hv : p.Solves J v) (he : EqOn u v (sea a {D,J})) : Contact a D J := by
  classical
  apply closure_eq_iff_isClosed.mp
  apply Subset.antisymm _ subset_closure
  intro q hq
  have hqD : q ∈ frontier D := closure_minimal inter_subset_left isClosed_frontier hq
  have hqJ : q ∈ frontier J := closure_minimal (fun x hx ↦ same_frontier hx.1 hx.2) isClosed_frontier hq
  have hswap : q ∈ closure (frontier J ∩ localSides a J D) := by
    apply closure_mono _ hq
    rintro x ⟨hx,hs⟩
    exact ⟨same_frontier hx hs,localSides_symm a D J ▸ hs⟩
  obtain ⟨H,A,c,ha,-,hf,hg⟩ := exists_simultaneous_graph_cylinder hD hJ hq
  have hboth : EqOn v u (sea a {J,D}) := by simpa [Finset.pair_comm] using he.symm
  exact ⟨hqD,c.localSides_of_layer_estimates hq (Complex.continuous_re.comp hu.continuous)
    (Complex.continuous_re.comp hv.continuous) A ha hf hg
    (double _ _ hD hu q hqD) (double _ _ hJ hv q hqJ)
    (con _ _ _ _ hD hJ hu hv a he q hq H A c ha hf hg)
    (con _ _ _ _ hJ hD hv hu a hboth q hswap H A c.swap ha hg hf)⟩

end Schiffer.Wave

namespace Schiffer.FiniteList.GraphCylinder

variable {X Y F : Type*} [NormedAddCommGroup X] [NormedAddCommGroup Y] [Zero F] [TopologicalSpace F]
  [T2Space F] {a q : X} {D J : Set X} (c : GraphCylinder Y q D J) {u v : X → F}

/-- A vertical approach from the common sea transfers the Dirichlet trace to
the upper wall, including the points where the graphs agree. -/
theorem eq_zero_on_upper_graph (hq : q ∈ closure (frontier D ∩ localSides a D J))
    (he : EqOn u v (sea a {D,J})) (hu : Continuous u) (hv : Continuous v)
    (hj : ∀ x ∈ J, v x = 0) {b : Y} (hb : b ∈ c.base) (hfg : c.f b ≤ c.g b) :
    u (c.coord (b,c.g b)) = 0 := by
  have hG := c.gRange hb
  have hJ : c.coord (b,c.g b) ∈ J := by
    by_contra hn
    exact (lt_irrefl _) ((c.fluidJ (b,c.g b) ⟨hb,hG⟩).mp hn)
  rw [← hj _ hJ]
  have hc : Continuous (fun t : ℝ ↦ c.coord (b,t)) :=
    c.coord.continuous.comp (continuous_const.prodMk continuous_id)
  apply tendsto_nhds_unique_of_eventuallyEq
    ((hu.comp hc).continuousAt.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi (c.g b))))
    ((hv.comp hc).continuousAt.tendsto.mono_left nhdsWithin_le_nhds)
  have hup : ∀ᶠ t in 𝓝[>] (c.g b), c.g b < t := self_mem_nhdsWithin
  filter_upwards [hup,(gt_mem_nhds hG.2).filter_mono nhdsWithin_le_nhds] with t ht hh
  exact he ((c.upper_sea hq) ⟨(b,t),⟨hb,max_lt (hfg.trans_lt ht) ht,hh⟩,rfl⟩)

/-- Trace of the first field at upper-wall frontier points of the cylinder
which are in the fluid of the first obstacle. -/
theorem eq_zero_on_upper_frontier (hq : q ∈ closure (frontier D ∩ localSides a D J))
    (he : EqOn u v (sea a {D,J})) (hu : Continuous u) (hv : Continuous v)
    (hj : ∀ x ∈ J, v x = 0) {z : Y × ℝ} (hz : z ∈ c.base ×ˢ Ioo c.low c.high)
    (hxD : c.coord z ∉ D) (hxJ : c.coord z ∈ frontier J) : u (c.coord z) = 0 := by
  obtain ⟨b,t⟩ := z
  have heq : t = c.g b := c.swap.frontier_height (z := (b,t)) hz hxJ
  subst t
  exact c.eq_zero_on_upper_graph hq he hu hv hj hz.1 ((c.fluidD _ hz).mp hxD).le

end Schiffer.FiniteList.GraphCylinder
