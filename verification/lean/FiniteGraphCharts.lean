import FiniteContactChart
import FiniteShape
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.ContDiff
import Mathlib.Analysis.Calculus.Deriv.Slope

/-!
# Simultaneous affine charts at limits of shared wall patches

Nearby exposed patches rule out opposed one-sided defining functions. A
single transverse direction then gives two C² graph heights in the same
affine cylinder, by the inverse function theorem.
-/

namespace Schiffer.FiniteList

open Set Filter Topology Metric
open scoped Classical
noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

omit [NormedSpace ℝ E] in
private theorem same_frontier {a x : E} {D J : Set E} (hx : x ∈ frontier D)
    (hs : x ∈ localSides a D J) : x ∈ frontier J := by
  have he : ∀ᶠ y in 𝓝 x, y ∈ D ↔ y ∈ J := by
    filter_upwards [mem_interior_iff_mem_nhds.mp hs] with y hy
    exact not_iff_not.mp (hy.1.trans hy.2.symm)
  rw [frontier_eq_closure_inter_closure] at hx ⊢
  constructor
  · exact mem_closure_iff_frequently.mpr
      (((mem_closure_iff_frequently.mp hx.1).and_eventually he).mono fun _ h ↦ h.2.mp h.1)
  · exact mem_closure_iff_frequently.mpr
      (((mem_closure_iff_frequently.mp hx.2).and_eventually he).mono fun _ h ↦ mt h.2.mpr h.1)

omit [NormedSpace ℝ E] in
private theorem height_zero {g : E → ℝ} {x : E} {D : Set E} (hx : x ∈ frontier D)
    (hg : ContinuousAt g x) (he : ∀ᶠ y in 𝓝 x, y ∈ D ↔ g y ≤ 0) : g x = 0 := by
  rw [frontier_eq_closure_inter_closure] at hx
  apply le_antisymm
  · by_contra! h
    obtain ⟨z,hz,he',hz'⟩ := ((mem_closure_iff_frequently.mp hx.1).and_eventually
      (he.and (hg (lt_mem_nhds h)))).exists
    exact hz'.not_ge (he'.mp hz)
  · by_contra! h
    obtain ⟨z,hz,he',hz'⟩ := ((mem_closure_iff_frequently.mp hx.2).and_eventually
      (he.and (hg (gt_mem_nhds h)))).exists
    exact hz (he'.mpr hz'.le)

private theorem positive_ray {g : E → ℝ} {x v : E} (hd : DifferentiableAt ℝ g x) (h₀ : g x = 0)
    (hv : 0 < fderiv ℝ g x v) : ∀ᶠ t in 𝓝[>] (0:ℝ), 0 < g (x + t • v) := by
  have hline : HasDerivAt (fun t : ℝ ↦ x + t • v) v 0 := by
    simpa using ((hasDerivAt_id (0:ℝ)).smul_const v).const_add x
  have hd' : HasDerivAt (fun t : ℝ ↦ g (x + t • v)) (fderiv ℝ g x v) 0 := by
    have hD : HasFDerivAt g (fderiv ℝ g x) (x + (0:ℝ) • v) := by simpa using hd.hasFDerivAt
    exact hD.comp_hasDerivAt 0 hline
  have hpos := hd'.tendsto_slope_zero_right (lt_mem_nhds hv)
  filter_upwards [hpos,self_mem_nhdsWithin] with t ht ht₀
  have hmul : 0 < t⁻¹ * g (x + t • v) := by simpa [h₀, smul_eq_mul] using ht
  exact pos_of_mul_pos_right hmul (inv_nonneg.mpr (le_of_lt ht₀))

private theorem common_direction {a q : E} {D J : Set E} {g h : E → ℝ}
    (hc : q ∈ closure (frontier D ∩ localSides a D J))
    (hg : ContDiffAt ℝ 2 g q) (hh : ContDiffAt ℝ 2 h q) (hg' : fderiv ℝ g q ≠ 0)
    (hh' : fderiv ℝ h q ≠ 0) (hD : ∀ᶠ z in 𝓝 q, z ∈ D ↔ g z ≤ 0)
    (hJ : ∀ᶠ z in 𝓝 q, z ∈ J ↔ h z ≤ 0) :
    ∃ v : E, 0 < fderiv ℝ g q v ∧ 0 < fderiv ℝ h q v := by
  have compat (v : E) (hv : 0 < fderiv ℝ g q v) : 0 ≤ fderiv ℝ h q v := by
    by_contra! hn
    have hgC := ((hg.fderiv_right (by decide : (0 : WithTop ℕ∞)+1 ≤ 2)).continuousAt).clm_apply
      (continuousAt_const (y := v))
    have hhC := ((hh.fderiv_right (by decide : (0 : WithTop ℕ∞)+1 ≤ 2)).continuousAt).clm_apply
      (continuousAt_const (y := v))
    have hnq : ∀ᶠ z in 𝓝 q, ContDiffAt ℝ 2 g z ∧ ContDiffAt ℝ 2 h z ∧
        0 < fderiv ℝ g z v ∧ fderiv ℝ h z v < 0 ∧
        (∀ᶠ y in 𝓝 z, y ∈ D ↔ g y ≤ 0) ∧ (∀ᶠ y in 𝓝 z, y ∈ J ↔ h y ≤ 0) :=
      (hg.eventually (by decide)).and <| (hh.eventually (by decide)).and <|
        Filter.Eventually.and (hgC (lt_mem_nhds hv)) <| Filter.Eventually.and (hhC (gt_mem_nhds hn)) <|
          (eventually_eventually_nhds.mpr hD).and (eventually_eventually_nhds.mpr hJ)
    obtain ⟨z,⟨hzD,hzS⟩,hzG,hzH,hvG,hvH,hzDg,hzJh⟩ := ((mem_closure_iff_frequently.mp hc).and_eventually hnq).exists
    have hzJ := same_frontier hzD hzS
    have hg₀ := height_zero hzD hzG.continuousAt hzDg
    have hh₀ := height_zero hzJ hzH.continuousAt hzJh
    have hhd := hzH.differentiableAt (by decide)
    have hneg : 0 < fderiv ℝ (fun z ↦ -h z) z v := by simpa [fderiv_fun_neg] using hvH
    have e₁ := positive_ray (hzG.differentiableAt (by decide)) hg₀ hvG
    have e₂ := positive_ray hhd.neg (by simp [hh₀]) hneg
    have hline : Tendsto (fun t : ℝ ↦ z + t • v) (𝓝[>] 0) (𝓝 z) := by
      simpa using ((show Continuous (fun t : ℝ ↦ z + t • v) by fun_prop).tendsto 0).mono_left
        (nhdsWithin_le_nhds (s := Ioi 0))
    have hnear : ∀ᶠ t in 𝓝[>] (0:ℝ), z + t • v ∈ D ↔ z + t • v ∈ J :=
      hline (by filter_upwards [mem_interior_iff_mem_nhds.mp hzS] with y hy
                exact not_iff_not.mp (hy.1.trans hy.2.symm))
    obtain ⟨t,ht₁,ht₂,htD,htJ,htEq⟩ := (e₁.and (e₂.and (Filter.Eventually.and (hline hzDg) (Filter.Eventually.and (hline hzJh) hnear)))).exists
    have hhneg : h (z + t • v) ≤ 0 := by simpa using ht₂.le
    exact ht₁.not_ge (htD.mp (htEq.mpr (htJ.mpr hhneg)))
  have positive (L : E →L[ℝ] ℝ) (hL : L ≠ 0) : ∃ v, 0 < L v := by
    by_contra! hn
    apply hL
    ext v
    exact le_antisymm (hn v) (by simpa using hn (-v))
  obtain ⟨v,hv⟩ := positive _ hg'
  obtain ⟨w,hw⟩ := positive _ hh'
  let c := (|fderiv ℝ g q w| + 1) / fderiv ℝ g q v
  have hc' : 0 < c := div_pos (by positivity) hv
  refine ⟨c • v + w, ?_, ?_⟩
  · rw [map_add, map_smul, smul_eq_mul, show c * fderiv ℝ g q v = _ from div_mul_cancel₀ _ hv.ne']
    linarith [neg_le_abs (fderiv ℝ g q w)]
  · rw [map_add, map_smul, smul_eq_mul]
    exact add_pos_of_nonneg_of_pos (mul_nonneg hc'.le (compat v hv)) hw

/-- A strict positive derivative in the last coordinate makes a level set
a C² graph, with the positive fluid above it. -/
private theorem graph_height {H : Type*} [NormedAddCommGroup H] [NormedSpace ℝ H]
    [CompleteSpace H] {G : H × ℝ → ℝ} (hG : ContDiffAt ℝ 2 G 0) (h₀ : G 0 = 0)
    (hv : 0 < fderiv ℝ G 0 (0,1)) :
    ∃ f : H → ℝ, f 0 = 0 ∧ ContDiffAt ℝ 2 f 0 ∧
      ∀ᶠ z : H × ℝ in 𝓝 0, 0 < G z ↔ f z.1 < z.2 := by
  let T := fderiv ℝ G 0
  let c := T (0,1)
  have hc : 0 < c := hv
  have hT (y : H) (t : ℝ) : T (y,t) = T (y,0) + t*c := by
    have h : (y,t) = (y,0) + t • (0,1) := by ext <;> simp
    conv_lhs => rw [h,map_add,map_smul]
    rfl
  let L := (ContinuousLinearMap.fst ℝ H ℝ).prod T
  have hk : LinearMap.ker L.toLinearMap = ⊥ := by
    apply LinearMap.ker_eq_bot'.mpr
    rintro ⟨y,t⟩ hz
    have hy : y = 0 := congrArg Prod.fst hz
    have ht : T (y,t) = 0 := congrArg Prod.snd hz
    subst y
    rw [hT] at ht
    have hzero : T (0,0) = 0 := T.map_zero
    simp [hzero, hc.ne'] at ht
    simp [ht]
  have hr : LinearMap.range L.toLinearMap = ⊤ := by
    apply LinearMap.range_eq_top.mpr
    rintro ⟨y,t⟩
    refine ⟨(y, (t-T (y,0))/c), Prod.ext rfl ?_⟩
    change T (y, _) = _
    rw [hT,div_mul_cancel₀ _ hc.ne']
    abel
  let A := ContinuousLinearEquiv.ofBijective L hk hr
  let F := fun z : H × ℝ ↦ (z.1, G z)
  have hF : ContDiffAt ℝ 2 F 0 := contDiffAt_fst.prodMk hG
  have hFd : HasFDerivAt F (A : (H×ℝ) →L[ℝ] H×ℝ) 0 :=
    hasFDerivAt_fst.prodMk (hG.differentiableAt (by decide)).hasFDerivAt
  have hF₀ : F 0 = 0 := Prod.ext rfl h₀
  let e := hF.toOpenPartialHomeomorph F hFd (by decide)
  have hx : (0 : H × ℝ) ∈ e.source := hF.mem_toOpenPartialHomeomorph_source hFd (by decide)
  have he₀ : e 0 = 0 := hF₀
  have hy : (0 : H × ℝ) ∈ e.target := he₀ ▸ e.map_source hx
  have hi₀ : e.symm 0 = 0 := by simpa only [he₀] using e.left_inv hx
  have hi : ContDiffAt ℝ 2 e.symm 0 := by
    rw [← he₀]
    exact hF.to_localInverse hFd (by decide)
  let f := fun y : H ↦ (e.symm (y,0)).2
  have hf₀ : f 0 = 0 := congrArg Prod.snd hi₀
  have hiH : ContDiffAt ℝ 2 (fun y : H ↦ (y,(0:ℝ))) 0 := contDiffAt_id.prodMk contDiffAt_const
  have hiH' : ContDiffAt ℝ 2 (fun y : H ↦ e.symm (y,0)) 0 :=
    ContDiffAt.comp (f := fun y : H ↦ (y,(0:ℝ))) 0 hi hiH
  have hf : ContDiffAt ℝ 2 f 0 := contDiffAt_snd.comp _ hiH'
  have hzero : ∀ᶠ y : H in 𝓝 0, G (y,f y) = 0 := by
    have hmap : Tendsto (fun y : H ↦ (y,(0:ℝ))) (𝓝 0) (𝓝 0) := continuousAt_id.prodMk continuousAt_const
    filter_upwards [hmap (e.open_target.mem_nhds hy)] with y hyt
    have he := e.right_inv hyt
    have hfst : (e.symm (y,0)).1 = y := congrArg Prod.fst he
    have hsnd : G (e.symm (y,0)) = 0 := congrArg Prod.snd he
    rwa [show (y,f y) = e.symm (y,0) from Prod.ext hfst.symm rfl]
  let γ := fun z : H × ℝ ↦ (z.1, f z.1)
  have hγ : Tendsto γ (𝓝 0) (𝓝 0) := by
    have h : ContinuousAt γ 0 := continuous_fst.continuousAt.prodMk
      (ContinuousAt.comp (x := (0 : H × ℝ)) (g := f) (f := @Prod.fst H ℝ) hf.continuousAt continuous_fst.continuousAt)
    have hγ₀ : γ 0 = 0 := Prod.ext rfl hf₀
    simpa only [hγ₀] using h.tendsto
  have hclose := (hG.hasStrictFDerivAt (by decide)).isLittleO.bound (half_pos hc)
  have hpair : Tendsto (fun z ↦ (z,γ z)) (𝓝 0) (𝓝 ((0,0) : (H×ℝ)×(H×ℝ))) :=
    tendsto_id.prodMk_nhds hγ
  refine ⟨f,hf₀,hf,?_⟩
  filter_upwards [hpair hclose, (continuous_fst.continuousAt (x := (0 : H × ℝ))).tendsto hzero] with z hz hzG
  have hd : z - γ z = ((0:H),z.2 - f z.1) := Prod.ext (sub_self _) rfl
  change ‖G z - G (z.1,f z.1) - T (z - γ z)‖ ≤ c / 2 * ‖z - γ z‖ at hz
  rw [hzG, sub_zero, hd, hT] at hz
  have hT₀ : T (0,0) = 0 := T.map_zero
  simp only [hT₀, zero_add, Prod.norm_mk, norm_zero, Real.norm_eq_abs, max_eq_right (abs_nonneg (z.2 - f z.1))] at hz
  obtain ⟨hlo,hhi⟩ := abs_le.mp hz
  rcases le_or_gt (z.2 - f z.1) 0 with hs | hs
  · rw [abs_of_nonpos hs] at hhi
    have hnc : (z.2 - f z.1) * c ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hs hc.le
    constructor <;> intro h <;> nlinarith
  · rw [abs_of_pos hs] at hlo
    have hpos := mul_pos hs hc
    constructor <;> intro h <;> nlinarith

private theorem split_axis [FiniteDimensional ℝ E] (T : E →L[ℝ] ℝ) (v : E) (hv : 0 < T v) :
    ∃ A : ((LinearMap.ker T.toLinearMap) × ℝ) ≃L[ℝ] E, A (0,1) = v := by
  let H := (LinearMap.ker T.toLinearMap)
  let L : H × ℝ →L[ℝ] E := H.subtypeL.comp (ContinuousLinearMap.fst ℝ H ℝ) +
    (ContinuousLinearMap.snd ℝ H ℝ).smulRight v
  have hk : LinearMap.ker L.toLinearMap = ⊥ := by
    apply LinearMap.ker_eq_bot'.mpr
    rintro ⟨y,t⟩ h
    change (y : E) + t • v = 0 at h
    have hy : T y = 0 := y.2
    have hscalar := congrArg T h
    simp [hy, hv.ne', smul_eq_mul] at hscalar
    subst t
    simp at h
    exact Prod.ext h rfl
  have hr : LinearMap.range L.toLinearMap = ⊤ := by
    apply LinearMap.range_eq_top.mpr
    intro y
    let t := T y / T v
    have ht : t * T v = T y := div_mul_cancel₀ _ hv.ne'
    have hy : y - t • v ∈ H := by
      change T (y - t • v) = 0
      simp [smul_eq_mul,ht]
    exact ⟨(⟨_,hy⟩,t), sub_add_cancel y _⟩
  letI : CompleteSpace H := FiniteDimensional.complete ℝ H
  exact ⟨ContinuousLinearEquiv.ofBijective L hk hr, by change ((0:H):E) + (1:ℝ) • v = v; simp⟩

private theorem affine_height {H : Type*} [NormedAddCommGroup H] [NormedSpace ℝ H]
    [CompleteSpace H] {q : E} (A : (H×ℝ) ≃L[ℝ] E) {g : E → ℝ} {D : Set E}
    (hg : ContDiffAt ℝ 2 g q) (hg₀ : g q = 0) (hgv : 0 < fderiv ℝ g q (A (0,1)))
    (hD : ∀ᶠ z in 𝓝 q, z ∈ D ↔ g z ≤ 0) :
    ∃ f : H → ℝ, f 0 = 0 ∧ ContDiffAt ℝ 2 f 0 ∧
      ∀ᶠ z : H × ℝ in 𝓝 0, q + A z ∉ D ↔ f z.1 < z.2 := by
  let F := fun z ↦ q + A z
  let G := g ∘ F
  have hF₀ : F 0 = q := by simp [F]
  have hF : ContDiff ℝ 2 F := contDiff_const.add A.contDiff
  have hFd : HasFDerivAt F (A : (H×ℝ) →L[ℝ] E) 0 := A.hasFDerivAt.const_add q
  have hg' : ContDiffAt ℝ 2 g (F 0) := hF₀.symm ▸ hg
  have hG := hg'.comp 0 hF.contDiffAt
  have hG₀ : G 0 = 0 := by simp [G,hF₀,hg₀]
  have hder := (hg'.differentiableAt (by decide)).hasFDerivAt.comp 0 hFd
  have hpos : 0 < fderiv ℝ G 0 (0,1) := by
    rw [show fderiv ℝ G 0 = _ from hder.fderiv]
    simpa only [ContinuousLinearMap.comp_apply,hF₀] using hgv
  obtain ⟨f,hf₀,hf,he⟩ := graph_height (G := G) hG hG₀ hpos
  refine ⟨f,hf₀,hf,?_⟩
  have ht : Tendsto F (𝓝 0) (𝓝 q) := hF₀ ▸ hF.continuous.tendsto 0
  filter_upwards [he,ht hD] with z hz hzD
  exact (not_congr hzD).trans (not_le.trans hz)

private theorem make_cylinder {H : Type*} [NormedAddCommGroup H] [NormedSpace ℝ H]
    {q : E} {D J : Set E} (A : (H×ℝ) ≃L[ℝ] E) {f g : H → ℝ}
    (hf₀ : f 0 = 0) (hg₀ : g 0 = 0) (hf : ContDiffAt ℝ 2 f 0) (hg : ContDiffAt ℝ 2 g 0)
    (hD : ∀ᶠ z : H × ℝ in 𝓝 0, q + A z ∉ D ↔ f z.1 < z.2)
    (hJ : ∀ᶠ z : H × ℝ in 𝓝 0, q + A z ∉ J ↔ g z.1 < z.2) :
    ∃ c : GraphCylinder H q D J, (∀ z, c.coord z = q + A z) ∧ c.coord.symm q = 0 ∧
      ContDiffOn ℝ 2 c.f c.base ∧ ContDiffOn ℝ 2 c.g c.base := by
  obtain ⟨r,hr,hboth⟩ := Metric.mem_nhds_iff.mp (hD.and hJ)
  have hI : Ioo (-r) r ∈ 𝓝 (0:ℝ) := Ioo_mem_nhds (neg_lt_zero.mpr hr) hr
  have hfI : ∀ᶠ y in 𝓝 (0:H), f y ∈ Ioo (-r) r := hf.continuousAt (hf₀.symm ▸ hI)
  have hgI : ∀ᶠ y in 𝓝 (0:H), g y ∈ Ioo (-r) r := hg.continuousAt (hg₀.symm ▸ hI)
  have hh := (hf.eventually (by decide)).and ((hg.eventually (by decide)).and (hfI.and hgI))
  obtain ⟨b,hb,hhb⟩ := Metric.mem_nhds_iff.mp (inter_mem (ball_mem_nhds (0:H) hr) hh)
  let B := ball (0:H) b
  have hfB : ContDiffOn ℝ 2 f B := fun y hy ↦ (hhb hy).2.1.contDiffWithinAt
  have hgB : ContDiffOn ℝ 2 g B := fun y hy ↦ (hhb hy).2.2.1.contDiffWithinAt
  let e := A.toHomeomorph.trans (Homeomorph.addLeft q)
  have he (z) : e z = q + A z := rfl
  have heq : e.symm q = 0 := by
    apply e.injective
    rw [e.apply_symm_apply,he,map_zero,add_zero]
  have hcyl {z : H × ℝ} (hz : z ∈ B ×ˢ Ioo (-r) r) : z ∈ ball 0 r := by
    change max (dist z.1 0) (dist z.2 0) < r
    refine max_lt (show dist z.1 0 < r from (hhb hz.1).1) ?_
    rw [Real.dist_0_eq_abs,abs_lt]
    exact hz.2
  let c : GraphCylinder H q D J :=
    { coord := e, base := B, baseOpen := isOpen_ball, baseConn := (convex_ball 0 b).isPreconnected
      low := -r, high := r, f := f, g := g, fCont := hfB.continuousOn, gCont := hgB.continuousOn
      fRange := fun _ hy ↦ (hhb hy).2.2.2.1
      gRange := fun _ hy ↦ (hhb hy).2.2.2.2
      center := by rw [heq]; exact ⟨mem_ball_self hb, neg_lt_zero.mpr hr,hr⟩
      fluidD := fun _ hz ↦ (hboth (hcyl hz)).1
      fluidJ := fun _ hz ↦ (hboth (hcyl hz)).2 }
  exact ⟨c,he,heq,hfB,hgB⟩

/-- A limit of exposed common wall points has a single affine coordinate
system in which both solids have C² one-sided graph descriptions. -/
theorem exists_simultaneous_graph_cylinder {X : Type*} [NormedAddCommGroup X]
    [InnerProductSpace ℝ X] [FiniteDimensional ℝ X] {a q : X} {D J : Set X}
    (hD : Schiffer.Solid D) (hJ : Schiffer.Solid J)
    (hq : q ∈ closure (frontier D ∩ localSides a D J)) :
    ∃ (H : Submodule ℝ X) (A : (H×ℝ) ≃L[ℝ] X) (c : GraphCylinder H q D J),
      (∀ z, c.coord z = q + A z) ∧ c.coord.symm q = 0 ∧
      ContDiffOn ℝ 2 c.f c.base ∧ ContDiffOn ℝ 2 c.g c.base := by
  have hqD : q ∈ frontier D := closure_minimal inter_subset_left isClosed_frontier hq
  have hqJ : q ∈ frontier J := closure_minimal (fun x hx ↦ same_frontier hx.1 hx.2) isClosed_frontier hq
  obtain ⟨g,hg,hg₀,hg',hgD⟩ := hD.wall q hqD
  obtain ⟨h,hh,hh₀,hh',hhJ⟩ := hJ.wall q hqJ
  obtain ⟨v,hv,hv'⟩ := common_direction hq hg hh hg' hh' hgD hhJ
  let H := LinearMap.ker (fderiv ℝ g q).toLinearMap
  obtain ⟨A,hA⟩ := split_axis (fderiv ℝ g q) v hv
  letI : CompleteSpace H := FiniteDimensional.complete ℝ H
  obtain ⟨f,hf₀,hf,hDf⟩ := affine_height A hg hg₀ (hA ▸ hv) hgD
  obtain ⟨j,hj₀,hj,hJj⟩ := affine_height A hh hh₀ (hA ▸ hv') hhJ
  exact ⟨H,A,make_cylinder A hf₀ hj₀ hf hj hDf hJj⟩

end

end Schiffer.FiniteList
