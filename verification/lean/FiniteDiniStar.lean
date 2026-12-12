import Scattering
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Analysis.SpecificLimits.Basic

/-! # Summable displacements of star centers at Dini-regular walls -/

open Set Filter Topology Metric
open scoped NNReal
noncomputable section

namespace Schiffer

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

theorem C2At.diniAt {X : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X] {D : Set X} {q : X} (h : C2At D q) : DiniAt D q := by
  obtain ⟨g,hg,hg0,hgn,hw⟩ := h
  obtain ⟨M,U,hU,hM⟩ := (hg.fderiv_right (by decide : (1 : WithTop ℕ∞)+1 ≤ 2)).exists_lipschitzOnWith
  obtain ⟨R,hR,hRU⟩ := Metric.mem_nhds_iff.mp hU
  refine ⟨g,hg.of_le (by decide),hg0,hgn,hw,R,hR,fun n ↦ ((M:ℝ)*R)*(1/2)^n,
    fun _ ↦ by positivity,?_,?_⟩
  · exact (summable_geometric_of_lt_one (by norm_num) (by norm_num)).mul_left _
  · intro x hx y hy n hxy
    change ‖fderiv ℝ g x-fderiv ℝ g y‖ ≤ ((M:ℝ)*R)*(1/2:ℝ)^n
    rw [← dist_eq_norm,mul_assoc]
    exact (hM.dist_le_mul _ (hRU hx) _ (hRU hy)).trans (mul_le_mul_of_nonneg_left hxy M.coe_nonneg)

private theorem taylor_at_scale {g : E → ℝ} {q x y : E} {δ T A : ℝ}
    (hx : x ∈ ball q δ) (hy : y ∈ ball q δ) (hd : ∀ z ∈ ball q δ, DifferentiableAt ℝ g z)
    (hgrad : ∀ z ∈ ball q δ, dist z x ≤ T → ‖fderiv ℝ g z-fderiv ℝ g x‖ ≤ A)
    (hxy : dist y x ≤ T) :
    |g y-g x-fderiv ℝ g x (y-x)| ≤ A*‖y-x‖ := by
  let S := ball q δ ∩ closedBall x (dist y x)
  have hc : Convex ℝ S := (convex_ball ..).inter (convex_closedBall ..)
  simpa [Real.norm_eq_abs] using hc.norm_image_sub_le_of_norm_fderiv_le'
    (fun z hz ↦ hd z hz.1) (fun z hz ↦ hgrad z hz.1 (hz.2.trans hxy))
    (show x ∈ S from ⟨hx,mem_closedBall_self dist_nonneg⟩)
    (show y ∈ S from ⟨hy,mem_closedBall.mpr le_rfl⟩)

private theorem dini_chord {g : E → ℝ} {q z y : E} {δ A : ℝ}
    (hz : z ∈ ball q δ) (hy : y ∈ ball q δ) (hy' : 0<g y)
    (hz' : 2*(A*‖z-y‖) < g z)
    (tay : ∀ x ∈ ball q δ, ‖x-y‖ ≤ ‖z-y‖ →
      |g x-g y-fderiv ℝ g y (x-y)| ≤ A*‖x-y‖)
    {s : ℝ} (hs : 0≤s) (hs' : s≤1) : 0<g (z+s • (y-z)) := by
  let x := z+s • (y-z)
  let t := 1-s
  have ht : 0≤t := sub_nonneg.mpr hs'
  have ht₁ : t≤1 := sub_le_self _ hs
  have hx : x ∈ ball q δ := by
    have h := (convex_ball q δ).mapsTo_lineMap hz hy (show s ∈ Icc (0:ℝ) 1 from ⟨hs,hs'⟩)
    simpa [x,AffineMap.lineMap_apply_module',add_comm] using h
  have hxy : x-y = t • (z-y) := by simp [x,t,sub_smul,smul_sub]; abel
  have hxn : ‖x-y‖ = t*‖z-y‖ := by rw [hxy,norm_smul,Real.norm_of_nonneg ht]
  have h₁ := (abs_le.mp (tay z hz le_rfl)).2
  have h₂ := (abs_le.mp (tay x hx (by rw [hxn]; exact mul_le_of_le_one_left (norm_nonneg _) ht₁))).1
  rw [hxn,hxy,map_smul,smul_eq_mul] at h₂
  have hl : t*(g z-2*(A*‖z-y‖))+(1-t)*g y ≤ g x := by
    linarith only [h₂,mul_le_mul_of_nonneg_left h₁ ht]
  apply lt_of_lt_of_le _ hl
  rcases ht.eq_or_lt with h | h
  · simp [← h,hy']
  · exact add_pos_of_pos_of_nonneg (mul_pos h (sub_pos.mpr hz'))
      (mul_nonneg (sub_nonneg.mpr ht₁) hy'.le)

/-- At every small starting radius the same summable sequence controls the
relative displacement on its successive dyadic scales. -/
theorem DiniAt.local_star_centers {D : Set E} {q : E} (hd : DiniAt D q) :
    ∃ ρ > 0, ∃ b : ℕ → ℝ, (∀ n, 0 ≤ b n ∧ b n ≤ 1/16) ∧ Summable b ∧
      ∀ p ∈ frontier D ∩ ball q ρ, ∀ r₀ : ℝ, 0<r₀ → r₀≤ρ → ∀ n : ℕ,
        let r := r₀*(1/2:ℝ)^n
        ∃ z ∈ Dᶜ, dist z p ≤ b n*r ∧ ∀ y ∈ ball z (4*r) ∩ Dᶜ,
          ∀ s : ℝ, 0≤s → s≤1 → z+s • (y-z) ∈ Dᶜ := by
  obtain ⟨g,hg,-,hgn,hw,R,hR,a,ha,hasum,hmod⟩ := hd
  have hne : ∃ v, fderiv ℝ g q v ≠ 0 := by
    by_contra! h
    exact hgn (ContinuousLinearMap.ext h)
  obtain ⟨v₀,hv₀⟩ := hne
  let v := (2/fderiv ℝ g q v₀) • v₀
  have hv : fderiv ℝ g q v = 2 := by simp [v,smul_eq_mul,hv₀]
  have hvc : ContinuousAt (fun x ↦ fderiv ℝ g x v) q :=
    (hg.fderiv_right (by decide : (0 : WithTop ℕ∞)+1 ≤ 1)).continuousAt.clm_apply continuousAt_const
  have hvert : ∀ᶠ x in 𝓝 q, 1<fderiv ℝ g x v := hvc
    (lt_mem_nhds (by change 1 < fderiv ℝ g q v; rw [hv]; norm_num))
  have hloc := inter_mem (ball_mem_nhds q hR) ((hg.eventually (by decide)).and (hvert.and hw))
  obtain ⟨δ,hδ,hU⟩ := Metric.mem_nhds_iff.mp hloc
  let amp := fun n : ℕ ↦ 10*(a n+(1/2:ℝ)^n)
  let B := fun n ↦ (‖v‖+1)*amp n
  have hpowers : Summable (fun n : ℕ ↦ (1/2:ℝ)^n) := summable_geometric_of_lt_one (by norm_num) (by norm_num)
  have hBs : Summable B := ((hasum.add hpowers).mul_left 10).mul_left _
  have hlt : ∀ᶠ n in atTop, B n < 1/16 := hBs.tendsto_atTop_zero.eventually_lt_const (by norm_num)
  have hsmall : ∀ᶠ n in atTop, B n ≤ 1/16 := hlt.mono fun _ h ↦ h.le
  obtain ⟨N,hN⟩ := eventually_atTop.mp hsmall
  let b := fun n ↦ B (N+n)
  have hamp (n : ℕ) : 0 < amp n := by dsimp [amp]; have := ha n; positivity
  have hb (n : ℕ) : 0≤b n ∧ b n ≤ 1/16 :=
    ⟨mul_nonneg (by positivity) (hamp _).le,hN _ (Nat.le_add_right ..)⟩
  let ρ := min (δ/8) (R*(1/2:ℝ)^N/4)
  have hρ : 0<ρ := lt_min (by positivity) (by positivity)
  have hρδ : ρ≤δ/8 := min_le_left ..
  have hρR : ρ≤R*(1/2:ℝ)^N/4 := min_le_right ..
  refine ⟨ρ,hρ,b,hb,hBs.comp_injective (fun i j h ↦ Nat.add_left_cancel h),?_⟩
  rintro p ⟨hp,hpq⟩ r₀ hr₀ hrρ n
  let r := r₀*(1/2:ℝ)^n
  let j := N+n
  have hr : 0<r := by dsimp [r]; positivity
  have hrρ' : r≤ρ := (mul_le_of_le_one_right hr₀.le (pow_le_one₀ (by norm_num) (by norm_num))).trans hrρ
  have hscale : 4*r ≤ R*(1/2:ℝ)^j := by
    have h := mul_le_mul_of_nonneg_right (hrρ.trans hρR) (show 0 ≤ (1/2:ℝ)^n by positivity)
    dsimp [j,r]
    rw [pow_add]
    linarith only [h]
  have hpq' : dist p q < ρ := hpq
  have hpU : p ∈ ball q δ := by change dist _ _ < _; linarith
  have hgp : 0≤g p := by
    by_contra! hneg
    have hlocal : ∀ᶠ z in 𝓝 p, z ∈ D := by
      filter_upwards [isOpen_ball.mem_nhds hpU,(hU hpU).2.1.continuousAt (gt_mem_nhds hneg)] with z hz hgz
      exact (hU hz).2.2.2.mpr hgz.le
    exact hp.2 (mem_interior_iff_mem_nhds.mpr hlocal)
  have htay {x y : E} (hx : x ∈ ball q δ) (hy : y ∈ ball q δ) (hxy : dist y x ≤ 4*r) :
      |g y-g x-fderiv ℝ g x (y-x)| ≤ a j*‖y-x‖ := by
    exact taylor_at_scale hx hy (fun z hz ↦ (hU hz).2.1.differentiableAt le_rfl)
      (fun z hz hzx ↦ hmod z (hU hz).1 x (hU hx).1 j (hzx.trans hscale)) hxy
  let z := p+(amp j*r) • v
  have hzp : z-p = (amp j*r) • v := add_sub_cancel_left p _
  have hnorm : ‖z-p‖ = amp j*r*‖v‖ := by rw [hzp,norm_smul,Real.norm_of_nonneg (mul_pos (hamp _) hr).le]
  have hlen : dist z p ≤ b n*r := by
    rw [dist_eq_norm,hnorm]
    change _ ≤ (‖v‖+1)*amp j*r
    nlinarith only [mul_pos (hamp j) hr]
  have hshort : dist z p ≤ r := hlen.trans (mul_le_of_le_one_left hr.le ((hb n).2.trans (by norm_num)))
  have hzq : dist z q < 2*ρ := by linarith [dist_triangle z p q]
  have hzU : z ∈ ball q δ := by change dist z q < δ; linarith
  have hgz : 8*(a j*r) < g z := by
    have he := (abs_le.mp (htay hpU hzU (hshort.trans (by linarith)))).1
    have he' := mul_le_mul_of_nonneg_left (show ‖z-p‖ ≤ r by simpa [dist_eq_norm] using hshort) (ha j)
    rw [show fderiv ℝ g p (z-p) = amp j*r*(fderiv ℝ g p v) by rw [hzp,map_smul,smul_eq_mul]] at he
    have happ := mul_lt_mul_of_pos_left (hU hpU).2.2.1 (mul_pos (hamp j) hr)
    have h10 : 9*(a j*r) ≤ amp j*r := by
      dsimp [amp]
      nlinarith only [mul_nonneg (ha j) hr.le,mul_nonneg (show 0 ≤ (1/2:ℝ)^j by positivity) hr.le]
    linarith only [hgp,he,he',happ,h10]
  have hzD : z ∈ Dᶜ := fun h ↦ ((mul_nonneg (by norm_num : (0:ℝ)≤8) (mul_nonneg (ha j) hr.le)).trans_lt hgz).not_ge
    ((hU hzU).2.2.2.mp h)
  refine ⟨z,hzD,hlen,?_⟩
  rintro y ⟨hyb,hyD⟩ s hs hs'
  have hyz : dist y z < 4*r := hyb
  have hyU : y ∈ ball q δ := by change dist y q < δ; linarith [dist_triangle y z q]
  have hyp : 0 < g y := lt_of_not_ge (mt (hU hyU).2.2.2.mpr hyD)
  have hnorm' : ‖z-y‖ ≤ 4*r := by simpa [dist_eq_norm,norm_sub_rev] using hyz.le
  have hzpos : 2*(a j*‖z-y‖) < g z := by nlinarith only [hgz,mul_le_mul_of_nonneg_left hnorm' (ha j)]
  have hxpos := dini_chord hzU hyU hyp hzpos (fun x hx hxy ↦ htay hyU hx (by
    rw [dist_eq_norm]; exact hxy.trans hnorm')) hs hs'
  have hxU := (convex_ball q δ).mapsTo_lineMap hzU hyU (show s ∈ Icc (0:ℝ) 1 from ⟨hs,hs'⟩)
  have hxU' : z+s • (y-z) ∈ ball q δ := by simpa [AffineMap.lineMap_apply_module',add_comm] using hxU
  exact fun h ↦ hxpos.not_ge ((hU hxU').2.2.2.mp h)

end Schiffer
