import FiniteStar
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.Convex.Strict

/-! # Strictly convex analytic perturbations of a circular level -/

open Set Metric Filter Topology InnerProductSpace
open scoped RealInnerProductSpace NNReal
noncomputable section

namespace OneWaveLevel

/-- Closed annulus on which the perturbation is controlled. -/
def band (j δ : ℝ) : Set ℂ := {z | j-δ ≤ ‖z‖ ∧ ‖z‖ ≤ j+δ}

def circleError (j : ℝ) (g : ℂ → ℝ) (z : ℂ) : ℝ := g z - (‖z‖^2-j^2)

/-- Value, gradient and Hessian bounds on the perturbation of the circular
defining function. All derivatives are real Fréchet derivatives. -/
def Close (j δ ε : ℝ) (g : ℂ → ℝ) : Prop := ∀ z ∈ band j δ,
  |circleError j g z| ≤ ε ∧ ‖fderiv ℝ (circleError j g) z‖ ≤ ε ∧
    ‖fderiv ℝ (fderiv ℝ (circleError j g)) z‖ ≤ ε

/-- Fill the inner ball and attach the nonpositive part of the annulus.
The choice of solid is fixed for all perturbations at this band width. -/
def levelSolid (j δ : ℝ) (g : ℂ → ℝ) : Set ℂ :=
  closedBall (0:ℂ) (j-δ) ∪ {z ∈ band j δ | g z ≤ 0}

/-- The annular zero set bounds a strictly convex compact set. On its
boundary the given analytic function itself is a regular defining function. -/
theorem convex_level {j δ : ℝ} (hj : 0 < j) (hδ : 0 < δ) (hδj : δ < j) :
    ∃ ε > 0, ∀ g : ℂ → ℝ, AnalyticOnNhd ℝ g (band j δ) → Close j δ ε g →
      let K := levelSolid j δ g
      IsCompact K ∧ StrictConvex ℝ K ∧ closedBall (0:ℂ) (j-δ) ⊆ interior K ∧
        K ⊆ ball 0 (j+δ) ∧ ∀ z ∈ frontier K, g z = 0 ∧ fderiv ℝ g z ≠ 0 ∧
          ∀ᶠ x in 𝓝 z, x ∈ K ↔ g x ≤ 0 := by
  let d := δ/4
  have hd : 0<d := by dsimp [d]; positivity
  have hδd : δ=4*d := by dsimp [d]; ring
  let ε := min (d^2/8) (min (d/8) (1/4))
  have he : 0<ε := lt_min (by positivity) (lt_min (by positivity) (by norm_num))
  have he₂ : ε ≤ d^2/8 := min_le_left ..
  have he₁ : ε ≤ d/8 := (min_le_right ..).trans (min_le_left ..)
  have he₀ : ε ≤ 1/4 := (min_le_right ..).trans (min_le_right ..)
  refine ⟨ε,he,?_⟩
  intro g hg hclose
  let h := circleError j g
  let S := band j δ
  let K := closedBall (0:ℂ) (j-δ) ∪ {z ∈ S | g z ≤ 0}
  have hSc : IsClosed S := (isClosed_le continuous_const continuous_norm).inter
    (isClosed_le continuous_norm continuous_const)
  have hKc : IsClosed K := isClosed_closedBall.union (hSc.isClosed_le
    (fun z hz ↦ (hg z hz).continuousAt.continuousWithinAt) continuousOn_const)
  have hform (x : ℂ) : g x = ‖x‖^2-j^2+h x := by dsimp [h,circleError]; ring
  have hreg {x : ℂ} (hx : x ∈ S) : ContDiffAt ℝ 2 h x :=
    (hg x hx).contDiffAt.sub ((contDiff_norm_sq ℝ).contDiffAt.sub contDiffAt_const)
  have hdiff {x : ℂ} (hx : x ∈ S) (w : ℂ) :
      fderiv ℝ g x w = 2*⟪x,w⟫_ℝ + fderiv ℝ h x w := by
    have heq : g = fun y ↦ ‖y‖^2-j^2+h y := funext hform
    have hder := (((hasFDerivAt_id x).norm_sq.sub_const (j^2)).add
      ((hreg hx).differentiableAt (by decide)).hasFDerivAt).fderiv
    conv_lhs => rw [heq]
    simpa only [ContinuousLinearMap.add_apply,ContinuousLinearMap.smul_apply,
      ContinuousLinearMap.comp_apply,ContinuousLinearMap.id_apply,id_eq,Pi.add_apply,innerSL_apply,
      nsmul_eq_mul,Nat.cast_ofNat] using congrArg (fun L : ℂ →L[ℝ] ℝ ↦ L w) hder
  have hlower : 0 < j-2*d := by linarith
  have hiSq : (j-2*d)^2+ε < j^2 := by nlinarith [mul_pos hd (show 0<j-2*d by linarith),sq_pos_of_pos hd]
  have hoSq : j^2+ε < (j+2*d)^2 := by nlinarith [mul_pos hj hd,sq_pos_of_pos hd]
  have core : ball (0:ℂ) (j-2*d) ⊆ K := by
    intro x hx
    have hh : ‖x‖ < j-2*d := by simpa [mem_ball] using hx
    by_cases hlo : ‖x‖ ≤ j-δ
    · exact Or.inl (by simpa [mem_closedBall] using hlo)
    · have hxS : x ∈ S := ⟨(lt_of_not_ge hlo).le,by linarith⟩
      have hsmall := (le_abs_self _).trans (hclose x hxS).1
      have hsq := pow_le_pow_left₀ (norm_nonneg x) hh.le 2
      refine Or.inr ⟨hxS,?_⟩
      rw [hform]
      change h x ≤ ε at hsmall
      linarith
  have hi : closedBall (0:ℂ) (j-δ) ⊆ interior K :=
    (closedBall_subset_ball (by linarith)).trans (interior_maximal core isOpen_ball)
  have radial {x : ℂ} (hx : x ∈ K) : ‖x‖^2 ≤ j^2+ε := by
    rcases hx with hxc | ⟨hxS,hxg⟩
    · have h1 : ‖x‖≤j-δ := by simpa [mem_closedBall] using hxc
      have hsq := pow_le_pow_left₀ (norm_nonneg x) (show ‖x‖≤j by linarith) 2
      linarith
    · have hl := (abs_le.mp (hclose x hxS).1).1
      rw [hform] at hxg
      change -ε ≤ h x at hl
      linarith
  have outer : K ⊆ ball 0 (j+2*d) := by
    intro x hx
    rw [mem_ball,dist_zero_right]
    exact lt_of_not_ge (fun hh ↦ ((radial hx).trans_lt hoSq).not_ge
      (pow_le_pow_left₀ (by positivity) hh 2))
  have chart {z : ℂ} (hz : j-δ < ‖z‖) (hz' : ‖z‖ < j+δ) :
      ∀ᶠ x in 𝓝 z, x ∈ K ↔ g x≤0 := by
    filter_upwards [continuous_norm.continuousAt (lt_mem_nhds hz),
      continuous_norm.continuousAt (gt_mem_nhds hz')] with x hx hx'
    change j-δ<‖x‖ at hx
    change ‖x‖<j+δ at hx'
    constructor
    · rintro (hc | hS)
      · exact False.elim (hx.not_ge (by simpa [mem_closedBall] using hc))
      · exact hS.2
    · exact fun h ↦ Or.inr ⟨⟨hx.le,hx'.le⟩,h⟩
  have low {z : ℂ} (hz : z ∉ interior K) : j-2*d ≤ ‖z‖ := by
    by_contra! hh
    exact hz (interior_maximal core isOpen_ball (by simpa [mem_ball] using hh))
  have pos {z : ℂ} (hz : z ∉ interior K) (ho : ‖z‖ < j+2*d) : 0≤g z := by
    have hl := low hz
    have hzS : z ∈ S := ⟨by linarith,by linarith⟩
    by_contra! hh
    apply hz
    apply mem_interior_iff_mem_nhds.mpr
    filter_upwards [chart (by linarith : j-δ<‖z‖) (by linarith), (hg z hzS).continuousAt
      (gt_mem_nhds hh)] with x hK hx using hK.mpr hx.le
  have support {z x : ℂ} (hz : z ∉ interior K) (ho : ‖z‖<j+2*d) (hx : x ∈ K) (hxz : x ≠ z) :
      fderiv ℝ g z (x-z) < 0 := by
    have hl := low hz
    have hzS : z ∈ S := ⟨by linarith,by linarith⟩
    have hgz := pos hz ho
    have hsq := norm_add_sq_real z (x-z)
    rw [add_sub_cancel ..] at hsq
    have hne : 0 < ‖x-z‖ := norm_pos_iff.mpr (sub_ne_zero.mpr hxz)
    rw [hdiff hzS]
    by_cases hnear : ‖x-z‖ < d
    · let U := ball z d
      have hUS : U ⊆ S := by
        intro y hy
        have hyd : dist y z < d := hy
        have h1 := dist_triangle y z 0
        have h2 := dist_triangle z y 0
        rw [dist_zero_right,dist_zero_right] at h1 h2
        rw [dist_comm z y] at h2
        exact ⟨by linarith,by linarith⟩
      have hxU : x ∈ U := by simpa [U,mem_ball,dist_eq_norm] using hnear
      have hzU : z ∈ U := mem_ball_self hd
      let M : ℝ≥0 := ⟨ε,he.le⟩
      have hL : LipschitzOnWith M (fderiv ℝ h) U := (convex_ball z d).lipschitzOnWith_of_nnnorm_fderiv_le
        (fun y hy ↦ ((hreg (hUS hy)).fderiv_right (by decide : (1 : WithTop ℕ∞)+1≤2)).differentiableAt le_rfl)
        (fun y hy ↦ (hclose y (hUS hy)).2.2)
      have ht := (abs_le.mp (Schiffer.quadratic_taylor (convex_ball z d)
        (fun y hy ↦ (hreg (hUS hy)).differentiableAt (by decide)) hL hzU hxU)).1
      have hxlo : j-δ<‖x‖ := by
        have h2 := dist_triangle z x 0
        rw [dist_zero_right,dist_zero_right,dist_eq_norm,norm_sub_rev z x] at h2
        linarith
      have hxo : ‖x‖ < j+2*d := by simpa [mem_ball] using outer hx
      have hxg := (chart hxlo (by linarith)).self_of_nhds.mp hx
      change -(ε*‖x-z‖^2) ≤ h x-h z-fderiv ℝ h z (x-z) at ht
      rw [hform] at hxg hgz
      nlinarith only [hxg,hgz,hsq,ht,mul_le_mul_of_nonneg_right he₀ (sq_nonneg ‖x-z‖),sq_pos_of_pos hne]
    · have hfar : d≤‖x-z‖ := le_of_not_gt hnear
      have hdz := (fderiv ℝ h z).le_of_opNorm_le (hclose z hzS).2.1 (x-z)
      have hlin := (le_abs_self _).trans hdz
      have her := (le_abs_self _).trans (hclose z hzS).1
      change h z ≤ ε at her
      rw [hform] at hgz
      have heDist : ε ≤ ‖x-z‖ / 8 := by linarith
      nlinarith only [hsq,hlin,her,hgz,radial hx,mul_le_mul_of_nonneg_right heDist hne.le,
        pow_le_pow_left₀ hd.le hfar 2,he₂,sq_pos_of_pos hne]
  have strict : StrictConvex ℝ K := by
    intro x hx y hy hxy a b ha hb hab
    let z := a • x+b • y
    have hzo : z ∈ ball 0 (j+2*d) := (convex_ball ..) (outer hx) (outer hy) ha.le hb.le hab
    have ho : ‖z‖ < j+2*d := by simpa [mem_ball] using hzo
    by_contra hz
    have hlin : a * fderiv ℝ g z (x-z) + b * fderiv ℝ g z (y-z) = 0 := by
      have heq : a • (x-z)+b • (y-z)=0 := by
        simp only [smul_sub]
        rw [show a • x-a • z+(b • y-b • z)=z-(a • z+b • z) by dsimp [z]; abel,← add_smul,hab,one_smul,sub_self]
      simpa only [map_add,map_smul,map_zero,smul_eq_mul] using congrArg (fderiv ℝ g z) heq
    have aux {v : ℂ} (hv : v ∈ K) : fderiv ℝ g z (v-z) ≤ 0 := by
      rcases eq_or_ne v z with rfl | hh
      · simp
      · exact (support hz ho hv hh).le
    by_cases hxz : x=z
    · have hyz : y≠z := fun hh ↦ hxy (hxz.trans hh.symm)
      linarith only [hlin,mul_nonpos_of_nonneg_of_nonpos ha.le (aux hx),mul_neg_of_pos_of_neg hb (support hz ho hy hyz)]
    · linarith only [hlin,mul_neg_of_pos_of_neg ha (support hz ho hx hxz),mul_nonpos_of_nonneg_of_nonpos hb.le (aux hy)]
  have hcompact : IsCompact K := (isCompact_closedBall 0 (j+2*d)).of_isClosed_subset hKc (outer.trans ball_subset_closedBall)
  refine ⟨hcompact,strict,hi,outer.trans (ball_subset_ball (by linarith)),?_⟩
  intro z hz
  have hzK := hKc.frontier_subset hz
  have ho : ‖z‖ < j+2*d := by simpa [mem_ball] using outer hzK
  have hl := low hz.2
  have heq := chart (by linarith : j-δ<‖z‖) (by linarith)
  refine ⟨le_antisymm (heq.self_of_nhds.mp hzK) (pos hz.2 ho),?_,heq⟩
  have h0 : (0:ℂ) ∈ K := core (mem_ball_self hlower)
  have hz0 : (0:ℂ)≠z := by intro heq; rw [← heq,norm_zero] at hl; linarith
  have hsep := support hz.2 ho h0 hz0
  intro hn
  simp [hn] at hsep

theorem exists_convex_level {j δ : ℝ} (hj : 0 < j) (hδ : 0 < δ) (hδj : δ < j) :
    ∃ ε > 0, ∀ g : ℂ → ℝ, AnalyticOnNhd ℝ g (band j δ) → Close j δ ε g →
      ∃ K : Set ℂ, IsCompact K ∧ StrictConvex ℝ K ∧ closedBall (0:ℂ) (j-δ) ⊆ interior K ∧
        K ⊆ ball 0 (j+δ) ∧ ∀ z ∈ frontier K, g z = 0 ∧ fderiv ℝ g z ≠ 0 ∧
          ∀ᶠ x in 𝓝 z, x ∈ K ↔ g x ≤ 0 := by
  obtain ⟨ε,he,H⟩ := convex_level hj hδ hδj
  exact ⟨ε,he,fun g hg hc ↦ ⟨_,H g hg hc⟩⟩

/-- Uniform convergence of the defining functions squeezes the same fixed
family of solids between balls of radii tending to the reference radius. -/
theorem levelSolid_sandwich {ι : Type*} {l : Filter ι} {G : ι → ℂ → ℝ} {j δ : ℝ}
    (hδ : 0<δ) (hδj : δ<j)
    (hconv : ∀ ε>0, ∀ᶠ i in l, ∀ z ∈ band j δ, |circleError j (G i) z| ≤ ε) :
    ∀ η>0, ∀ᶠ i in l, closedBall (0:ℂ) (j-η) ⊆ interior (levelSolid j δ (G i)) ∧
      levelSolid j δ (G i) ⊆ ball 0 (j+η) := by
  intro η hη
  let d := min (η/2) (δ/2)
  have hd : 0<d := lt_min (by positivity) (by positivity)
  have hdη : d<η := (min_le_left ..).trans_lt (by linarith)
  have hdδ : d<δ := (min_le_right ..).trans_lt (by linarith)
  have hinner : 0<j^2-(j-d)^2 := by nlinarith [mul_pos hd (show 0<j-d by linarith),sq_pos_of_pos hd]
  have houter : 0<(j+d)^2-j^2 := by nlinarith [mul_pos hd (hδ.trans hδj),sq_pos_of_pos hd]
  let e := min (j^2-(j-d)^2) ((j+d)^2-j^2) / 2
  have h₁ : e < j^2-(j-d)^2 := by dsimp [e]; linarith only [hinner,min_le_left (j^2-(j-d)^2) ((j+d)^2-j^2)]
  have h₂ : e < (j+d)^2-j^2 := by dsimp [e]; linarith only [houter,min_le_right (j^2-(j-d)^2) ((j+d)^2-j^2)]
  filter_upwards [hconv e (half_pos (lt_min hinner houter))] with i hi
  have hcore : ball (0:ℂ) (j-d) ⊆ levelSolid j δ (G i) := by
    intro z hz
    have hnorm : ‖z‖<j-d := by simpa [mem_ball] using hz
    by_cases hc : ‖z‖≤j-δ
    · exact Or.inl (by simpa [mem_closedBall] using hc)
    · have hs : z ∈ band j δ := ⟨(lt_of_not_ge hc).le,by linarith⟩
      have he := (abs_le.mp (hi z hs)).2
      dsimp [circleError] at he
      exact Or.inr ⟨hs,by linarith [pow_le_pow_left₀ (norm_nonneg z) hnorm.le 2]⟩
  refine ⟨(closedBall_subset_ball (by linarith)).trans (interior_maximal hcore isOpen_ball),?_⟩
  rintro z (hz | ⟨hs,hg⟩)
  · exact (closedBall_subset_ball (by linarith)) hz
  · have he := (abs_le.mp (hi z hs)).1
    dsimp [circleError] at he
    rw [mem_ball,dist_zero_right]
    by_contra! hn
    have hsq := pow_le_pow_left₀ (show 0≤j+d by linarith) (show j+d≤‖z‖ by linarith) 2
    linarith

end OneWaveLevel
