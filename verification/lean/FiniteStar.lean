import FiniteShape

/-!
# Uniform local star centers for a regular boundary

A positive displacement of order `r²` in one fixed outgoing direction
dominates the quadratic bending error of a C² defining function. The same
constants work for boundary points near a fixed point of the wall.
-/

namespace Schiffer

open Set Metric Filter Topology
open scoped NNReal

noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- A Lipschitz Fréchet derivative bounds the quadratic Taylor remainder on a convex set. -/
theorem quadratic_taylor {g : E → ℝ} {U : Set E} (hU : Convex ℝ U)
    (hd : ∀ x ∈ U, DifferentiableAt ℝ g x) {M : ℝ≥0} (hM : LipschitzOnWith M (fderiv ℝ g) U)
    {x y : E} (hx : x ∈ U) (hy : y ∈ U) :
    |g y - g x - fderiv ℝ g x (y-x)| ≤ (M:ℝ) * ‖y-x‖^2 := by
  let S := U ∩ closedBall x (dist y x)
  have hS : Convex ℝ S := hU.inter (convex_closedBall _ _)
  have hxy : x ∈ S := ⟨hx, mem_closedBall_self dist_nonneg⟩
  have hyy : y ∈ S := ⟨hy,mem_closedBall.mpr le_rfl⟩
  have hgrad (z : E) (hz : z ∈ S) : ‖fderiv ℝ g z - fderiv ℝ g x‖ ≤ (M:ℝ)*‖y-x‖ := by
    rw [← dist_eq_norm, ← dist_eq_norm]
    exact (hM.dist_le_mul _ hz.1 _ hx).trans (mul_le_mul_of_nonneg_left hz.2 M.coe_nonneg)
  have h := hS.norm_image_sub_le_of_norm_fderiv_le' (fun z hz ↦ hd z hz.1) hgrad hxy hyy
  simpa [Real.norm_eq_abs, pow_two, mul_assoc] using h

private theorem chord_positive {g : E → ℝ} {U : Set E} (hU : Convex ℝ U) {M : ℝ} (hM : 0 ≤ M)
    (htay : ∀ x ∈ U, ∀ y ∈ U, |g y - g x - fderiv ℝ g x (y-x)| ≤ M * ‖y-x‖^2)
    {z y : E} (hz : z ∈ U) (hy : y ∈ U) (hy' : 0 < g y) (hz' : 2*(M*‖z-y‖^2) < g z)
    {s : ℝ} (hs : 0 ≤ s) (hs' : s ≤ 1) : 0 < g (z + s • (y-z)) := by
  let x := z + s • (y-z)
  let t := 1-s
  have ht : 0 ≤ t := sub_nonneg.mpr hs'
  have ht₁ : t ≤ 1 := sub_le_self _ hs
  have hx : x ∈ U := by
    have := hU.mapsTo_lineMap hz hy (show s ∈ Icc (0:ℝ) 1 from ⟨hs,hs'⟩)
    simpa [x,AffineMap.lineMap_apply_module', add_comm] using this
  have hxy : x-y = t • (z-y) := by simp [x,t,sub_smul,smul_sub]; abel
  let B := M * ‖z-y‖^2
  have hB : 0 ≤ B := mul_nonneg hM (sq_nonneg _)
  have h₁ : g z - g y - fderiv ℝ g y (z-y) ≤ B := (abs_le.mp (htay y hy z hz)).2
  have h₂ := (abs_le.mp (htay y hy x hx)).1
  rw [hxy,map_smul,smul_eq_mul,norm_smul,Real.norm_of_nonneg ht] at h₂
  have h₃ : M * (t*‖z-y‖)^2 ≤ t * B := by
    calc
      M * (t*‖z-y‖)^2 = t^2 * B := by dsimp [B]; ring
      _ ≤ t * B := mul_le_mul_of_nonneg_right (by nlinarith [mul_nonneg ht (sub_nonneg.mpr ht₁)]) hB
  have hl : t * (g z - 2*B) + (1-t)*g y ≤ g x := by
    linarith only [h₂,h₃,mul_le_mul_of_nonneg_left h₁ ht]
  have hp : 0 < t * (g z - 2*B) + (1-t)*g y := by
    rcases ht.eq_or_lt with h | h
    · simp [← h,hy']
    · exact add_pos_of_pos_of_nonneg (mul_pos h (sub_pos.mpr hz')) (mul_nonneg (sub_nonneg.mpr ht₁) hy'.le)
  exact hp.trans_le hl

/-- The exterior of a C² solid is uniformly star-shaped in balls of radius
`4*r` about centers at distance at most `C*r²` from the boundary. -/
theorem Solid.local_star_centers {X : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X]
    [FiniteDimensional ℝ X] {D : Set X} (hD : Solid D) {q : X} (hq : q ∈ frontier D) :
    ∃ ρ > 0, ∃ C > 0, ∀ p ∈ frontier D ∩ ball q ρ, ∀ r : ℝ, 0 < r → r < ρ →
      ∃ z : X, dist z p ≤ C*r^2 ∧ ∀ y ∈ ball z (4*r) ∩ Dᶜ, ∀ s : ℝ, 0 ≤ s → s ≤ 1 →
        z + s • (y-z) ∈ Dᶜ := by
  obtain ⟨g,hg,-,hgrad,hwall⟩ := hD.wall q hq
  have hne : ∃ w, fderiv ℝ g q w ≠ 0 := by
    by_contra! h
    exact hgrad (ContinuousLinearMap.ext h)
  obtain ⟨w,hw⟩ := hne
  let v := (2 / fderiv ℝ g q w) • w
  have hv : fderiv ℝ g q v = 2 := by simp [v,smul_eq_mul,hw]
  have hg₁ := hg.fderiv_right (by decide : (1 : WithTop ℕ∞) + 1 ≤ 2)
  obtain ⟨M,V,hV,hM⟩ := hg₁.exists_lipschitzOnWith
  have hvc : ContinuousAt (fun p ↦ fderiv ℝ g p v) q := hg₁.continuousAt.clm_apply continuousAt_const
  have hpos : ∀ᶠ p in 𝓝 q, 1 < fderiv ℝ g p v := hvc (lt_mem_nhds (by change 1 < fderiv ℝ g q v; rw [hv]; norm_num))
  have hreg := (hg.eventually (by decide)).and (hpos.and hwall)
  obtain ⟨δ,hδ,hδU⟩ := Metric.mem_nhds_iff.mp (inter_mem hV hreg)
  let U := ball q δ
  have hU : Convex ℝ U := convex_ball _ _
  have htay := @quadratic_taylor X _ _ g U hU
    (fun x hx ↦ (hδU hx).2.1.differentiableAt (by decide)) M (hM.mono (fun _ hx ↦ (hδU hx).1))
  let K := 34 * (M:ℝ) + 1
  have hK : 0 < K := by dsimp [K]; positivity
  let C := K*(‖v‖+1)
  have hC : 0 < C := by dsimp [C]; positivity
  let ρ := min (δ/8) (1/C)
  have hρ : 0 < ρ := lt_min (by positivity) (by positivity)
  have hρδ : ρ ≤ δ/8 := min_le_left ..
  refine ⟨ρ,hρ,C,hC,?_⟩
  rintro p ⟨hp,hpq⟩ r hr hrρ
  have hpq' : dist p q < ρ := hpq
  have hpU : p ∈ U := by change dist p q < δ; linarith
  have hgp : g p = 0 := by
    have he := (hδU hpU).2.2.2
    have hle := he.mp (hD.compact.isClosed.frontier_subset hp)
    by_contra hn
    have hlt := lt_of_le_of_ne hle hn
    have hlocal : ∀ᶠ z in 𝓝 p, z ∈ D := by
      filter_upwards [isOpen_ball.mem_nhds hpU, (hδU hpU).2.1.continuousAt (gt_mem_nhds hlt)] with z hz hgz
      exact (hδU hz).2.2.2.mpr hgz.le
    exact hp.2 (mem_interior_iff_mem_nhds.mpr hlocal)
  let z := p + (K*r^2) • v
  have hzp : z-p = (K*r^2) • v := add_sub_cancel_left p _
  have hnorm : ‖z-p‖ = K*r^2*‖v‖ := by rw [hzp,norm_smul,Real.norm_of_nonneg (by positivity)]
  have hlen : dist z p ≤ C*r^2 := by rw [dist_eq_norm,hnorm]; dsimp [C]; nlinarith [sq_nonneg r]
  have hrC : r*C < 1 := (lt_div_iff₀ hC).mp (hrρ.trans_le (min_le_right ..))
  have hshort : C*r^2 ≤ r := by nlinarith [mul_le_mul_of_nonneg_right hrC.le hr.le]
  have hzpR := hlen.trans hshort
  have hzq : dist z q < 2*ρ := by linarith [dist_triangle z p q]
  have hzU : z ∈ U := by change dist z q < δ; linarith
  have hgz : 32*((M:ℝ)*r^2) < g z := by
    have hlow := (abs_le.mp (htay hpU hzU)).1
    rw [hgp,sub_zero,hzp,map_smul,smul_eq_mul] at hlow
    have ht : ‖z-p‖^2 ≤ r^2 := by simpa [dist_eq_norm] using pow_le_pow_left₀ dist_nonneg hzpR 2
    rw [← hzp] at hlow
    have hdir := (hδU hpU).2.2.1
    have hbig := mul_lt_mul_of_pos_left hdir (show 0 < K*r^2 by positivity)
    dsimp [K] at hbig hlow
    nlinarith [mul_le_mul_of_nonneg_left ht M.coe_nonneg, sq_pos_of_pos hr, M.coe_nonneg]
  refine ⟨z,hlen,?_⟩
  rintro y ⟨hyb,hyD⟩ s hs hs'
  have hyz : dist y z < 4*r := hyb
  have hyU : y ∈ U := by change dist y q < δ; linarith [dist_triangle y z q]
  have hyp : 0 < g y := lt_of_not_ge (mt (hδU hyU).2.2.2.mpr hyD)
  have hbd : ‖z-y‖^2 ≤ (4*r)^2 := by
    apply pow_le_pow_left₀ (norm_nonneg _) _ 2
    simpa [dist_eq_norm,norm_sub_rev] using hyz.le
  have hzpos : 2*((M:ℝ)*‖z-y‖^2) < g z := by
    nlinarith only [hgz,mul_le_mul_of_nonneg_left hbd M.coe_nonneg]
  have hxpos := chord_positive hU M.coe_nonneg (fun x hx y hy ↦ htay hx hy) hzU hyU hyp hzpos hs hs'
  have hxU := hU.mapsTo_lineMap hzU hyU (show s ∈ Icc (0:ℝ) 1 from ⟨hs,hs'⟩)
  have hxU' : z + s • (y-z) ∈ U := by simpa [AffineMap.lineMap_apply_module', add_comm] using hxU
  exact fun h ↦ hxpos.not_ge ((hδU hxU').2.2.2.mp h)

end

end Schiffer
