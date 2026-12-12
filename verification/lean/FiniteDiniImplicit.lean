import FiniteDiniModulus
import FiniteGraphCharts

/-! # An integral Dini modulus for the implicit graph of a Dini defining function -/

open Set Metric Topology Filter
open private Schiffer.FiniteList.split_axis Schiffer.FiniteList.graph_height from FiniteGraphCharts
noncomputable section

namespace Schiffer

variable {E Y : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y]

private theorem graph_zero {G : Y × ℝ → ℝ} {f : Y → ℝ}
    (hg : ContDiffAt ℝ 1 G 0) (hf : ContinuousAt f 0) (hf0 : f 0 = 0)
    (he : ∀ᶠ z : Y × ℝ in 𝓝 0, 0 < G z ↔ f z.1 < z.2) :
    ∀ᶠ y in 𝓝 0, G (y,f y) = 0 := by
  have ht : Tendsto (fun y : Y ↦ (y,f y)) (𝓝 0) (𝓝 0) := by
    simpa [hf0] using (continuousAt_id.prodMk hf).tendsto
  filter_upwards [ht he.eventually_nhds,ht (hg.eventually (by decide))] with y hy hG
  change ContDiffAt ℝ 1 G (y,f y) at hG
  have hle := not_lt.mp ((not_congr hy.self_of_nhds).mpr (lt_irrefl (f y)))
  apply le_antisymm hle
  by_contra! hlt
  have hc : Continuous (fun t : ℝ ↦ (y,t)) := continuous_const.prodMk continuous_id
  have hloc : ∀ᶠ t in 𝓝[>] (f y), 0<G (y,t) ↔ f y<t :=
    (hc.continuousAt.tendsto.mono_left nhdsWithin_le_nhds) hy
  have hneg : ∀ᶠ t in 𝓝[>] (f y), G (y,t)<0 :=
    ((hG.continuousAt.comp hc.continuousAt).tendsto.mono_left nhdsWithin_le_nhds) (gt_mem_nhds hlt)
  have habove : ∀ᶠ t in 𝓝[>] (f y), f y<t := self_mem_nhdsWithin
  obtain ⟨t,ht,he',hn⟩ := (habove.and (hloc.and hneg)).exists
  exact hn.not_gt (he'.mpr ht)

private theorem modulus_of_implicit {q : E} (A : (Y × ℝ) ≃L[ℝ] E) {g : E → ℝ} {f : Y → ℝ}
    (hg : ContDiffAt ℝ 1 g q) (hv : 1 < fderiv ℝ g q (A (0,1)))
    (hf : ContDiffAt ℝ 1 f 0) (hf0 : f 0 = 0) (hz : ∀ᶠ y in 𝓝 0, g (q+A (y,f y)) = 0)
    {R : ℝ} (hR : 0<R) {a : ℕ → ℝ} (ha : ∀ n, 0≤a n) (hasum : Summable a)
    (hmod : ∀ x ∈ ball q R, ∀ y ∈ ball q R, ∀ n : ℕ, dist x y ≤ R*(1/2:ℝ)^n →
      ‖fderiv ℝ g x-fderiv ℝ g y‖ ≤ a n) :
    ∃ ω : ℝ → ℝ, DiniModulus ω ∧ ∃ ρ > 0, ∀ x ∈ ball (0:Y) ρ, ∀ y ∈ ball (0:Y) ρ,
      ‖fderiv ℝ f x-fderiv ℝ f y‖ ≤ ω (dist x y) := by
  let F := fun y ↦ q+A (y,f y)
  let W := fun y ↦ fderiv ℝ g (F y)
  let L := fun y ↦ A.toContinuousLinearMap.comp ((ContinuousLinearMap.id ℝ Y).prod (fderiv ℝ f y))
  have hF : ContDiffAt ℝ 1 F 0 := contDiffAt_const.add (A.contDiff.contDiffAt.comp 0 (contDiffAt_id.prodMk hf))
  have hF0 : F 0 = q := by simp [F,hf0]
  have ht : Tendsto F (𝓝 0) (𝓝 q) := hF0 ▸ hF.continuousAt.tendsto
  have hver : ∀ᶠ x in 𝓝 q, 1 < fderiv ℝ g x (A (0,1)) :=
    ((hg.fderiv_right (by decide : (0 : WithTop ℕ∞)+1 ≤ 1)).continuousAt.clm_apply continuousAt_const)
      (lt_mem_nhds hv)
  obtain ⟨M,V,hV,hM⟩ := hF.exists_lipschitzOnWith
  let C := ‖fderiv ℝ F 0‖+1
  have hC : 0<C := by dsimp [C]; positivity
  have hbound : ∀ᶠ x in 𝓝 0, ‖fderiv ℝ F x‖ < C :=
    (hF.fderiv_right (by decide : (0 : WithTop ℕ∞)+1 ≤ 1)).continuousAt.norm
      (gt_mem_nhds (by dsimp [C]; linarith))
  have hloc := inter_mem hV ((hf.eventually (by decide)).and (hbound.and (hz.eventually_nhds.and
    (ht (inter_mem (ball_mem_nhds q hR) ((hg.eventually (by decide)).and hver))))))
  obtain ⟨δ,hδ,hδU⟩ := Metric.mem_nhds_iff.mp hloc
  let T := R/((M:ℝ)+1)
  have hT : 0<T := by dsimp [T]; positivity
  have hMT : (M:ℝ)*T ≤ R := by
    have hrel : T*((M:ℝ)+1)=R := div_mul_cancel₀ _ (by positivity)
    nlinarith only [hrel,hT]
  let ρ := min δ (T/3)
  have hρ : 0<ρ := lt_min hδ (by positivity)
  have hρT : ρ ≤ T/3 := min_le_right ..
  let S := ball (0:Y) ρ
  have hU {x : Y} (hx : x ∈ S) := hδU ((ball_subset_ball (min_le_left ..)) hx)
  have hL {x : Y} (hx : x ∈ S) : HasFDerivAt F (L x) x :=
    (A.hasFDerivAt.comp x ((hasFDerivAt_id x).prodMk ((hU hx).2.1.differentiableAt le_rfl).hasFDerivAt)).const_add q
  have hzero {x : Y} (hx : x ∈ S) (v : Y) : W x (L x v) = 0 := by
    have der := (((hU hx).2.2.2.2.2.1.differentiableAt le_rfl).hasFDerivAt.comp x (hL hx)).fderiv
    have he : g ∘ F =ᶠ[𝓝 x] fun _ ↦ 0 := (hU hx).2.2.2.1
    have hh := der.symm.trans (he.fderiv_eq (𝕜 := ℝ))
    simpa [W] using congrArg (fun B : Y →L[ℝ] ℝ ↦ B v) hh
  have hdiam (x : Y) (hx : x ∈ S) (y : Y) (hy : y ∈ S) : dist x y ≤ T := by
    have h1 : dist x 0 < ρ := hx
    have h2 : dist y 0 < ρ := hy
    linarith [dist_triangle_right x y 0]
  have hosc (x : Y) (hx : x ∈ S) (y : Y) (hy : y ∈ S) (n : ℕ) (hxy : dist x y ≤ T*(1/2:ℝ)^n) :
      ‖fderiv ℝ f x - fderiv ℝ f y‖ ≤ C*a n := by
    have hsmall : dist (F x) (F y) ≤ R*(1/2:ℝ)^n :=
      (hM.dist_le_mul x (hU hx).1 y (hU hy).1).trans ((mul_le_mul_of_nonneg_left hxy M.coe_nonneg).trans
        (by rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right hMT (by positivity)))
    have hgrad : ‖W y-W x‖ ≤ a n := hmod _ (hU hy).2.2.2.2.1 _ (hU hx).2.2.2.2.1 n
      (by simpa only [dist_comm] using hsmall)
    have hb : ‖L x‖ ≤ C := by rw [← (hL hx).fderiv]; exact (hU hx).2.2.1.le
    apply ContinuousLinearMap.opNorm_le_bound _ (mul_nonneg hC.le (ha n))
    intro v
    let d := (fderiv ℝ f x - fderiv ℝ f y) v
    have dy : L x v-L y v = d • A (0,1) := by
      change A (v,fderiv ℝ f x v)-A (v,fderiv ℝ f y v)=d • A (0,1)
      rw [← map_sub,← map_smul]
      congr 1
      apply Prod.ext <;> simp [d]
    have heq : (W y-W x) (L x v) = d* W y (A (0,1)) := by
      have hz₁ := hzero hx v
      have hz₂ := hzero hy v
      have hh := congrArg (W y) dy
      rw [map_sub,map_smul,smul_eq_mul,hz₂,sub_zero] at hh
      simpa [hz₁] using hh
    have hcoef : 1 < W y (A (0,1)) := (hU hy).2.2.2.2.2.2
    have hle : ‖d‖ ≤ ‖(W y-W x) (L x v)‖ := by
      rw [heq,norm_mul,Real.norm_of_nonneg (show 0 ≤ W y (A (0,1)) by linarith)]
      exact le_mul_of_one_le_right (norm_nonneg _) hcoef.le
    calc
      _ ≤ _ := hle
      _ ≤ a n*‖L x v‖ := (W y-W x).le_of_opNorm_le hgrad _
      _ ≤ a n*(C*‖v‖) := mul_le_mul_of_nonneg_left ((L x).le_of_opNorm_le hb _) (ha n)
      _ = _ := by ring
  obtain ⟨ω,hω,hfω⟩ := exists_diniModulus_of_dyadic (fderiv ℝ f) S hT
    (fun n ↦ mul_nonneg hC.le (ha n)) (hasum.mul_left C) hdiam hosc
  exact ⟨ω,hω,ρ,hρ,hfω⟩

/-- A regular defining function with a summable dyadic modulus can be
written locally as a one-sided graph with an integral Dini modulus. -/
theorem DiniAt.graphAt {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] [FiniteDimensional ℝ X]
    {D : Set X} {q : X} (h : DiniAt D q) : GraphAt D q := by
  obtain ⟨g,hg,hg0,hgn,hw,R,hR,a,ha,hasum,hmod⟩ := h
  have hn : ∃ y, fderiv ℝ g q y ≠ 0 := by
    by_contra! hh
    exact hgn (ContinuousLinearMap.ext hh)
  obtain ⟨y,hy⟩ := hn
  let v := (2/fderiv ℝ g q y) • y
  have hv : fderiv ℝ g q v = 2 := by simp [v,smul_eq_mul,hy]
  let H := LinearMap.ker (fderiv ℝ g q).toLinearMap
  obtain ⟨A,hA⟩ := Schiffer.FiniteList.split_axis (fderiv ℝ g q) v (by rw [hv]; norm_num)
  let F := fun z : H × ℝ ↦ q + A z
  let G := g ∘ F
  have hF0 : F 0 = q := by simp [F]
  have hg' : ContDiffAt ℝ 1 g (F 0) := hF0.symm ▸ hg
  have hG : ContDiffAt ℝ 1 G 0 := hg'.comp 0 ((contDiff_const.add A.contDiff).contDiffAt)
  have hG0 : G 0 = 0 := by simpa [G,hF0] using hg0
  have hd := (hg'.differentiableAt le_rfl).hasFDerivAt.comp 0
    (A.hasFDerivAt.const_add q : HasFDerivAt F A.toContinuousLinearMap 0)
  have hV : fderiv ℝ G 0 (0,1) = 2 := by
    rw [hd.fderiv]
    change fderiv ℝ g (F 0) (A (0,1)) = 2
    rw [hF0,show A ((0,1):H×ℝ)=v from hA,hv]
  haveI : CompleteSpace H := FiniteDimensional.complete ℝ H
  obtain ⟨f,hf0,hf,he⟩ := Schiffer.FiniteList.graph_height hG hG0 (by rw [hV]; norm_num)
  have hz := graph_zero hG hf.continuousAt hf0 he
  have hdir : 1<fderiv ℝ g q (A (0,1)) := by rw [hA,hv]; norm_num
  obtain ⟨ω,hω,ρ,hρ,hωb⟩ := modulus_of_implicit A hg hdir hf hf0 hz hR ha hasum hmod
  refine ⟨H,A.symm,f,ω,hf0,hf,?_,hω,ρ,hρ,fun x hx y hy _ ↦ hωb x hx y hy⟩
  have ht : Tendsto (fun x : X ↦ A.symm (x-q)) (𝓝 q) (𝓝 0) := by
    have hcont : ContinuousAt (fun x : X ↦ A.symm (x-q)) q := A.symm.continuous.continuousAt.comp
      (continuousAt_id.sub continuousAt_const)
    simpa using hcont.tendsto
  filter_upwards [ht he,hw] with x hx hw
  have heq : G (A.symm (x-q)) = g x := by simp [G,F,add_comm q]
  change 0<G (A.symm (x-q)) ↔ f (A.symm (x-q)).1 < (A.symm (x-q)).2 at hx
  rw [heq] at hx
  exact hw.trans (by simpa only [not_lt] using not_congr hx)

end Schiffer
