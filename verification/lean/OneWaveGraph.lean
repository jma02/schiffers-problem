import OneWaveDerivative
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.FDeriv

/-!
# Solving the graph equation and identifying its scalar evaluations

The derivative in the algebra variable is a nonzero real multiple of
the identity. A single strict derivative estimate on the algebra gives
uniqueness of all small scalar roots after evaluation. Both scalar roots
are first lifted to constant graphs, so no inverse estimate for the
evaluation homomorphism is needed.
-/

open Set Filter Topology Metric
open scoped Classical NNReal
noncomputable section

namespace OneWave.Graph
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

theorem implicit_of_scalar {B : Type*} [NormedAddCommGroup B] [NormedSpace ℝ B]
    [CompleteSpace V] [CompleteSpace B] {F : V × B → B} {dF : V × B →L[ℝ] B}
    {v₀ : V} {c : ℝ} (hf : HasStrictFDerivAt F dF (v₀,0)) (hz : F (v₀,0) = 0)
    (hc : c ≠ 0) (hvert : ∀ t, dF (0,t) = c • t) :
    ∃ (s : V → B) (ds : V →L[ℝ] B), s v₀ = 0 ∧ HasStrictFDerivAt s ds v₀ ∧
      ∀ᶠ v in 𝓝 v₀, F (v,s v) = 0 := by
  let G (x : V × B) := (x.1,F x)
  let dG := (ContinuousLinearMap.fst ℝ V B).prod dF
  have hker : LinearMap.ker dG.toLinearMap = ⊥ := by
    apply eq_bot_iff.mpr
    rintro ⟨v,t⟩ h
    change (v,dF (v,t)) = (0,0) at h
    obtain ⟨rfl,ht⟩ := Prod.mk.inj h
    rw [hvert] at ht
    exact Prod.ext rfl ((smul_eq_zero.mp ht).resolve_left hc)
  have hrange : LinearMap.range dG.toLinearMap = ⊤ := by
    rw [LinearMap.range_eq_top]
    rintro ⟨v,t⟩
    let b := c⁻¹ • (t-dF (v,0))
    refine ⟨(v,b),Prod.ext rfl ?_⟩
    change dF (v,b) = t
    rw [show (v,b) = ((v,0):V×B)+(0,b) by simp,map_add,hvert]
    dsimp [b]
    rw [smul_inv_smul₀ hc,add_sub_cancel]
  let L := ContinuousLinearEquiv.ofBijective dG hker hrange
  let x : V × B := (v₀,0)
  have hg : HasStrictFDerivAt G (L : V × B →L[ℝ] V × B) x :=
    (hasStrictFDerivAt_id (𝕜:=ℝ) x).fst.prodMk hf
  let g := hg.localInverse G L x
  have hx : G x = (v₀,0) := Prod.ext rfl hz
  have h₀ : g (v₀,0) = (v₀,0) := by
    have hh := hg.localInverse_apply_image
    rw [hx] at hh
    exact hh
  have hgi : HasStrictFDerivAt g (L.symm : V × B →L[ℝ] V × B) (v₀,0) := by
    have hi := hg.to_localInverse
    rw [hx] at hi
    exact hi
  have hj := (hasStrictFDerivAt_id (𝕜:=ℝ) v₀).prodMk (hasStrictFDerivAt_const (0:B) v₀)
  refine ⟨fun v => (g (v,0)).2,_,congrArg Prod.snd h₀,(hgi.comp v₀ hj).snd,?_⟩
  have inv := hg.eventually_right_inverse
  rw [hx] at inv
  filter_upwards [hj.continuousAt.eventually inv] with v hv
  have hv' : ((g (v,0)).1,F (g (v,0))) = (v,0) := hv
  have h₁ := (Prod.mk.inj hv').1
  have h₂ := (Prod.mk.inj hv').2
  exact (congrArg F (Prod.ext h₁.symm rfl : (v,(g (v,0)).2) = g (v,0))).trans h₂


variable {A : Type*} [NormedCommRing A] [NormedAlgebra ℂ A]
  [NormOneClass A]

open OneWaveSubstitution
open private OneWaveSubstitution.character_norm_le from OneWaveSubstitution

/-- The radius of scalar uniqueness is independent of the evaluation point. -/
theorem uniform_scalar_unique {F : V × A → A} {dF : V × A →L[ℝ] A} {v₀ : V} {c : ℝ}
    (hf : HasStrictFDerivAt F dF (v₀,0)) (hc : c ≠ 0)
    (hvert : ∀ t, dF (0,t) = c • t) :
    ∃ ε > 0, ∀ᶠ v in 𝓝 v₀, ∀ (χ : A →A[ℂ] ℂ) (z w : ℂ), ‖z‖ < ε → ‖w‖ < ε →
      χ (F (v,algebraMap ℂ A z)) = χ (F (v,algebraMap ℂ A w)) → z = w := by
  have hcn := norm_pos_iff.mpr hc
  let d : ℝ≥0 := ⟨‖c‖/2,(half_pos hcn).le⟩
  obtain ⟨S,hS,happ⟩ := hf.approximates_deriv_on_nhds
    (c := d) (Or.inr (show (0:ℝ) < ‖c‖/2 from half_pos hcn))
  obtain ⟨ε,hε,hsub⟩ := Metric.mem_nhds_iff.mp hS
  refine ⟨ε,hε,?_⟩
  filter_upwards [ball_mem_nhds v₀ hε] with v hv
  intro χ z w hz hw he
  let ι := algebraMap ℂ A
  have mem (t : ℂ) (ht : ‖t‖ < ε) : (v,ι t) ∈ S := by
    apply hsub
    rw [mem_ball,Prod.dist_eq,max_lt_iff,dist_zero_right]
    exact ⟨mem_ball.mp hv,by simpa only [ι,norm_algebraMap'] using ht⟩
  have b := happ _ (mem z hz) _ (mem w hw)
  have hdif : ((v,ι z) - (v,ι w) : V × A) = (0,ι (z-w)) :=
    Prod.ext (sub_self v) (map_sub ι z w).symm
  rw [hdif,hvert,Prod.norm_def,norm_zero,max_eq_right (norm_nonneg _),
    show ‖ι (z-w)‖ = ‖z-w‖ from norm_algebraMap' ..] at b
  have b' := (OneWaveSubstitution.character_norm_le χ _).trans b
  have hs (t : A) : χ (c • t) = c • χ t := by
    rw [Algebra.smul_def,Algebra.smul_def,IsScalarTower.algebraMap_apply ℝ ℂ A,
      map_mul,AlgHomClass.commutes,Algebra.algebraMap_self_apply]
  rw [map_sub,map_sub,he,sub_self,zero_sub,norm_neg,hs] at b'
  have ev : χ (ι (z-w)) = z-w := by simp only [ι,AlgHomClass.commutes,Algebra.algebraMap_self_apply]
  rw [ev,norm_smul] at b'
  by_contra h
  have hn := norm_pos_iff.mpr (sub_ne_zero.mpr h)
  exact (mul_lt_mul_of_pos_right (half_lt_self hcn) hn).not_ge b'

section series
variable {B : Type*} [NormedCommRing B] [NormedAlgebra ℝ B] [NormOneClass B] [CompleteSpace B]
open Asymptotics Derivative

/-- A quadratic remainder estimate in the algebra gives the derivative
in the graph variable without differentiating an infinite sum. -/
theorem frozen_derivative (a : ℕ → V →L[ℝ] B) {δ M : ℝ} (hδ : 0 < δ)
    (hC : ∀ n, ‖a n‖ * δ^n ≤ M) (v : V) :
    HasFDerivAt (fun t : B => substitute a (v,t))
      (ContinuousLinearMap.mul ℝ B (a 1 v)) 0 := by
  apply hasFDerivAt_iff_isLittleO_nhds_zero.mpr
  refine IsBigO.trans_isLittleO ?_ (isLittleO_norm_pow_id (by decide : 1 < 2))
  apply IsBigO.of_bound (2*M*‖v‖/δ^2)
  have hM : 0 ≤ M := (by simpa only [pow_zero,mul_one] using hC 0 : ‖a 0‖ ≤ M).trans'
    (norm_nonneg _)
  filter_upwards [ball_mem_nhds (0:B) (half_pos hδ)] with t ht
  have ht' : ‖t‖ < δ/2 := by simpa only [mem_ball,dist_zero_right] using ht
  have hsmall : ‖t‖ < δ := by linarith
  have err := (substitution_tail a hδ hC v t hsmall 2).2
  have htwo : (1 - ‖t‖/δ)⁻¹ ≤ 2 := by
    have he : ‖t‖/δ < 1/2 := (div_lt_iff₀ hδ).mpr (by linarith)
    rw [inv_le_iff_one_le_mul₀ (by linarith : 0 < 1 - ‖t‖/δ)]
    linarith
  simp only [Finset.sum_range_succ,Finset.sum_range_zero,zero_add,pow_zero,pow_one,mul_one] at err
  simp only [zero_add,substitution_zero_graph,sub_sub,
    Real.norm_of_nonneg (sq_nonneg _)]
  exact err.trans ((mul_le_mul_of_nonneg_left htwo
    (by positivity : 0 ≤ M*‖v‖*(‖t‖/δ)^2)).trans_eq (by ring1))

theorem partial_graph_derivative (a : ℕ → V →L[ℝ] B) {δ M : ℝ} (hδ : 0 < δ)
    (hC : ∀ n, ‖a n‖ * δ^n ≤ M) (v : V) {D : V × B →L[ℝ] B}
    (hd : HasStrictFDerivAt (substitute a) D (v,0)) (t : B) : D (0,t) = a 1 v * t := by
  have he := hd.comp (0:B) ((hasStrictFDerivAt_const (𝕜 := ℝ) v (0:B)).prodMk
    (hasStrictFDerivAt_id (𝕜 := ℝ) (0:B)))
  exact DFunLike.congr_fun (he.hasFDerivAt.unique (frozen_derivative a hδ hC v)) t

theorem derivative_after_substitution (a : ℕ → V →L[ℝ] B) {δ M : ℝ} (hδ : 0 < δ)
    (hC : ∀ n, ‖a n‖ * δ^n ≤ M) (v : V) {s : V → B} {ds : V →L[ℝ] B}
    (hs : HasStrictFDerivAt s ds v) (hs₀ : s v = 0) (hq : a 1 v = 0) :
    HasStrictFDerivAt (fun y => substitute a (y,s y)) (a 0) v := by
  have hd := (analyticAt_substitute a hδ hC (v,0) (by simpa using hδ)).hasStrictFDerivAt
  let D := fderiv ℝ (substitute a) (v,0)
  have h₀ (y : V) : D (y,0) = a 0 y := by
    have he := hd.comp v ((hasStrictFDerivAt_id (𝕜:=ℝ) v).prodMk
      (hasStrictFDerivAt_const (𝕜:=ℝ) (0:B) v))
    have h : HasFDerivAt (fun x : V => substitute a (x,0)) (a 0) v := by
      simpa only [substitution_zero_graph] using (a 0).hasFDerivAt (x:=v)
    exact DFunLike.congr_fun (he.hasFDerivAt.unique h) y
  have hhead : HasStrictFDerivAt (substitute a) D (v,s v) := by rw [hs₀]; exact hd
  convert hhead.comp v ((hasStrictFDerivAt_id (𝕜:=ℝ) v).prodMk hs) using 1
  ext y
  change a 0 y = D (y,ds y)
  have ht : D (0,ds y) = 0 := by
    rw [partial_graph_derivative a hδ hC v hd,hq,zero_mul]
  rw [show (y,ds y) = ((y,0):V×B)+(0,ds y) by simp,map_add,ht,h₀,add_zero]

end series

variable [CompleteSpace A]

/-- A bounded analytic family in a scalar disk. Its coefficients act
real-linearly on the incident and outgoing data. -/
def ScalarFamily (F : ℂ → V →L[ℝ] A) : Prop :=
  ∃ δ : ℝ≥0, 0 < δ ∧ ∃ M : ℝ, 0 ≤ M ∧
    (∀ v, DiffContOnCl ℂ (fun z => F z v) (ball 0 (δ:ℝ))) ∧
    ∀ z ∈ sphere 0 (δ:ℝ), ‖F z‖ ≤ M

/-- The linear term for a varying algebra graph is determined by the
ordinary real derivative along constant scalar graphs. -/
theorem coefficient_one {a : ℕ → V →L[ℝ] A} {δ M : ℝ} (hδ : 0 < δ)
    (hC : ∀ n, ‖a n‖ * δ^n ≤ M) {v₀ : V} {F : ℂ → V →L[ℝ] A}
    (ag : ∀ t : ℂ, ‖t‖ < δ → substitute a (v₀, algebraMap ℂ A t) = F t v₀)
    {b : A} (hd : HasDerivAt (fun t : ℝ => F t v₀) b 0) : a 1 v₀ = b := by
  have hi : HasDerivAt (fun t : ℝ => t • (1:A)) (1:A) 0 := by
    simpa only [one_smul] using (hasDerivAt_id' (0:ℝ)).smul_const (1:A)
  have he : (fun t : ℝ => substitute a (v₀,t • (1:A))) =ᶠ[𝓝 0] (fun t : ℝ => F t v₀) := by
    filter_upwards [ball_mem_nhds (0:ℝ) hδ] with t ht
    have ht' : ‖(t:ℂ)‖ < δ := by simpa only [Complex.norm_real,mem_ball,dist_zero_right] using ht
    rw [← ag _ ht',Algebra.smul_def,mul_one,IsScalarTower.algebraMap_apply ℝ ℂ A]
    rfl
  have h := frozen_derivative a hδ hC v₀
  rw [← zero_smul ℝ (1:A)] at h
  have h' := h.comp_hasDerivAt (0:ℝ) hi
  have hh := h'.unique (hd.congr_of_eventuallyEq he)
  simpa using hh

omit [CompleteSpace A] [NormOneClass A] in
theorem coefficient_zero {a : ℕ → V →L[ℝ] A} {b : V →L[ℝ] A}
    (h : ∀ v, substitute a (v,0) = b v) : a 0 = b := by
  ext v
  rw [← Derivative.substitution_zero_graph a v,h]

/-- Solve the algebra equation for the first coordinate and evaluate the
second coordinate on the resulting graph. On every sufficiently small
physical root t of the first coordinate the same evaluation gives Q(t).
The first variation of the second coordinate is exactly Q(0). -/
theorem solve_and_identify [CompleteSpace V] {P Q : ℂ → V →L[ℝ] A}
    (hP : ScalarFamily P) (hQ : ScalarFamily Q) {v₀ : V} {c : ℝ}
    (hz : P 0 v₀ = 0) (hc : c ≠ 0)
    (hd : HasDerivAt (fun t : ℝ => P t v₀) (c • (1:A)) 0)
    (hq : HasDerivAt (fun t : ℝ => Q t v₀) 0 0) :
    ∃ Z : V → A, Z v₀ = Q 0 v₀ ∧ HasStrictFDerivAt Z (Q 0) v₀ ∧
      ∃ ρ > 0, ∀ᶠ v in 𝓝 v₀, ∀ (χ : A →A[ℂ] ℂ) (t : ℂ), ‖t‖ < ρ →
        χ (P t v) = 0 → χ (Z v) = χ (Q t v) := by
  obtain ⟨δ,hδ,M,hM,ha,hb⟩ := hP
  obtain ⟨δ',hδ',M',hM',ha',hb'⟩ := hQ
  obtain ⟨a,ac,ae,an,ax⟩ := scalar_to_algebra P δ hδ hM ha hb
  obtain ⟨b,bc,be,_,bx⟩ := scalar_to_algebra Q δ' hδ' hM' ha' hb'
  have hδ₀ : 0 < (δ:ℝ) := hδ
  have hδ₁ : 0 < (δ':ℝ) := hδ'
  have ha₀ : a 0 = P 0 := coefficient_zero fun v => by
    simpa only [map_zero] using ae v 0 (by simpa using hδ₀)
  have hb₀ : b 0 = Q 0 := coefficient_zero fun v => by
    simpa only [map_zero] using be v 0 (by simpa using hδ₁)
  have ha₁ := coefficient_one hδ₀ ac (ae v₀) hd
  have hb₁ := coefficient_one hδ₁ bc (be v₀) hq
  let F := substitute a
  let D := fderiv ℝ F (v₀,0)
  have hf : HasStrictFDerivAt F D (v₀,0) :=
    (an (v₀,0) (by simpa using hδ₀)).hasStrictFDerivAt
  have hf₀ : F (v₀,0) = 0 := by rw [show F = substitute a from rfl,
    Derivative.substitution_zero_graph,ha₀,hz]
  have hdF (t : A) : D (0,t) = c • t := by
    rw [partial_graph_derivative a hδ₀ ac v₀ hf,ha₁,smul_mul_assoc,one_mul]
  obtain ⟨s,ds,hs₀,hs,hsol⟩ := implicit_of_scalar hf hf₀ hc hdF
  obtain ⟨ε,hε,hunique⟩ := uniform_scalar_unique hf hc hdF
  let Z (v : V) := substitute b (v,s v)
  let ρ := min ε (min (δ:ℝ) (δ':ℝ))
  have hρ : 0 < ρ := lt_min hε (lt_min hδ₀ hδ₁)
  have h₁ : ρ ≤ ε := min_le_left ..
  have h₂ : ρ ≤ (δ:ℝ) := (min_le_right ..).trans (min_le_left ..)
  have h₃ : ρ ≤ (δ':ℝ) := (min_le_right ..).trans (min_le_right ..)
  refine ⟨Z,?_,?_,ρ,hρ,?_⟩
  · dsimp only [Z]
    rw [hs₀,Derivative.substitution_zero_graph,hb₀]
  · rw [← hb₀]
    exact derivative_after_substitution b hδ₁ bc v₀ hs hs₀ hb₁
  · have small : ∀ᶠ v in 𝓝 v₀, ‖s v‖ < ρ :=
      hs.continuousAt.norm.eventually (gt_mem_nhds (by simpa [hs₀] using hρ))
    filter_upwards [small,hunique,hsol] with v hv hu hsolv
    intro χ t ht ht₀
    have ht' := (OneWaveSubstitution.character_norm_le χ (s v)).trans_lt hv
    have hresult : χ (P (χ (s v)) v) = 0 := by
      rw [← ax χ v (s v) (hv.trans_le h₂), show substitute a (v,s v) = 0 from hsolv,map_zero]
    have hsχ : χ (s v) = t := by
      apply hu χ _ _ (ht'.trans_le h₁) (ht.trans_le h₁)
      dsimp [F]
      rw [ae _ _ (ht'.trans_le h₂),ae _ _ (ht.trans_le h₂),hresult,ht₀]
    exact (bx χ v (s v) (hv.trans_le h₃)).trans (by rw [hsχ])

end OneWave.Graph
