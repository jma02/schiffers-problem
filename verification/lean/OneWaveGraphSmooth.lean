import OneWaveGraph
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.ContDiff

/-!
# Continuous differentiability of the evaluated physical graph

The triangular map sending an algebra graph to its residual is continuously
differentiable. Its local inverse therefore gives a continuously differentiable
branch, to which the uniform scalar uniqueness estimate applies.
-/

open Set Filter Topology Metric
open scoped Classical NNReal
noncomputable section

namespace OneWave.Graph
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

theorem implicit_of_scalar_contDiffAt {B : Type*} [NormedAddCommGroup B] [NormedSpace ℝ B]
    [CompleteSpace V] [CompleteSpace B] {F : V × B → B} {dF : V × B →L[ℝ] B}
    {v₀ : V} {c : ℝ} (hf : HasStrictFDerivAt F dF (v₀,0)) (hF : ContDiffAt ℝ 1 F (v₀,0))
    (hz : F (v₀,0) = 0)
    (hc : c ≠ 0) (hvert : ∀ t, dF (0,t) = c • t) :
    ∃ (s : V → B) (ds : V →L[ℝ] B), s v₀ = 0 ∧ HasStrictFDerivAt s ds v₀ ∧
      ContDiffAt ℝ 1 s v₀ ∧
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
  have hgc : ContDiffAt ℝ 1 G x := contDiffAt_fst.prodMk hF
  have hgi : ContDiffAt ℝ 1 g (v₀,0) := by
    rw [← hx]
    exact hgc.to_localInverse hg.hasFDerivAt le_rfl
  have hj : ContDiffAt ℝ 1 (fun v : V => (v,(0:B))) v₀ :=
    contDiffAt_id.prodMk contDiffAt_const
  have hs := (hgi.comp v₀ hj).snd
  refine ⟨fun v => (g (v,0)).2,_,congrArg Prod.snd h₀,hs.hasStrictFDerivAt (by simp),hs,?_⟩
  have inv := hg.eventually_right_inverse
  rw [hx] at inv
  filter_upwards [hj.continuousAt.eventually inv] with v hv
  have hv' : ((g (v,0)).1,F (g (v,0))) = (v,0) := hv
  have h₁ := (Prod.mk.inj hv').1
  have h₂ := (Prod.mk.inj hv').2
  exact (congrArg F (Prod.ext h₁.symm rfl : (v,(g (v,0)).2) = g (v,0))).trans h₂


variable {A : Type*} [NormedCommRing A] [NormedAlgebra ℂ A]
  [NormOneClass A] [CompleteSpace A]

open OneWaveSubstitution
open private OneWaveSubstitution.character_norm_le from OneWaveSubstitution

/-- Solve the algebra equation for the first coordinate and evaluate the
second coordinate on the resulting graph. On every sufficiently small
physical root t of the first coordinate the same evaluation gives Q(t).
The first variation of the second coordinate is exactly Q(0). -/
theorem solve_and_identify_contDiffAt [CompleteSpace V] {P Q : ℂ → V →L[ℝ] A}
    (hP : ScalarFamily P) (hQ : ScalarFamily Q) {v₀ : V} {c : ℝ}
    (hz : P 0 v₀ = 0) (hc : c ≠ 0)
    (hd : HasDerivAt (fun t : ℝ => P t v₀) (c • (1:A)) 0)
    (hq : HasDerivAt (fun t : ℝ => Q t v₀) 0 0) :
    ∃ Z : V → A, Z v₀ = Q 0 v₀ ∧ HasStrictFDerivAt Z (Q 0) v₀ ∧
      ContDiffAt ℝ 1 Z v₀ ∧
      ∃ ρ > 0, ∀ᶠ v in 𝓝 v₀, ∀ (χ : A →A[ℂ] ℂ) (t : ℂ), ‖t‖ < ρ →
        χ (P t v) = 0 → χ (Z v) = χ (Q t v) := by
  obtain ⟨δ,hδ,M,hM,ha,hb⟩ := hP
  obtain ⟨δ',hδ',M',hM',ha',hb'⟩ := hQ
  obtain ⟨a,ac,ae,an,ax⟩ := scalar_to_algebra P δ hδ hM ha hb
  obtain ⟨b,bc,be,bn,bx⟩ := scalar_to_algebra Q δ' hδ' hM' ha' hb'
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
  obtain ⟨s,ds,hs₀,hs,hsc,hsol⟩ :=
    implicit_of_scalar_contDiffAt hf (an (v₀,0) (by simpa using hδ₀)).contDiffAt hf₀ hc hdF
  obtain ⟨ε,hε,hunique⟩ := uniform_scalar_unique hf hc hdF
  let Z (v : V) := substitute b (v,s v)
  let ρ := min ε (min (δ:ℝ) (δ':ℝ))
  have hρ : 0 < ρ := lt_min hε (lt_min hδ₀ hδ₁)
  have h₁ : ρ ≤ ε := min_le_left ..
  have h₂ : ρ ≤ (δ:ℝ) := (min_le_right ..).trans (min_le_left ..)
  have h₃ : ρ ≤ (δ':ℝ) := (min_le_right ..).trans (min_le_right ..)
  refine ⟨Z,?_,?_,?_,ρ,hρ,?_⟩
  · dsimp only [Z]
    rw [hs₀,Derivative.substitution_zero_graph,hb₀]
  · rw [← hb₀]
    exact derivative_after_substitution b hδ₁ bc v₀ hs hs₀ hb₁
  · have hbc := bn (v₀,s v₀) (by simpa [hs₀] using hδ₁)
    exact hbc.contDiffAt.comp v₀ (contDiffAt_id.prodMk hsc)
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
