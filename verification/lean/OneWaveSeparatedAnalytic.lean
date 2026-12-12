import Mathlib.Analysis.Complex.LocallyUniformLimit
import Mathlib.Analysis.Analytic.Constructions
import Mathlib.Analysis.Normed.Lp.lpSpace

/-! # Normal convergence of separated radial and angular analytic factors -/

namespace OneWave.DiskGeometry
open Set Filter Metric
open scoped Topology BigOperators
noncomputable section

private abbrev Seq (ι : Type*) := lp (fun _ : ι => ℂ) 1

private def coordinate {ι : Type*} (i : ι) : Seq ι →L[ℂ] ℂ :=
  LinearMap.mkContinuous
    { toFun := fun f => f i
      map_add' := fun _ _ => rfl
      map_smul' := fun _ _ => rfl } 1 (fun f => by
      simpa using lp.norm_apply_le_norm (p:=1) one_ne_zero f i)

private theorem coordinate_bound {ι : Type*} (i : ι) : ‖coordinate i‖ ≤ 1 :=
  ContinuousLinearMap.opNorm_le_bound _ zero_le_one (fun f => by
    simpa [coordinate] using lp.norm_apply_le_norm (p:=1) one_ne_zero f i)

/-- A normally convergent series of products of separated one-variable
holomorphic functions is jointly analytic. The two geometric majorants
can absorb opposite exponential weights between the radial and angular
factors. This proof packages the factors in ℓ¹ and its continuous dual. -/
theorem analyticAt_separated_tsum {ι : Type*} (f g : ι → ℂ → ℂ)
    {U V : Set ℂ} (hU : IsOpen U) (hV : IsOpen V) {a b : ι → ℝ}
    (ha : Summable a) (hb : Summable b) (hf : ∀ i, DifferentiableOn ℂ (f i) U)
    (hg : ∀ i, DifferentiableOn ℂ (g i) V)
    (bf : ∀ i z, z ∈ U → ‖f i z‖ ≤ a i) (bg : ∀ i z, z ∈ V → ‖g i z‖ ≤ b i)
    {x y : ℂ} (hx : x ∈ U) (hy : y ∈ V) :
    AnalyticAt ℂ (fun z : ℂ × ℂ => ∑' i, (f i z.1)*(g i z.2)) (x,y) := by
  classical
  let e (i : ι) : Seq ι := lp.single 1 i 1
  let F (i : ι) (z : ℂ) := f i z • e i
  let G (i : ι) (z : ℂ) := g i z • coordinate i
  have e_norm (i : ι) : ‖e i‖ = 1 := by
    dsimp only [e]
    rw [lp.norm_single (by norm_num : (0:ENNReal) < 1),norm_one]
  have Fbound (i : ι) (z : ℂ) (hz : z ∈ U) : ‖F i z‖ ≤ a i := by
    dsimp only [F]
    rw [norm_smul,e_norm,mul_one]
    exact bf i z hz
  have Gbound (i : ι) (z : ℂ) (hz : z ∈ V) : ‖G i z‖ ≤ b i := by
    dsimp only [G]
    rw [norm_smul]
    exact (mul_le_of_le_one_right (norm_nonneg _) (coordinate_bound i)).trans (bg i z hz)
  have SF (z : ℂ) (hz : z ∈ U) := ha.of_norm_bounded (fun i => Fbound i z hz)
  have SG (z : ℂ) (hz : z ∈ V) := hb.of_norm_bounded (fun i => Gbound i z hz)
  have af : AnalyticAt ℂ (fun z => ∑' i, F i z) x := (Complex.differentiableOn_tsum_of_summable_norm ha
    (fun i => (hf i).smul_const (e i)) hU Fbound).analyticAt (hU.mem_nhds hx)
  have ag : AnalyticAt ℂ (fun z => ∑' i, G i z) y := (Complex.differentiableOn_tsum_of_summable_norm hb
    (fun i => (hg i).smul_const (coordinate i)) hV Gbound).analyticAt (hV.mem_nhds hy)
  let B := Seq ι
  have combo : AnalyticAt ℂ (fun z : ℂ × ℂ => (∑' i, G i z.2) (∑' i, F i z.1)) (x,y) := ((ContinuousLinearMap.apply ℂ ℂ : B →L[ℂ] (B →L[ℂ] ℂ) →L[ℂ] ℂ).analyticAt_bilinear
    ((∑' i, F i x),∑' i, G i y)).comp₂ (x:=(x,y))
      (f:=fun z : ℂ × ℂ => ∑' i, F i z.1) (g:=fun z : ℂ × ℂ => ∑' i, G i z.2)
      (af.comp (x:=(x,y)) (g:=fun z => ∑' i, F i z) (f:=Prod.fst) analyticAt_fst)
      (ag.comp (x:=(x,y)) (g:=fun z => ∑' i, G i z) (f:=Prod.snd) analyticAt_snd)
  apply combo.congr
  filter_upwards [(hU.prod hV).mem_nhds (show (x,y) ∈ U ×ˢ V from ⟨hx,hy⟩)] with z hz
  have eval (i : ι) : coordinate i (∑' j, F j z.1) = f i z.1 := by
    rw [←((coordinate i).hasSum (SF z.1 hz.1).hasSum).tsum_eq]
    refine (tsum_eq_single i ?_).trans ?_
    · intro j hji
      change f j z.1 * lp.single (E:=fun _ : ι => ℂ) 1 j (1:ℂ) i = 0
      rw [lp.single_apply_ne _ _ _ hji.symm,mul_zero]
    · change f i z.1 * lp.single (E:=fun _ : ι => ℂ) 1 i (1:ℂ) i = _
      rw [lp.single_apply_self,mul_one]
  change (∑' i, G i z.2) (∑' j, F j z.1) = ∑' i, f i z.1 * g i z.2
  refine ((ContinuousLinearMap.apply ℂ ℂ (∑' j, F j z.1)).hasSum (SG z.2 hz.2).hasSum).tsum_eq.symm.trans ?_
  apply tsum_congr
  intro i
  change g i z.2 * coordinate i (∑' j, F j z.1) = f i z.1 * g i z.2
  rw [eval,mul_comm]

end
end OneWave.DiskGeometry
