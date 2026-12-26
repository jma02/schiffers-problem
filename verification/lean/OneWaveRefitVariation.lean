import OneWaveRefit
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.FDeriv.CompCLM

/-!
# First variation when a new disk is coupled to an existing solution

At zero disk response the return operator annihilates the variation of the old
solution. Its own variation acts on the unperturbed incident field at the disk.
-/

open Set Filter Topology
noncomputable section

namespace OneWave.Return

variable {X C Y : Type*}
  [NormedAddCommGroup X] [NormedSpace ℝ X]
  [NormedAddCommGroup C] [NormedSpace ℝ C]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y]

/-- Apply a Fréchet derivative to a one-sided first-order variation. The path
may have an arbitrary value at zero and need only have a scaled limit. -/
theorem scaled_variation {f : X → C} {L : X →L[ℝ] C} (hf : HasFDerivAt f L 0)
    {u : ℝ → X} {d : X} (hu : Tendsto (fun s => s⁻¹ • u s) (𝓝[>] 0) (𝓝 d)) :
    Tendsto (fun s => s⁻¹ • (f (u s) - f 0)) (𝓝[>] 0) (𝓝 (L d)) := by
  let v (s : ℝ) := if s = 0 then (0:X) else u s
  have h0 : v 0 = 0 := if_pos rfl
  have hpos : ∀ᶠ s : ℝ in 𝓝[>] 0, 0 < s := self_mem_nhdsWithin
  have hd : HasDerivWithinAt v d (Ioi 0) 0 := by
    apply (hasDerivWithinAt_iff_tendsto_slope' notMem_Ioi_self).mpr
    refine hu.congr' ?_
    filter_upwards [hpos] with s hs
    simp [slope,v,h0,hs.ne']
  have comp := hf.comp_hasDerivWithinAt_of_eq 0 hd h0.symm
  refine ((hasDerivWithinAt_iff_tendsto_slope' notMem_Ioi_self).mp comp).congr' ?_
  filter_upwards [hpos] with s hs
  simp [slope,v,hs.ne']

/-- For a small new return operator the old probe and coefficient adjustment
solve the feedback equation on one C¹ branch. Its derivative is evaluation of
the operator on the old incident field at the new disk. -/
theorem small_operator_refit [CompleteSpace X] {c : X → C} (hc : ContDiffAt ℝ 1 c 0)
    (b : Y) (m : C →L[ℝ] Y) (n : X →L[ℝ] Y) :
    ∃ Z : (Y →L[ℝ] X) → X, Z 0 = 0 ∧ ContDiffAt ℝ 1 Z 0 ∧
      (∀ᶠ S in 𝓝 0, Z S = S (b + m (c (Z S)) + n (Z S))) ∧
      HasFDerivAt Z (ContinuousLinearMap.apply ℝ X (b + m (c 0))) 0 ∧
      ∀ (S : ℝ → Y →L[ℝ] X) (D : Y →L[ℝ] X),
        Tendsto (fun s => s⁻¹ • S s) (𝓝[>] 0) (𝓝 D) →
        Tendsto (fun s => s⁻¹ • Z (S s)) (𝓝[>] 0) (𝓝 (D (b + m (c 0)))) ∧
        Tendsto (fun s => s⁻¹ • (c (Z (S s)) - c 0)) (𝓝[>] 0)
          (𝓝 (fderiv ℝ c 0 (D (b + m (c 0))))) := by
  let H (z : X) := b + m (c z) + n z
  have hH : ContDiffAt ℝ 1 H 0 :=
    (contDiffAt_const.add (m.contDiff.contDiffAt.comp 0 hc)).add n.contDiff.contDiffAt
  let F (q : X × (Y →L[ℝ] X)) := q.1 - q.2 (H q.1)
  let a : X × (Y →L[ℝ] X) := (0,0)
  have hF : ContDiffAt ℝ 1 F a := contDiffAt_fst.sub
    (contDiffAt_snd.clm_apply (hH.comp a contDiffAt_fst))
  have hid := hasStrictFDerivAt_id (𝕜:=ℝ) a
  have hFd := hid.fst.sub (hid.snd.clm_apply ((hH.hasStrictFDerivAt (by decide)).comp a hid.fst))
  let L := fderiv ℝ F a
  have hform (x : X) (S : Y →L[ℝ] X) : L (x,S) = x - S (b + m (c 0)) := by
    have h : HasFDerivAt F _ a := hFd.hasFDerivAt
    dsimp only [L]
    rw [h.fderiv]
    change x - ((0 : Y →L[ℝ] X) (fderiv ℝ H 0 x) + S (H 0)) = _
    simp [H]
  have hbij : Function.Bijective (fun x => L (x,0)) := by
    simpa only [hform,ContinuousLinearMap.zero_apply,sub_zero] using (Function.bijective_id : Function.Bijective (id : X → X))
  have hz : F a = 0 := by simp [F,a]
  obtain ⟨Z,h0,hZ,he,hlin,_⟩ := implicit_refit hz hF (hF.hasStrictFDerivAt (by decide)) hbij
  have hder : HasFDerivAt Z (ContinuousLinearMap.apply ℝ X (b+m (c 0))) 0 := by
    convert (hZ.differentiableAt (by decide)).hasFDerivAt using 1
    ext S
    exact (sub_eq_zero.mp ((hform _ S).symm.trans (hlin S))).symm
  refine ⟨Z,h0,hZ,he.mono (fun S h => sub_eq_zero.mp h),hder,?_⟩
  intro S D hS
  have hlim : Tendsto (fun s => s⁻¹ • Z (S s)) (𝓝[>] 0) (𝓝 (D (b+m (c 0)))) := by
    simpa only [h0,sub_zero] using scaled_variation hder hS
  exact ⟨hlim,scaled_variation (hc.differentiableAt (by decide)).hasFDerivAt hlim⟩

end OneWave.Return
