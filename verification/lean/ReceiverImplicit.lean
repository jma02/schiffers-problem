import Mathlib.Analysis.Calculus.InverseFunctionTheorem.ContDiff
import Mathlib.Analysis.Calculus.Deriv.Prod

/-! # A local graph for a receiver angle at a regular zero -/

open Set Filter Topology
noncomputable section

namespace Schiffer.Receiver

/-- Near a zero with nonzero derivative in the last coordinate, the receiver
angle is a continuously differentiable function of the other two coordinates. -/
theorem implicit_graph {x : ℝ × ℝ} {t : ℝ} {H : (ℝ × ℝ) × ℝ → ℝ}
    (cont : ContDiffAt ℝ 1 H (x,t)) (zero : H (x,t) = 0)
    (reg : deriv (fun s => H (x,s)) t ≠ 0) :
    ∃ (W : Set ((ℝ × ℝ) × ℝ)) (g : (ℝ × ℝ) → ℝ), IsOpen W ∧ (x,t) ∈ W ∧
      ∀ z ∈ W, H z = 0 → z.2 = g z.1 ∧ ContDiffAt ℝ 1 g z.1 := by
  let T := fderiv ℝ H (x,t)
  have dH : HasFDerivAt H T (x,t) := (cont.differentiableAt le_rfl).hasFDerivAt
  have line : HasDerivAt (fun s : ℝ => (x,s)) (0,1) t :=
    (hasDerivAt_const t x).prodMk (hasDerivAt_id t)
  have nz : T (0,1) ≠ 0 := by rwa [← (dH.comp_hasDerivAt t line).deriv]
  have vertical (s : ℝ) : T (0,s) = s * T (0,1) := by
    rw [show ((0,s) : (ℝ × ℝ) × ℝ) = s • (0,1) by simp, map_smul, smul_eq_mul]
  let L := (ContinuousLinearMap.fst ℝ (ℝ × ℝ) ℝ).prod T
  have ker : LinearMap.ker L.toLinearMap = ⊥ := by
    apply LinearMap.ker_eq_bot'.mpr
    rintro ⟨y,s⟩ h
    obtain ⟨rfl,hs⟩ := Prod.mk.inj (show (y,T (y,s)) = (0,0) from h)
    exact Prod.ext rfl ((mul_eq_zero.mp ((vertical s).symm.trans hs)).resolve_right nz)
  have surj : LinearMap.range L.toLinearMap = ⊤ := by
    apply LinearMap.range_eq_top.mpr
    rintro ⟨y,b⟩
    let s := (b - T (y,0)) / T (0,1)
    refine ⟨(y,s),Prod.ext rfl ?_⟩
    change T (y,s) = b
    rw [show (y,s) = ((y,0) : (ℝ × ℝ) × ℝ) + (0,s) by simp, map_add, vertical,
      div_mul_cancel₀ _ nz, add_sub_cancel]
  let A := ContinuousLinearEquiv.ofBijective L ker surj
  let F (z : (ℝ × ℝ) × ℝ) := (z.1,H z)
  have smooth : ContDiffAt ℝ 1 F (x,t) := contDiffAt_fst.prodMk cont
  have derivF : HasFDerivAt F (A : _ →L[ℝ] _) (x,t) := hasFDerivAt_fst.prodMk dH
  let e := smooth.toOpenPartialHomeomorph F derivF le_rfl
  let g (y : ℝ × ℝ) := (e.symm (y,0)).2
  have atRoot : e (x,t) = (x,0) := Prod.ext rfl zero
  have inv : ContDiffAt ℝ 1 e.symm (x,0) := by
    rw [← atRoot]
    exact smooth.to_localInverse derivF le_rfl
  have cg : ContDiffAt ℝ 1 g x :=
    (inv.comp (f := fun y : ℝ × ℝ => (y,(0:ℝ))) x
      (contDiffAt_id.prodMk contDiffAt_const)).snd
  have near : ∀ᶠ z : (ℝ × ℝ) × ℝ in 𝓝 (x,t),
      H z = 0 → z.2 = g z.1 ∧ ContDiffAt ℝ 1 g z.1 := by
    filter_upwards [e.open_source.mem_nhds (smooth.mem_toOpenPartialHomeomorph_source derivF le_rfl),
      continuous_fst.continuousAt.eventually (cg.eventually (by decide))] with z hz hgz
    intro h
    have value := e.left_inv hz
    change e.symm (z.1,H z) = z at value
    rw [h] at value
    exact ⟨congrArg Prod.snd value.symm,hgz⟩
  obtain ⟨W,hW,op,mem⟩ := mem_nhds_iff.mp near
  exact ⟨W,g,op,mem,fun _ hz => hW hz⟩

end Schiffer.Receiver
