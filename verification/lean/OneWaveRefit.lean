import Mathlib.Analysis.Calculus.InverseFunctionTheorem.ContDiff

/-!
# Local solutions parametrized by the incident data

The partial derivative in the coefficient variable identifies the zero set
locally with a graph over the parameter space. Its tangent vectors solve the
linearized joint equation.
-/

open Filter Topology
noncomputable section

namespace OneWave.Return

variable {X P Y : Type*}
  [NormedAddCommGroup X] [NormedSpace ℝ X] [CompleteSpace X]
  [NormedAddCommGroup P] [NormedSpace ℝ P] [CompleteSpace P]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y] [CompleteSpace Y]

/-- At any zero with bijective coefficient derivative, a unique local coefficient
branch solves the residual and its derivative solves the tangent equation. -/
theorem implicit_refit {F : X × P → Y} {dF : X × P →L[ℝ] Y} {c : X} {p : P}
    (hz : F (c,p) = 0) (hF : ContDiffAt ℝ 1 F (c,p))
    (hd : HasStrictFDerivAt F dF (c,p)) (hbij : Function.Bijective (fun x => dF (x,0))) :
    ∃ f : P → X, f p = c ∧ ContDiffAt ℝ 1 f p ∧
      (∀ᶠ v in 𝓝 p, F (f v,v) = 0) ∧
      (∀ v, dF (fderiv ℝ f p v,v) = 0) ∧
      ∀ᶠ z in 𝓝 (c,p), F z = 0 → z.1 = f z.2 := by
  let G (z : X × P) := (F z, z.2)
  let D := dF.prod (ContinuousLinearMap.snd ℝ X P)
  have hk : LinearMap.ker D.toLinearMap = ⊥ := by
    apply LinearMap.ker_eq_bot'.mpr
    rintro ⟨x,v⟩ he
    obtain ⟨hy,hv⟩ := Prod.mk.inj (show (dF (x,v),v) = (0,0) from he)
    subst v
    exact Prod.ext (hbij.1 (hy.trans dF.map_zero.symm)) rfl
  have hr : LinearMap.range D.toLinearMap = ⊤ := by
    apply LinearMap.range_eq_top.mpr
    rintro ⟨y,v⟩
    obtain ⟨x,hx⟩ := hbij.2 (y - dF (0,v))
    change dF (x,0) = y - dF (0,v) at hx
    refine ⟨(x,v),Prod.ext ?_ rfl⟩
    change dF (x,v) = y
    rw [show (x,v) = (x,(0:P))+((0:X),v) by simp, map_add, hx, sub_add_cancel]
  let L := ContinuousLinearEquiv.ofBijective D hk hr
  have hG : HasStrictFDerivAt G (L : X × P →L[ℝ] Y × P) (c,p) :=
    hd.prodMk (hasStrictFDerivAt_id (𝕜:=ℝ) (c,p)).snd
  have hGc : ContDiffAt ℝ 1 G (c,p) := hF.prodMk contDiffAt_snd
  have hG₀ : G (c,p) = (0,p) := Prod.ext hz rfl
  let g := hG.localInverse G L (c,p)
  have hg₀ : g (0,p) = (c,p) := hG₀ ▸ hG.localInverse_apply_image
  have hgc : ContDiffAt ℝ 1 g (0,p) := hG₀ ▸ hGc.to_localInverse hG.hasFDerivAt le_rfl
  have hi : ContDiffAt ℝ 1 (fun v : P => ((0:Y),v)) p := contDiffAt_const.prodMk contDiffAt_id
  let f (v : P) := (g (0,v)).1
  have hbase : f p = c := congrArg Prod.fst hg₀
  have hc : ContDiffAt ℝ 1 f p := (hgc.comp p hi).fst
  have he := hG.eventually_right_inverse
  rw [hG₀] at he
  have hsol : ∀ᶠ v in 𝓝 p, F (f v,v) = 0 := by
    filter_upwards [hi.continuousAt.eventually he] with v hv
    have h₁ : F (g (0,v)) = 0 := congrArg Prod.fst hv
    have h₂ : (g (0,v)).2 = v := congrArg Prod.snd hv
    exact (congrArg F (Prod.ext rfl h₂.symm : (f v,v) = g (0,v))).trans h₁
  refine ⟨f,hbase,hc,hsol,?_,?_⟩
  · have hgraph := (hc.differentiableAt (by decide)).hasFDerivAt.prodMk (hasFDerivAt_id p)
    have hd' : HasFDerivAt F dF (f p,p) := by rw [hbase]; exact hd.hasFDerivAt
    have hcomp := hd'.comp (f := fun v => (f v,v)) p hgraph
    have hconst : HasFDerivAt (fun v => F (f v,v)) 0 p :=
      (hasFDerivAt_const (𝕜:=ℝ) (0:Y) p).congr_of_eventuallyEq hsol
    exact fun v => DFunLike.congr_fun (hcomp.unique hconst) v
  · filter_upwards [hG.eventually_left_inverse] with z hz'
    intro h
    have hg : g (F z,z.2) = z := hz'
    rw [h] at hg
    exact congrArg Prod.fst hg.symm

end OneWave.Return
