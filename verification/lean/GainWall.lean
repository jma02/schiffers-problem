import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Slope

/-! # The second-order identity along a differentiable wall curve

Only continuity of the curve velocity at the crossing is required. The
proof takes a difference quotient of the covectors applied to this velocity.
-/

open Filter
open scoped Topology

namespace Schiffer.Gain

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- A field constant along a wall curve has differential annihilating its
velocity at all nearby parameters. -/
private theorem differential_zero_on_curve {u : E → ℝ} {du : E → E →L[ℝ] ℝ}
    {γ velocity : ℝ → E}
    (hu : ∀ᶠ t in 𝓝 0, HasFDerivAt u (du (γ t)) (γ t))
    (hγ : ∀ᶠ t in 𝓝 0, HasDerivAt γ (velocity t) t)
    (hwall : (u ∘ γ) =ᶠ[𝓝 0] fun _ => u (γ 0)) :
    ∀ᶠ t in 𝓝 0, du (γ t) (velocity t) = 0 := by
  filter_upwards [hu, hγ, hwall.deriv] with t hdu hdγ hconstant
  simpa using (hdu.comp_hasDerivAt t hdγ).deriv.symm.trans hconstant

/-- If both fields are constant on a C¹ wall curve and their differentials
at the crossing satisfy the displayed proportionality, their Hessians
satisfy the same identity on the tangent velocity. -/
theorem wall_tangent_identity
    {a b : E → ℝ} {da db : E → E →L[ℝ] ℝ} {ha hb : E →L[ℝ] E →L[ℝ] ℝ}
    {γ velocity : ℝ → E} {a₁ b₁ : ℝ}
    (hγ : ∀ᶠ t in 𝓝 0, HasDerivAt γ (velocity t) t)
    (hv : ContinuousAt velocity 0)
    (hda : ∀ᶠ t in 𝓝 0, HasFDerivAt a (da (γ t)) (γ t))
    (hdb : ∀ᶠ t in 𝓝 0, HasFDerivAt b (db (γ t)) (γ t))
    (hha : HasFDerivAt da ha (γ 0)) (hhb : HasFDerivAt db hb (γ 0))
    (hwallA : (a ∘ γ) =ᶠ[𝓝 0] fun _ => a (γ 0))
    (hwallB : (b ∘ γ) =ᶠ[𝓝 0] fun _ => b (γ 0))
    (hnormal : a₁ • db (γ 0) = b₁ • da (γ 0)) :
    a₁ * hb (velocity 0) (velocity 0) = b₁ * ha (velocity 0) (velocity 0) := by
  let D : ℝ → E →L[ℝ] ℝ := fun t => a₁ • db (γ t) - b₁ • da (γ t)
  let D' := a₁ • hb (velocity 0) - b₁ • ha (velocity 0)
  have hz : D 0 = 0 := sub_eq_zero.mpr hnormal
  have hd : HasDerivAt D D' 0 :=
    ((hhb.comp_hasDerivAt 0 hγ.self_of_nhds).const_smul a₁).sub
      ((hha.comp_hasDerivAt 0 hγ.self_of_nhds).const_smul b₁)
  have hvel : Tendsto velocity (𝓝[≠] 0) (𝓝 (velocity 0)) :=
    hv.tendsto.mono_left nhdsWithin_le_nhds
  have heval : Continuous (fun z : (E →L[ℝ] ℝ) × E => z.1 z.2) :=
    continuous_fst.clm_apply continuous_snd
  have hlimit : Tendsto (fun t => slope D 0 t (velocity t)) (𝓝[≠] 0)
      (𝓝 (D' (velocity 0))) :=
    heval.continuousAt.tendsto.comp ((hasDerivAt_iff_tendsto_slope.mp hd).prodMk_nhds hvel)
  have hzero : (fun t => slope D 0 t (velocity t)) =ᶠ[𝓝[≠] 0] fun _ => 0 := by
    apply Filter.Eventually.filter_mono nhdsWithin_le_nhds
    filter_upwards [differential_zero_on_curve hda hγ hwallA,
      differential_zero_on_curve hdb hγ hwallB] with t hat hbt
    simp [slope_def_module, hz, D, hat, hbt]
  have hout : D' (velocity 0) = 0 :=
    tendsto_nhds_unique hlimit (tendsto_const_nhds.congr' hzero.symm)
  simpa [D', sub_eq_zero] using hout

end Schiffer.Gain
