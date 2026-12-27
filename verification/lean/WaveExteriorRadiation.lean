import WaveTwoQuadraturesRadiation

/-! # Comparing outgoing fields with arbitrary illuminations

Only exterior equations, Sommerfeld radiation and the full complex far
pattern enter this step. The incident term may be a plane wave or the
angular derivative of one.
-/

open Set Filter Topology Metric MeasureTheory InnerProductSpace
noncomputable section

namespace Schiffer.Wave
open private scalarMap from WaveTwoQuadraturesRadiation

def farResidual (k : ℝ) (A u : ℂ → ℂ) (x : ℂ) : ℂ :=
  spreading x • (Forward.phase k x * u x) - A (direction x)

def radialResidual (k : ℝ) (u : ℂ → ℂ) (x : ℂ) : ℂ :=
  spreading x • (fderiv ℝ u x (direction x) - Complex.I * k * u x)

structure Radiates (k : ℝ) (D : Set ℂ) (u A : ℂ → ℂ) : Prop where
  continuous : Continuous u
  analytic : AnalyticOnNhd ℝ u Dᶜ
  pde : ∀ x ∉ D, laplacian u x = -(k^2) • u x
  outgoing : Tendsto (radialResidual k u) (cocompact ℂ) (𝓝 0)
  pattern : Tendsto (farResidual k A u) (cocompact ℂ) (𝓝 0)

theorem Solves.radiates {p : Wave ℂ} {D : Set ℂ} {u : ℂ → ℂ}
    (hu : p.Solves D u) : Radiates p.k D (p.scattered u) p.F :=
  ⟨hu.continuous.sub (continuous_iff_continuousAt.mpr fun x => (p.plane_analytic x).continuousAt),
    fun _ hx => hu.analytic_scattered hx,fun _ hx => hu.scattered_pde hx,
    hu.far.outgoing,hu.far.pattern⟩

theorem Radiates.compare {k : ℝ} {D J : Set ℂ} {u v A B : ℂ → ℂ}
    (hu : Radiates k D u A) (hv : Radiates k J v B)
    (pos : 0 < k) (hd : IsCompact D) (hj : IsCompact J)
    (a b : ℂ) (hF : ∀ x ∈ sphere (0:ℂ) 1, a * A x = b * B x) :
    (fun x => a * u x) =ᶠ[cocompact ℂ] (fun x => b * v x) := by
  let F := scalarMap a ∘ u
  let G := scalarMap (-b) ∘ v
  have fa : AnalyticOnNhd ℝ F Dᶜ := fun x hx => ((scalarMap a).analyticAt _).comp (hu.analytic _ hx)
  have ga : AnalyticOnNhd ℝ G Jᶜ := fun x hx => ((scalarMap (-b)).analyticAt _).comp (hv.analytic _ hx)
  have weighted : Tendsto (fun x => spreading x • (F+G) x) (cocompact ℂ) (𝓝 0) := by
    apply tendsto_zero_iff_norm_tendsto_zero.mpr
    have error := ((hu.pattern.const_mul a).sub (hv.pattern.const_mul b)).norm
    simp only [mul_zero,sub_zero,norm_zero] at error
    apply error.congr'
    filter_upwards [(isCompact_singleton (x:=(0:ℂ))).compl_mem_cocompact] with x hx
    have hn := norm_ne_zero_iff.mpr (show x ≠ 0 from hx)
    have unit : direction x ∈ sphere (0:ℂ) 1 := by simp [direction,hn]
    have cancel : a * farResidual k A u x - b * farResidual k B v x =
        Forward.phase k x * (spreading x • (F+G) x) := by
      change a * farResidual k A u x - b * farResidual k B v x = Forward.phase k x *
        (spreading x • (a * u x + -b * v x))
      simp only [farResidual,Complex.real_smul]
      linear_combination -(hF _ unit)
    rw [cancel,norm_mul,Forward.phase_norm,one_mul]
  have radial : Tendsto (fun x => spreading x • fderiv ℝ (F+G) x (direction x))
      (cocompact ℂ) (𝓝 0) := by
    have lim := ((hu.outgoing.const_mul a).add (hv.outgoing.const_mul (-b))).add
      (weighted.const_mul (Complex.I * k))
    simp only [mul_zero,add_zero] at lim
    apply lim.congr'
    filter_upwards [hd.compl_mem_cocompact,hj.compl_mem_cocompact] with x hx hy
    have dF := (scalarMap a).hasFDerivAt.comp x (hu.analytic _ hx).differentiableAt.hasFDerivAt
    have dG := (scalarMap (-b)).hasFDerivAt.comp x (hv.analytic _ hy).differentiableAt.hasFDerivAt
    rw [fderiv_add (fa x hx).differentiableAt (ga x hy).differentiableAt,dF.fderiv,dG.fderiv]
    change a * radialResidual k u x + -b * radialResidual k v x +
      Complex.I * k * (spreading x • (a * u x + -b * v x)) =
      spreading x • (a * fderiv ℝ (u) x (direction x) +
        -b * fderiv ℝ (v) x (direction x))
    simp only [radialResidual,Complex.real_smul]
    ring
  obtain ⟨R,hR,bound⟩ := (hd.union hj).isBounded.exists_pos_norm_le
  have outside {x : ℂ} (hx : R < ‖x‖) : x ∉ D ∧ x ∉ J :=
    ⟨fun h => hx.not_ge (bound x (Or.inl h)),fun h => hx.not_ge (bound x (Or.inr h))⟩
  have ca := hu.continuous
  have cb := hv.continuous
  have hc : Continuous (F+G) :=
    ((scalarMap a).continuous.comp ca).add ((scalarMap (-b)).continuous.comp cb)
  have smooth : ContDiffOn ℝ 3 (F+G) {x : ℂ | R < ‖x‖} := fun x hx =>
    ((fa x (outside hx).1).add (ga x (outside hx).2)).contDiffAt.contDiffWithinAt
  have helmholtz (x : ℂ) (hx : R < ‖x‖) : laplacian (F+G) x = -(k^2) • (F+G) x := by
    obtain ⟨dx,jx⟩ := outside hx
    rw [((fa x dx).contDiffAt (n:=2)).laplacian_add ((ga x jx).contDiffAt (n:=2))]
    dsimp only [F,G]
    rw [(hu.analytic _ dx).contDiffAt.laplacian_CLM_comp_left,
      (hv.analytic _ jx).contDiffAt.laplacian_CLM_comp_left,Function.comp_apply,Function.comp_apply,
      hu.pde _ dx,hv.pde _ jx,map_smul,map_smul,Pi.add_apply,smul_add]
    rfl
  have zero := Rellich.exterior_zero_of_moment_equations volume hR.le pos hc smooth
    weighted radial (fun _ m lower => Rellich.moment_ode volume (by simp) hR m hc smooth helmholtz lower)
  filter_upwards [(isCompact_closedBall (0:ℂ) R).compl_mem_cocompact] with x hx
  have eq : a * u x + -b * v x = 0 :=
    zero x (by simpa [mem_closedBall_zero_iff] using hx)
  simpa only [neg_mul,← sub_eq_add_neg,sub_eq_zero] using eq

end Schiffer.Wave
