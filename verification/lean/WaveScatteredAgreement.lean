import WaveTwoQuadraturesRadiation

/-! # Rellich agreement for scattered fields from different incident directions -/

open Set Filter Topology Metric MeasureTheory InnerProductSpace
noncomputable section

namespace Schiffer.Wave
open private scalarMap from WaveTwoQuadraturesRadiation

/-- Equal weighted far patterns at a common frequency give equal weighted
scattered fields outside a compact set, for arbitrary incident directions
and arbitrary complex weights. -/
theorem scattered_weighted_agreement {p r : Wave ℂ} {D J : Set ℂ} {u v : ℂ → ℂ}
    (hd : IsCompact D) (hj : IsCompact J) (hu : p.Solves D u) (hv : r.Solves J v)
    (hk : r.k = p.k) (a b : ℂ) (hF : ∀ x ∈ sphere (0:ℂ) 1, a * p.F x = b * r.F x) :
    (fun x => a * p.scattered u x) =ᶠ[cocompact ℂ] (fun x => b * r.scattered v x) := by
  let F := scalarMap a ∘ p.scattered u
  let G := scalarMap (-b) ∘ r.scattered v
  have fa : AnalyticOnNhd ℝ F Dᶜ := fun x hx => ((scalarMap a).analyticAt _).comp (hu.analytic_scattered hx)
  have ga : AnalyticOnNhd ℝ G Jᶜ := fun x hx => ((scalarMap (-b)).analyticAt _).comp (hv.analytic_scattered hx)
  have weighted : Tendsto (fun x => spreading x • (F+G) x) (cocompact ℂ) (𝓝 0) := by
    apply tendsto_zero_iff_norm_tendsto_zero.mpr
    have error := ((hu.far.pattern.const_mul a).sub (hv.far.pattern.const_mul b)).norm
    simp only [mul_zero,sub_zero,norm_zero] at error
    apply error.congr'
    filter_upwards [(isCompact_singleton (x:=(0:ℂ))).compl_mem_cocompact] with x hx
    have hn := norm_ne_zero_iff.mpr (show x ≠ 0 from hx)
    have unit : direction x ∈ sphere (0:ℂ) 1 := by simp [direction,hn]
    have cancel : a * p.farError u x - b * r.farError v x =
        Forward.phase p.k x * (spreading x • (F+G) x) := by
      change a * p.farError u x - b * r.farError v x = Forward.phase p.k x *
        (spreading x • (a * p.scattered u x + -b * r.scattered v x))
      simp only [farError,Forward.phase,hk,Complex.real_smul]
      linear_combination -(hF _ unit)
    rw [cancel,norm_mul,Forward.phase_norm,one_mul]
  have radial : Tendsto (fun x => spreading x • fderiv ℝ (F+G) x (direction x))
      (cocompact ℂ) (𝓝 0) := by
    have lim := ((hu.far.outgoing.const_mul a).add (hv.far.outgoing.const_mul (-b))).add
      (weighted.const_mul (Complex.I * p.k))
    simp only [mul_zero,add_zero] at lim
    apply lim.congr'
    filter_upwards [hd.compl_mem_cocompact,hj.compl_mem_cocompact] with x hx hy
    have dF := (scalarMap a).hasFDerivAt.comp x (hu.analytic_scattered hx).differentiableAt.hasFDerivAt
    have dG := (scalarMap (-b)).hasFDerivAt.comp x (hv.analytic_scattered hy).differentiableAt.hasFDerivAt
    rw [fderiv_add (fa x hx).differentiableAt (ga x hy).differentiableAt,dF.fderiv,dG.fderiv]
    change a * p.sommerfeld u x + -b * r.sommerfeld v x +
      Complex.I * p.k * (spreading x • (a * p.scattered u x + -b * r.scattered v x)) =
      spreading x • (a * fderiv ℝ (p.scattered u) x (direction x) +
        -b * fderiv ℝ (r.scattered v) x (direction x))
    simp only [sommerfeld,hk,Complex.real_smul]
    ring
  obtain ⟨R,hR,bound⟩ := (hd.union hj).isBounded.exists_pos_norm_le
  have outside {x : ℂ} (hx : R < ‖x‖) : x ∉ D ∧ x ∉ J :=
    ⟨fun h => hx.not_ge (bound x (Or.inl h)),fun h => hx.not_ge (bound x (Or.inr h))⟩
  have ca := hu.continuous.sub (continuous_iff_continuousAt.mpr fun x => (p.plane_analytic x).continuousAt)
  have cb := hv.continuous.sub (continuous_iff_continuousAt.mpr fun x => (r.plane_analytic x).continuousAt)
  have hc : Continuous (F+G) :=
    ((scalarMap a).continuous.comp ca).add ((scalarMap (-b)).continuous.comp cb)
  have smooth : ContDiffOn ℝ 3 (F+G) {x : ℂ | R < ‖x‖} := fun x hx =>
    ((fa x (outside hx).1).add (ga x (outside hx).2)).contDiffAt.contDiffWithinAt
  have helmholtz (x : ℂ) (hx : R < ‖x‖) : laplacian (F+G) x = -(p.k^2) • (F+G) x := by
    obtain ⟨dx,jx⟩ := outside hx
    rw [((fa x dx).contDiffAt (n:=2)).laplacian_add ((ga x jx).contDiffAt (n:=2))]
    dsimp only [F,G]
    rw [(hu.analytic_scattered dx).contDiffAt.laplacian_CLM_comp_left,
      (hv.analytic_scattered jx).contDiffAt.laplacian_CLM_comp_left,Function.comp_apply,Function.comp_apply,
      hu.scattered_pde dx,hv.scattered_pde jx,hk,map_smul,map_smul,Pi.add_apply,smul_add]
    rfl
  have zero := Rellich.exterior_zero_of_moment_equations volume hR.le p.positive hc smooth
    weighted radial (fun _ m lower => Rellich.moment_ode volume (by simp) hR m hc smooth helmholtz lower)
  filter_upwards [(isCompact_closedBall (0:ℂ) R).compl_mem_cocompact] with x hx
  have eq : a * p.scattered u x + -b * r.scattered v x = 0 :=
    zero x (by simpa [mem_closedBall_zero_iff] using hx)
  simpa only [neg_mul,← sub_eq_add_neg,sub_eq_zero] using eq

/-- At a common frequency, equality of the far patterns on the observation
circle forces the scattered fields to agree outside a compact set. -/
theorem scattered_agreement {p r : Wave ℂ} {D J : Set ℂ} {u v : ℂ → ℂ}
    (hd : IsCompact D) (hj : IsCompact J) (hu : p.Solves D u) (hv : r.Solves J v)
    (hk : r.k = p.k) (hF : EqOn p.F r.F (sphere (0:ℂ) 1)) :
    p.scattered u =ᶠ[cocompact ℂ] r.scattered v := by
  simpa only [one_mul] using scattered_weighted_agreement hd hj hu hv hk 1 1
    (fun x hx => by simpa only [one_mul] using hF hx)

end Schiffer.Wave
