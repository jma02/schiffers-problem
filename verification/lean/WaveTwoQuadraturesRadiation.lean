import WaveNestedPair
import Mathlib.LinearAlgebra.Complex.FiniteDimensional
import Mathlib.MeasureTheory.Measure.Lebesgue.Complex

/-! # An outgoing Helmholtz combination with vanishing real part -/

open Set Filter Topology Metric MeasureTheory InnerProductSpace
noncomputable section

namespace Schiffer.Wave
variable {D : Set ℂ} {p r : Wave ℂ} {u v : ℂ → ℂ}

private def scalarMap (z : ℂ) : ℂ →L[ℝ] ℂ :=
  (ContinuousLinearMap.mul ℂ ℂ z).restrictScalars ℝ

private theorem weighted_imaginary_decay {f : ℂ → ℂ} {k : ℝ} (positive : 0 < k)
    (compact : IsCompact D) (analytic : AnalyticOnNhd ℝ f Dᶜ)
    (realZero : ∀ x ∈ Dᶜ, (f x).re = 0)
    (out : Tendsto (fun x => spreading x • (fderiv ℝ f x (direction x) - Complex.I * k * f x))
      (cocompact ℂ) (𝓝 0)) :
    Tendsto (fun x => spreading x • f x) (cocompact ℂ) (𝓝 0) ∧
    Tendsto (fun x => spreading x • fderiv ℝ f x (direction x)) (cocompact ℂ) (𝓝 0) := by
  let s (x : ℂ) := spreading x • (fderiv ℝ f x (direction x) - Complex.I * k * f x)
  have hfder (x : ℂ) (hx : x ∈ Dᶜ) : (fderiv ℝ f x (direction x)).re = 0 := by
    have eq : Complex.re ∘ f =ᶠ[𝓝 x] (0 : ℂ → ℝ) :=
      mem_of_superset (compact.isClosed.isOpen_compl.mem_nhds hx) (fun y hy => realZero y hy)
    have comp := Complex.reCLM.hasFDerivAt.comp x (analytic x hx).differentiableAt.hasFDerivAt
    have ev := congrArg (fun L : ℂ →L[ℝ] ℝ => L (direction x))
      (comp.fderiv.symm.trans eq.fderiv_eq)
    simpa using ev
  have hvalue : Tendsto (fun x => spreading x • f x) (cocompact ℂ) (𝓝 0) := by
    have realLim : Tendsto (fun x => (s x).re) (cocompact ℂ) (𝓝 0) :=
      Complex.continuous_re.continuousAt.tendsto.comp (show Tendsto s (cocompact ℂ) (𝓝 0) from out)
    have imagLim : Tendsto (fun x => ((s x).re / k : ℝ) • Complex.I) (cocompact ℂ) (𝓝 ((0/k:ℝ) • Complex.I)) :=
      (realLim.div_const k).smul_const Complex.I
    simp only [zero_div,zero_smul] at imagLim
    apply imagLim.congr'
    filter_upwards [compact.compl_mem_cocompact] with x hx
    apply Complex.ext
    · simp [Complex.real_smul,realZero x hx]
    · simp [s,Complex.real_smul,hfder x hx]
      field_simp
  have hderiv : Tendsto (fun x => spreading x • fderiv ℝ f x (direction x))
      (cocompact ℂ) (𝓝 0) := by
    have h := out.add (hvalue.const_mul (Complex.I * k))
    simp only [mul_zero,add_zero] at h
    apply h.congr'
    filter_upwards with x
    simp [Complex.real_smul]
    ring
  exact ⟨hvalue,hderiv⟩

private theorem radiation_zero {f : ℂ → ℂ} {k : ℝ} (positive : 0 < k)
    (compact : IsCompact D) (hc : Continuous f) (analytic : AnalyticOnNhd ℝ f Dᶜ)
    (pde : ∀ x ∈ Dᶜ, laplacian f x = -(k^2) • f x)
    (realZero : ∀ x ∈ Dᶜ, (f x).re = 0)
    (out : Tendsto (fun x => spreading x • (fderiv ℝ f x (direction x) - Complex.I * k * f x))
      (cocompact ℂ) (𝓝 0)) : f =ᶠ[cocompact ℂ] 0 := by
  obtain ⟨hvalue,hderiv⟩ := weighted_imaginary_decay positive compact analytic realZero out
  obtain ⟨R,hR,bound⟩ := compact.isBounded.exists_pos_norm_le
  have inc : {x : ℂ | R < ‖x‖} ⊆ Dᶜ := fun x hx hxD => hx.not_ge (bound x hxD)
  have smooth : ContDiffOn ℝ 3 f {x : ℂ | R < ‖x‖} :=
    fun x hx => (analytic x (inc hx)).contDiffAt.contDiffWithinAt
  have hn : 2 ≤ Module.finrank ℝ ℂ := by rw [Complex.finrank_real_complex]
  have outsidePDE (x : ℂ) (hx : R < ‖x‖) : laplacian f x = -(k^2) • f x := pde x (inc hx)
  have zero := Rellich.exterior_zero_of_moment_equations volume hR.le positive hc smooth hvalue hderiv
    (fun _ a lower => Rellich.moment_ode volume hn hR a hc smooth outsidePDE lower)
  filter_upwards [(isCompact_closedBall (0:ℂ) R).compl_mem_cocompact] with x hx
  exact zero x (by simpa [mem_closedBall_zero_iff] using hx)

/-- The complex scattered combination vanishes near infinity if its real
part vanishes on the common exterior at the same frequency. -/
theorem scattered_pair_zero_near_infinity (hu : p.Solves D u) (hv : r.Solves D v)
    (compact : IsCompact D) (hk : r.k = p.k) (A B : ℂ)
    (zero : ∀ x ∈ Dᶜ, (A * p.scattered u x + B * r.scattered v x).re = 0) :
    (fun x => A * p.scattered u x + B * r.scattered v x) =ᶠ[cocompact ℂ] 0 := by
  let F := scalarMap A ∘ p.scattered u
  let G := scalarMap B ∘ r.scattered v
  have ca := hu.continuous.sub (continuous_iff_continuousAt.mpr fun x => (p.plane_analytic x).continuousAt)
  have cb := hv.continuous.sub (continuous_iff_continuousAt.mpr fun x => (r.plane_analytic x).continuousAt)
  have fa : AnalyticOnNhd ℝ F Dᶜ := fun x hx => ((scalarMap A).analyticAt _).comp (hu.analytic_scattered hx)
  have ga : AnalyticOnNhd ℝ G Dᶜ := fun x hx => ((scalarMap B).analyticAt _).comp (hv.analytic_scattered hx)
  refine radiation_zero (f:=F+G) p.positive compact
    (((scalarMap A).continuous.comp ca).add ((scalarMap B).continuous.comp cb)) (fa.add ga) ?_ zero ?_
  · intro x hx
    rw [((fa x hx).contDiffAt (n:=2)).laplacian_add ((ga x hx).contDiffAt (n:=2))]
    dsimp only [F,G]
    rw [(hu.analytic_scattered hx).contDiffAt.laplacian_CLM_comp_left,
      (hv.analytic_scattered hx).contDiffAt.laplacian_CLM_comp_left,Function.comp_apply,Function.comp_apply,
      hu.scattered_pde hx,hv.scattered_pde hx,hk,map_smul,map_smul,Pi.add_apply,smul_add]
    rfl
  · have lim := (hu.far.outgoing.const_mul A).add (hv.far.outgoing.const_mul B)
    simp only [mul_zero,add_zero] at lim
    apply lim.congr'
    filter_upwards [compact.compl_mem_cocompact] with x hx
    have dF := (scalarMap A).hasFDerivAt.comp x (hu.analytic_scattered hx).differentiableAt.hasFDerivAt
    have dG := (scalarMap B).hasFDerivAt.comp x (hv.analytic_scattered hx).differentiableAt.hasFDerivAt
    rw [fderiv_add (fa x hx).differentiableAt (ga x hx).differentiableAt,dF.fderiv,dG.fderiv]
    change A * (spreading x • (_ - Complex.I * p.k * _)) + B * (spreading x • (_ - Complex.I * r.k * _)) =
      spreading x • ((A * fderiv ℝ (p.scattered u) x (direction x) + B * fderiv ℝ (r.scattered v) x (direction x)) -
        Complex.I * p.k * (A * p.scattered u x + B * r.scattered v x))
    rw [hk]
    simp only [Complex.real_smul]
    ring

end Schiffer.Wave
