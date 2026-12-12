import WaveForwardScaled
import Mathlib.Topology.UniformSpace.UniformApproximation

/-! # Positivity of the limiting outgoing flux on a fixed annulus -/

open Set Filter Topology Metric MeasureTheory InnerProductSpace
open scoped ComplexConjugate
noncomputable section

namespace Schiffer.Forward

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

/-- The annular flux of an outgoing wave converges to the squared norm
of its far pattern. A vanishing flux forces the pattern to vanish throughout
the open annulus, using positivity of Haar measure on open sets. -/
theorem zero_of_flux {k : ℝ} (hk : 0<k) {A V : ℝ → E → ℂ} {F : E → ℂ}
    (ha : TendstoUniformlyOn A F atTop (shell E))
    (hv : TendstoUniformlyOn V (fun _ ↦ 0) atTop (shell E))
    (hA : ∀ᶠ r in atTop, ContinuousOn (A r) (shell E))
    (hV : ∀ᶠ r in atTop, ContinuousOn (V r) (shell E))
    (hg : ∀ᶠ r in atTop, (∫ x in shell E,
      density x*(conj (A r x)*(V r x+Complex.I*k*A r x)).im ∂μ)=0) :
    ∀ x : E, 1<‖x‖ → ‖x‖<2 → F x=0 := by
  let S := shell E
  have hS := shell_compact (E:=E)
  haveI : IsFiniteMeasure (μ.restrict S) := ⟨by simpa [S] using hS.measure_lt_top (μ:=μ)⟩
  have hF := ha.continuousOn hA
  obtain ⟨C,hC⟩ := hS.exists_bound_of_continuousOn hF
  obtain ⟨B,hB⟩ := hS.exists_bound_of_continuousOn density_continuous
  let M := |C|+1
  have hA' : ∀ᶠ r in atTop, ∀ x ∈ S, ‖A r x‖≤M := by
    filter_upwards [Metric.tendstoUniformlyOn_iff.mp ha 1 zero_lt_one] with r hr x hx
    have H := hr x hx
    rw [dist_eq_norm] at H
    dsimp [M]
    linarith [hC x hx,le_abs_self C,norm_le_norm_add_norm_sub (F x) (A r x)]
  have hV' : ∀ᶠ r in atTop, ∀ x ∈ S, ‖V r x‖≤1 := by
    filter_upwards [Metric.tendstoUniformlyOn_iff.mp hv 1 zero_lt_one] with r hr x hx
    simpa using (hr x hx).le
  let g (r : ℝ) (x : E) := density x*(conj (A r x)*(V r x+Complex.I*k*A r x)).im
  let q (x : E) := density x*(k*‖F x‖^2)
  have qc : ContinuousOn q S := density_continuous.mul (continuousOn_const.mul (hF.norm.pow 2))
  have limit : Tendsto (fun r ↦ ∫ x in S, g r x ∂μ) atTop (𝓝 (∫ x in S, q x ∂μ)) := by
    apply tendsto_integral_filter_of_dominated_convergence (fun _ ↦ B*(M*(1+k*M)))
    · filter_upwards [hA,hV] with r ar vr
      apply ContinuousOn.aestronglyMeasurable _ hS.isClosed.measurableSet
      exact density_continuous.mul (Complex.continuous_im.comp_continuousOn
        ((Complex.continuous_conj.comp_continuousOn ar).mul (vr.add (continuousOn_const.mul ar))))
    · filter_upwards [hA',hV'] with r ar vr
      filter_upwards [ae_restrict_mem (μ:=μ) hS.isClosed.measurableSet] with x hx
      have hm : 0≤M := by dsimp [M]; positivity
      have hu : ‖V r x+Complex.I*k*A r x‖ ≤ 1+k*M := by
        apply (norm_add_le ..).trans
        simp only [norm_mul,Complex.norm_I,Complex.norm_real,Real.norm_of_nonneg hk.le,one_mul]
        exact add_le_add (vr x hx) (mul_le_mul_of_nonneg_left (ar x hx) hk.le)
      change ‖density x*_‖ ≤ _
      rw [norm_mul,Real.norm_eq_abs]
      apply mul_le_mul (hB x hx) _ (abs_nonneg _) ((norm_nonneg _).trans (hB x hx))
      exact (Complex.abs_im_le_norm _).trans (by rw [norm_mul,RCLike.norm_conj]; gcongr; apply ar _ hx)
    · exact integrable_const _
    · filter_upwards [ae_restrict_mem (μ:=μ) hS.isClosed.measurableSet] with x hx
      have a := ha.tendsto_at hx
      have v := hv.tendsto_at hx
      have e := (Complex.continuous_conj.continuousAt.tendsto.comp a).mul (v.add (a.const_mul (Complex.I*k)))
      have im := (Complex.continuous_im.continuousAt.tendsto.comp e).const_mul (density x)
      convert im using 2
      dsimp [q,Function.comp_def]
      rw [← Complex.normSq_eq_norm_sq,Complex.normSq_apply]
      ring
  have hze : (fun r ↦ ∫ x in S, g r x ∂μ) =ᶠ[atTop] (fun _ ↦ (0:ℝ)) := hg
  have iz := tendsto_nhds_unique limit (tendsto_const_nhds.congr' hze.symm)
  have ae := (integral_eq_zero_iff_of_nonneg (fun x ↦ mul_nonneg (density_nonneg _) (mul_nonneg hk.le (sq_nonneg _)))
    (qc.integrableOn_compact hS)).mp iz
  let O := {x : E | ‖x‖ ∈ Ioo 1 2}
  have op : IsOpen O := isOpen_Ioo.preimage continuous_norm
  have sub : O ⊆ S := fun _ hx ↦ ⟨hx.1.le,hx.2.le⟩
  have eq := Measure.eqOn_open_of_ae_eq (μ:=μ) (ae_restrict_of_ae_restrict_of_subset sub ae) op
    (qc.mono sub) continuousOn_const
  intro x hx hy
  have hz : q x=0 := eq (show x ∈ O from ⟨hx,hy⟩)
  exact norm_eq_zero.mp (pow_eq_zero_iff (by decide : 2≠0) |>.mp
    ((mul_eq_zero.mp ((mul_eq_zero.mp hz).resolve_left (density_pos hx hy).ne')).resolve_left hk.ne'))

end Schiffer.Forward
