import WaveMeasurement
import WaveHarmonicAnalytic
import WaveHarmonicLift
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

/-! # The classical scattering problem with no interior regularity shortcuts

The fluid solution need only be twice continuously differentiable there
and continuous up to the wall. Interior analyticity follows by harmonic
lifting. The uniform far-field expansion implies decay without assuming
a separate regularity or boundedness property of the measured pattern.
-/

open Set Metric Filter Topology InnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- Every classical Helmholtz field in dimension at least two is real
analytic. No connectedness or boundary regularity enters this fact. -/
theorem helmholtz_analytic (hn : 2 ≤ Module.finrank ℝ E) (k : ℝ)
    {G : Set E} {u : E → ℂ} (ho : IsOpen G) (hu : ContDiffOn ℝ 2 u G)
    (he : ∀ x ∈ G, laplacian u x = -(k^2) • u x) :
    AnalyticOnNhd ℝ u G := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  obtain ⟨w,hw⟩ := exists_ne (0:E)
  have hd : ‖‖w‖⁻¹ • w‖ = 1 := by
    rw [norm_smul,Real.norm_of_nonneg (inv_nonneg.mpr (norm_nonneg _)),
      inv_mul_cancel₀ (norm_ne_zero_iff.mpr hw)]
  apply HarmonicLift.analyticOnNhd _ k hd ho hu he
  intro V f hV hf hz
  have dim : Module.finrank ℝ (HarmonicLift.Double E) = 2*(Module.finrank ℝ E-1)+2 := by
    rw [HarmonicLift.finrank_double]
    omega
  exact Newton.harmonic_analytic (by omega) dim hV hf hz

namespace Wave
variable {p : Wave E} {D : Set E} {u : E → ℂ}

open Forward

/-- Scattering as an exterior boundary-value problem. The values filled
in inside the solid have no effect on these conditions. -/
structure ClassicalField (p : Wave E) (D : Set E) (u : E → ℂ) : Prop where
  continuous : ContinuousOn u (closure Dᶜ)
  regular : ContDiffOn ℝ 2 u Dᶜ
  zero : ∀ z ∈ frontier D, u z = 0
  helmholtz : ∀ z ∈ Dᶜ, laplacian u z = -(p.k^2) • u z
  outgoing : Tendsto (p.sommerfeld u) (cocompact E) (𝓝 0)
  expansion : p.FarExpansion u

omit [FiniteDimensional ℝ E] in
private theorem demod_norm (p : Wave E) (u : E → ℂ) (x : E) :
    ‖p.farError u x + p.F (direction x)‖ = spreading x * ‖p.scattered u x‖ := by
  have hpos : 0 ≤ spreading x := Real.rpow_nonneg (norm_nonneg _) _
  rw [farError,sub_add_cancel,norm_smul,norm_mul]
  change ‖spreading x‖ * (‖phase p.k x‖ * _) = _
  rw [phase_norm,one_mul,Real.norm_of_nonneg hpos]

/-- A single sufficiently distant sphere already bounds the full pattern.
In particular, the pattern need not be assumed continuous in the input. -/
theorem pattern_bounded (hc : Continuous u) (hr : p.FarExpansion u) :
    ∃ B, ∀ w : E, ‖w‖ = 1 → ‖p.F w‖ ≤ B := by
  have ht : Tendsto (p.farError u) (cocompact E) (𝓝 0) := InverseRadius.tendsto hr
  obtain ⟨r,h,hr⟩ := ((compact_shell (ht (ball_mem_nhds (0:ℂ) zero_lt_one))).and
    (eventually_gt_atTop (0:ℝ))).exists
  have hu : Continuous (p.scattered u) :=
    hc.sub (continuous_iff_continuousAt.mpr (fun z => (p.plane_analytic z).continuousAt))
  obtain ⟨M,hM⟩ := (isCompact_sphere (0:E) r).exists_bound_of_continuousOn hu.continuousOn
  refine ⟨1+r^(order E)*M,?_⟩
  intro w hw
  have hnorm : ‖r • w‖ = r := by simp [norm_smul,hw,abs_of_pos hr]
  have dir : direction (r • w) = w := by rw [direction_scale hr];simp [direction,hw]
  let z := r • w
  have he : ‖p.farError u z‖ < 1 := mem_ball_zero_iff.mp (h w (by simp [shell,hw]))
  have hm := hM z (mem_sphere_zero_iff_norm.mpr hnorm)
  have hs := p.demod_norm u z
  rw [dir,spreading,hnorm] at hs
  apply (norm_le_norm_sub_add _ (p.farError u z + p.F w)).trans
  rw [hs,show p.F w - (p.farError u z + p.F w) = -p.farError u z by abel,norm_neg]
  exact add_le_add he.le (mul_le_mul_of_nonneg_left hm (Real.rpow_nonneg hr.le _))

theorem decay_of_expansion (hn : 2 ≤ Module.finrank ℝ E) (hc : Continuous u)
    (hr : p.FarExpansion u) : Tendsto (p.scattered u) (cocompact E) (𝓝 0) := by
  have ht : Tendsto (p.farError u) (cocompact E) (𝓝 0) := InverseRadius.tendsto hr
  obtain ⟨B,hB⟩ := pattern_bounded hc hr
  have hp : 0 < order E := by
    have hn' : 2 ≤ (Module.finrank ℝ E : ℝ) := by exact_mod_cast hn
    unfold order
    linarith
  have hS : Tendsto (spreading (E:=E)) (cocompact E) atTop :=
    (tendsto_rpow_atTop hp).comp tendsto_norm_cocompact_atTop
  apply tendsto_zero_iff_norm_tendsto_zero.mpr
  refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_
    (tendsto_const_nhds.div_atTop (a:=1+B) hS)
  filter_upwards [ht (ball_mem_nhds (0:ℂ) zero_lt_one),
    tendsto_norm_cocompact_atTop.eventually_gt_atTop 0] with x hx hx'
  have hw : ‖direction x‖ = 1 := by
    rw [direction,norm_smul,Real.norm_of_nonneg (inv_nonneg.mpr (norm_nonneg _)),inv_mul_cancel₀ hx'.ne']
  have hpos : 0 < spreading x := Real.rpow_pos_of_pos hx' _
  rw [le_div_iff₀ hpos,mul_comm,← demod_norm]
  exact (norm_add_le ..).trans (add_le_add (mem_ball_zero_iff.mp hx).le (hB _ hw))

/-- Extend by zero on the material. Only the prescribed exterior values and
wall trace enter the solution, and the measured pattern is unchanged. -/
theorem ClassicalField.extend (hn : 2 ≤ Module.finrank ℝ E) (hD : IsCompact D)
    (h : p.ClassicalField D u) :
    p.Solves D (Dᶜ.indicator u) ∧ p.FarExpansion (Dᶜ.indicator u) := by
  let v := Dᶜ.indicator u
  have eq (x : E) (hx : x ∈ Dᶜ) : u =ᶠ[𝓝 x] v :=
    mem_of_superset (hD.isClosed.isOpen_compl.mem_nhds hx) fun _ he => (indicator_of_mem he u).symm
  have hc : Continuous v := continuous_indicator (by rw [frontier_compl]; exact h.zero) h.continuous
  have ha := helmholtz_analytic hn p.k hD.isClosed.isOpen_compl h.regular h.helmholtz
  have hr : p.FarExpansion v := h.expansion.congr
    (mem_of_superset hD.compl_mem_cocompact fun x hx => (eq x hx).self_of_nhds)
  have outgoing : Tendsto (p.sommerfeld v) (cocompact E) (𝓝 0) := by
    apply h.outgoing.congr'
    filter_upwards [hD.compl_mem_cocompact] with x hx
    have he : p.scattered u =ᶠ[𝓝 x] p.scattered v := (eq x hx).sub (EventuallyEq.refl _ _)
    rw [sommerfeld,sommerfeld,he.fderiv_eq,he.self_of_nhds]
  refine ⟨⟨hc,fun x hx => indicator_of_notMem (notMem_compl_iff.mpr hx) u,
    fun x hx => (ha x hx).congr (eq x hx),?_,decay_of_expansion hn hc hr,
    outgoing,InverseRadius.tendsto hr⟩,hr⟩
  intro x hx
  exact (laplacian_congr_nhds (eq x hx)).self_of_nhds.symm.trans
    ((h.helmholtz x hx).trans (congrArg (-(p.k^2) • ·) (eq x hx).self_of_nhds))

theorem Solves.classicalField (hD : IsClosed D) (h : p.Solves D u) (hr : p.FarExpansion u) :
    p.ClassicalField D u :=
  ⟨h.continuous.continuousOn,fun x hx => (h.analytic x hx).contDiffAt.contDiffWithinAt,
    fun x hx => h.zero x (hD.frontier_subset hx),h.pde,h.far.outgoing,hr⟩

/-- Uniqueness in the original exterior formulation, without prescribing
anything inside the obstacle or assuming equality of the observations. -/
theorem ClassicalField.unique {q : Wave E} {v : E → ℂ} (hn : 2 ≤ Module.finrank ℝ E)
    (hD : Solid D) (hu : p.ClassicalField D u) (hv : q.ClassicalField D v)
    (hk : p.k=q.k) (hd : p.d=q.d) :
    EqOn u v Dᶜ ∧ EqOn p.F q.F (sphere 0 1) := by
  have h := Solves.forward_unique hn hD (hu.extend hn hD.compact).1 (hv.extend hn hD.compact).1 hk hd
  refine ⟨fun x hx => ?_,h.2⟩
  simpa only [indicator_of_mem hx] using congrFun h.1 x

/-- One-sided graph walls and classical exterior fields as in the paper. -/
def classicalList (p : Wave E) : Set (Set E) :=
  {D | D.Nonempty ∧ IsCompact D ∧ D ⊆ closure (interior D) ∧ IsConnected Dᶜ ∧
    (∀ x ∈ frontier D, GraphAt D x) ∧ ∃ u, p.ClassicalField D u}

theorem classicalList_eq (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    p.classicalList = p.measured := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0<Module.finrank ℝ E)
  ext D
  constructor
  · rintro ⟨h,hc,hr,he,hw,u,hu⟩
    exact ⟨h,⟨hc,hr,he.2,fun x hx => (hw x hx).diniAt⟩,_,hu.extend hn hc⟩
  · rintro ⟨h,hD,u,hu,hr⟩
    exact ⟨h,hD.compact,hD.regular,⟨nonempty_compl.mpr hD.compact.ne_univ,hD.exterior⟩,
      fun x hx => (hD.wall x hx).graphAt,u,hu.classicalField hD.compact.isClosed hr⟩

end Wave
end Schiffer
