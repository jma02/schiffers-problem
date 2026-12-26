import WaveRellich
import WaveRellichIntegrals
import FiniteRellichDensity
import FiniteRellichPolynomial
import FiniteRellichRadialWeak

/-!
# Angular moment induction for Rellich uniqueness

Homogeneous products of linear coordinates suffice. The Laplacian of a
degree-l product produces only lower-degree terms, so each radial equation
becomes homogeneous after the preceding moments have vanished.
-/

open Set Filter Topology Metric MeasureTheory InnerProductSpace
noncomputable section

namespace Schiffer.Rellich

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

/-- Terminal data for the derivative of a raw moment. The spatial radial
derivative and the ray derivative agree at every positive radius. -/
theorem moment_derivative_at_infinity {l : ℕ} (a : Fin l → E) {f : E → ℂ} {R : ℝ}
    (hR : 0 ≤ R) (hf : ContDiffOn ℝ 1 f {x | R < ‖x‖})
    (hd : Tendsto (fun x => Wave.spreading x • fderiv ℝ f x (Wave.direction x))
      (cocompact E) (𝓝 0)) :
    Tendsto (fun r : ℝ => r ^ (((Module.finrank ℝ E : ℝ) - 1) / 2) • deriv (moment μ a f) r)
      atTop (𝓝 0) := by
  apply (weighted_angular_limit μ.toSphere (fun ω => ∏ j, inner ℝ (a j) (ω:E))
    (by fun_prop) hd).congr'
  filter_upwards [eventually_gt_atTop R] with r hr
  rw [(moment_derivative μ a hR hf hr).deriv]
  congr 1
  apply integral_congr_ae
  filter_upwards with ω
  have e : Wave.direction (r • (ω : E)) = (ω:E) := by
    simp [Wave.direction, norm_smul, Real.norm_eq_abs, abs_of_pos (hR.trans_lt hr),
      mem_sphere_zero_iff_norm.mp ω.property, smul_smul, (hR.trans_lt hr).ne']
  rw [e]

/-- The homogeneous radial equation, in the convention of the unscaled
angular moment. -/
def MomentODE (k : ℝ) (l : ℕ) (M : ℝ → ℂ) (r : ℝ) (n : ℕ) : Prop :=
  deriv (deriv M) r + (((n : ℝ)-1)/r) • deriv M r +
    (k^2 - (l:ℝ)*(l+n-2)/r^2) • M r = 0

/-- Convert the second-order moment equation to the derivative in the
inverse-square ODE, with 2a=n-1 and eigenvalue l(l+n-2). -/
theorem momentODE_derivative {R k r : ℝ} {n l : ℕ} {M : ℝ → ℂ}
    (hreg : ContDiffOn ℝ 2 M (Ioi R)) (hr : R < r) (eq : MomentODE k l M r n) :
    HasDerivAt (deriv M)
      ((((l:ℝ)*(l+n-2))/r^2-k^2) • M r - (2*(((n:ℝ)-1)/2)/r) • deriv M r) r := by
  have hreg' : ContDiffOn ℝ 1 (deriv M) (Ioi R) :=
    (contDiffOn_succ_iff_deriv_of_isOpen (n := 1) isOpen_Ioi).1 hreg |>.2.2
  have h := (hreg' r hr).contDiffAt (isOpen_Ioi.mem_nhds hr)
  convert (h.differentiableAt le_rfl).hasDerivAt using 1
  unfold MomentODE at eq
  rw [show 2*(((n:ℝ)-1)/2) = (n:ℝ)-1 by ring,
    show (l:ℝ)*(l+n-2)/r^2-k^2 = -(k^2-(l:ℝ)*(l+n-2)/r^2) by ring, neg_smul]
  linear_combination (norm := abel) -eq

/-- Once lower moments vanish, a homogeneous angular mode with vanishing
weighted Cauchy data at infinity vanishes at every exterior radius. -/
theorem moment_zero_of_ode {l : ℕ} (a : Fin l → E) {f : E → ℂ} {R k : ℝ}
    (hR : 0 ≤ R) (hk : 0 < k) (hf : ContDiffOn ℝ 3 f {x | R < ‖x‖})
    (hval : Tendsto (fun x => Wave.spreading x • f x) (cocompact E) (𝓝 0))
    (hder : Tendsto (fun x => Wave.spreading x • fderiv ℝ f x (Wave.direction x))
      (cocompact E) (𝓝 0))
    (hode : ∀ r > R, MomentODE k l (moment μ a f) r (Module.finrank ℝ E)) :
    ∀ r > R, moment μ a f r = 0 := by
  let M := moment μ a f
  let n := Module.finrank ℝ E
  let d := ((n : ℝ)-1)/2
  let c := (l : ℝ)*(l+n-2)
  have hM : Tendsto (fun r : ℝ => r^d • M r) atTop (𝓝 0) :=
    weighted_angular_limit μ.toSphere (fun ω => ∏ j, inner ℝ (a j) (ω:E)) (by fun_prop) hval
  have hM' := moment_derivative_at_infinity μ a hR (hf.of_le (by decide)) hder
  have hreg := moment_contDiffOn_two μ a hR hf
  apply Wave.complex_radial_moment_zero (a := d) (eig := c) (V := deriv M) hk hR _ _ hM hM'
  · intro r hr
    exact (moment_derivative μ a hR (hf.of_le (by decide)) hr).differentiableAt.hasDerivAt
  · exact fun r hr => momentODE_derivative hreg hr (hode r hr)

/-- Project the spatial Helmholtz equation onto one homogeneous coordinate
product. Its Laplacian terms vanish by the lower-degree assumption. -/
theorem moment_ode [Nontrivial E] {R k : ℝ} (hn : 2 ≤ Module.finrank ℝ E) (hR : 0 < R)
    {l : ℕ} (a : Fin l → E) {u : E → ℂ} (hc : Continuous u)
    (hu : ContDiffOn ℝ 3 u {x | R < ‖x‖})
    (hpde : ∀ x, R < ‖x‖ → laplacian u x = -(k^2) • u x)
    (hlow : ∀ m < l, ∀ b : Fin m → E, ∀ s > R, moment μ b u s = 0) (r : ℝ) (hr : R < r) :
    MomentODE k l (moment μ a u) r (Module.finrank ℝ E) := by
  apply radial_ode_of_weak hn hR (moment_contDiffOn_two μ a hR.le hu) _ r hr
  intro ψ hψ hcomp hsup
  apply moment_weak μ hR hc (hu.of_le (by decide)) hpde a _ (hψ.of_le (by decide)) hcomp hsup
  intro s hs
  exact laplacian_moment_zero (μ := μ) a s (hc.comp (continuous_const.smul continuous_subtype_val))
    (fun m hm b => hlow m hm b s hs)

/-- Equality of all pointwise field values in the far exterior follows
from an induction on monomial degree and the density of polynomial angular
tests. The same radius works for every degree. -/
theorem exterior_zero_of_moment_equations [Nontrivial E] {R k : ℝ} (hR : 0 ≤ R) (hk : 0 < k)
    {f : E → ℂ} (hc : Continuous f) (hf : ContDiffOn ℝ 3 f {x | R < ‖x‖})
    (hval : Tendsto (fun x => Wave.spreading x • f x) (cocompact E) (𝓝 0))
    (hder : Tendsto (fun x => Wave.spreading x • fderiv ℝ f x (Wave.direction x))
      (cocompact E) (𝓝 0))
    (eqns : ∀ (l : ℕ) (a : Fin l → E),
      (∀ m < l, ∀ b : Fin m → E, ∀ r > R, moment μ b f r = 0) →
      ∀ r > R, MomentODE k l (moment μ a f) r (Module.finrank ℝ E)) :
    ∀ x, R < ‖x‖ → f x = 0 := by
  have all (l : ℕ) : ∀ a : Fin l → E, ∀ r > R, moment μ a f r = 0 := by
    induction l using Nat.strong_induction_on with
    | h l ih =>
      intro a
      exact moment_zero_of_ode μ a hR hk hf hval hder (eqns l a ih)
  haveI := toSphere_open_pos μ
  intro x hx
  have hn : 0 < ‖x‖ := hR.trans_lt hx
  let ω : sphere (0:E) 1 := ⟨Wave.direction x, mem_sphere_zero_iff_norm.mpr (by
    simp [Wave.direction, norm_smul, hn.ne'])⟩
  have hz := zero_of_moments μ.toSphere (f := fun v : sphere (0:E) 1 => f (‖x‖ • (v:E)))
    (hc.comp (continuous_const.smul continuous_subtype_val)) (fun l a => all l a _ hx)
  simpa [ω, Wave.direction, smul_smul, hn.ne'] using congrFun hz ω

end Schiffer.Rellich

namespace Schiffer.Wave

open Set Filter Topology Metric InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {p : Wave E} {D J : Set E} {u v : E → ℂ}

/-- Outside one ball, the difference of two candidate solutions is smooth
and satisfies the homogeneous Helmholtz equation there. -/
theorem exterior_difference_compact (hd : IsCompact D) (hj : IsCompact J) (hu : p.Solves D u) (hv : p.Solves J v) :
    ∃ R : ℝ, 0 < R ∧ ContDiffOn ℝ 3 (u-v) {x | R < ‖x‖} ∧
      ∀ x, R < ‖x‖ → laplacian (u-v) x = -(p.k^2) • (u-v) x := by
  obtain ⟨B, hB⟩ := hd.isBounded.exists_norm_le
  obtain ⟨C, hC⟩ := hj.isBounded.exists_norm_le
  let R := max 1 (max B C)
  have ext {x : E} (hx : R < ‖x‖) : x ∈ Dᶜ ∧ x ∈ Jᶜ := by
    refine ⟨fun h => hx.not_ge ((hB x h).trans ?_), fun h => hx.not_ge ((hC x h).trans ?_)⟩
    · exact (le_max_left ..).trans (le_max_right ..)
    · exact (le_max_right ..).trans (le_max_right ..)
  refine ⟨R, zero_lt_one.trans_le (le_max_left ..), ?_, ?_⟩
  · intro x hx
    exact ((hu.analytic x (ext hx).1).contDiffAt.sub
      (hv.analytic x (ext hx).2).contDiffAt).contDiffWithinAt
  · intro x hx
    have h₁ : ContDiffAt ℝ 2 u x := (hu.analytic x (ext hx).1).contDiffAt
    have h₂ : ContDiffAt ℝ 2 v x := (hv.analytic x (ext hx).2).contDiffAt
    have neg : laplacian (-v) x = -laplacian v x := by
      simpa using laplacian_smul (-1) h₂
    have nh : ContDiffAt ℝ 2 (-v) x := h₂.neg
    rw [sub_eq_add_neg, h₁.laplacian_add nh, neg, hu.pde x (ext hx).1, hv.pde x (ext hx).2]
    simp only [Pi.add_apply, Pi.neg_apply, smul_add, smul_neg]

/-- Specialization to solids in the original scattering class. -/
theorem exterior_difference (hd : Solid D) (hj : Solid J) (hu : p.Solves D u) (hv : p.Solves J v) :
    ∃ R : ℝ, 0 < R ∧ ContDiffOn ℝ 3 (u-v) {x | R < ‖x‖} ∧
      ∀ x, R < ‖x‖ → laplacian (u-v) x = -(p.k^2) • (u-v) x :=
  exterior_difference_compact hd.compact hj.compact hu hv

/-- In dimensions at least two, two compact Dirichlet candidates in the same
plane-wave experiment have identical fields outside one ball. -/
theorem rellich_compact (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (hd : IsCompact D) (hj : IsCompact J) (hu : p.Solves D u) (hv : p.Solves J v) :
    u =ᶠ[cocompact E] v := by
  letI : MeasurableSpace E := borel E
  letI : BorelSpace E := ⟨rfl⟩
  haveI : Nontrivial E := ⟨⟨p.d, 0, fun e => by simpa [e] using p.unit⟩⟩
  let μ : Measure E := Measure.addHaar
  letI : μ.IsAddHaarMeasure := by dsimp [μ]; infer_instance
  obtain ⟨R, hR,hreg,hpde⟩ := exterior_difference_compact hd hj hu hv
  have hc : Continuous (u-v) := hu.continuous.sub hv.continuous
  have hzero := Rellich.exterior_zero_of_moment_equations μ hR.le p.positive hc hreg
    (hu.far.weighted_difference hv.far) (weighted_radial_difference_compact hd hj hu hv)
    (fun _ a hlo => Rellich.moment_ode μ hn hR a hc hreg hpde hlo)
  apply Metric.mem_cocompact_of_closedBall_compl_subset 0 ⟨R, ?_⟩
  intro x hx
  have hnorm : R < ‖x‖ := by simpa [mem_closedBall, dist_zero_right] using hx
  exact sub_eq_zero.mp (hzero x hnorm)

/-- Rellich agreement for the original scattering class. -/
theorem rellich (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) : p.Rellich :=
  fun _ _ _ _ hd hj hu hv => p.rellich_compact hn hd.compact hj.compact hu hv

end Schiffer.Wave
