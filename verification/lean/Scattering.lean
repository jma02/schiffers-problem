import Mathlib.Analysis.InnerProductSpace.Laplacian
import Mathlib.Analysis.Complex.Exponential
import Mathlib.Topology.Algebra.Indicator
import Mathlib.Analysis.Analytic.Uniqueness
import Mathlib.Analysis.NormedSpace.Connected
import Mathlib.Analysis.InnerProductSpace.PiL2

/-!
# One plane wave and its full complex far field

A solid is represented by the closure of its material. In the fluid the
total field is analytic and solves the classical Helmholtz equation. Its
zero extension has the same far field and encodes the Dirichlet trace.
The scattered field obeys the outgoing Sommerfeld condition uniformly
in direction. The far-field convention has no dimensional prefactor.
The comparison and construction proofs use these same definitions.
-/

open Set Filter Topology InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- A local, regular, one-sided C² defining function for the solid. -/
def C2At (D : Set E) (x : E) : Prop :=
  ∃ g : E → ℝ, ContDiffAt ℝ 2 g x ∧ g x = 0 ∧ fderiv ℝ g x ≠ 0 ∧
    ∀ᶠ y in 𝓝 x, y ∈ D ↔ g y ≤ 0

/-- A regular, one-sided C¹ defining function whose differential has a
summable dyadic modulus on a fixed neighborhood of the point. -/
def DiniAt {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] (D : Set X) (q : X) : Prop :=
  ∃ g : X → ℝ, ContDiffAt ℝ 1 g q ∧ g q = 0 ∧ fderiv ℝ g q ≠ 0 ∧
    (∀ᶠ y in 𝓝 q, y ∈ D ↔ g y ≤ 0) ∧
    ∃ R > 0, ∃ a : ℕ → ℝ, (∀ n, 0 ≤ a n) ∧ Summable a ∧
      ∀ x ∈ ball q R, ∀ y ∈ ball q R, ∀ n : ℕ, dist x y ≤ R*(1/2:ℝ)^n →
        ‖fderiv ℝ g x-fderiv ℝ g y‖ ≤ a n

/-- Allowing the empty set here permits the free-space experiment as a
control. Physical candidates below are required to have material. -/
structure Solid (D : Set E) : Prop where
  compact : IsCompact D
  regular : D ⊆ closure (interior D)
  exterior : IsPreconnected Dᶜ
  wall : ∀ x ∈ frontier D, DiniAt D x

/-- A single experiment fixes both the incidence and the entire observed
pattern. Only the values of F on the unit sphere enter the definition. -/
structure Wave (E : Type*) [NormedAddCommGroup E] where
  k : ℝ
  positive : 0 < k
  d : E
  unit : ‖d‖ = 1
  F : E → ℂ

namespace Wave

def plane (p : Wave E) (x : E) : ℂ :=
  Complex.exp (((p.k * ⟪x,p.d⟫_ℝ : ℝ) : ℂ) * Complex.I)

omit [FiniteDimensional ℝ E] in
theorem norm_plane (p : Wave E) (x : E) : ‖p.plane x‖ = 1 :=
  Complex.norm_exp_ofReal_mul_I _

def direction (x : E) := ‖x‖⁻¹ • x

def spreading (x : E) : ℝ := ‖x‖ ^ (((Module.finrank ℝ E : ℝ) - 1) / 2)

def scattered (p : Wave E) (u : E → ℂ) : E → ℂ := fun x => u x - p.plane x

def sommerfeld (p : Wave E) (u : E → ℂ) (x : E) : ℂ :=
  spreading x • (fderiv ℝ (p.scattered u) x (direction x) -
    Complex.I * p.k * p.scattered u x)

def farError (p : Wave E) (u : E → ℂ) (x : E) : ℂ :=
  spreading x • (Complex.exp (-((p.k * ‖x‖ : ℝ) : ℂ) * Complex.I) *
    p.scattered u x) - p.F (direction x)

structure AtInfinity (p : Wave E) (u : E → ℂ) : Prop where
  decay : Tendsto (p.scattered u) (cocompact E) (𝓝 0)
  outgoing : Tendsto (p.sommerfeld u) (cocompact E) (𝓝 0)
  pattern : Tendsto (p.farError u) (cocompact E) (𝓝 0)

/-- Classical local solution in the fluid, continued by zero on the material. -/
structure Solves (p : Wave E) (D : Set E) (u : E → ℂ) : Prop where
  continuous : Continuous u
  zero : ∀ x ∈ D, u x = 0
  analytic : AnalyticOnNhd ℝ u Dᶜ
  pde : ∀ x ∉ D, laplacian u x = -(p.k^2) • u x
  far : p.AtInfinity u

def candidates (p : Wave E) : Set (Set E) :=
  {D | D.Nonempty ∧ Solid D ∧ ∃ u, p.Solves D u}

variable {p : Wave E} {D J : Set E} {u v : E → ℂ}

omit [FiniteDimensional ℝ E] in
/-- Every common far-field convention and the radiation condition are
preserved by a change supported in any compact set. -/
theorem AtInfinity.congr (h : p.AtInfinity u) (e : u =ᶠ[cocompact E] v) :
    p.AtInfinity v := by
  have w : p.scattered u =ᶠ[cocompact E] p.scattered v :=
    e.mono fun _ he => congrArg (· - _) he
  have dw : ∀ᶠ x in cocompact E, fderiv ℝ (p.scattered u) x = fderiv ℝ (p.scattered v) x := by
    obtain ⟨K,hK,hs⟩ := mem_cocompact.mp w
    filter_upwards [hK.compl_mem_cocompact] with x hx
    have hw : p.scattered u =ᶠ[𝓝 x] p.scattered v := by
      filter_upwards [hK.isClosed.isOpen_compl.mem_nhds hx] with y hy
      exact hs hy
    exact hw.fderiv_eq
  refine ⟨h.decay.congr' w,h.outgoing.congr' ?_,h.pattern.congr' ?_⟩
  · filter_upwards [dw,w] with x hd hw
    simp only [sommerfeld,hd,hw]
  · filter_upwards [w] with x hw
    simp only [farError,hw]

omit [FiniteDimensional ℝ E] in
theorem AtInfinity.nonzero (h : p.AtInfinity u) : ∀ᶠ x in cocompact E, u x ≠ 0 := by
  filter_upwards [h.decay (ball_mem_nhds (0 : ℂ) zero_lt_one)] with x hx
  intro hu
  have hlt := mem_ball.mp hx
  simp [scattered,hu,norm_plane] at hlt

/-- The step from equal measured patterns to equality in a neighborhood of
infinity. This names a proof obligation and does not postulate an axiom. -/
def Rellich (p : Wave E) : Prop :=
  ∀ D J u v, Solid D → Solid J → p.Solves D u → p.Solves J v → u =ᶠ[cocompact E] v

/-- The only entire solution with the prescribed incident plane and an
outgoing remainder is the incident plane. -/
def FreeSpace (p : Wave E) : Prop := ∀ u, p.Solves ∅ u → u = p.plane

/-- If the same total field vanishes on an extra wall, fill its interior.
No equality of the two far fields or solution on the new exterior is
assumed. -/
theorem Solves.fill (h : p.Solves D u) (hj : IsCompact J) (sub : D ⊆ J)
    (hz : ∀ x ∈ frontier J, u x = 0) :
    p.Solves J (Jᶜ.indicator u) := by
  have eq {x} (hx : x ∈ Jᶜ) : Jᶜ.indicator u =ᶠ[𝓝 x] u := by
    filter_upwards [hj.isClosed.isOpen_compl.mem_nhds hx] with y hy
    exact indicator_of_mem hy u
  constructor
  · refine continuous_indicator (fun x hx => ?_) h.continuous.continuousOn
    rw [frontier_compl] at hx
    exact hz x hx
  · intro x hx
    exact indicator_of_notMem (show x ∉ Jᶜ from fun hn => hn hx) u
  · intro x hx
    exact (h.analytic x (fun hd => hx (sub hd))).congr (eq hx).symm
  · intro x hx
    have he := eq hx
    have hl : laplacian (Jᶜ.indicator u) x = laplacian u x := by
      simp only [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,
        (he.iteratedFDeriv ℝ 2).self_of_nhds]
    rw [hl,h.pde x (fun hd => hx (sub hd)),he.self_of_nhds]
  · apply h.far.congr
    filter_upwards [hj.compl_mem_cocompact] with x hx
    exact (indicator_of_mem hx u).symm

theorem nonunique_of_extra_wall (h : p.Solves D u) (hd : Solid D) (hj : Solid J)
    (hn : D.Nonempty) (sub : D ⊂ J) (hz : ∀ x ∈ frontier J, u x = 0) :
    D ∈ p.candidates ∧ J ∈ p.candidates ∧ D ≠ J := by
  exact ⟨⟨hn,hd,u,h⟩,⟨hn.mono sub.1,hj,_,h.fill hj.compact sub.1 hz⟩,sub.ne⟩

end Wave
end Schiffer
