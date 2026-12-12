import FiniteContactChart
import FiniteFarField
import FiniteShape
import WaveFreeSpace

/-!
# A single-wall boundary estimate suffices for the physical comparison

The input concerns a single field on its own side of one regular graph.
In particular it says nothing about agreement with another field or the
relative positions of the two obstacles. Heights that agree on patches
have the same differential at limits of those patches. The two independent
one-sided estimates therefore supply the leading traces for the Rolle
argument in FiniteContact.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

open FiniteList
namespace Wave

section Leading
variable {Y : Type*} [NormedAddCommGroup Y] [NormedSpace ℝ Y]

/-- One-sided homogeneous expansion of a vertical derivative. The leading
coefficient on the tangent plane is analytic and is not identically zero.
The order may depend on the boundary point. -/
def Leading (Ω : Set Y) (f : Y → ℝ) (W : Y → ℝ → ℝ → ℝ) (b : Y) : Prop :=
  ∃ (m : ℕ) (P : (Y × ℝ) × ℝ → ℝ), Continuous P ∧
    (∀ h : ℝ, 0 < h → ∀ z, P (h • z) = h ^ m * P z) ∧
    AnalyticOnNhd ℝ (fun w : Y × ℝ => P (w, fderiv ℝ f b w.1)) univ ∧
    (fun w : Y × ℝ => P (w, fderiv ℝ f b w.1)) ≠ 0 ∧
    ∀ ε > 0, ∀ᶠ z : (Y × ℝ) × ℝ in 𝓝 0, b + z.1.1 ∈ Ω → f (b + z.1.1) < f b + z.2 →
      |deriv (W (b + z.1.1) z.1.2) (f b + z.2) - P z| ≤ ε * ‖z‖ ^ m

/-- Matching the first derivatives here uses only C¹ regularity on the
base. No differentiability across the zero extension is used. -/
theorem Leading.secant {Ω : Set Y} (ho : IsOpen Ω) {f g : Y → ℝ}
    (hf : ContDiffOn ℝ 2 f Ω) (hg : ContDiffOn ℝ 2 g Ω)
    {W : Y → ℝ → ℝ → ℝ} {b : Y} (hb : b ∈ Ω ∩ closure (interior {y | f y = g y}))
    (h : Leading Ω f W b) : Nonempty (FiniteContact.SecantExpansion Ω f g W b) := by
  let S := interior {y | f y = g y}
  haveI : (𝓝[S] b).NeBot := mem_closure_iff_clusterPt.mp hb.2
  have hfg : f =ᶠ[𝓝[S] b] g := by
    filter_upwards [self_mem_nhdsWithin] with y hy using (interior_subset hy : y ∈ {x | f x = g x})
  have hd : fderiv ℝ f =ᶠ[𝓝[S] b] fderiv ℝ g := by
    filter_upwards [self_mem_nhdsWithin] with y hy
    have eq : f =ᶠ[𝓝 y] g := mem_interior_iff_mem_nhds.mp hy
    exact eq.fderiv_eq
  have eq : f b = g b := tendsto_nhds_unique_of_eventuallyEq
    (hf.continuousOn.continuousAt (ho.mem_nhds hb.1)).continuousWithinAt
    (hg.continuousOn.continuousAt (ho.mem_nhds hb.1)).continuousWithinAt hfg
  have deq : fderiv ℝ f b = fderiv ℝ g b :=
    tendsto_nhds_unique_of_eventuallyEq
      ((hf.continuousOn_fderiv_of_isOpen ho (by decide)).continuousAt
        (ho.mem_nhds hb.1)).continuousWithinAt
      ((hg.continuousOn_fderiv_of_isOpen ho (by decide)).continuousAt
        (ho.mem_nhds hb.1)).continuousWithinAt hd
  have df := ((hf b hb.1).contDiffAt (ho.mem_nhds hb.1)).differentiableAt (by decide)
  have dg := ((hg b hb.1).contDiffAt (ho.mem_nhds hb.1)).differentiableAt (by decide)
  obtain ⟨m,P,hc,hm,ha,hne,he⟩ := h
  exact ⟨FiniteContact.SecantExpansion.of_gradient_expansion df.hasFDerivAt
    (deq.symm ▸ dg.hasFDerivAt) eq m P hc hm ha hne he⟩

def wallLift (p : Wave E) (u : E → ℂ) (coord : Y × ℝ ≃ₜ E)
    (y : Y) (s t : ℝ) : ℝ := Real.exp (p.k*s) * (u (coord (y,t))).re

end Leading

/-- Boundary analysis still required for general C² obstacles. This is a
statement about one physical solution in a single affine chart. -/
def BoundaryExpansion (p : Wave E) : Prop :=
  ∀ D u, Solid D → p.Solves D u → ∀ (H : Submodule ℝ E)
    (coord : (H × ℝ) ≃ₜ E) (q : E) (A : (H × ℝ) ≃L[ℝ] E),
    (∀ z, coord z = q + A z) →
    ∀ (Ω : Set H) (f : H → ℝ) (l h : ℝ), IsOpen Ω → ContDiffOn ℝ 2 f Ω →
      MapsTo f Ω (Ioo l h) →
      (∀ z ∈ Ω ×ˢ Ioo l h, coord z ∉ D ↔ f z.1 < z.2) →
      ∀ b ∈ Ω, Leading Ω f (p.wallLift u coord) b

variable {p : Wave E} {D J : Set E} {u v : E → ℂ} {a q : E}

private theorem on_graph {H : Submodule ℝ E} {coord : H × ℝ ≃ₜ E} {Ω : Set H}
    {f : H → ℝ} {l h : ℝ} (hd : p.Solves D u) (hm : MapsTo f Ω (Ioo l h))
    (he : ∀ z ∈ Ω ×ˢ Ioo l h, coord z ∉ D ↔ f z.1 < z.2) :
    ∀ y ∈ Ω, ∀ s, ContinuousOn (p.wallLift u coord y s) (Icc (f y) h) ∧
      p.wallLift u coord y s (f y) = 0 := by
  intro y hy s
  have hz : coord (y,f y) ∈ D := by
    by_contra hh
    exact (lt_irrefl (f y)) ((he _ ⟨hy,hm hy⟩).mp hh)
  refine ⟨?_,?_⟩
  · exact (continuous_const.mul (Complex.continuous_re.comp (hd.continuous.comp
      (coord.continuous.comp (continuous_const.prodMk continuous_id))))).continuousOn
  · simp [wallLift,hd.zero _ hz]

/-- Use two single-field expansions only after access to the common
exterior has been established. -/
theorem contact_in_chart (h : p.BoundaryExpansion)
    (hD : Solid D) (hJ : Solid J) (hd : p.Solves D u) (hj : p.Solves J v)
    (he : EqOn u v (sea a {D,J})) (hq : q ∈ closure (frontier D ∩ localSides a D J))
    {H : Submodule ℝ E} (c : GraphCylinder H q D J)
    (A : (H × ℝ) ≃L[ℝ] E) (ha : ∀ z, c.coord z = q + A z)
    (hf : ContDiffOn ℝ 2 c.f c.base) (hg : ContDiffOn ℝ 2 c.g c.base) :
    q ∈ localSides a D J := by
  apply c.localSides_of_fields hq
  refine ⟨p.wallLift u c.coord,p.wallLift v c.coord,
    on_graph hd c.fRange c.fluidD,on_graph hj c.gRange c.fluidJ,?_,?_,?_⟩
  · intro z _ hz s
    simp [wallLift,he hz]
  · intro b hb
    exact Leading.secant c.baseOpen hf hg hb
      (h _ _ hD hd H c.coord q A ha _ _ _ _ c.baseOpen hf c.fRange c.fluidD b hb.1)
  · intro b hb
    have hb' : b ∈ c.base ∩ closure (interior {y | c.g y = c.f y}) := by
      simpa only [@eq_comm ℝ (c.g _) (c.f _)] using hb
    exact Leading.secant c.baseOpen hg hf hb'
      (h _ _ hJ hj H c.coord q A ha _ _ _ _ c.baseOpen hg c.gRange c.fluidJ b hb.1)

end Wave
end Schiffer
