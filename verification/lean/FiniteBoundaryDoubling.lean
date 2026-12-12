import FiniteDilationEnergy
import FiniteMassPhysical
import FiniteStripContact

/-!
# Local boundary doubling for a Helmholtz field at a C¹,Dini wall

This proof works with the real field itself, including the potential
term in the frequency inequality. The expansion of the boundary gradient
is unnecessary here. Only the interior equation and continuous zero values
are used in the energy argument.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

open WeakEnergy Dilation Real
variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]
  {k : ℝ} {U : Set E} {u : E → ℝ}

/-- Shift the center to a point of the fluid. The same correction k² works
for every admissible center and radius. -/
theorem star_convexity (h : Field k U u)
    (hne : ∀ V : Set E, IsOpen V → V.Nonempty → V ⊆ U → ∃ x ∈ V, u x ≠ 0)
    {z : E} (hz : z ∈ U) {R : ℝ} (hR : 0 < R)
    (star : ∀ y ∈ ball z R ∩ U, ∀ s : ℝ, 0 ≤ s → s ≤ 1 → z+s • (y-z) ∈ U) :
    ConvexOn ℝ (Iio (log R))
      (fun t => log (Mass.scaled μ u z (exp t)) + k^2 * exp t ^ 2) := by
  apply corrected_convexity μ (h.translate z) hR
  · intro y hy r hr hle
    have hb : z + y ∈ ball z R := by
      simpa [mem_ball,dist_eq_norm] using (show y ∈ ball (0:E) R from hy.1)
    simpa only [add_sub_cancel_left] using star (z+y) ⟨hb,hy.2⟩ r hr hle
  · intro t _
    have pos := Mass.positive μ h.continuous h.isOpen hne (subset_closure hz) (exp_pos t)
    rw [Mass.rescale μ u z (exp_pos t)] at pos
    exact pos_of_mul_pos_right pos (by positivity)

/-- The constant and neighborhood can be chosen uniformly along the wall
near q. Positivity rules out the degenerate zero-mass alternative. -/
theorem Wave.volumeDoubling (p : Wave E) : p.VolumeDoubling μ := by
  intro D u hD hu q hq
  have hv := hu.re_field hD
  have hn := hu.re_nonzero_on_open hD
  obtain ⟨δ,hδ,A,hA,hd⟩ := Mass.local_doubling μ hD hq hv.continuous hn
    one_pos (sq_nonneg p.k) (fun z _ hz r hr _ star =>
      star_convexity μ hv hn hz (by positivity : 0 < (4:ℝ)*r) star)
  refine ⟨δ,hδ,A,hA,?_⟩
  intro x hx r hr hle
  have hcl : x ∈ closure Dᶜ :=
    frontier_subset_closure (by rw [frontier_compl]; exact hx.1)
  exact ⟨hu.re_ballMass_positive μ hD hcl hr,hd x hx r hr hle⟩

end Schiffer
