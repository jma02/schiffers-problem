import FinitePhysicalCost
import FiniteMass

/-! # Positivity of physical boundary mass -/

namespace Schiffer
open Set Metric MeasureTheory
noncomputable section
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {p : Wave E} {D : Set E} {u : E → ℂ}

/-- The physical real part cannot vanish throughout a nonempty open fluid set. -/
theorem Wave.Solves.re_nonzero_on_open (hu : p.Solves D u) (hD : Solid D) (V : Set E)
    (hV : IsOpen V) (hne : V.Nonempty) (sub : V ⊆ Dᶜ) : ∃ x ∈ V, (u x).re ≠ 0 := by
  by_contra! h
  have hz := Quadratures.quadrature_independence hu.analytic hD.exterior sub hV hne
    (hu.ray_phases hD.compact) (a:=1) (b:=0) (fun x hx => by simp [h x hx])
  exact one_ne_zero hz.1

variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

theorem Wave.Solves.re_ballMass_positive (hu : p.Solves D u) (hD : Solid D)
    {z : E} (hz : z ∈ closure Dᶜ) {r : ℝ} (hr : 0 < r) :
    0 < ∫ x in ball z r, (u x).re ^ 2 ∂μ :=
  Mass.ballMass_positive μ (Complex.continuous_re.comp hu.continuous) hD.compact.isClosed.isOpen_compl
    (hu.re_nonzero_on_open hD) hz hr

end
end Schiffer
