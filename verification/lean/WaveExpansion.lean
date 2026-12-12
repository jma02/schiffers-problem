import Scattering

/-! # The uniform remainder in the full complex far-field expansion

After removing the spherical spreading and outgoing oscillation, bound
the error uniformly by a constant divided by the distance from the origin.
-/

open Set Filter Topology Metric
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E]

/-- Uniform O(1/|x|) on the complement of a compact set. -/
def InverseRadius (f : E → ℂ) : Prop :=
  ∃ C : ℝ, ∀ᶠ x in cocompact E, ‖f x‖ ≤ C / ‖x‖

namespace InverseRadius
variable {f g : E → ℂ}

theorem zero : InverseRadius (0 : E → ℂ) :=
  ⟨0,Eventually.of_forall fun x => by simp⟩

theorem congr (h : InverseRadius f) (he : f =ᶠ[cocompact E] g) : InverseRadius g := by
  obtain ⟨C,hC⟩ := h
  refine ⟨C,?_⟩
  filter_upwards [hC,he] with x hx heq
  rwa [← heq]

theorem add (h : InverseRadius f) (k : InverseRadius g) : InverseRadius (f+g) := by
  obtain ⟨C,hC⟩ := h
  obtain ⟨B,hB⟩ := k
  refine ⟨C+B,?_⟩
  filter_upwards [hC,hB] with x hx hy
  rw [add_div]
  exact (norm_add_le _ _).trans (add_le_add hx hy)

theorem smul (c : ℝ) (h : InverseRadius f) : InverseRadius (c • f) := by
  obtain ⟨C,hC⟩ := h
  refine ⟨‖c‖*C,?_⟩
  filter_upwards [hC] with x hx
  rw [Pi.smul_apply,norm_smul,mul_div_assoc]
  exact mul_le_mul_of_nonneg_left hx (norm_nonneg _)

theorem tendsto [ProperSpace E] (h : InverseRadius f) : Tendsto f (cocompact E) (𝓝 0) := by
  obtain ⟨C,hC⟩ := h
  exact tendsto_zero_iff_norm_tendsto_zero.mpr (squeeze_zero'
    (Eventually.of_forall fun _ => norm_nonneg _) hC
    (tendsto_const_nhds.div_atTop tendsto_norm_cocompact_atTop))

end InverseRadius

namespace Wave
variable [InnerProductSpace ℝ E] {p : Wave E} {u v : E → ℂ}

/-- Equation (2) in the problem statement, in the dimension of the experiment. -/
def FarExpansion (p : Wave E) (u : E → ℂ) := InverseRadius (p.farError u)

theorem FarExpansion.congr (h : p.FarExpansion u) (he : u =ᶠ[cocompact E] v) :
    p.FarExpansion v := by
  apply InverseRadius.congr h
  filter_upwards [he] with x hx
  simp only [farError,scattered,hx]

end Wave
end Schiffer
