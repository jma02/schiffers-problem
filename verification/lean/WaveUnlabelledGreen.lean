import WaveUnlabelled
import ProjectiveGreen
import ProjectiveRunge

/-!
# The inverse theorem from forward fields and Green identities

In the physical application H is the angular L² space, the columns F
are the full complex patterns, A is the normalized far-field operator,
and R records incident fields and gradients on bounded sets. The hypotheses
below include the fixed-domain direct theory, the flux and Green estimates,
and the fundamental solution representation of dual observations. They do
not assume any comparison or approximation result for pairs of obstacles.
-/

open Set Schiffer.Projective
noncomputable section
namespace Schiffer.Wave

variable {H Y Z : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    [NormedAddCommGroup Y] [NormedSpace ℂ Y] [NormedAddCommGroup Z] [InnerProductSpace ℂ Z]
    {k : ℝ} {R : Set ℂ → H →L[ℂ] Y} {tr : (H →L[ℂ] ℂ) → ℂ → ℂ}

theorem data_of_green {D : Set ℂ} (d : OpenObstacle D) {F : ℂ → H}
    {A : H →L[ℂ] H} {K : Y →L[ℂ] Z} {γ : ℝ}
    (probes : Probes k R tr) (volume : Restriction k R tr D)
    (wave : ColumnData k (closure D) F) (gram : GramData F A)
    (green : Green A (R D) K γ) : Data k R D F A :=
  ⟨wave,gram,probes.volume d volume,green.comparison.1,green.comparison.2⟩

/-- No association of the incident directions of two matching
recordings is given. In particular they may be unequal or opposite. -/
theorem open_unlabelled_of_green (p : Wave ℂ) {F : p.openList → ℂ → H}
    {A : p.openList → H →L[ℂ] H} {K : p.openList → Y →L[ℂ] Z} {γ : ℝ}
    (probes : Probes k R tr)
    (volume : ∀ i : p.openList, Restriction k R tr i.val)
    (wave : ∀ i, ColumnData k (closure i.val) (F i))
    (gram : ∀ i, GramData (F i) (A i))
    (green : ∀ i, Green (A i) (R i.val) (K i) γ) :
    ∃ S : Set ℂ, S.Finite ∧ S ⊆ {e | ‖e‖ = 1} ∧
      ∀ i j, ∀ e f a b : ℂ, ‖e‖ = 1 → ‖f‖ = 1 → e ∉ S → a ≠ 0 →
        a • F i e = b • F j f → i = j ∧ e = f ∧ a = b :=
  open_unlabelled p fun i =>
    data_of_green i.property.1 probes (volume i) (wave i) (gram i) (green i)

end Schiffer.Wave
