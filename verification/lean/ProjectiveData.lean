import ProjectiveForm
import ProjectiveAverages
import ProjectiveInclusion
import WaveProjectiveData

/-!
# A single-obstacle interface for the unknown-source problem

The input to the inverse proof is specified separately for each fixed
obstacle. The same restriction operator R is used on all bounded sets.
The proportionality constant allows a fixed far-field normalization.
-/

open Set
noncomputable section
namespace Schiffer.Projective

variable {H Y : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  [NormedAddCommGroup Y] [NormedSpace ℂ Y]
  {k : ℝ} {D E : Set ℂ} {F G : ℂ → H} {A B : H →L[ℂ] H} {R : Set ℂ → H →L[ℂ] Y}

/-- The angular Gram identity, up to normalization. For the unscaled
column integral on the unit circle the factor is one. -/
def GramData (F : ℂ → H) (A : H →L[ℂ] H) : Prop :=
  ∃ c : ℝ, 0 < c ∧ ∀ v, ‖(star A) v‖^2 = c * columnEnergy F v

theorem GramData.comparison (ha : GramData F A) (hb : GramData G B)
    (hf : Columns F) (hg : Columns G) (sub : lines F ⊆ lines G) :
    Below (modulusForm A) (modulusForm B) := by
  obtain ⟨a,pa,ea⟩ := ha
  obtain ⟨b,pb,eb⟩ := hb
  obtain ⟨c,pc,cmp⟩ := column_comparison hf hg sub
  have bound (v : H) : ‖(star A) v‖^2 ≤ (a*c/b) * ‖(star B) v‖^2 := by
    rw [ea,eb,← mul_assoc,div_mul_cancel₀ _ pb.ne',mul_assoc]
    exact mul_le_mul_of_nonneg_left (cmp v) pa.le
  obtain ⟨C,hC,le⟩ := modulus_compare (by positivity : 0 < a*c/b) bound
  exact Below.of_all hC le

/-- All hypotheses here refer to one scatterer. The volume comparison
allows a finite-dimensional loss on either side. -/
structure Data (k : ℝ) (R : Set ℂ → H →L[ℂ] Y) (D : Set ℂ) (F : ℂ → H)
    (A : H →L[ℂ] H) : Prop where
  wave : Wave.ColumnData k (closure D) F
  gram : GramData F A
  volume : VolumeData R D
  lower : Below (volumeForm R D) (modulusForm A)
  upper : Below (modulusForm A) (volumeForm R D)

theorem Data.columns (h : Data k R D F A) (d : OpenObstacle D) : Columns F :=
  h.wave.columns d.solid.compact (by rw [d.regular]; exact d.nonempty) d.exterior.2

theorem Data.subset (hd : Data k R D F A) (he : Data k R E G B)
    (d : OpenObstacle D) (e : OpenObstacle E) (sub : lines F ⊆ lines G) : D ⊆ E :=
  (inclusion_iff d e hd.volume he.volume hd.lower hd.upper he.lower he.upper).mpr
    (hd.gram.comparison he.gram (hd.columns d) (he.columns e) sub)

theorem Data.distinct (hd : Data k R D F A) (he : Data k R E G B)
    (d : OpenObstacle D) (e : OpenObstacle E) (ne : D ≠ E) : lines F ≠ lines G := by
  intro eq
  exact ne (Subset.antisymm (hd.subset he d e eq.subset) (he.subset hd e d eq.symm.subset))

end Schiffer.Projective
