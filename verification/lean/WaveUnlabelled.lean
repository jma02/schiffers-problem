import ProjectiveData

/-!
# Finite exceptions for a second plane of unknown direction and complex scale

Assumptions are single-obstacle forward data, the volume approximation
property and the two energy estimates. In particular the theorem does
not assume any separation between obstacles or any correspondence
between their column curves.
-/

open Set Schiffer.Projective
noncomputable section

namespace Schiffer.Wave

variable {H Y : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    [NormedAddCommGroup Y] [NormedSpace ℂ Y]
    {k : ℝ} {R : Set ℂ → H →L[ℂ] Y}

/-- The angles in a matching pair need not be equal. -/
theorem matching_pairs_finite {D E : Set ℂ} {F G : ℂ → H} {A B : H →L[ℂ] H}
    (d : OpenObstacle D) (e : OpenObstacle E) (ne : D ≠ E)
    (hd : Data k R D F A) (he : Data k R E G B) :
    {z : ℂ × ℂ | ‖z.1‖ = 1 ∧ ‖z.2‖ = 1 ∧
      ∃ a b : ℂ, a ≠ 0 ∧ a • F z.1 = b • G z.2}.Finite := by
  have hf := hd.columns d
  have hg := he.columns e
  apply (finite_pairs hf hg (hd.distinct he d e ne)).subset
  rintro z ⟨he,hf',a,b,ha,eq⟩
  exact scaled_match hf hg he hf' ha eq

/-- For an arbitrary calibrated first record in the plane, the unknown
second source may have any bearing outside a finite set. The competing
explanation has no restriction on its bearing. The second frequency k
is common and need not agree with the first. -/
theorem open_unlabelled (p : Wave ℂ) {F : p.openList → ℂ → H}
    {A : p.openList → H →L[ℂ] H} (data : ∀ i, Data k R i.val (F i) (A i)) :
    ∃ S : Set ℂ, S.Finite ∧ S ⊆ {e | ‖e‖ = 1} ∧
      ∀ i j, ∀ e f a b : ℂ, ‖e‖ = 1 → ‖f‖ = 1 → e ∉ S → a ≠ 0 →
        a • F i e = b • F j f → i = j ∧ e = f ∧ a = b := by
  haveI : Finite p.openList := (p.openList_finite (by simp)).to_subtype
  apply finite_exceptions (fun i => (data i).columns i.property.1)
  intro i j eq
  exact by_contra fun ne => (data i).distinct (data j) i.property.1 j.property.1
    (fun same => ne (Subtype.ext same)) eq

end Schiffer.Wave
