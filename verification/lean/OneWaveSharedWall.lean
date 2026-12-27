import OneWaveInstallData

/-! # A fixed exterior wall shared by the whole installation -/

open Set Metric Schiffer
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry Observation Derivative

def SharedWall {q : ℕ} (V : Set (Fin q) ↪o Set ℂ) : Prop :=
  ∃ J : Set ℂ, IsCompact J ∧ (interior J).Nonempty ∧
    frontier J ⊆ closure (V ∅) ∧ frontier J ⊆ closure (closure (V univ))ᶜ

/-- Each disk in the configuration provides a fixed material piece whose
whole boundary can be approached from the exterior of the greatest choice. -/
theorem InstallData.sharedWall {q : ℕ} {L h B a : ℝ} {s : Fin q → ℂ} {S : Configuration B}
    {C : Inputs q} {p : Fin q → Regular L} {w : ℂ → ℂ}
    (d : InstallData (h:=h) a s S C p w) {b : Disk} (hb : b ∈ S.val)
    (k : ℝ) (hk : 0 < k) (V : Set (Fin q) ↪o Set ℂ)
    (mat : ∀ t, closure (V t) = (Scale.dilation k hk) ⁻¹'
      material S (⋃ i, if i ∈ t then d.outer i else d.inner i)) : SharedWall V := by
  let e := (Scale.dilation k hk).toHomeomorph
  let J := closedBall b.center b.radius
  let M := closedBall (0 : ℂ) B ∪ ⋃ c ∈ S.val.erase b, closedBall c.center c.radius
  have piece : Piece J := Piece.closedDisk _ (S.property.1 b hb).1
  have fixed : J ⊆ disksOf S := fun _ hx => mem_iUnion₂.mpr ⟨b,hb,hx⟩
  have closedM : IsClosed M := isClosed_closedBall.union
    ((S.val.erase b).isCompact_biUnion fun _ _ => isCompact_closedBall ..).isClosed
  have apart : Disjoint J M := by
    apply disjoint_left.mpr
    rintro x hx (central | other)
    · exact disjoint_left.mp (disjoint_center S) central (fixed hx)
    · obtain ⟨c,hc,hx'⟩ := mem_iUnion₂.mp other
      obtain ⟨ne,inc⟩ := Finset.mem_erase.mp hc
      exact disjoint_left.mp (S.property.disjoint hb inc ne.symm) hx hx'
  have top : closure (V univ) ⊆ e ⁻¹' (J ∪ M) := by
    rw [mat]
    intro x hx
    rcases hx with central | disks
    · obtain ⟨i,hi⟩ := mem_iUnion.mp central
      exact Or.inr (Or.inl (d.outer_inside i (by simpa using hi)))
    · obtain ⟨c,hc,member⟩ := mem_iUnion₂.mp disks
      by_cases eq : c = b
      · subst c
        exact Or.inl member
      · exact Or.inr (Or.inr (mem_iUnion₂.mpr ⟨c,Finset.mem_erase.mpr ⟨eq,hc⟩,member⟩))
  have split : interior (J ∪ M) = interior J ∪ interior M :=
    interior_union_of_disjoint_closure (by simpa only [piece.compact.isClosed.closure_eq,
      closedM.closure_eq] using apart)
  refine ⟨e ⁻¹' J,e.isCompact_preimage.mpr piece.compact,?_,?_,?_⟩
  · rw [← e.preimage_interior]
    exact piece.inside.preimage e.surjective
  · rw [← e.preimage_frontier,mat]
    exact fun _ hx => Or.inr (fixed (piece.compact.isClosed.frontier_subset hx))
  · rw [← e.preimage_frontier,closure_compl]
    intro x hx inside
    have hit := interior_mono top inside
    rw [← e.preimage_interior,split] at hit
    exact hit.elim hx.2 (fun hm => disjoint_left.mp apart
      (piece.compact.isClosed.frontier_subset hx) (interior_subset hm))

end OneWave.Many
