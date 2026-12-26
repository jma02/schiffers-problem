import OneWaveManyGeometry
import OneWaveScale

/-! # A small-piece cover in physical coordinates -/

open Set Metric
noncomputable section

namespace OneWave.Many
open DiskGeometry

/-- The scaled central pieces and the scaled array disks form a disjoint compact
cover. Each member fits inside a ball of physical radius `1/k`. -/
theorem scaled_material_cover (q : ℕ) {B : ℝ} (S : Configuration B)
    (A : Fin q → Set ℂ) (s : Fin q → ℂ) (pieces : ∀ i, Piece (A i))
    (inside : ∀ i, A i ⊆ closedBall 0 B) (apart : Pairwise fun i j => Disjoint (A i) (A j))
    (narrow : ∀ i, A i ⊆ closedBall (s i) 1) (k : ℝ) (hk : 0 < k) :
    let e := Scale.dilation k hk
    ∃ (ι : Type) (_ : Fintype ι) (K : ι → Set ℂ) (c : ι → ℂ),
      (∀ i, IsCompact (K i)) ∧ (Pairwise fun i j => Disjoint (K i) (K j)) ∧
      ((⋃ i, e ⁻¹' (A i)) ∪ (e ⁻¹' (disksOf S)) ⊆ ⋃ i, K i) ∧
      (∀ i, K i ⊆ closedBall (c i) (1/k)) := by
  classical
  let e := Scale.dilation k hk
  let C : Fin q ⊕ ↥S.val → Set ℂ
    | .inl i => A i
    | .inr d => closedBall d.val.center d.val.radius
  let center : Fin q ⊕ ↥S.val → ℂ
    | .inl i => s i
    | .inr d => d.val.center
  have cross (i : Fin q) (d : ↥S.val) : Disjoint (A i) (C (.inr d)) :=
    (disjoint_center S).mono (inside i) (fun _ hx => mem_iUnion₂.mpr ⟨d.val,d.property,hx⟩)
  refine ⟨Fin q ⊕ ↥S.val, inferInstance, fun i => e ⁻¹' C i, fun i => k⁻¹ • center i,
    ?_, ?_, ?_, ?_⟩
  · intro i
    apply e.toHomeomorph.isCompact_preimage.mpr
    cases i with
    | inl i => exact (pieces i).compact
    | inr d => exact isCompact_closedBall _ _
  · intro i j hij
    apply Disjoint.preimage e
    cases i with
    | inl i =>
      cases j with
      | inl j => exact apart (fun h => hij (congrArg Sum.inl h))
      | inr d => exact cross i d
    | inr d =>
      cases j with
      | inl j => exact (cross j d).symm
      | inr f =>
        exact S.property.disjoint d.property f.property
          (fun h => hij (congrArg Sum.inr (Subtype.ext h)))
  · rintro x (hx | hx)
    · obtain ⟨i,hi⟩ := mem_iUnion.mp hx
      exact mem_iUnion.mpr ⟨.inl i, hi⟩
    obtain ⟨d,hd,hx⟩ := mem_iUnion₂.mp hx
    exact mem_iUnion.mpr ⟨.inr ⟨d,hd⟩, hx⟩
  · intro i
    rw [← Scale.pull_disk hk]
    apply preimage_mono
    cases i with
    | inl i => exact narrow i
    | inr d => exact closedBall_subset_closedBall (S.property.1 d.val d.property).2.1.le

end OneWave.Many
