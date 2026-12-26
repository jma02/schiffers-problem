import OneWaveManyOpen
import OneWaveExteriorTest

/-! # Exact geometry and fields for the installed walls -/

open Set Metric Topology Schiffer
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry

/-- Every selection has its prescribed material and shares the raw total field,
including in the fluid between the two walls. -/
theorem many_open_common_geometry {q : ℕ} (hq : 0 < q) (a : ℝ) {L : ℝ} (S : Configuration L)
    (A B : Fin q → Set ℂ) (inner : ∀ i, Piece (A i)) (outer : ∀ i, Piece (B i))
    (strict : ∀ i, A i ⊂ B i) (inside : ∀ i, B i ⊆ closedBall 0 L)
    (sep : Pairwise fun i j => Disjoint (B i) (B j))
    (s : Fin q → ℂ) (incl : ∀ i, A i ⊆ interior (B i))
    (narrow : ∀ i, A i ⊆ closedBall (s i) 1)
    (conn : ∀ i, IsPreconnected (wallGap (A i) (B i)))
    (w : ℂ → ℂ) (emit : Emitted ((⋃ i, A i) ∪ disksOf S) w)
    (zero : ∀ i z, z ∈ frontier (A i) ∨ z ∈ frontier (B i) → (incidentPhase a + w) z = 0)
    (clear : ∀ i z, z ∈ wallGap (A i) (B i) → (incidentPhase a + w) z ≠ 0)
    (aux : ∀ d ∈ S.val, ∀ z, dist z d.center = d.radius → (incidentPhase a + w) z = 0) :
    ∃ (F : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      (∀ t, closure (U t) = material S (⋃ i, if i ∈ t then B i else A i)) ∧
      (∀ t, OpenObstacle (U t) ∧ (experiment a F).ClassicalField (closure (U t)) (incidentPhase a + w) ∧
        ∀ x ∈ frontier (closure (U t)), AnalyticWall (closure (U t)) x) ∧
      Wave.Exhausted (experiment a F) U (incidentPhase a + w) := by
  obtain ⟨F, U, mat, members, exhaust, _⟩ := many_open_common_geometry_scaled hq a S A B inner outer
    strict inside sep s incl narrow conn w emit zero clear aux 1 zero_lt_one
  have scale : Scale.wave (experiment a F) 1 zero_lt_one = experiment a F := by
    simp [Scale.wave,experiment]
  have dil : ⇑(Scale.dilation 1 zero_lt_one) = id := by ext x; simp
  refine ⟨F,U,?_,?_,?_⟩
  · simpa only [dil,preimage_id_eq] using mat
  · simpa only [scale,dil,Function.comp_id] using members
  · simpa only [scale,dil,Function.comp_id] using exhaust

/-- A homeomorphism maps each fluid chamber to a chamber and preserves compact closure. -/
private theorem no_boundedChambers_preimage (e : ℂ ≃ₜ ℂ) (D : Set ℂ) (u : ℂ → ℂ)
    (empty : Wave.boundedChambers D u = ∅) :
    Wave.boundedChambers (e ⁻¹' D) (u ∘ e) = ∅ := by
  let N := {x | Dᶜ.indicator u x ≠ 0}
  have eq : {x | (e ⁻¹' D)ᶜ.indicator (u ∘ e) x ≠ 0} = e ⁻¹' N := by
    ext x
    by_cases hx : e x ∈ D <;> simp [N, hx]
  apply eq_empty_iff_forall_notMem.mpr
  rintro Z ⟨⟨x, hx, rfl⟩, compact⟩
  change x ∈ {x | (e ⁻¹' D)ᶜ.indicator (u ∘ e) x ≠ 0} at hx
  rw [eq] at hx compact
  have image := e.isCompact_image.mpr compact
  rw [e.image_closure, e.image_connectedComponentIn hx, e.image_preimage] at image
  exact eq_empty_iff_forall_notMem.mp empty _
    ⟨⟨e x, hx, rfl⟩, image⟩

/-- At any positive wave number the same top-chamber test in unit coordinates
gives the entire measured list and its cardinality. -/
theorem many_open_scaled_exact_of_no_boundedChambers {q : ℕ} (hq : 0 < q) (a : ℝ) {L : ℝ} (S : Configuration L)
    (A B : Fin q → Set ℂ) (inner : ∀ i, Piece (A i)) (outer : ∀ i, Piece (B i))
    (strict : ∀ i, A i ⊂ B i) (inside : ∀ i, B i ⊆ closedBall 0 L)
    (sep : Pairwise fun i j => Disjoint (B i) (B j))
    (s : Fin q → ℂ) (incl : ∀ i, A i ⊆ interior (B i))
    (narrow : ∀ i, A i ⊆ closedBall (s i) 1)
    (conn : ∀ i, IsPreconnected (wallGap (A i) (B i)))
    (w : ℂ → ℂ) (emit : Emitted ((⋃ i, A i) ∪ disksOf S) w)
    (zero : ∀ i z, z ∈ frontier (A i) ∨ z ∈ frontier (B i) → (incidentPhase a + w) z = 0)
    (clear : ∀ i z, z ∈ wallGap (A i) (B i) → (incidentPhase a + w) z ≠ 0)
    (aux : ∀ d ∈ S.val, ∀ z, dist z d.center = d.radius → (incidentPhase a + w) z = 0)
    (empty : Wave.boundedChambers (material S (⋃ i, B i)) (incidentPhase a + w) = ∅)
    (k : ℝ) (hk : 0 < k) :
    ∃ (F : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      (∀ t, closure (U t) = (Scale.dilation k hk) ⁻¹' material S (⋃ i, if i ∈ t then B i else A i)) ∧
      (Scale.wave (experiment a F) k hk).openList = range U ∧
      (Scale.wave (experiment a F) k hk).openList.ncard = 2^q := by
  obtain ⟨F,U,mat,members,exhaust,_⟩ := many_open_common_geometry_scaled hq a S A B inner outer
    strict inside sep s incl narrow conn w emit zero clear aux k hk
  have top := no_boundedChambers_preimage (Scale.dilation k hk).toHomeomorph _ _ empty
  have full : closure (U univ) = (Scale.dilation k hk) ⁻¹' material S (⋃ i, B i) := by
    simpa only [mem_univ, if_true] using mat univ
  have greatest := (members univ).2.1.greatest_of_no_boundedChambers
    (by simp [Complex.finrank_real_complex]) (members univ).1 (full.symm ▸ top)
  have list : (Scale.wave (experiment a F) k hk).openList = range U :=
    Subset.antisymm (fun D hD => exhaust.1 D hD (greatest.2 hD))
      (range_subset_iff.mpr fun t => ⟨(members t).1,_,(members t).2.1⟩)
  refine ⟨F,U,mat,list,?_⟩
  rw [list, ← image_univ, ncard_image_of_injective _ U.injective,
    ← powerset_univ, ncard_powerset, ncard_univ, Nat.card_fin]

end OneWave.Many
