import OneWaveMask
import OneWaveSmallAssembly
import OneWaveManyOrder
import Mathlib.Analysis.Real.Pi.Bounds

/-! # Exhaustion of scaled choices by the physical shell criterion -/

open Set Metric Topology Schiffer
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry

/-- The matching open obstacles inside the largest scaled choice are precisely
the choices of which sites to fill. -/
theorem scaled_exhaust {q : ℕ} {L : ℝ} (S : Configuration L)
    (A B : Fin q → Set ℂ) (s : Fin q → ℂ) (inner : ∀ i, Piece (A i))
    (outer : ∀ i, Piece (B i)) (incl : ∀ i, A i ⊆ interior (B i))
    (inside : ∀ i, B i ⊆ closedBall 0 L) (apart : Pairwise fun i j => Disjoint (B i) (B j))
    (small : ∀ i, A i ⊆ closedBall (s i) 1) (conn : ∀ i, IsPreconnected (wallGap (A i) (B i)))
    (k : ℝ) (hk : 0 < k) (p : Schiffer.Wave ℂ) (hp : p.k = k) (u : ℂ → ℂ)
    (mem : ∀ t, scaledChoice S A B k hk t ∈ p.openList)
    (base : p.ClassicalField (closure (scaledChoice S A B k hk ∅)) u)
    (top : p.ClassicalField (closure (scaledChoice S A B k hk Set.univ)) u)
    (nz : ∀ i x, Scale.dilation k hk x ∈ wallGap (A i) (B i) → u x ≠ 0) :
    Wave.Exhausted p (scaledChoice S A B k hk) u := by
  classical
  let e := (Scale.dilation k hk).toHomeomorph
  have sub (i) : A i ⊆ B i := (incl i).trans interior_subset
  obtain ⟨ι, inst, K, c, compactK, apartK, cover, disks⟩ :=
    scaled_material_cover q S A s inner (fun i => (sub i).trans (inside i))
      (fun i j hij => (apart hij).mono (sub i) (sub j)) small k hk
  letI := inst
  have compactC : IsCompact (disksOf S) := S.val.isCompact_biUnion fun _ _ => isCompact_closedBall ..
  have gap (i) : interior (e ⁻¹' B i) \ (e ⁻¹' A i) = e ⁻¹' wallGap (A i) (B i) := by
    rw [← e.preimage_interior]
    rfl
  refine Wave.openList_exhaust_masks (e ⁻¹' disksOf S) (fun i => e ⁻¹' A i) (fun i => e ⁻¹' B i)
    (scaledChoice S A B k hk) (compactC.isClosed.preimage e.continuous)
    (fun i => e.isCompact_preimage.mpr (outer i).compact) (fun _ _ hij => (apart hij).preimage e)
    (fun i => ((disjoint_center S).mono_left (inside i)).preimage e)
    (fun i => (inner i).compact.isClosed.preimage e.continuous) ?_ ?_ ?_ mem u base top
    (fun i => (gap i).symm ▸ e.isPreconnected_preimage.mpr (conn i))
    (fun i x hx => nz i x (show x ∈ e ⁻¹' wallGap (A i) (B i) from (gap i) ▸ hx))
    K compactK apartK cover c (by positivity) disks ?_
  · intro i
    rw [← e.preimage_interior]
    exact preimage_mono (incl i)
  · intro i
    rw [← e.preimage_interior, ← e.preimage_closure, (outer i).regular]
  · intro t
    let P (i : Fin q) := if i ∈ t then B i else A i
    have psub (i) : P i ⊆ B i := by
      by_cases h : i ∈ t <;> simp [P, h, sub i]
    have piece (i) : Piece (P i) := by
      by_cases h : i ∈ t <;> simp [P, h, inner i, outer i]
    have body := (Body.iUnion (fun i => ofPiece (piece i))
      (fun i j hij => (apart hij).mono (psub i) (psub j))).material S
      (iUnion_subset fun i => (psub i).trans (inside i))
    have solid : Solid (e ⁻¹' material S (⋃ i, P i)) :=
      (body.linear_preimage (Scale.dilation k hk)).solid_walls.1
    change closure (interior (e ⁻¹' material S (⋃ i, P i))) = _
    rw [subset_antisymm (closure_minimal interior_subset solid.compact.isClosed) solid.regular]
    change e ⁻¹' ((⋃ i, P i) ∪ disksOf S) = _
    rw [preimage_union, preimage_iUnion]
    congr 1
    apply iUnion_congr
    intro i
    by_cases hi : i ∈ t <;> simp [P, hi]
  · rw [hp]
    calc
      2 * k * (1/k) = 2 := by field_simp
      _ < Real.pi := lt_trans (by norm_num : (2 : ℝ) < 3) Real.pi_gt_three

end OneWave.Many
