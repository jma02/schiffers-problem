import Mathlib.Analysis.NormedSpace.Connected
import Mathlib.Analysis.Normed.Module.Ball.Pointwise
import Mathlib.Analysis.Complex.Basic
import Mathlib.LinearAlgebra.Complex.FiniteDimensional

/-! # Removing a separated closed disk from a connected planar exterior -/

open Set Metric
noncomputable section

namespace Schiffer.Projective

/-- Cutting a preconnected set along a preconnected common boundary
preserves preconnectedness on each side of a closed cover. -/
private theorem cut_closed {α : Type*} [TopologicalSpace α] {S U V : Set α}
    (conn : IsPreconnected S) (hu : IsClosed U) (hv : IsClosed V) (cover : S ⊆ U ∪ V)
    (seam : IsPreconnected (S ∩ (U ∩ V))) : IsPreconnected (S ∩ V) := by
  apply isPreconnected_iff_subset_of_disjoint_closed.mpr
  intro A B hA hB ab sep
  have disjointAB : ∀ y ∈ S ∩ V, y ∈ A → y ∉ B := by
    intro y hy a b
    exact Set.eq_empty_iff_forall_notMem.mp sep y ⟨hy,a,b⟩
  have disjointSeam : (S ∩ (U ∩ V)) ∩ (A ∩ B) = ∅ :=
    Set.eq_empty_iff_forall_notMem.mpr fun y h =>
      disjointAB y ⟨h.1.1,h.1.2.2⟩ h.2.1 h.2.2
  have side := isPreconnected_iff_subset_of_disjoint_closed.mp seam A B hA hB
    (fun y h => ab ⟨h.1,h.2.2⟩) disjointSeam
  have extendSide {P Q : Set α} (hp : IsClosed P) (hq : IsClosed Q)
      (pq : S ∩ V ⊆ P ∪ Q) (avoid : ∀ y ∈ S ∩ V, y ∈ P → y ∉ Q)
      (attached : S ∩ (U ∩ V) ⊆ P) : S ∩ V ⊆ P ∨ S ∩ V ⊆ Q := by
    have cov : S ⊆ (U ∪ P) ∪ (V ∩ Q) := by
      intro y hy
      rcases cover hy with u | v
      · exact Or.inl (Or.inl u)
      · exact (pq ⟨hy,v⟩).elim (fun p => Or.inl (Or.inr p)) (fun q => Or.inr ⟨v,q⟩)
    have exc : S ∩ ((U ∪ P) ∩ (V ∩ Q)) = ∅ := by
      apply Set.eq_empty_iff_forall_notMem.mpr
      rintro y ⟨s,u|p,v,q⟩
      · exact avoid y ⟨s,v⟩ (attached ⟨s,u,v⟩) q
      · exact avoid y ⟨s,v⟩ p q
    exact (isPreconnected_iff_subset_of_disjoint_closed.mp conn _ _ (hu.union hp) (hv.inter hq)
      cov exc).imp (fun all y h => (all h.1).elim (fun u => attached ⟨h.1,u,h.2⟩) id)
      (fun all y h => (all h.1).2)
  rcases side with a | b
  · exact extendSide hA hB ab disjointAB a
  · exact (extendSide hB hA (fun y hy => (ab hy).symm)
      (fun y hy b a => disjointAB y hy a b) b).symm

/-- A closed disk disjoint from the compact obstacle can be removed from
its connected complement without disconnecting the remaining fluid. -/
theorem remove_disk {D : Set ℂ} (compact : IsCompact D) (conn : IsPreconnected Dᶜ)
    {x : ℂ} {r : ℝ} (pos : 0 < r) (apart : closedBall x r ⊆ Dᶜ) :
    IsPreconnected (Dᶜ ∩ (closedBall x r)ᶜ) := by
  obtain ⟨ε,hε,large⟩ := (isCompact_closedBall x r).exists_cthickening_subset_open
    compact.isClosed.isOpen_compl apart
  rw [cthickening_closedBall hε.le pos.le] at large
  apply isPreconnected_of_forall_pair
  intro a ha b hb
  have da : r < dist a x := lt_of_not_ge ha.2
  have db : r < dist b x := lt_of_not_ge hb.2
  obtain ⟨R,hr,hR⟩ := exists_between (lt_min (lt_min da db) (by linarith only [hε] : r < ε + r))
  obtain ⟨⟨haR,hbR⟩,largeR⟩ := (lt_min_iff.mp hR).imp_left lt_min_iff.mp
  refine ⟨Dᶜ ∩ (ball x R)ᶜ,fun y h => ⟨h.1,fun hy => h.2 (mem_ball.mpr ((mem_closedBall.mp hy).trans_lt hr))⟩,
    ⟨ha.1,not_lt.mpr haR.le⟩,⟨hb.1,not_lt.mpr hbR.le⟩,?_⟩
  apply cut_closed (U:=closedBall x R) conn isClosed_closedBall isOpen_ball.isClosed_compl
    (fun y _ => by by_cases h : y ∈ ball x R; exact Or.inl (ball_subset_closedBall h); exact Or.inr h)
  have eq : closedBall x R ∩ (ball x R)ᶜ = sphere x R := closedBall_diff_ball
  rw [eq,inter_eq_right.mpr (sphere_subset_closedBall.trans
    ((closedBall_subset_closedBall largeR.le).trans large))]
  exact isPreconnected_sphere (Module.one_lt_rank_of_one_lt_finrank (by simp : 1 < Module.finrank ℝ ℂ)) x R

end Schiffer.Projective
