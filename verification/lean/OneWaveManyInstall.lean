import OneWaveManyOpen
import OneWaveSite
import OneWaveEmission

/-! # Installing the translated local zero walls in the common array -/

open Set Metric Topology Schiffer
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry Observation Derivative

/-- The translated control has the outgoing field of an angular series centered at the site. -/
theorem emitted_control_shift {h : ℝ} (hh : 0 < h) (hh' : h ≤ 1)
    (series : SeriesRadiate) (c : Coefficients) (s : ℂ) :
    Emitted (closedBall s h) (fun x => control h c (x-s)) := by
  apply (series h hh hh' c (norm_sum c).summable.of_norm s).disk_congr
  intro x hx
  have hn : x-s ≠ 0 := sub_ne_zero.mpr (dist_pos.mp (hh.trans_le hx))
  simp only [control_eq h c hn, angularField, angularTerm, sub_zero]

/-- Translate every local pair into the physical coordinates of its site, and fill any
combination of the resulting zero walls. The auxiliary array is shared by all choices. -/
theorem many_install_order {q : ℕ} (hq : 0 < q) (θ : ℝ) {L h B : ℝ}
    (hh : 0 < h) (hh' : h ≤ 1) (series : SeriesRadiate) (s : Fin q → ℂ)
    (inside : ∀ i, ‖s i‖ + L < B) (sep : ∀ i j, i ≠ j → 2*L < dist (s i) (s j))
    (S : Configuration B) (C : Fin q → Coefficients) (v : Fin q → Regular L)
    (pairs : ∀ i, ZeroPair h L (C i,v i)) (u : ℂ → ℂ) (scat : Emitted (disksOf S) u)
    (central : ∀ i z, z ∈ closedBall (0:ℂ) L →
      total h L (C i,v i) z = incidentPhase θ (s i+z) +
        ((∑ j, (fun x => control h (C j) (x-s j))) (s i+z) + u (s i+z)))
    (aux : ∀ d ∈ S.val, ∀ z, dist z d.center = d.radius →
      incidentPhase θ z + ((∑ j, (fun x => control h (C j) (x-s j))) z + u z) = 0)
    (k : ℝ) (hk : 0 < k) :
    ∃ (F : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      ∀ t, U t ∈ (Scale.wave (experiment θ F) k hk).openList := by
  classical
  choose K W nested core zeroK zeroW using pairs
  let A (i : Fin q) := shift (s i) (K i)
  let T (i : Fin q) := shift (s i) (W i)
  let D := (⋃ i, A i) ∪ disksOf S
  let scatter (i : Fin q) := fun x => control h (C i) (x-s i)
  let w := (∑ i, scatter i) + u
  have inner (i : Fin q) : Piece (A i) := shift_piece (nested i).inner _
  have outer (i : Fin q) : Piece (T i) := shift_piece (nested i).outer _
  have incl (i : Fin q) : A i ⊂ T i := by
    refine ⟨preimage_mono (nested i).strict.1,?_⟩
    intro rev
    apply (nested i).strict.2
    intro x hx
    have he : s i + x - s i = x := add_sub_cancel_left ..
    have ht : s i + x ∈ T i := by
      change s i + x - s i ∈ W i
      rwa [he]
    exact he ▸ (rev ht : s i + x - s i ∈ K i)
  have at_site (i : Fin q) : T i ⊆ closedBall (s i) L := by
    intro x hx
    exact mem_closedBall.mpr (by
      rw [dist_eq_norm]
      exact mem_closedBall_zero_iff.mp ((nested i).bound hx))
  have bound (i : Fin q) : T i ⊆ closedBall (0:ℂ) B := (at_site i).trans
    (closedBall_subset_closedBall' (by simpa only [dist_zero_right,add_comm L] using (inside i).le))
  have apart : Pairwise fun i j => Disjoint (T i) (T j) :=
    fun i j hij => (closedBall_disjoint_closedBall (by simpa only [two_mul] using sep i j hij)).mono
      (at_site i) (at_site j)
  have hc : IsCompact D := (isCompact_iUnion fun i => (inner i).compact).union
    (S.val.isCompact_biUnion fun _ _ => isCompact_closedBall ..)
  have emission (i : Fin q) : Emitted D (scatter i) := by
    apply (emitted_control_shift hh hh' series (C i) (s i)).restrict
    intro x hx
    exact Or.inl (mem_iUnion.mpr ⟨i,show x - s i ∈ K i from interior_subset (core i (relative_mem hx))⟩)
  have full : Emitted D w :=
    (Emitted.sum (s:=Finset.univ) (fun i _ => emission i) hc).add (scat.restrict subset_union_right) hc
  apply many_open_common_order hq θ S A T inner outer incl bound apart w full _ aux k hk
  intro i z hz
  have htot : z - s i ∈ closedBall (0:ℂ) L ∧ total h L (C i,v i) (z - s i) = 0 := by
    rcases hz with ha|ht
    · have h := mem_frontier_shift.mp ha
      exact ⟨(nested i).bound ((nested i).strict.1 ((nested i).inner.compact.isClosed.frontier_subset h)),
        zeroK i _ h⟩
    · have h := mem_frontier_shift.mp ht
      exact ⟨(nested i).bound ((nested i).outer.compact.isClosed.frontier_subset h),zeroW i _ h⟩
  have he := (central i _ htot.1).symm.trans htot.2
  simpa only [add_sub_cancel] using he

end OneWave.Many
