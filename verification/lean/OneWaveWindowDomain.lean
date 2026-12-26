import OneWaveArrayFit
import OneWaveExterior

/-! # Source positions outside all closed windows of an array -/

open Set Metric Filter Topology
open scoped Classical
noncomputable section

namespace OneWave.Many

open private joinedIn_exterior from OneWaveExterior

/-- The complement of finitely many disjoint positive-radius disks remains
path connected after removing any finite set of exterior points. -/
theorem disk_exterior_remove_finite {ι : Type*} [Finite ι] (c : ι → ℂ) (r : ι → ℝ)
    (pos : ∀ i, 0 < r i)
    (apart : Pairwise fun i j ↦ Disjoint (closedBall (c i) (r i)) (closedBall (c j) (r j)))
    {P : Set ℂ} (hP : P.Finite) (outside : P ⊆ (⋃ i, closedBall (c i) (r i))ᶜ) :
    IsPathConnected ((⋃ i, closedBall (c i) (r i))ᶜ \ P) := by
  letI := Fintype.ofFinite ι
  let D := fun i ↦ closedBall (c i) (r i)
  have hd : Disjoint P (⋃ i ∈ (Finset.univ : Finset ι), D i) := by
    simpa only [Finset.mem_univ, iUnion_true] using
      (disjoint_left.mpr fun x hx hxD ↦ outside hx hxD : Disjoint P (⋃ i, D i))
  have compact : IsCompact (P ∪ ⋃ i ∈ (Finset.univ : Finset ι), D i) :=
    hP.isCompact.union (Finset.univ.isCompact_biUnion fun i _ ↦ isCompact_closedBall _ _)
  have rank : 1 < Module.rank ℝ ℂ :=
    Module.one_lt_rank_of_one_lt_finrank (by rw [Complex.finrank_real_complex]; decide)
  have path : IsPathConnected (P ∪ ⋃ i ∈ (Finset.univ : Finset ι), D i)ᶜ := by
    refine isPathConnected_iff.mpr ⟨nonempty_compl.mpr compact.ne_univ, ?_⟩
    intro x hx y hy
    exact joinedIn_exterior D (fun _ hp ↦ hp.countable.isPathConnected_compl_of_one_lt_rank rank)
      Finset.univ (fun i _ ↦ isCompact_closedBall _ _) (fun i _ ↦ convex_closedBall ..)
      (fun i _ ↦ ⟨c i, ball_subset_interior_closedBall (mem_ball_self (pos i))⟩)
      (fun i _ j _ hij ↦ apart hij) P hP hd x y hx hy
  simpa only [Finset.mem_univ, iUnion_true, compl_union, diff_eq, inter_comm, D] using path

/-- Geometry of an admissible source region, including uniform access from infinity. -/
structure SourceExterior (O : Set ℂ) : Prop where
  isOpen : IsOpen O
  pathConnected : IsPathConnected O
  punctured : ∀ x ∈ O, IsPathConnected (O \ {x})
  far : ∃ R > 0, ∀ z : ℂ, R < ‖z‖ → z ∈ O

theorem SourceExterior.ray {O : Set ℂ} (h : SourceExterior O) {d : ℂ} (hd : d ≠ 0) :
    ∀ᶠ t : ℝ in atTop, t • d ∈ O := by
  obtain ⟨R, _, far⟩ := h.far
  filter_upwards [eventually_gt_atTop (max 0 (R / ‖d‖))] with t ht
  apply far
  rw [norm_smul, Real.norm_of_nonneg ((le_max_left ..).trans ht.le)]
  exact (div_lt_iff₀ (norm_pos_iff.mpr hd)).mp ((le_max_right ..).trans_lt ht)

theorem disk_source_exterior {ι : Type*} [Finite ι] (c : ι → ℂ) (r : ι → ℝ)
    (pos : ∀ i, 0 < r i)
    (apart : Pairwise fun i j ↦ Disjoint (closedBall (c i) (r i)) (closedBall (c j) (r j))) :
    SourceExterior (⋃ i, closedBall (c i) (r i))ᶜ := by
  have comp : IsCompact (⋃ i, closedBall (c i) (r i)) :=
    isCompact_iUnion fun _ ↦ isCompact_closedBall _ _
  refine ⟨comp.isClosed.isOpen_compl, ?_, ?_, ?_⟩
  · simpa using disk_exterior_remove_finite c r pos apart finite_empty (empty_subset _)
  · intro x hx
    exact disk_exterior_remove_finite c r pos apart (finite_singleton x) (singleton_subset_iff.mpr hx)
  · obtain ⟨R, hR, bound⟩ := comp.isBounded.exists_pos_norm_le
    exact ⟨R, hR, fun z hz h ↦ hz.not_ge (bound z h)⟩

/-- Admissible sources outside the central windows and all reporting windows. -/
def windowDomain {q : ℕ} (L : ℝ) (s : Fin q → ℂ) (W : Finset ℂ) : Set ℂ :=
  ((⋃ i, closedBall (s i) L) ∪ ⋃ w : ↥W, closedBall w.val 1)ᶜ

theorem mem_windowDomain_iff {q : ℕ} {L : ℝ} {s : Fin q → ℂ} {W : Finset ℂ} {y : ℂ} :
    y ∈ windowDomain L s W ↔ (∀ i, L < ‖y-s i‖) ∧ (∀ w : ↥W, 1 < ‖y-w.val‖) := by
  simp [windowDomain, mem_closedBall, dist_eq_norm]

theorem windowDomain_exterior {q : ℕ} {L B : ℝ} {s : Fin q → ℂ} {W : Finset ℂ}
    (hL : 0 < L) (hB : 0 < B) (inside : ∀ i, ‖s i‖ + L < B)
    (sep : ∀ i j, i ≠ j → 2*L < dist (s i) (s j))
    (apart : ∀ x ∈ W, ∀ y ∈ W, x ≠ y → 3 ≤ dist x y)
    (remote : ∀ x ∈ W, 2*B + 3 ≤ ‖x‖) : SourceExterior (windowDomain L s W) := by
  let center : Fin q ⊕ ↥W → ℂ := Sum.elim s Subtype.val
  let radius : Fin q ⊕ ↥W → ℝ := Sum.elim (fun _ ↦ L) (fun _ ↦ 1)
  have cross (i : Fin q) (w : ↥W) : Disjoint (closedBall (s i) L) (closedBall w.val 1) := by
    apply closedBall_disjoint_closedBall
    rw [dist_comm, dist_eq_norm]
    linarith only [hB, inside i, remote w.val w.property, norm_sub_norm_le w.val (s i)]
  have pair : Pairwise fun i j ↦ Disjoint (closedBall (center i) (radius i))
      (closedBall (center j) (radius j)) := by
    rintro (i|u) (j|v) hne
    · apply closedBall_disjoint_closedBall
      simpa only [two_mul] using sep i j (fun he ↦ hne (congrArg Sum.inl he))
    · exact cross i v
    · exact (cross j u).symm
    · apply closedBall_disjoint_closedBall
      have h := apart u.val u.property v.val v.property (fun he ↦ hne (congrArg Sum.inr (Subtype.ext he)))
      change (1:ℝ)+1 < dist u.val v.val
      linarith
  have pos : ∀ j, 0 < radius j := by rintro (i|w) <;> first | exact hL | exact zero_lt_one
  have good := disk_source_exterior center radius pos pair
  rwa [iUnion_sum] at good

theorem ArraySetup.windowDomain_exterior {q : ℕ} {h L a : ℝ} (D : ArraySetup q h L a) :
    SourceExterior (windowDomain L D.s D.A.centers) :=
  Many.windowDomain_exterior D.hL D.hB D.inside D.sep D.A.apart D.A.remote

end OneWave.Many
