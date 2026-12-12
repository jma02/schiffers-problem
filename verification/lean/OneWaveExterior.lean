import Mathlib.Analysis.Convex.Gauge
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.NormedSpace.Connected

/-!
# Exterior of a finite family of disjoint convex obstacles

A radial deformation pushes paths away from a compact convex solid while fixing
a disjoint compact set. Induction applies this deformation to one obstacle at a
time, starting with paths that avoid finitely many points.
-/

namespace OneWaveExterior

open Set
open scoped Pointwise Topology

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- Outside an interior point of a convex solid, push points radially past its
boundary. The deformation fixes a chosen disjoint compact set, and no point
outside that set is pushed into it. -/
private theorem exists_push {C K : Set E} {a : E} (hc : IsCompact C) (hv : Convex ℝ C)
    (ha : a ∈ interior C) (hk : IsCompact K) (hne : K.Nonempty) (hd : Disjoint C K) :
    ∃ f : E → E, ContinuousOn f {a}ᶜ ∧ EqOn f id K ∧
      (∀ x, x ≠ a → f x ∉ C) ∧ (∀ x, f x ∈ K → f x = x) := by
  let D : Set E := -a +ᵥ C
  have hD : Convex ℝ D := hv.vadd (-a)
  have hD₀ : D ∈ 𝓝 (0 : E) := by
    simpa [D, ← mem_interior_iff_mem_nhds, interior_vadd, mem_vadd_set_iff_neg_vadd_mem]
      using ha
  have hDb : Bornology.IsVonNBounded ℝ D :=
    (NormedSpace.isVonNBounded_of_isBounded ℝ hc.isBounded).vadd (-a)
  have hDcl : IsClosed D := hc.isClosed.vadd (-a)
  let g : E → ℝ := fun x ↦ gauge D (x - a)
  have hg : Continuous g := (continuous_gauge hD hD₀).comp (continuous_id.sub continuous_const)
  have hpos {x : E} (hx : x ≠ a) : 0 < g x :=
    (gauge_pos (absorbent_nhds_zero hD₀) hDb).2 (sub_ne_zero.mpr hx)
  have hmem (x : E) : g x ≤ 1 ↔ x ∈ C := by
    change gauge D (x - a) ≤ 1 ↔ _
    rw [gauge_le_one_iff_mem_closure hD hD₀, hDcl.closure_eq]
    simp [D, mem_vadd_set_iff_neg_vadd_mem, vadd_eq_add, sub_eq_add_neg]
  obtain ⟨k, hkK, hmin⟩ := hk.exists_isMinOn hne hg.continuousOn
  have hk1 : 1 < g k := lt_of_not_ge fun h ↦ Set.disjoint_left.1 hd ((hmem k).1 h) hkK
  obtain ⟨r, hr, hrk⟩ := exists_between hk1
  have hr₀ : 0 < r := zero_lt_one.trans hr
  have hprotected {x : E} (hx : x ∈ K) : r < g x := hrk.trans_le (hmin hx)
  let f : E → E := fun x ↦ (max r (g x) / g x) • (x - a) + a
  have hfix {x : E} (hx : r ≤ g x) : f x = x := by
    simp [f, max_eq_right hx, (hr₀.trans_le hx).ne']
  have hgf {x : E} (hx : x ≠ a) : g (f x) = max r (g x) := by
    simp only [g, f, add_sub_cancel_right]
    rw [gauge_smul_of_nonneg (div_nonneg (hr₀.le.trans (le_max_left ..)) (hpos hx).le),
      smul_eq_mul, div_mul_cancel₀ _ (hpos hx).ne']
  refine ⟨f, ?_, fun x hx ↦ hfix (hprotected hx).le, ?_, ?_⟩
  · apply ContinuousOn.add _ continuousOn_const
    apply ContinuousOn.smul _ (continuous_id.sub continuous_const).continuousOn
    exact (continuous_const.max hg).continuousOn.div hg.continuousOn fun x hx ↦ (hpos hx).ne'
  · intro x hx h
    exact (hr.trans_le (le_max_left r (g x))).not_ge (hgf hx ▸ (hmem (f x)).2 h)
  · intro x hfx
    by_cases h : r ≤ g x
    · exact hfix h
    · by_cases he : x = a
      · subst x
        simp [f]
      · have hh := hprotected hfx
        rw [hgf he, max_eq_left (le_of_not_ge h)] at hh
        exact hh.false.elim

/-- A path avoiding the center and the other obstacles can be deformed to
avoid the whole solid, with both endpoints fixed. -/
private theorem detour {C B : Set E} {a x y : E} (hc : IsCompact C) (hv : Convex ℝ C)
    (ha : a ∈ interior C) (hb : IsCompact B) (hd : Disjoint C B)
    (hx : x ∉ C) (hy : y ∉ C) (hp : JoinedIn (insert a B)ᶜ x y) :
    JoinedIn (C ∪ B)ᶜ x y := by
  let K := insert x (insert y B)
  have hdK : Disjoint C K := by
    simpa [K, disjoint_insert_right, hx, hy] using hd
  obtain ⟨f, hf, hfixed, hfC, hfin⟩ :=
    exists_push hc hv ha ((hb.insert y).insert x) (insert_nonempty x _) hdK
  have hxy := hp.map_continuousOn (hf.mono (compl_subset_compl.mpr (singleton_subset_iff.mpr
    (mem_insert a B))))
  rw [hfixed (mem_insert x _), hfixed (mem_insert_of_mem x (mem_insert y B))] at hxy
  apply hxy.mono
  rintro _ ⟨z, hz, rfl⟩
  obtain ⟨hza, hzB⟩ : z ≠ a ∧ z ∉ B := by simpa using hz
  rintro (hzC | hz')
  · exact hfC z hza hzC
  · exact hzB (hfin z (mem_insert_of_mem x (mem_insert_of_mem y hz')) ▸ hz')

private theorem joinedIn_exterior {ι : Type*} (C : ι → Set E)
    (hpoints : ∀ P : Set E, P.Finite → IsPathConnected Pᶜ) (s : Finset ι)
    (hc : ∀ i ∈ s, IsCompact (C i)) (hv : ∀ i ∈ s, Convex ℝ (C i))
    (hi : ∀ i ∈ s, (interior (C i)).Nonempty) (hd : (s : Set ι).PairwiseDisjoint C)
    (P : Set E) (hP : P.Finite) (hD : Disjoint P (⋃ i ∈ s, C i))
    (x y : E) (hx : x ∈ (P ∪ ⋃ i ∈ s, C i)ᶜ) (hy : y ∈ (P ∪ ⋃ i ∈ s, C i)ᶜ) :
    JoinedIn (P ∪ ⋃ i ∈ s, C i)ᶜ x y := by
  classical
  induction s using Finset.induction_on generalizing P with
  | empty =>
    simpa using (hpoints P hP).joinedIn x (by simpa using hx) y (by simpa using hy)
  | @insert i s his ih =>
    let U := ⋃ j ∈ s, C j
    have hU : IsCompact U := s.isCompact_biUnion fun j hj ↦ hc j (Finset.mem_insert_of_mem hj)
    rw [Finset.coe_insert, Set.pairwiseDisjoint_insert_of_notMem (s := (s : Set ι)) his] at hd
    have hdU : Disjoint (C i) U :=
      Set.disjoint_iUnion_right.mpr fun j ↦ Set.disjoint_iUnion_right.mpr (hd.2 j)
    have hUnion : (⋃ j ∈ insert i s, C j) = C i ∪ U := by simp [U]
    rw [hUnion, disjoint_union_right] at hD
    rw [hUnion] at hx hy ⊢
    obtain ⟨a, ha⟩ := hi i (Finset.mem_insert_self i s)
    have haC := interior_subset ha
    have haU := Set.disjoint_left.mp hdU haC
    have hx' : x ∉ P ∧ x ∉ C i ∧ x ∉ U := by simpa using hx
    have hy' : y ∉ P ∧ y ∉ C i ∧ y ∉ U := by simpa using hy
    have hpa : JoinedIn ((insert a P) ∪ U)ᶜ x y := by
      apply ih (fun j hj ↦ hc j (Finset.mem_insert_of_mem hj))
        (fun j hj ↦ hv j (Finset.mem_insert_of_mem hj))
        (fun j hj ↦ hi j (Finset.mem_insert_of_mem hj)) hd.1 _ (hP.insert a)
      · exact disjoint_insert_left.mpr ⟨haU, hD.2⟩
      · have hxa : x ≠ a := fun he ↦ hx'.2.1 (he ▸ haC)
        change x ∈ (insert a P ∪ U)ᶜ
        simp [hxa, hx'.1, hx'.2.2]
      · have hya : y ≠ a := fun he ↦ hy'.2.1 (he ▸ haC)
        change y ∈ (insert a P ∪ U)ᶜ
        simp [hya, hy'.1, hy'.2.2]
    have hp := detour (hc i (Finset.mem_insert_self i s)) (hv i (Finset.mem_insert_self i s))
      ha (hP.isCompact.union hU) (disjoint_union_right.mpr ⟨hD.1.symm, hdU⟩) hx'.2.1 hy'.2.1
      (by simpa only [insert_union] using hpa)
    simpa only [union_left_comm] using hp

/-- The exterior of a finite disjoint family of compact convex solids is path
connected in every real normed space of dimension greater than one. -/
theorem isPathConnected_compl_biUnion {ι : Type*} (s : Finset ι) (C : ι → Set E)
    (hdim : 1 < Module.rank ℝ E) (hc : ∀ i ∈ s, IsCompact (C i))
    (hv : ∀ i ∈ s, Convex ℝ (C i)) (hi : ∀ i ∈ s, (interior (C i)).Nonempty)
    (hd : (s : Set ι).PairwiseDisjoint C) : IsPathConnected (⋃ i ∈ s, C i)ᶜ := by
  letI : Nontrivial E := (rank_pos_iff_nontrivial (R := ℝ)).1 (zero_lt_one.trans hdim)
  refine isPathConnected_iff.mpr ⟨nonempty_compl.mpr (s.isCompact_biUnion hc).ne_univ, ?_⟩
  intro x hx y hy
  simpa using joinedIn_exterior C
    (fun _ hP ↦ hP.countable.isPathConnected_compl_of_one_lt_rank hdim) s hc hv hi hd
    ∅ finite_empty disjoint_bot_left x y (by simpa using hx) (by simpa using hy)

/-- Planar specialization for the union of the closed solids in an array. -/
theorem planar_exterior_pathConnected {ι : Type*} (s : Finset ι)
    (C : ι → Set (EuclideanSpace ℝ (Fin 2))) (hc : ∀ i ∈ s, IsCompact (C i))
    (hv : ∀ i ∈ s, Convex ℝ (C i)) (hi : ∀ i ∈ s, (interior (C i)).Nonempty)
    (hd : (s : Set ι).PairwiseDisjoint C) : IsPathConnected (⋃ i ∈ s, C i)ᶜ :=
  isPathConnected_compl_biUnion s C
    (Module.one_lt_rank_of_one_lt_finrank (by rw [finrank_euclideanSpace_fin]; decide)) hc hv hi hd

end OneWaveExterior
