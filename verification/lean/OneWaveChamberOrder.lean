import WaveNestedPair

/-! # Chamber counts along nested open obstacles

A chamber of a smaller matching obstacle either persists outside the larger
obstacle or lies in the open gap. This gives a rank bound at every member
of a Boolean family, even when the exterior fields are chosen separately.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.Wave
open FiniteList ChamberCost

private theorem indicator_ne_zero {E : Type*} {K : Set E} {f : E → ℂ} {z : E} :
    Kᶜ.indicator f z ≠ 0 ↔ z ∉ K ∧ f z ≠ 0 := by
  by_cases h : z ∈ K <;> simp [h]

private theorem chamber_nonzero {E : Type*} [TopologicalSpace E]
    {f : E → ℂ} {B : Set E} (h : IsChamber f B) :
    B ⊆ {z | f z ≠ 0} := by
  obtain ⟨x, _, rfl⟩ := h
  exact connectedComponentIn_subset _ _

private theorem chambers_cut {E : Type*} [NormedAddCommGroup E] {J : Set E} {f g : E → ℂ}
    (cut : ∀ z, g z ≠ 0 ↔ f z ≠ 0 ∧ z ∉ closure J)
    (wall : ∀ z ∈ frontier J, f z = 0) :
    chambers g = {B ∈ chambers f | B ⊆ (closure J)ᶜ} := by
  have comp (x : E) (hx : g x ≠ 0) :
      connectedComponentIn {z | f z ≠ 0} x = connectedComponentIn {z | g z ≠ 0} x := by
    have fx := (cut x).mp hx
    have outside : connectedComponentIn {z | f z ≠ 0} x ⊆ (closure J)ᶜ := by
      apply no_cross isPreconnected_connectedComponentIn isClosed_closure.isOpen_compl
        ⟨x, mem_connectedComponentIn fx.1, fx.2⟩
      intro z hz h
      rw [frontier_compl] at hz
      exact (connectedComponentIn_subset {z | f z ≠ 0} x h) (wall z (frontier_closure_subset hz))
    apply Subset.antisymm _ (connectedComponentIn_mono x fun z hz => ((cut z).mp hz).1)
    apply isPreconnected_connectedComponentIn.subset_connectedComponentIn (mem_connectedComponentIn fx.1)
    exact fun z hz => (cut z).mpr ⟨connectedComponentIn_subset _ _ hz, outside hz⟩
  ext B
  constructor
  · rintro ⟨⟨x, hx, rfl⟩, hc⟩
    exact ⟨⟨⟨x, ((cut x).mp hx).1, comp x hx⟩, hc⟩,
      fun z hz => ((cut z).mp (connectedComponentIn_subset _ _ hz)).2⟩
  · rintro ⟨⟨⟨x, hx, rfl⟩, hc⟩, out⟩
    have gx := (cut x).mpr ⟨hx, out (mem_connectedComponentIn hx)⟩
    exact ⟨⟨x, gx, (comp x gx).symm⟩, hc⟩

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {p : Wave E} {D J : Set E} {u v : E → ℂ}

private theorem nested_agreement (hn : 2 ≤ Module.finrank ℝ E)
    (hD : OpenObstacle D) (hJ : OpenObstacle J) (sub : D ⊆ J)
    (hu : p.ClassicalField (closure D) u) (hv : p.ClassicalField (closure J) v) :
    EqOn u v (closure J)ᶜ ∧ ∀ z ∈ frontier J, u z = 0 := by
  rcases eq_or_ssubset_of_subset sub with rfl | strict
  · refine ⟨(hu.unique hn hJ.solid hv rfl rfl).1, fun z hz => hu.zero z ?_⟩
    rwa [frontier, closure_closure, hJ.regular, ← hJ.isOpen.frontier_eq]
  · obtain ⟨agree, wall, _⟩ := hu.nested hn hD hJ strict hv
    exact ⟨agree, wall⟩

/-- Exactly the smaller obstacle's chambers in the larger exterior survive. -/
theorem ClassicalField.boundedChambers_eq_exterior (hn : 2 ≤ Module.finrank ℝ E)
    (hD : OpenObstacle D) (hJ : OpenObstacle J) (sub : D ⊆ J)
    (hu : p.ClassicalField (closure D) u) (hv : p.ClassicalField (closure J) v) :
    boundedChambers (closure J) v =
      {B ∈ boundedChambers (closure D) u | B ⊆ (closure J)ᶜ} := by
  obtain ⟨agree, wall⟩ := nested_agreement hn hD hJ sub hu hv
  apply chambers_cut
  · intro z
    rw [indicator_ne_zero, indicator_ne_zero]
    constructor
    · rintro ⟨hz, hvz⟩
      exact ⟨⟨fun hd => hz (closure_mono sub hd), by rwa [agree hz]⟩, hz⟩
    · rintro ⟨⟨_, huz⟩, hz⟩
      exact ⟨hz, by rwa [← agree hz]⟩
  · intro z hz
    by_contra ne
    exact (indicator_ne_zero.mp ne).2 (wall z hz)

/-- Chambers lost on enlarging the obstacle are precisely the nonzero
components of the smaller fluid field contained in the open gap. -/
theorem ClassicalField.boundedChambers_diff (hn : 2 ≤ Module.finrank ℝ E)
    (hD : OpenObstacle D) (hJ : OpenObstacle J) (sub : D ⊆ J)
    (hu : p.ClassicalField (closure D) u) (hv : p.ClassicalField (closure J) v) :
    boundedChambers (closure D) u \ boundedChambers (closure J) v =
      {B | IsChamber ((closure D)ᶜ.indicator u) B ∧ B ⊆ J \ closure D} := by
  have wall := (nested_agreement hn hD hJ sub hu hv).2
  rw [hu.boundedChambers_eq_exterior hn hD hJ sub hv]
  ext B
  constructor
  · rintro ⟨hb, lost⟩
    have nz := chamber_nonzero hb.1
    obtain ⟨x, hx, hcl⟩ := Set.not_subset.mp (fun out => lost ⟨hb, out⟩)
    have avoids (z : E) (hz : z ∈ frontier J) (h : z ∈ B) : False :=
      (indicator_ne_zero.mp (nz h)).2 (wall z hz)
    have xin : x ∈ J := by
      by_contra h
      exact avoids x (hJ.isOpen.frontier_eq.symm ▸ ⟨not_not.mp hcl, h⟩) hx
    have pre : IsPreconnected B := by
      obtain ⟨y, _, rfl⟩ := hb.1
      exact isPreconnected_connectedComponentIn
    have inside := no_cross pre hJ.isOpen ⟨x, hx, xin⟩ avoids
    exact ⟨hb.1, fun z hz => ⟨inside hz, (indicator_ne_zero.mp (nz hz)).1⟩⟩
  · rintro ⟨hb, gap⟩
    have ins : B ⊆ J := fun _ h => (gap h).1
    refine ⟨⟨hb, hJ.solid.compact.of_isClosed_subset isClosed_closure (closure_mono ins)⟩, ?_⟩
    obtain ⟨x, hx⟩ := hb.nonempty
    exact fun h => h.2 hx (subset_closure (ins hx))

/-- Chamber sets reverse inclusion of matching obstacles. -/
theorem ClassicalField.boundedChambers_subset (hn : 2 ≤ Module.finrank ℝ E)
    (hD : OpenObstacle D) (hJ : OpenObstacle J) (sub : D ⊆ J)
    (hu : p.ClassicalField (closure D) u) (hv : p.ClassicalField (closure J) v) :
    boundedChambers (closure J) v ⊆ boundedChambers (closure D) u := by
  rw [hu.boundedChambers_eq_exterior hn hD hJ sub hv]
  exact fun _ h => h.1

/-- Every proper enlargement consumes a bounded chamber. -/
theorem ClassicalField.boundedChambers_ssubset (hn : 2 ≤ Module.finrank ℝ E)
    (hD : OpenObstacle D) (hJ : OpenObstacle J) (sub : D ⊂ J)
    (hu : p.ClassicalField (closure D) u) (hv : p.ClassicalField (closure J) v) :
    boundedChambers (closure J) v ⊂ boundedChambers (closure D) u := by
  refine ⟨hu.boundedChambers_subset hn hD hJ sub.1 hv, ?_⟩
  obtain ⟨_, _, B, hb, gap⟩ := hu.nested hn hD hJ sub hv
  have lost : B ∈ boundedChambers (closure D) u \ boundedChambers (closure J) v := by
    rw [hu.boundedChambers_diff hn hD hJ sub.1 hv]
    exact ⟨hb.1, gap⟩
  exact fun h => lost.2 (h hb)

/-- The chamber count of each classical field is finite. -/
theorem ClassicalField.boundedChambers_finite (hn : 2 ≤ Module.finrank ℝ E)
    (hD : OpenObstacle D) (hu : p.ClassicalField (closure D) u) :
    (boundedChambers (closure D) u).Finite := by
  have sol := (hu.extend hn hD.solid.compact).1
  have hne := hD.nonempty.mono subset_closure
  have valid : closure D ∈ p.candidates := ⟨hne, hD.solid, _, sol⟩
  obtain ⟨w, _, solve, list⟩ := p.finite_list hn
  have eq := sol.same_pattern_unique (solve _ valid) hn hne hD.solid
  change (chambers ((closure D)ᶜ.indicator u)).Finite
  rw [eq]
  exact (list.capacity _ valid).1

private theorem rank_drop {α : Type*} [Finite α] (cost : Set α → ℕ)
    (decreases : StrictAnti cost) {t s : Set α} (sub : t ⊆ s) :
    s.ncard - t.ncard + cost s ≤ cost t := by
  rcases eq_or_ssubset_of_subset sub with rfl | strict
  · simp
  · obtain ⟨i, hi, hit⟩ := Set.not_subset.mp strict.2
    have smaller : t ⊆ s \ {i} := by
      intro z hz
      exact ⟨sub hz, fun h => hit ((Set.mem_singleton_iff.mp h) ▸ hz)⟩
    have prev := rank_drop cost decreases smaller
    have step := decreases (show s \ {i} ⊂ s from
      ⟨diff_subset, fun h => (h hi).2 rfl⟩)
    have card := ncard_diff_singleton_add_one hi
    omega
termination_by s.ncard
decreasing_by exact ncard_diff_singleton_lt_of_mem hi

/-- Every interval of a Boolean family consumes at least its rank difference
in chambers, in addition to all chambers that survive at its upper end. -/
theorem boolean_chamber_rank {q : ℕ} (hn : 2 ≤ Module.finrank ℝ E)
    (U : Set (Fin q) ↪o Set E) (w : Set (Fin q) → E → ℂ)
    (obstacle : ∀ t, OpenObstacle (U t)) (field : ∀ t, p.ClassicalField (closure (U t)) (w t))
    {t s : Set (Fin q)} (sub : t ⊆ s) :
    s.ncard - t.ncard + (boundedChambers (closure (U s)) (w s)).ncard ≤
      (boundedChambers (closure (U t)) (w t)).ncard := by
  apply rank_drop (fun a => (boundedChambers (closure (U a)) (w a)).ncard) _ sub
  intro a b h
  exact ncard_lt_ncard ((field a).boundedChambers_ssubset hn (obstacle a) (obstacle b)
    (U.strictMono h) (field b)) ((field a).boundedChambers_finite hn (obstacle a))

/-- At least one bounded chamber remains for every site still available to fill. -/
theorem boolean_chamber_lower_bound {q : ℕ} (hn : 2 ≤ Module.finrank ℝ E)
    (U : Set (Fin q) ↪o Set E) (obstacle : ∀ t, OpenObstacle (U t))
    (field : ∀ t, p.ClassicalField (closure (U t)) u) (t : Set (Fin q)) :
    q - t.ncard ≤ (boundedChambers (closure (U t)) u).ncard := by
  have h := boolean_chamber_rank hn U (fun _ => u) obstacle field (subset_univ t)
  simp only [ncard_univ, Nat.card_fin] at h
  omega

end Schiffer.Wave
