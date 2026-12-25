import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Finset.Lattice.Fold

/-!
# A degree-sensitive edge bound

The graph is a finite family of unordered two-element sets. The maximum
degree is zero for the empty family. An avoiding cover for an edge meets
every other edge while omitting both endpoints of the distinguished edge.
-/

namespace Schiffer.DegreeGraph

variable {α : Type*} [DecidableEq α]

/-- All vertices incident to an edge. -/
def vertices (E : Finset (Finset α)) : Finset α := E.biUnion id

/-- The neighbors of a vertex in the edge family. -/
def neighbors (E : Finset (Finset α)) (x : α) : Finset α :=
  (vertices E).filter fun y => x ≠ y ∧ {x, y} ∈ E

/-- The largest degree, with value zero for an empty edge family. -/
def maxDegree (E : Finset (Finset α)) : ℕ :=
  (vertices E).sup fun x => (neighbors E x).card

/-- Every neighborhood is an independent set. -/
def TriangleFree (E : Finset (Finset α)) : Prop :=
  ∀ x, ∀ y ∈ neighbors E x, ∀ z ∈ neighbors E x, {y, z} ∉ E

/-- A vertex cover meets every edge. -/
def IsCover (F : Finset (Finset α)) (C : Finset α) : Prop :=
  ∀ e ∈ F, (C ∩ e).Nonempty

/-- An edge has an avoiding cover if the remaining edges can be hit
by vertices outside that edge. -/
def HasAvoidingCovers (E : Finset (Finset α)) (h : ℕ) : Prop :=
  ∀ e ∈ E, ∃ A : Finset α, A.card ≤ h ∧ Disjoint A e ∧
    ∀ f ∈ E, f ≠ e → (A ∩ f).Nonempty

theorem mem_neighbors {E : Finset (Finset α)} {x y : α} :
    y ∈ neighbors E x ↔ x ≠ y ∧ {x, y} ∈ E := by
  refine ⟨fun hy => (Finset.mem_filter.mp hy).2, fun ⟨hne, he⟩ =>
    Finset.mem_filter.mpr ⟨?_, hne, he⟩⟩
  exact Finset.mem_biUnion.mpr ⟨{x, y}, he, by simp⟩

theorem degree_le_maxDegree (E : Finset (Finset α)) (x : α) :
    (neighbors E x).card ≤ maxDegree E := by
  by_cases hx : x ∈ vertices E
  · exact Finset.le_sup (f := fun z => (neighbors E z).card) hx
  · have empty : neighbors E x = ∅ := by
      apply Finset.eq_empty_iff_forall_notMem.mpr
      intro y hy
      exact hx (Finset.mem_biUnion.mpr ⟨{x, y}, (mem_neighbors.mp hy).2, by simp⟩)
    simp [empty]

structure ResidualCover (E : Finset (Finset α)) (U : Finset α)
    (y : α) (T : ℕ) (C : Finset α) : Prop where
  budget : C.card + U.card ≤ T
  outside : ∀ z ∈ C, z ∉ U
  adjacent : neighbors E y ⊆ C
  covers : ∀ a b, {a, b} ∈ E → a ∉ U → b ∉ U → a ∈ C ∨ b ∈ C

/-- The cover at xy spends one vertex on each member of the neighborhood
of x after the two endpoints have been put back. -/
theorem residual_cover {E : Finset (Finset α)} {h : ℕ}
    (tri : TriangleFree E) (avoid : HasAvoidingCovers E h)
    {x y : α} (hy : y ∈ neighbors E x) :
    ∃ C, ResidualCover E (neighbors E x) y (h+2) C := by
  let U := neighbors E x
  let e : Finset α := {x, y}
  have he : e ∈ E := (mem_neighbors.mp hy).2
  obtain ⟨A, hA, hdis, hit⟩ := avoid e he
  let W := A ∪ e
  have at_endpoint : ∀ v ∈ e, neighbors E v ⊆ W := by
    intro v hv z hz
    have hf := (mem_neighbors.mp hz).2
    by_cases same : {v, z} = e
    · exact Finset.mem_union_right _ (same ▸ (show z ∈ ({v, z} : Finset α) by simp))
    obtain ⟨w, hw⟩ := hit _ hf same
    obtain ⟨hwA, hwf⟩ := Finset.mem_inter.mp hw
    rcases Finset.mem_insert.mp hwf with h | h
    · exact False.elim (Finset.disjoint_left.mp hdis hwA (h ▸ hv))
    · exact Finset.mem_union_left _ (Finset.mem_singleton.mp h ▸ hwA)
  have sub : U ⊆ W := at_endpoint x (by simp [e])
  have hW : W.card ≤ h+2 :=
    (Finset.card_union_le A e).trans (Nat.add_le_add hA Finset.card_le_two)
  refine ⟨W \ U, ⟨?_, fun _ hz => (Finset.mem_sdiff.mp hz).2, ?_, ?_⟩⟩
  · rwa [Finset.card_sdiff_add_card_eq_card sub]
  · intro z hz
    refine Finset.mem_sdiff.mpr ⟨at_endpoint y (by simp [e]) hz, ?_⟩
    exact fun hzu => tri x y hy z hzu (mem_neighbors.mp hz).2
  · intro a b hab ha hb
    have meets : (({a, b} : Finset α) ∩ W).Nonempty := by
      by_cases same : {a, b} = e
      · exact ⟨a, Finset.mem_inter.mpr ⟨by simp, Finset.mem_union_right _
          (same ▸ (show a ∈ ({a,b} : Finset α) by simp))⟩⟩
      obtain ⟨w, hw⟩ := hit _ hab same
      obtain ⟨hwA, hwab⟩ := Finset.mem_inter.mp hw
      exact ⟨w, Finset.mem_inter.mpr ⟨hwab, Finset.mem_union_left _ hwA⟩⟩
    obtain ⟨w, hw⟩ := meets
    obtain ⟨hpair, hwW⟩ := Finset.mem_inter.mp hw
    rcases Finset.mem_insert.mp hpair with hw | hw
    · exact Or.inl (Finset.mem_sdiff.mpr ⟨hw ▸ hwW, ha⟩)
    · exact Or.inr (Finset.mem_sdiff.mpr ⟨Finset.mem_singleton.mp hw ▸ hwW, hb⟩)

def stars (S : Finset α) (f : α → Finset α) : Finset (Finset α) :=
  S.biUnion fun x => (f x).image fun y => {x, y}

theorem mem_stars {S : Finset α} {f : α → Finset α} {x y : α}
    (hx : x ∈ S) (hy : y ∈ f x) : {x,y} ∈ stars S f :=
  Finset.mem_biUnion.mpr ⟨x, hx, Finset.mem_image.mpr ⟨y, hy, rfl⟩⟩

theorem card_stars_le {S : Finset α} {f : α → Finset α} {n : ℕ}
    (hf : ∀ x ∈ S, (f x).card ≤ n) : (stars S f).card ≤ S.card * n := by
  apply Finset.card_biUnion_le_card_mul
  intro x hx
  exact Finset.card_image_le.trans (hf x hx)

/-- Count edges at a maximum-degree vertex with a nonempty neighborhood. -/
private theorem count_at_vertex {E : Finset (Finset α)} {h : ℕ}
    (two : ∀ e ∈ E, e.card = 2) (tri : TriangleFree E)
    (avoid : HasAvoidingCovers E h) (x : α)
    (hmax : maxDegree E = (neighbors E x).card) (hne : (neighbors E x).Nonempty) :
    maxDegree E ≤ h+2 ∧ E.card ≤ (h+2) * (h+2-maxDegree E) := by
  let U := neighbors E x
  let D := U.card
  let T := h+2
  let q := T-D
  obtain ⟨y₀, hy₀⟩ := hne
  obtain ⟨C₀, c₀⟩ := residual_cover tri avoid hy₀
  have budget₀ : C₀.card+D ≤ T := c₀.budget
  have hD : D ≤ T := by omega
  have hC₀ : C₀.card ≤ q := by dsimp [q]; omega
  -- Every small residual cover contains each vertex of residual degree above q.
  let K := C₀.filter fun z => q < ((neighbors E z) \ U).card
  have heavy : ∀ {y C}, ResidualCover E U y T C → K ⊆ C := by
    intro y C c z hz
    obtain ⟨hz₀, hbig⟩ := Finset.mem_filter.mp hz
    have hzU : z ∉ U := c₀.outside z hz₀
    by_contra hzc
    have sub : (neighbors E z) \ U ⊆ C := by
      intro w hw
      obtain ⟨hzw, hwU⟩ := Finset.mem_sdiff.mp hw
      exact (c.covers z w (mem_neighbors.mp hzw).2 hzU hwU).resolve_left hzc
    have hcard := Finset.card_le_card sub
    have hbudget : C.card + D ≤ T := c.budget
    dsimp [q] at hbig
    omega
  have hK₀ : K ⊆ C₀ := heavy c₀
  have hK : K.card ≤ q := (Finset.card_le_card hK₀).trans hC₀
  -- First count all edges touching K, then those at U avoiding K.
  let A := stars K (neighbors E)
  let B := stars U (fun y => (neighbors E y) \ K)
  let F := stars (C₀ \ K) (fun z => (neighbors E z) \ U)
  have hA : A.card ≤ K.card*D := by
    apply card_stars_le
    intro z _
    exact (degree_le_maxDegree E z).trans hmax.le
  have hB : B.card ≤ D*(q-K.card) := by
    apply card_stars_le
    intro y hy
    obtain ⟨C, c⟩ := residual_cover tri avoid hy
    have sub : (neighbors E y) \ K ⊆ C \ K := by
      intro w hw
      obtain ⟨hn, ho⟩ := Finset.mem_sdiff.mp hw
      exact Finset.mem_sdiff.mpr ⟨c.adjacent hn, ho⟩
    have card := Finset.card_le_card sub
    rw [Finset.card_sdiff_of_subset (heavy c)] at card
    have hc : C.card + D ≤ T := c.budget
    dsimp [q]
    omega
  -- The remaining edges meet C₀ outside K, where residual degrees are small.
  have hF : F.card ≤ (q-K.card)*q := by
    have bound : F.card ≤ (C₀ \ K).card*q := by
      apply card_stars_le
      intro z hz
      obtain ⟨hc, hk⟩ := Finset.mem_sdiff.mp hz
      exact le_of_not_gt fun big => hk (Finset.mem_filter.mpr ⟨hc, big⟩)
    rw [Finset.card_sdiff_of_subset hK₀] at bound
    exact bound.trans (Nat.mul_le_mul_right q (Nat.sub_le_sub_right hC₀ _))
  have captured : E ⊆ (A ∪ B) ∪ F := by
    intro e he
    obtain ⟨a,b,hab,rfl⟩ := Finset.card_eq_two.mp (two e he)
    have hab' := mem_neighbors.mpr ⟨hab, he⟩
    have he' : {b,a} ∈ E := Finset.pair_comm a b ▸ he
    have hba := mem_neighbors.mpr ⟨hab.symm, he'⟩
    by_cases haK : a ∈ K
    · exact Finset.mem_union_left _ (Finset.mem_union_left _ (mem_stars haK hab'))
    by_cases hbK : b ∈ K
    · rw [Finset.pair_comm a b]
      exact Finset.mem_union_left _ (Finset.mem_union_left _ (mem_stars hbK hba))
    by_cases haU : a ∈ U
    · exact Finset.mem_union_left _ (Finset.mem_union_right _
        (mem_stars haU (Finset.mem_sdiff.mpr ⟨hab', hbK⟩)))
    by_cases hbU : b ∈ U
    · rw [Finset.pair_comm a b]
      exact Finset.mem_union_left _ (Finset.mem_union_right _
        (mem_stars hbU (Finset.mem_sdiff.mpr ⟨hba, haK⟩)))
    rcases c₀.covers a b he haU hbU with ha | hb
    · exact Finset.mem_union_right _ (mem_stars (Finset.mem_sdiff.mpr ⟨ha, haK⟩)
        (Finset.mem_sdiff.mpr ⟨hab', hbU⟩))
    · rw [Finset.pair_comm a b]
      exact Finset.mem_union_right _ (mem_stars (Finset.mem_sdiff.mpr ⟨hb, hbK⟩)
        (Finset.mem_sdiff.mpr ⟨hba, haU⟩))
  have count := Finset.card_le_card captured
  have sum₁ := Finset.card_union_le (A ∪ B) F
  have sum₂ := Finset.card_union_le A B
  have split : K.card + (q-K.card) = q := by omega
  have total : D + q = T := by dsimp [q]; omega
  rw [hmax]
  refine ⟨hD, ?_⟩
  change E.card ≤ T*q
  calc
    E.card ≤ K.card*D + D*(q-K.card) + (q-K.card)*q := by omega
    _ ≤ D*q + q*q := by
      rw [Nat.mul_comm K.card D, ← Nat.mul_add, split]
      exact Nat.add_le_add_left (Nat.mul_le_mul_right _ (Nat.sub_le _ _)) _
    _ = T*q := by rw [← Nat.add_mul, total]

/-- For a triangle-free graph with h-vertex avoiding covers, setting T = h+2
gives maximum degree D ≤ T and at most T(T−D) edges. -/
theorem edge_count_bound {E : Finset (Finset α)} {h : ℕ}
    (two : ∀ e ∈ E, e.card = 2) (tri : TriangleFree E)
    (avoid : HasAvoidingCovers E h) :
    maxDegree E ≤ h+2 ∧ E.card ≤ (h+2) * (h+2-maxDegree E) := by
  rcases E.eq_empty_or_nonempty with rfl | ⟨e, he⟩
  · simp [maxDegree, vertices]
  obtain ⟨a,b,hab,rfl⟩ := Finset.card_eq_two.mp (two e he)
  have ha : a ∈ vertices E := Finset.mem_biUnion.mpr ⟨{a,b}, he, by simp⟩
  obtain ⟨x, _, hx⟩ := Finset.exists_mem_eq_sup (vertices E) ⟨a,ha⟩
    (fun z => (neighbors E z).card)
  apply count_at_vertex two tri avoid x hx
  apply Finset.card_pos.mp
  have hneighbor : b ∈ neighbors E a := mem_neighbors.mpr ⟨hab, he⟩
  exact (Finset.card_pos.mpr ⟨b,hneighbor⟩).trans_le
    ((degree_le_maxDegree E a).trans hx.le)

end Schiffer.DegreeGraph
