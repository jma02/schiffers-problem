import FiniteDegreeGraph
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Zify

/-!
# The small residual graph around a maximum-degree vertex

When every vertex can be omitted by a small cover, a vertex of degree k
forces its entire neighborhood to be another such cover. Above k(k−1)
there are adjacent vertices of degree k. At k² there is a second such
edge disjoint from the first.
-/

namespace Schiffer.DegreeGraph

variable {α : Type*} [DecidableEq α] {F : Finset (Finset α)} {C : Finset α} {k : ℕ}

theorem cover_sum (two : ∀ e ∈ F, e.card = 2) (cover : IsCover F C) :
    F.card ≤ ∑ a ∈ C, (neighbors F a).card := by
  let star := fun a => (neighbors F a).image fun b => ({a,b} : Finset α)
  have hs : F ⊆ C.biUnion star := by
    intro e he
    obtain ⟨a,b,hab,rfl⟩ := Finset.card_eq_two.mp (two e he)
    obtain ⟨v,hv⟩ := cover _ he
    obtain ⟨hvC,hve⟩ := Finset.mem_inter.mp hv
    refine Finset.mem_biUnion.mpr ⟨v,hvC,Finset.mem_image.mpr ?_⟩
    rcases Finset.mem_insert.mp hve with h|h
    · subst v
      exact ⟨b,mem_neighbors.mpr ⟨hab,he⟩,rfl⟩
    · have h' := Finset.mem_singleton.mp h
      subst v
      exact ⟨a,mem_neighbors.mpr ⟨hab.symm,by rwa [Finset.pair_comm]⟩,Finset.pair_comm b a⟩
  exact (Finset.card_le_card hs).trans (Finset.card_biUnion_le.trans
    (Finset.sum_le_sum fun _ _ => Finset.card_image_le))

private theorem cover_has_full (two : ∀ e ∈ F, e.card = 2)
    (cap : ∀ z, (neighbors F z).card ≤ k) (small : C.card ≤ k)
    (cover : IsCover F C) (big : k*(k-1) < F.card) :
    ∃ a ∈ C, (neighbors F a).card = k := by
  by_contra no
  have upper (z : α) (hz : z ∈ C) : (neighbors F z).card ≤ k-1 := by
    have ne : (neighbors F z).card ≠ k := fun eq => no ⟨z,hz,eq⟩
    have := cap z
    omega
  apply (not_le.mpr big)
  calc
    F.card ≤ ∑ z ∈ C, (neighbors F z).card := cover_sum two cover
    _ ≤ ∑ _z ∈ C, (k-1) := Finset.sum_le_sum upper
    _ = C.card*(k-1) := Finset.sum_const_nat fun _ _ => rfl
    _ ≤ k*(k-1) := Nat.mul_le_mul_right _ small

private theorem cover_all_full (two : ∀ e ∈ F, e.card = 2)
    (cap : ∀ z, (neighbors F z).card ≤ k) (small : C.card ≤ k)
    (cover : IsCover F C) (eq : F.card = k^2) {a : α} (ha : a ∈ C) :
    (neighbors F a).card = k := by
  apply le_antisymm (cap a)
  by_contra! h
  have bad : F.card < k^2 := by
    calc
      F.card ≤ ∑ z ∈ C, (neighbors F z).card := cover_sum two cover
      _ < ∑ _z ∈ C, k := Finset.sum_lt_sum (fun z _ => cap z) ⟨a,ha,h⟩
      _ = C.card*k := Finset.sum_const_nat fun _ _ => rfl
      _ ≤ k^2 := by rw [sq]; exact Nat.mul_le_mul_right _ small
  omega

private theorem neighborhood_cover (skip : ∀ z, ∃ C, C.card ≤ k ∧ IsCover F C ∧ z ∉ C)
    {a : α} (ha : (neighbors F a).card = k) : IsCover F (neighbors F a) := by
  obtain ⟨C,hC,c,miss⟩ := skip a
  have sub : neighbors F a ⊆ C := by
    intro b hb
    obtain ⟨z,hz⟩ := c _ (mem_neighbors.mp hb).2
    obtain ⟨hzC,hze⟩ := Finset.mem_inter.mp hz
    rcases Finset.mem_insert.mp hze with h|h
    · exact False.elim (miss (h ▸ hzC))
    · exact Finset.mem_singleton.mp h ▸ hzC
  rwa [Finset.eq_of_subset_of_card_le sub (hC.trans ha.ge)]

theorem critical_edges (two : ∀ e ∈ F, e.card = 2) (tri : TriangleFree F)
    (hk : 2 ≤ k) (cap : ∀ z, (neighbors F z).card ≤ k)
    (cover : ∃ C, C.card ≤ k ∧ IsCover F C)
    (skip : ∀ z, ∃ C, C.card ≤ k ∧ IsCover F C ∧ z ∉ C)
    (big : k*(k-1) < F.card) :
    ∃ a b, {a,b} ∈ F ∧ a ≠ b ∧ (neighbors F a).card = k ∧ (neighbors F b).card = k ∧
      (F.card = k^2 → ∃ c d, {c,d} ∈ F ∧ c ≠ d ∧ Disjoint ({a,b} : Finset α) {c,d} ∧
        (neighbors F c).card = k ∧ (neighbors F d).card = k) := by
  obtain ⟨C,small,cov⟩ := cover
  obtain ⟨a,_,fa⟩ := cover_has_full two cap small cov big
  have ca := neighborhood_cover skip fa
  obtain ⟨b,ba,fb⟩ := cover_has_full two cap fa.le ca big
  obtain ⟨ab,e⟩ := mem_neighbors.mp ba
  refine ⟨a,b,e,ab,fa,fb,?_⟩
  intro eq
  obtain ⟨c,ca',cb⟩ := Finset.exists_mem_ne (by omega : 1 < (neighbors F a).card) b
  have fc := cover_all_full two cap fa.le ca eq ca'
  have cc := neighborhood_cover skip fc
  obtain ⟨d,dc,da⟩ := Finset.exists_mem_ne (by omega : 1 < (neighbors F c).card) a
  obtain ⟨cd,f⟩ := mem_neighbors.mp dc
  have ac := (mem_neighbors.mp ca').1
  have db : d ≠ b := by
    rintro rfl
    exact tri a c ca' d ba f
  refine ⟨c,d,f,cd,?_,fc,cover_all_full two cap fc.le cc eq dc⟩
  rw [Finset.disjoint_left]
  simp only [Finset.mem_insert,Finset.mem_singleton]
  rintro i (rfl|rfl) (rfl|rfl) <;> contradiction

theorem drop_arithmetic {T D k m : ℕ} (eq : T = D+k+1) (big : 8 ≤ T)
    (dense : T^2 < 4*m) (bound : m ≤ D*(k+1)+k^2)
    (tight : 2 ≤ k → m ≤ D*(k+1)+k*(k-1)) :
    4*(D+1) ≤ 3*T := by
  subst T
  by_contra! h
  by_cases hk : 2 ≤ k
  · specialize tight hk
    have hd : 3*k ≤ D := by omega
    zify [show 1 ≤ k by omega] at dense tight hd hk
    nlinarith only [dense,tight,hd,hk,
      mul_nonneg (show 0 ≤ (D:ℤ)-3*k by omega) (show 0 ≤ (D:ℤ)+k-2 by omega)]
  · have hgap : k+1+2*k ≤ D := by omega
    zify at dense bound hgap big
    nlinarith only [dense,bound,hgap,mul_nonneg
      (show 0 ≤ (D:ℤ)-3*k-1 by omega) (show 0 ≤ (D:ℤ)+k-1 by omega)]

/-- A missed edge in a disjoint family consumes its own place in the
difference between the row and its covering set. Sum over the rows. -/
theorem row_deficits {F : Finset (Finset α)} {U : Finset α} (B : α → Finset α) {k : ℕ}
    (covers : ∀ y ∈ U, ∃ C : Finset α, C.card ≤ k ∧ IsCover F C ∧ B y ⊆ C)
    (J : Finset (Finset α)) (hj : J ⊆ F)
    (hd : ∀ e ∈ J, ∀ f ∈ J, e ≠ f → Disjoint e f)
    (miss : ∀ e ∈ J, k-1 ≤ (U.filter (fun y => Disjoint e (B y))).card) :
    (∑ y ∈ U, (B y).card) + J.card*(k-1) ≤ U.card*k := by
  classical
  let loss (e : Finset α) (y : α) : ℕ := if Disjoint e (B y) then 1 else 0
  have per_row (y : α) (hy : y ∈ U) : (B y).card + (∑ e ∈ J, loss e y) ≤ k := by
    obtain ⟨C,small,cover,sub⟩ := covers y hy
    let P := J.filter (fun e => Disjoint e (B y))
    let pick (e : Finset α) : α := if h : e ∈ J then (cover e (hj h)).choose else y
    have hit {e} (he : e ∈ P) : pick e ∈ C ∩ e := by
      have h := (Finset.mem_filter.mp he).1
      simpa only [pick,dif_pos h] using (cover e (hj h)).choose_spec
    have cost : P.card ≤ (C \ B y).card := by
      apply Finset.card_le_card_of_injOn pick
      · intro e he
        obtain ⟨hc,hu⟩ := Finset.mem_inter.mp (hit he)
        exact Finset.mem_sdiff.mpr ⟨hc, Finset.disjoint_left.mp (Finset.mem_filter.mp he).2 hu⟩
      · intro e he f hf h
        by_contra ne
        have dis := hd e (Finset.mem_filter.mp he).1 f (Finset.mem_filter.mp hf).1 ne
        exact Finset.disjoint_left.mp dis (Finset.mem_inter.mp (hit he)).2
          (h.symm ▸ (Finset.mem_inter.mp (hit hf)).2)
    have count : (∑ e ∈ J, loss e y) = P.card := by
      unfold loss
      rw [← Finset.sum_filter]
      simp [P]
    rw [count]
    have := Finset.card_sdiff_add_card_eq_card sub
    omega
  have per_edge (e : Finset α) (he : e ∈ J) : k-1 ≤ ∑ y ∈ U, loss e y := by
    unfold loss
    rw [← Finset.sum_filter]
    simpa using miss e he
  have lower := Finset.sum_le_sum per_edge
  rw [Finset.sum_const_nat (m:=k-1) (fun _ _ => rfl), Finset.sum_comm] at lower
  have upper := Finset.sum_le_sum per_row
  rw [Finset.sum_add_distrib, Finset.sum_const_nat (m:=k) (fun _ _ => rfl)] at upper
  exact (Nat.add_le_add_left lower _).trans upper

end Schiffer.DegreeGraph
