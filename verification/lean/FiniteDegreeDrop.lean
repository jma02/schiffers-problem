import FiniteDegreeCover
import Mathlib.Tactic.Linarith

/-!
# A degree drop above the quadratic threshold

At a vertex of maximum degree, remove the vertex and its neighbors.
An avoiding cover at each incident edge then restricts to a small cover
of the remaining graph which contains the corresponding external neighbors.
-/

namespace Schiffer.DegreeGraph

variable {α : Type*} [DecidableEq α] {E F : Finset (Finset α)} {x : α}

private theorem flip {a b : α} (h : b ∈ neighbors E a) : a ∈ neighbors E b := by
  obtain ⟨hne, he⟩ := mem_neighbors.mp h
  exact mem_neighbors.mpr ⟨hne.symm, Finset.pair_comm a b ▸ he⟩

private def interior (E : Finset (Finset α)) (x : α) :=
  E.filter fun e => Disjoint e (insert x (neighbors E x))

private def row (E : Finset (Finset α)) (x y : α) := (neighbors E y).erase x

private theorem interior_tri (tri : TriangleFree E) : TriangleFree (interior E x) := by
  have sub : ∀ a, neighbors (interior E x) a ⊆ neighbors E a := by
    intro a b hb
    obtain ⟨hne, he⟩ := mem_neighbors.mp hb
    exact mem_neighbors.mpr ⟨hne, (Finset.mem_filter.mp he).1⟩
  intro a b hb c hc he
  exact tri a b (sub _ hb) c (sub _ hc) (Finset.mem_filter.mp he).1

private theorem cover_hits {C : Finset α} (c : IsCover F C) {a b : α}
    (he : {a,b} ∈ F) : a ∈ C ∨ b ∈ C := by
  obtain ⟨w, hw⟩ := c _ he
  obtain ⟨hc, hw⟩ := Finset.mem_inter.mp hw
  rcases Finset.mem_insert.mp hw with h | h
  · exact .inl (h ▸ hc)
  · exact .inr (Finset.mem_singleton.mp h ▸ hc)

private theorem row_cover {h : ℕ} (two : ∀ e ∈ E, e.card = 2)
    (tri : TriangleFree E) (avoid : HasAvoidingCovers E h)
    {y : α} (hy : y ∈ neighbors E x) :
    ∃ C, C.card + (neighbors E x).card + 1 ≤ h+2 ∧
      IsCover (interior E x) C ∧ row E x y ⊆ C := by
  obtain ⟨A, c⟩ := residual_cover tri avoid hy
  have hx : x ∈ A := c.adjacent (flip hy)
  refine ⟨A.erase x, ?_, ?_, ?_⟩
  · have hc := c.budget
    have eq := Finset.card_erase_add_one hx
    omega
  · intro e he
    obtain ⟨hE, hd⟩ := Finset.mem_filter.mp he
    obtain ⟨a,b,_,rfl⟩ := Finset.card_eq_two.mp (two _ hE)
    have out (z : α) (hz : z ∈ ({a,b} : Finset α)) : z ≠ x ∧ z ∉ neighbors E x := by
      simpa using Finset.disjoint_left.mp hd hz
    obtain ⟨ha, hau⟩ := out a (by simp)
    obtain ⟨hb, hbu⟩ := out b (by simp)
    rcases c.covers a b hE hau hbu with h | h
    · exact ⟨a, Finset.mem_inter.mpr ⟨Finset.mem_erase.mpr ⟨ha,h⟩,by simp⟩⟩
    · exact ⟨b, Finset.mem_inter.mpr ⟨Finset.mem_erase.mpr ⟨hb,h⟩,by simp⟩⟩
  · exact Finset.erase_subset_erase _ c.adjacent

/-- Every edge is at a neighbor of x or survives in the interior. -/
private theorem partition_edges (two : ∀ e ∈ E, e.card = 2) :
    E ⊆ stars (neighbors E x) (neighbors E) ∪ interior E x := by
  intro e he
  obtain ⟨a,b,hab,rfl⟩ := Finset.card_eq_two.mp (two _ he)
  have hn := mem_neighbors.mpr ⟨hab,he⟩
  by_cases ha : a ∈ neighbors E x
  · exact Finset.mem_union_left _ (mem_stars ha hn)
  by_cases hb : b ∈ neighbors E x
  · rw [Finset.pair_comm a b]
    exact Finset.mem_union_left _ (mem_stars hb (flip hn))
  have hax : a ≠ x := by rintro rfl; exact hb hn
  have hbx : b ≠ x := by rintro rfl; exact ha (flip hn)
  apply Finset.mem_union_right _ (Finset.mem_filter.mpr ⟨he, ?_⟩)
  apply Finset.disjoint_left.mpr
  intro w hw
  rcases Finset.mem_insert.mp hw with hw | hw
  · simpa [hw] using And.intro hax ha
  · simpa [Finset.mem_singleton.mp hw] using And.intro hbx hb

private theorem card_stars_sum (S : Finset α) (f : α → Finset α) :
    (stars S f).card ≤ ∑ y ∈ S, (f y).card :=
  Finset.card_biUnion_le.trans (Finset.sum_le_sum fun _ _ => Finset.card_image_le)

private theorem total_rows (two : ∀ e ∈ E, e.card = 2) :
    E.card ≤ (neighbors E x).card + (∑ y ∈ neighbors E x, (row E x y).card) +
      (interior E x).card := by
  have h := Finset.card_le_card (partition_edges (x:=x) two)
  have h' := Finset.card_union_le (stars (neighbors E x) (neighbors E)) (interior E x)
  have hs := card_stars_sum (neighbors E x) (neighbors E)
  have eq : (∑ y ∈ neighbors E x, (neighbors E y).card) =
      (∑ y ∈ neighbors E x, (row E x y).card) + (neighbors E x).card := by
    calc
      _ = ∑ y ∈ neighbors E x, ((row E x y).card+1) :=
        Finset.sum_congr rfl fun y hy => (Finset.card_erase_add_one (flip hy)).symm
      _ = _ := by simp [Finset.sum_add_distrib]
  omega

private theorem interior_degree {C K : Finset α} {k : ℕ}
    (c : IsCover F C) (size : C.card ≤ k) (sub : K ⊆ C) {z : α} (hz : z ∉ C) :
    ((neighbors F z) \ K).card ≤ k-K.card := by
  have inc : neighbors F z \ K ⊆ C \ K := by
    intro w hw
    obtain ⟨hn, hk⟩ := Finset.mem_sdiff.mp hw
    exact Finset.mem_sdiff.mpr ⟨(cover_hits c (mem_neighbors.mp hn).2).resolve_left hz,hk⟩
  have bound := Finset.card_le_card inc
  rw [Finset.card_sdiff_of_subset sub] at bound
  omega

private theorem core_count {k D : ℕ} (two : ∀ e ∈ E, e.card = 2)
    (deg : maxDegree E = D) (ucard : (neighbors E x).card = D)
    (C₀ K : Finset α) (s₀ : C₀.card ≤ k) (c₀ : IsCover (interior E x) C₀)
    (core : ∀ C : Finset α, C.card ≤ k → IsCover (interior E x) C → K ⊆ C)
    (skip : ∀ z ∉ K, ∃ C : Finset α, C.card ≤ k ∧ IsCover (interior E x) C ∧ z ∉ C)
    (cov : ∀ y ∈ neighbors E x, ∃ C : Finset α, C.card ≤ k ∧
      IsCover (interior E x) C ∧ row E x y ⊆ C) :
    E.card ≤ D*(k+1) + (k-K.card)^2 := by
  let U := neighbors E x
  let F := interior E x
  let A := stars K (neighbors E)
  let B := stars U (fun y => neighbors E y \ K)
  let G := stars (C₀ \ K) (fun z => neighbors F z \ K)
  have core₀ := core _ s₀ c₀
  have hK : K.card ≤ k := (Finset.card_le_card core₀).trans s₀
  have hA : A.card ≤ K.card*D := card_stars_le fun z _ => (degree_le_maxDegree E z).trans deg.le
  have hB : B.card ≤ D*(k-K.card+1) := by
    rw [← ucard]
    apply card_stars_le
    intro y hy
    obtain ⟨C,sz,c,hs⟩ := cov _ hy
    have sub : (neighbors E y \ K) ⊆ insert x (C \ K) := by
      intro z hz
      obtain ⟨hn,hk⟩ := Finset.mem_sdiff.mp hz
      by_cases same : z = x
      · simp [same]
      exact Finset.mem_insert_of_mem (Finset.mem_sdiff.mpr ⟨hs (Finset.mem_erase.mpr ⟨same,hn⟩),hk⟩)
    have cb := (Finset.card_le_card sub).trans (Finset.card_insert_le ..)
    rw [Finset.card_sdiff_of_subset (core _ sz c)] at cb
    omega
  have hG : G.card ≤ (k-K.card)^2 := by
    have bound : G.card ≤ (C₀ \ K).card * (k-K.card) := by
      apply card_stars_le
      intro z hz
      obtain ⟨C,sz,c,ha⟩ := skip z (Finset.mem_sdiff.mp hz).2
      exact interior_degree c sz (core _ sz c) ha
    rw [Finset.card_sdiff_of_subset core₀] at bound
    exact bound.trans (by rw [pow_two]; exact Nat.mul_le_mul_right _ (Nat.sub_le_sub_right s₀ _))
  have captured : E ⊆ (A ∪ B) ∪ G := by
    intro e he
    obtain ⟨a,b,hab,rfl⟩ := Finset.card_eq_two.mp (two _ he)
    have hn := mem_neighbors.mpr ⟨hab,he⟩
    have swap := flip hn
    by_cases ha : a ∈ K
    · exact Finset.mem_union_left _ (Finset.mem_union_left _ (mem_stars ha hn))
    by_cases hb : b ∈ K
    · rw [Finset.pair_comm a b]
      exact Finset.mem_union_left _ (Finset.mem_union_left _ (mem_stars hb swap))
    rcases Finset.mem_union.mp (partition_edges (x:=x) two he) with outer | inner
    · obtain ⟨y,hy,hp⟩ := Finset.mem_biUnion.mp outer
      obtain ⟨z,hz,eq⟩ := Finset.mem_image.mp hp
      have nz : z ∉ K := by
        have hzab : z ∈ ({a,b} : Finset α) := eq ▸ (show z ∈ ({y,z} : Finset α) by simp)
        rcases Finset.mem_insert.mp hzab with s | s
        · exact s ▸ ha
        · exact Finset.mem_singleton.mp s ▸ hb
      rw [← eq]
      exact Finset.mem_union_left _ (Finset.mem_union_right _
        (mem_stars hy (Finset.mem_sdiff.mpr ⟨hz,nz⟩)))
    · have hf := mem_neighbors.mpr ⟨hab,inner⟩
      rcases cover_hits c₀ inner with h | h
      · exact Finset.mem_union_right _ (mem_stars (Finset.mem_sdiff.mpr ⟨h,ha⟩)
          (Finset.mem_sdiff.mpr ⟨hf,hb⟩))
      · rw [Finset.pair_comm a b]
        exact Finset.mem_union_right _ (mem_stars (Finset.mem_sdiff.mpr ⟨h,hb⟩)
          (Finset.mem_sdiff.mpr ⟨flip hf,ha⟩))
  have m := Finset.card_le_card captured
  have s₁ := Finset.card_union_le (A ∪ B) G
  have s₂ := Finset.card_union_le A B
  have split : K.card + (k-K.card+1) = k+1 := by omega
  calc
    E.card ≤ K.card*D + D*(k-K.card+1) + (k-K.card)^2 := by omega
    _ = _ := by rw [Nat.mul_comm K.card D, ← Nat.mul_add, split]

/-- The two interior neighborhoods and the visible vertices of U all count
against the sum of the degrees of the critical endpoints. -/
private theorem missed_rows {h k : ℕ} (tri : TriangleFree E) (avoid : HasAvoidingCovers E h)
    (budget : h+2 = (neighbors E x).card+k+1)
    {a b : α} (he : {a,b} ∈ interior E x) (hne : a ≠ b)
    (fa : (neighbors (interior E x) a).card = k)
    (fb : (neighbors (interior E x) b).card = k) :
    k-1 ≤ ((neighbors E x).filter (fun y => Disjoint ({a,b} : Finset α) (row E x y))).card := by
  let F := interior E x
  let U := neighbors E x
  let p := fun y => Disjoint ({a,b} : Finset α) (row E x y)
  let S := U.filter (fun y => ¬p y)
  have here := (Finset.mem_filter.mp he).1
  obtain ⟨C,c⟩ := residual_cover tri avoid (mem_neighbors.mpr ⟨hne,here⟩)
  have cap := (Finset.card_le_card c.adjacent)
  have budget' := c.budget
  have liftN {v w : α} (hw : w ∈ neighbors F v) : w ∈ neighbors E v ∧ w ∉ U := by
    obtain ⟨ne, edge⟩ := mem_neighbors.mp hw
    obtain ⟨edge', dis⟩ := Finset.mem_filter.mp edge
    exact ⟨mem_neighbors.mpr ⟨ne,edge'⟩, fun hU => Finset.disjoint_left.mp dis
      (show w ∈ ({v,w} : Finset α) by simp) (Finset.mem_insert_of_mem hU)⟩
  have indep : Disjoint (neighbors F a) (neighbors F b) := by
    apply Finset.disjoint_left.mpr
    intro w ha hb
    exact interior_tri tri w a (flip ha) b (flip hb) he
  have diff : Disjoint S (neighbors F a ∪ neighbors F b) := by
    apply Finset.disjoint_left.mpr
    intro w hw hw'
    have hU := (Finset.mem_filter.mp hw).1
    rcases Finset.mem_union.mp hw' with h | h <;> exact (liftN h).2 hU
  have inc : S ∪ (neighbors F a ∪ neighbors F b) ⊆ neighbors E a ∪ neighbors E b := by
    intro w hw
    rcases Finset.mem_union.mp hw with h | h
    · obtain ⟨z,hz,hr⟩ := Finset.not_disjoint_iff.mp (Finset.mem_filter.mp h).2
      have adj := flip (Finset.mem_erase.mp hr).2
      rcases Finset.mem_insert.mp hz with h | h
      · exact Finset.mem_union_left _ (h ▸ adj)
      · exact Finset.mem_union_right _ (Finset.mem_singleton.mp h ▸ adj)
    · rcases Finset.mem_union.mp h with h | h
      · exact Finset.mem_union_left _ (liftN h).1
      · exact Finset.mem_union_right _ (liftN h).1
  have count := (Finset.card_le_card inc).trans (Finset.card_union_le ..)
  rw [Finset.card_union_of_disjoint diff, Finset.card_union_of_disjoint indep] at count
  have eq := Finset.filter_card_add_filter_neg_card_eq_card (s := U) p
  change (U.filter p).card + S.card = U.card at eq
  change k-1 ≤ (U.filter p).card
  change h+2 = U.card+k+1 at budget
  change (neighbors F a).card = k at fa
  change (neighbors F b).card = k at fb
  omega

private theorem empty_core_count {k h : ℕ} (hk : 2 ≤ k)
    (two : ∀ e ∈ E, e.card = 2) (tri : TriangleFree E) (avoid : HasAvoidingCovers E h)
    (budget : h+2 = (neighbors E x).card+k+1)
    (cov : ∀ y ∈ neighbors E x, ∃ C : Finset α, C.card ≤ k ∧
      IsCover (interior E x) C ∧ row E x y ⊆ C)
    (someCover : ∃ C : Finset α, C.card ≤ k ∧ IsCover (interior E x) C)
    (skip : ∀ z, ∃ C : Finset α, C.card ≤ k ∧ IsCover (interior E x) C ∧ z ∉ C) :
    E.card ≤ (neighbors E x).card*(k+1)+k*(k-1) := by
  let F := interior E x
  let U := neighbors E x
  let B := row E x
  have twoF : ∀ e ∈ F, e.card = 2 := fun e he => two e (Finset.mem_filter.mp he).1
  have cap (z : α) : (neighbors F z).card ≤ k := by
    obtain ⟨C,sz,c,h⟩ := skip z
    simpa using interior_degree (K:=∅) c sz (Finset.empty_subset C) h
  obtain ⟨C₀,sz₀,c₀⟩ := someCover
  have square : F.card ≤ k^2 := by
    calc
      F.card ≤ ∑ z ∈ C₀, (neighbors F z).card := cover_sum twoF c₀
      _ ≤ ∑ _z ∈ C₀, k := Finset.sum_le_sum fun z _ => cap z
      _ = C₀.card*k := Finset.sum_const_nat fun _ _ => rfl
      _ ≤ k^2 := by rw [pow_two]; exact Nat.mul_le_mul_right k sz₀
  have count : E.card ≤ U.card+(∑ y ∈ U, (B y).card)+F.card := total_rows two
  have bound : (∑ y ∈ U, (B y).card) ≤ U.card*k := by
    have each (y) (hy : y ∈ U) : (B y).card ≤ k := by
      obtain ⟨C,s,_,sub⟩ := cov y hy
      exact (Finset.card_le_card sub).trans s
    exact (Finset.sum_le_sum each).trans_eq (Finset.sum_const_nat fun _ _ => rfl)
  change E.card ≤ U.card*(k+1)+k*(k-1)
  rw [Nat.mul_add, Nat.mul_one]
  by_cases small : F.card ≤ k*(k-1)
  · omega
  obtain ⟨a,b,he,ne,fa,fb,second⟩ := critical_edges twoF (interior_tri tri) hk cap
    ⟨C₀,sz₀,c₀⟩ skip (by omega)
  have misses := missed_rows tri avoid budget he ne fa fb
  let e : Finset α := {a,b}
  have diff : k^2 = k*(k-1)+k := by
    calc
      k^2 = k*((k-1)+1) := by rw [pow_two, show k-1+1=k by omega]
      _ = _ := by simp [Nat.mul_add]
  by_cases full : F.card = k^2
  · obtain ⟨c,d,hf,ne',dis,fc,fd⟩ := second full
    let f : Finset α := {c,d}
    have miss' := missed_rows tri avoid budget hf ne' fc fd
    have distinct : e ≠ f := by
      intro eq
      exact Finset.disjoint_left.mp dis (show a ∈ e by simp [e])
        (show a ∈ f from eq ▸ (show a ∈ e by simp [e]))
    have lower := row_deficits B cov ({e,f} : Finset (Finset α))
      (by simpa [Finset.insert_subset_iff] using And.intro he hf)
      (by
        intro u hu v hv huv
        simp only [Finset.mem_insert, Finset.mem_singleton] at hu hv
        rcases hu with rfl | rfl <;> rcases hv with rfl | rfl
        · contradiction
        · exact dis
        · exact dis.symm
        · contradiction)
      (by
        intro u hu
        rcases Finset.mem_insert.mp hu with eq | h
        · exact eq ▸ misses
        · exact Finset.mem_singleton.mp h ▸ miss')
    change (∑ y ∈ U, (B y).card) + ({e,f} : Finset _).card*(k-1) ≤ U.card*k at lower
    rw [Finset.card_pair distinct] at lower
    omega
  · have lower := row_deficits B cov ({e} : Finset (Finset α))
      (by simpa using he) (by simp)
      (fun u hu => Finset.mem_singleton.mp hu ▸ misses)
    change (∑ y ∈ U, (B y).card) + ({e} : Finset _).card*(k-1) ≤ U.card*k at lower
    rw [Finset.card_singleton, one_mul] at lower
    omega

/-- Above the quadratic bound, the maximum degree of the candidate graph
must drop below three quarters of its avoiding-cover budget. -/
theorem dense_degree_drop {h : ℕ} (two : ∀ e ∈ E, e.card = 2)
    (tri : TriangleFree E) (avoid : HasAvoidingCovers E h)
    (large : 8 ≤ h+2) (dense : (h+2)^2 < 4*E.card) :
    4*(maxDegree E+1) ≤ 3*(h+2) := by
  classical
  obtain ⟨e,he⟩ : E.Nonempty := Finset.card_pos.mp (by omega)
  obtain ⟨a,b,ab,rfl⟩ := Finset.card_eq_two.mp (two _ he)
  have ha : a ∈ vertices E := Finset.mem_biUnion.mpr ⟨{a,b},he,by simp⟩
  obtain ⟨x,_,hmax⟩ := Finset.exists_mem_eq_sup (vertices E) ⟨a,ha⟩
    (fun z => (neighbors E z).card)
  let U := neighbors E x
  let F := interior E x
  let D := U.card
  let k := h+2-D-1
  change maxDegree E = D at hmax
  have pos := Finset.card_pos.mpr ⟨b, mem_neighbors.mpr ⟨ab,he⟩⟩
  have hDpos : 0 < D := pos.trans_le ((degree_le_maxDegree E a).trans hmax.le)
  obtain ⟨y₀,hy₀⟩ : U.Nonempty := Finset.card_pos.mp hDpos
  have rows (y : α) (hy : y ∈ U) : ∃ C : Finset α, C.card ≤ k ∧
      IsCover F C ∧ row E x y ⊆ C := by
    obtain ⟨C,size,c,sub⟩ := row_cover two tri avoid hy
    change C.card+D+1 ≤ h+2 at size
    exact ⟨C,by dsimp [k]; omega,c,sub⟩
  obtain ⟨C₀,sz₀,c₀,_⟩ := rows y₀ hy₀
  obtain ⟨C',size',_,_⟩ := row_cover two tri avoid hy₀
  change C'.card+D+1 ≤ h+2 at size'
  have budget : h+2 = D+k+1 := by dsimp [k]; omega
  let K := C₀.filter (fun z => ∀ C : Finset α, C.card ≤ k → IsCover F C → z ∈ C)
  have core (C : Finset α) (sz : C.card ≤ k) (c : IsCover F C) : K ⊆ C :=
    fun _ hz => (Finset.mem_filter.mp hz).2 C sz c
  have skip (z : α) (hz : z ∉ K) : ∃ C : Finset α, C.card ≤ k ∧ IsCover F C ∧ z ∉ C := by
    by_contra no
    have must (C : Finset α) (sz : C.card ≤ k) (c : IsCover F C) : z ∈ C :=
      by_contra fun miss => no ⟨C,sz,c,miss⟩
    exact hz (Finset.mem_filter.mpr ⟨must C₀ sz₀ c₀,must⟩)
  have bound := core_count two hmax (show (neighbors E x).card = D from rfl)
    C₀ K sz₀ c₀ core skip rows
  rw [hmax]
  apply drop_arithmetic budget large dense (bound.trans (Nat.add_le_add_left
    (Nat.pow_le_pow_left (Nat.sub_le _ _) 2) _))
  intro hk
  rcases K.eq_empty_or_nonempty with hK | hK
  · exact empty_core_count hk two tri avoid budget rows ⟨C₀,sz₀,c₀⟩
      (fun z => skip z (by simp [hK]))
  · have p := Finset.card_pos.mpr hK
    have dec : k-K.card ≤ k-1 := by omega
    have cheap : (k-K.card)^2 ≤ k*(k-1) := by
      rw [pow_two]
      exact Nat.mul_le_mul (Nat.sub_le ..) dec
    exact bound.trans (Nat.add_le_add_left cheap _)

end Schiffer.DegreeGraph
