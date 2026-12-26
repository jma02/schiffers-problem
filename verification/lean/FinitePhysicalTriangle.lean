import FiniteComponentOpen
import FiniteDegreeGraph

/-!
# Triangle exclusion for whole material components

If all three pair unions match, the two pairs containing any exposed
piece already have the full joint material union. Their common exterior
therefore supplies an exterior collar around that piece. The third pair
can replace the exposed piece by an empty filling in both owners.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

variable {X : Type*} [TopologicalSpace X]

/-- The endpoints are the two distinct whole components of a matching pair. -/
structure MaterialPair (F : Set (Set X)) (P Q : Set X) : Prop where
  distinct : P ≠ Q
  valid : P ∪ Q ∈ F
  leftPiece : P ∈ materialPieces (P ∪ Q)
  rightPiece : Q ∈ materialPieces (P ∪ Q)

namespace MaterialPair
variable {F : Set (Set X)} {P Q : Set X}

theorem mono {G : Set (Set X)} (e : MaterialPair F P Q) (sub : F ⊆ G) : MaterialPair G P Q :=
  ⟨e.distinct,sub e.valid,e.leftPiece,e.rightPiece⟩

theorem symm (e : MaterialPair F P Q) : MaterialPair F Q P := by
  exact ⟨e.distinct.symm, union_comm P Q ▸ e.valid,
    union_comm P Q ▸ e.rightPiece, union_comm P Q ▸ e.leftPiece⟩

theorem component_at (e : MaterialPair F P Q) {x : X} (hx : x ∈ P) :
    connectedComponentIn (P ∪ Q) x = P := by
  obtain ⟨y,_,hy⟩ := e.leftPiece
  exact (connectedComponentIn_eq (hy.symm ▸ hx)).symm.trans hy

theorem disjoint (e : MaterialPair F P Q) : Disjoint P Q := by
  refine Set.disjoint_left.mpr fun x hx hy => e.distinct ?_
  have right := e.symm.component_at hy
  rw [union_comm Q P] at right
  exact (e.component_at hx).symm.trans right

end MaterialPair

variable {Y : Type*} [NormedAddCommGroup Y] [NormedSpace ℝ Y]
  {r : Data Y} {A B C : Set Y}

/-- On the connected exterior of their union, the two fields agree. When the
individual obstacles are disjoint, their fluid fields thus paste across every
point of space, giving a match on empty material. -/
theorem Data.empty_of_disjoint_matches (ha : A ∈ r.fiber) (hb : B ∈ r.fiber)
    (dis : Disjoint A B) (conn : IsPreconnected (A ∪ B)ᶜ) : ∅ ∈ r.fiber := by
  let a := Data.field_spec ha
  let b := Data.field_spec hb
  have outside : r.anchor ∈ (A ∪ B)ᶜ := fun h => h.elim a.outside b.outside
  have agree := a.agree b conn outside (compl_subset_compl.mpr subset_union_left)
    (compl_subset_compl.mpr subset_union_right)
  refine ⟨A.piecewise (r.field B) (r.field A), Data.match_of_local (empty_subset _)
    (by simpa using (isPreconnected_univ : IsPreconnected (univ : Set Y))) ?_⟩
  intro x
  by_cases hx : x ∈ A
  · refine ⟨B,_,b,?_⟩
    filter_upwards [b.closed.isOpen_compl.mem_nhds (Set.disjoint_left.mp dis hx)] with y hy
    have hyB : y ∉ B := hy
    refine ⟨by simp [hyB],?_⟩
    by_cases hyA : y ∈ A
    · simp [hyA]
    · simpa [hyA] using agree (subset_closure
        (show y ∈ (A ∪ B)ᶜ from fun h => h.elim hyA hyB))
  · refine ⟨A,_,a,?_⟩
    filter_upwards [a.closed.isOpen_compl.mem_nhds hx] with y hy
    have hn : y ∉ A := hy
    simp [hn]

/-- A pair and both singleton fillings cannot all match the same physical data. -/
theorem no_singleton_triangle (nonempty : ∀ D ∈ r.fiber, D.Nonempty)
    (pair : MaterialPair r.fiber A B) (ha : A ∈ r.fiber) (hb : B ∈ r.fiber) : False :=
  Set.not_nonempty_empty (nonempty ∅ (Data.empty_of_disjoint_matches ha hb pair.disjoint
    (Data.field_spec pair.valid).exterior))

omit [NormedSpace ℝ Y] in
private theorem sea_two (a : Y) (D J : Set Y) :
    sea a {D,J} = connectedComponentIn (D ∪ J)ᶜ a := by
  unfold sea
  congr 1
  ext x
  simp [fluid]

/-- If the exposed piece is A, erase A in the match A ∪ B using B ∪ C
as the donor. Both owner pairs have the same joint exterior as the pair
consisting of that match and its donor. -/
private theorem erase_exposed (hr : Regular r)
    (ab : MaterialPair r.fiber A B) (ac : MaterialPair r.fiber A C)
    (bc : MaterialPair r.fiber B C) {x : Y} (hx : x ∈ A)
    (reach : x ∈ closure (connectedComponentIn (A ∪ B ∪ C)ᶜ r.anchor)) :
    B ∈ r.fiber := by
  let S : Finset (Set Y) := {A ∪ B,A ∪ C}
  have unionOwners : (A ∪ B) ∪ (A ∪ C) = A ∪ B ∪ C := by
    ext y
    simp only [mem_union]
    tauto
  have unionDonor : (A ∪ B) ∪ (B ∪ C) = A ∪ B ∪ C := by
    ext y
    simp only [mem_union]
    tauto
  have common : sea r.anchor S = connectedComponentIn (A ∪ B ∪ C)ᶜ r.anchor := by
    rw [show S = _ from rfl,sea_two,unionOwners]
  have there : x ∈ closure (sea r.anchor S) := common.symm ▸ reach
  have left : A ∪ B ∈ S := by simp [S]
  have shape : ∀ D ∈ S, Shape D := by
    intro D hd
    rcases Finset.mem_insert.mp hd with rfl | h
    · exact hr.shape _ ab.valid
    · exact Finset.mem_singleton.mp h ▸ hr.shape _ ac.valid
  have allOwners : ∀ D ∈ S, connectedComponentIn D x = A := by
    intro D hd
    rcases Finset.mem_insert.mp hd with rfl | h
    · exact ab.component_at hx
    · exact Finset.mem_singleton.mp h ▸ ac.component_at hx
  have wall := wall_of_owner left (shape _ left).closed there (Or.inl hx)
  have collar := outside_collar shape left wall there allOwners
  have same : sea r.anchor S = sea r.anchor {A ∪ B,B ∪ C} := by
    rw [common,sea_two,unionDonor]
  rw [same] at collar
  have filled := Data.replacement ab.valid bc.valid (shape _ left) (Or.inl hx)
    (ab.component_at hx) collar
  have erased : replace A (B ∪ C) (A ∪ B) = B := by
    ext y
    have d₁ : y ∈ A → y ∉ B := fun ha => Set.disjoint_left.mp ab.disjoint ha
    have d₂ : y ∈ A → y ∉ C := fun ha => Set.disjoint_left.mp ac.disjoint ha
    simp only [replace,mem_union,mem_diff,mem_inter_iff]
    tauto
  rwa [erased] at filled

private theorem exposed_triangle (hr : Regular r) (nonempty : ∀ D ∈ r.fiber, D.Nonempty)
    (ab : MaterialPair r.fiber A B) (ac : MaterialPair r.fiber A C)
    (bc : MaterialPair r.fiber B C) {x : Y} (hx : x ∈ A)
    (reach : x ∈ closure (connectedComponentIn (A ∪ B ∪ C)ᶜ r.anchor)) : False := by
  have hB := erase_exposed hr ab ac bc hx reach
  have reorder : A ∪ C ∪ B = A ∪ B ∪ C := by ac_rfl
  have hC := erase_exposed hr ac ab bc.symm hx (reorder.symm ▸ reach)
  exact no_singleton_triangle nonempty bc hB hC

/-- Three material vertices cannot give three matching pair unions. -/
theorem no_material_triangle (hr : Regular r) (nonempty : ∀ D ∈ r.fiber, D.Nonempty)
    (ab : MaterialPair r.fiber A B) (ac : MaterialPair r.fiber A C)
    (bc : MaterialPair r.fiber B C) : False := by
  let S : Finset (Set Y) := {A ∪ B,A ∪ C}
  have valid : ∀ D ∈ S, D ∈ r.fiber := by
    intro D hd
    rcases Finset.mem_insert.mp hd with rfl | h
    · exact ab.valid
    · exact Finset.mem_singleton.mp h ▸ ac.valid
  have left : A ∪ B ∈ S := by simp [S]
  have near := Data.far_sea valid r.remote
  obtain ⟨z,hz⟩ := nonempty _ ab.valid
  have proper : sea r.anchor S ≠ univ := fun eq =>
    sea_sub (show z ∈ sea r.anchor S by rw [eq]; trivial) _ left hz
  obtain ⟨x,front⟩ := nonempty_frontier_iff.mpr ⟨⟨r.anchor,near⟩,proper⟩
  obtain ⟨D,hd,hx⟩ := occupied_frontier (Data.closed_family valid) front
  have which : x ∈ (A ∪ B) ∪ C := by
    rcases Finset.mem_insert.mp hd with rfl | h
    · exact Or.inl hx
    · rcases (Finset.mem_singleton.mp h ▸ hx : x ∈ A ∪ C) with hA | hC
      · exact Or.inl (Or.inl hA)
      · exact Or.inr hC
  have unionEq : (A ∪ B) ∪ (A ∪ C) = A ∪ B ∪ C := by
    ext y
    simp only [mem_union]
    tauto
  have reach := frontier_subset_closure front
  change x ∈ closure (sea r.anchor {A ∪ B,A ∪ C}) at reach
  rw [sea_two,unionEq] at reach
  rcases which with (hA | hB) | hC
  · exact exposed_triangle hr nonempty ab ac bc hA reach
  · have eq : B ∪ A ∪ C = A ∪ B ∪ C := by ac_rfl
    exact exposed_triangle hr nonempty ab.symm bc ac hB (eq.symm ▸ reach)
  · have eq : C ∪ A ∪ B = A ∪ B ∪ C := by ac_rfl
    exact exposed_triangle hr nonempty ac.symm bc.symm ab hC (eq.symm ▸ reach)

section Graph
variable {ι : Type*} [DecidableEq ι]

/-- For either type of physical triangle, read the three candidate matches
off its edges. Auxiliary vertices only have material neighbors. -/
private theorem triangleFree_of_obstructions {F : Set (Set X)}
    (E : Finset (Finset (Sum (Set X) ι)))
    (material : ∀ P Q, {Sum.inl P, Sum.inl Q} ∈ E → MaterialPair F P Q)
    (single : ∀ P i, {Sum.inl P, Sum.inr i} ∈ E → P ∈ F)
    (aux : ∀ i j, {Sum.inr i, Sum.inr j} ∉ E)
    (noPair : ∀ {P Q R}, MaterialPair F P Q → MaterialPair F P R →
      MaterialPair F Q R → False)
    (noSingle : ∀ {P Q}, MaterialPair F P Q → P ∈ F → Q ∈ F → False) :
    DegreeGraph.TriangleFree E := by
  intro x y hy z hz yz
  have xy := (DegreeGraph.mem_neighbors.mp hy).2
  have xz := (DegreeGraph.mem_neighbors.mp hz).2
  have flip {a b : Sum (Set X) ι} (h : {a,b} ∈ E) : {b,a} ∈ E :=
    Finset.pair_comm a b ▸ h
  cases x <;> cases y <;> cases z
  · exact noPair (material _ _ xy) (material _ _ xz) (material _ _ yz)
  · exact noSingle (material _ _ xy) (single _ _ xz) (single _ _ yz)
  · exact noSingle (material _ _ xz) (single _ _ xy) (single _ _ (flip yz))
  · exact aux _ _ yz
  · exact noSingle (material _ _ yz) (single _ _ (flip xy)) (single _ _ (flip xz))
  · exact aux _ _ xz
  · exact aux _ _ xy
  · exact aux _ _ xy

/-- The graph of two-piece matches and any collection of auxiliary copies
of singleton matches is triangle-free. -/
theorem physical_triangleFree (hr : Regular r) (nonempty : ∀ D ∈ r.fiber, D.Nonempty)
    (E : Finset (Finset (Sum (Set Y) ι)))
    (material : ∀ P Q, {Sum.inl P, Sum.inl Q} ∈ E → MaterialPair r.fiber P Q)
    (single : ∀ P i, {Sum.inl P, Sum.inr i} ∈ E → P ∈ r.fiber)
    (aux : ∀ i j, {Sum.inr i, Sum.inr j} ∉ E) : DegreeGraph.TriangleFree E :=
  triangleFree_of_obstructions E material single aux
    (no_material_triangle hr nonempty) (no_singleton_triangle nonempty)

end Graph

end Schiffer.FiniteList

namespace Schiffer.Wave
open FiniteList

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  {ι : Type*} [DecidableEq ι]

/-- The PDE reduction excludes three matching pair unions of whole components. -/
theorem classical_no_material_triangle (p : Wave V) (hn : 2 ≤ Module.finrank ℝ V)
    {P Q R : Set V} (pq : MaterialPair p.classicalList P Q)
    (pr : MaterialPair p.classicalList P R) (qr : MaterialPair p.classicalList Q R) : False := by
  obtain ⟨r,eq,hr,_,_,nonempty,_⟩ := p.classical_comparison_data hn ⟨_,pq.valid⟩
  rw [eq] at pq pr qr
  exact no_material_triangle hr nonempty pq pr qr

/-- A classical pair cannot coexist with both singleton matches. -/
theorem classical_no_singleton_triangle (p : Wave V) (hn : 2 ≤ Module.finrank ℝ V)
    {P Q : Set V} (pq : MaterialPair p.classicalList P Q)
    (hP : P ∈ p.classicalList) (hQ : Q ∈ p.classicalList) : False := by
  obtain ⟨r,eq,_,_,_,nonempty,_⟩ := p.classical_comparison_data hn ⟨_,hP⟩
  rw [eq] at pq hP hQ
  exact no_singleton_triangle nonempty pq hP hQ

/-- All weighted material-component graphs drawn from the classical
one-wave list obey the two triangle exclusions. -/
theorem classical_triangleFree (p : Wave V) (hn : 2 ≤ Module.finrank ℝ V)
    (E : Finset (Finset (Sum (Set V) ι)))
    (material : ∀ P Q, {Sum.inl P, Sum.inl Q} ∈ E → MaterialPair p.classicalList P Q)
    (single : ∀ P i, {Sum.inl P, Sum.inr i} ∈ E → P ∈ p.classicalList)
    (aux : ∀ i j, {Sum.inr i, Sum.inr j} ∉ E) : DegreeGraph.TriangleFree E :=
  triangleFree_of_obstructions E material single aux (p.classical_no_material_triangle hn)
    (p.classical_no_singleton_triangle hn)

/-- A sublist may omit any classical matches and use any auxiliary vertices. -/
theorem classical_subfamily_triangleFree (p : Wave V) (hn : 2 ≤ Module.finrank ℝ V)
    {F : Set (Set V)} (sub : F ⊆ p.classicalList) (E : Finset (Finset (Sum (Set V) ι)))
    (material : ∀ P Q, {Sum.inl P, Sum.inl Q} ∈ E → MaterialPair F P Q)
    (single : ∀ P i, {Sum.inl P, Sum.inr i} ∈ E → P ∈ F)
    (aux : ∀ i j, {Sum.inr i, Sum.inr j} ∉ E) : DegreeGraph.TriangleFree E :=
  p.classical_triangleFree hn E (fun P Q he => (material P Q he).mono sub)
    (fun P i he => sub (single P i he)) aux

private theorem closure_materialPair (p : Wave V) (hn : 2 ≤ Module.finrank ℝ V)
    {P Q : Set V} (e : MaterialPair p.openList P Q) :
    MaterialPair p.classicalList (closure P) (closure Q) := by
  haveI : Nontrivial V := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ V)
  have obj := e.valid.1
  have neq : closure P ≠ closure Q := by
    intro eq
    exact e.distinct ((obj.interior_closure_piece e.leftPiece).symm.trans
      ((congrArg interior eq).trans (obj.interior_closure_piece e.rightPiece)))
  refine ⟨neq,?_,?_,?_⟩
  · rw [← closure_union]
    exact p.closure_open_classical hn ⟨_,e.valid,rfl⟩
  · rw [← closure_union]
    exact obj.closure_piece e.leftPiece
  · rw [← closure_union]
    exact obj.closure_piece e.rightPiece

/-- For bounded open C² candidates, the whole open pieces give the same
triangle exclusion. Their closures are distinct components of the solid pair. -/
theorem open_triangleFree (p : Wave V) (hn : 2 ≤ Module.finrank ℝ V)
    (E : Finset (Finset (Sum (Set V) ι)))
    (material : ∀ P Q, {Sum.inl P, Sum.inl Q} ∈ E → MaterialPair p.openList P Q)
    (single : ∀ P i, {Sum.inl P, Sum.inr i} ∈ E → P ∈ p.openList)
    (aux : ∀ i j, {Sum.inr i, Sum.inr j} ∉ E) : DegreeGraph.TriangleFree E := by
  apply triangleFree_of_obstructions E material single aux
  · intro P Q R pq pr qr
    exact p.classical_no_material_triangle hn (closure_materialPair p hn pq)
      (closure_materialPair p hn pr) (closure_materialPair p hn qr)
  · intro P Q pq hP hQ
    exact p.classical_no_singleton_triangle hn (closure_materialPair p hn pq)
      (p.closure_open_classical hn ⟨_,hP,rfl⟩) (p.closure_open_classical hn ⟨_,hQ,rfl⟩)

/-- Whole open components also give triangle-free graphs on every open sublist. -/
theorem open_subfamily_triangleFree (p : Wave V) (hn : 2 ≤ Module.finrank ℝ V)
    {F : Set (Set V)} (sub : F ⊆ p.openList) (E : Finset (Finset (Sum (Set V) ι)))
    (material : ∀ P Q, {Sum.inl P, Sum.inl Q} ∈ E → MaterialPair F P Q)
    (single : ∀ P i, {Sum.inl P, Sum.inr i} ∈ E → P ∈ F)
    (aux : ∀ i j, {Sum.inr i, Sum.inr j} ∉ E) : DegreeGraph.TriangleFree E :=
  p.open_triangleFree hn E (fun P Q he => (material P Q he).mono sub)
    (fun P i he => sub (single P i he)) aux

end Schiffer.Wave
