import FinitePhysicalGraph

/-!
# A required carrier that cannot match alone

Every two-piece candidate then has one piece on the carrier and one off it.
Exchanging the carrier fillings realizes every cell in the product of these
two sets of choices. At one cell an avoiding cover has to mark every other
row and column. This charges both sets of choices to one chamber budget.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph
open DegreeGraph

section Geometry
variable {X : Type*} [TopologicalSpace X] {D W P A B : Set X}

private theorem grid_component_at (hp : P ∈ materialPieces W) {x : X} (hx : x ∈ P) :
    connectedComponentIn W x = P := by
  obtain ⟨z,_,eq⟩ := hp
  exact (connectedComponentIn_eq (eq.symm ▸ hx)).symm.trans eq

/-- If both sides of an upper component are occupied, the two-piece cutoff
forces the carrier intersection and its complement to be the two whole pieces. -/
private theorem grid_split (hp : P ∈ materialPieces W) (sub : D ⊆ W) (small : Small D)
    (inside : (D ∩ P).Nonempty) (outside : (D \ P).Nonempty) :
    materialPieces D = {D ∩ P, D \ P} := by
  obtain ⟨x,hxD,hxP⟩ := inside
  obtain ⟨y,hyD,hyP⟩ := outside
  let A := connectedComponentIn D x
  let B := connectedComponentIn D y
  have ax : x ∈ A := mem_connectedComponentIn hxD
  have by' : y ∈ B := mem_connectedComponentIn hyD
  have aP : A ⊆ P := (grid_component_at hp hxP) ▸ connectedComponentIn_mono x sub
  have bP : Disjoint B P := by
    apply Set.disjoint_left.mpr
    intro z hz hP
    have hzW := connectedComponentIn_mono y sub hz
    have eq := (connectedComponentIn_eq hzW).trans (grid_component_at hp hP)
    exact hyP (eq ▸ mem_connectedComponentIn (sub hyD))
  have ne : A ≠ B := fun eq => hyP (aP (eq.symm ▸ by'))
  have pieces : materialPieces D = {A,B} := by
    apply Eq.symm
    apply ((Set.finite_singleton B).insert A).eq_of_subset_of_encard_le
    · rintro _ (rfl | h)
      · exact ⟨x,hxD,rfl⟩
      · exact (Set.mem_singleton_iff.mp h).symm ▸ ⟨y,hyD,rfl⟩
    · rw [Set.encard_pair ne]
      exact small.2
  have cover := union_pieces D
  rw [pieces,Set.sUnion_pair] at cover
  have eqA : D ∩ P = A := by
    ext z
    constructor
    · rintro ⟨hzD,hzP⟩
      exact ((cover.symm ▸ hzD : z ∈ A ∪ B)).resolve_right (fun h => Set.disjoint_left.mp bP h hzP)
    · exact fun h => ⟨connectedComponentIn_subset D x h,aP h⟩
  have eqB : D \ P = B := by
    ext z
    constructor
    · rintro ⟨hzD,hzP⟩
      exact ((cover.symm ▸ hzD : z ∈ A ∪ B)).resolve_left (fun h => hzP (aP h))
    · exact fun h => ⟨connectedComponentIn_subset D y h,Set.disjoint_left.mp bP h⟩
  rwa [eqA,eqB]

private theorem grid_piece_properties (closed : IsClosed D) (hp : P ∈ materialPieces D) :
    IsClosed P ∧ IsConnected P := by
  obtain ⟨x,hx,rfl⟩ := hp
  exact ⟨closed_piece closed hx,⟨⟨x,mem_connectedComponentIn hx⟩,isPreconnected_connectedComponentIn⟩⟩

private theorem grid_union_component (hA : IsClosed A) (hB : IsClosed B) (conn : IsConnected A)
    (dis : Disjoint A B) {x : X} (hx : x ∈ A) : connectedComponentIn (A ∪ B) x = A := by
  let C := connectedComponentIn (A ∪ B) x
  have which (y : X) (hy : y ∈ C) : y ∈ Bᶜ ↔ y ∈ A :=
    ⟨fun hn => (connectedComponentIn_subset (A ∪ B) x hy).resolve_right hn,
      fun h => Set.disjoint_left.mp dis h⟩
  have all := propagate isPreconnected_connectedComponentIn hB.isOpen_compl hA
    (mem_connectedComponentIn (show x ∈ A ∪ B from Or.inl hx)) (Set.disjoint_left.mp dis hx) which
  exact Subset.antisymm (fun y hy => (which y hy).mp (all hy))
    (conn.2.subset_connectedComponentIn hx subset_union_left)

private theorem grid_union_pieces (ac : IsClosed A) (bc : IsClosed B)
    (a : IsConnected A) (b : IsConnected B) (dis : Disjoint A B) :
    materialPieces (A ∪ B) = {A,B} := by
  have left := fun x (hx : x ∈ A) => grid_union_component ac bc a dis hx
  have right (x : X) (hx : x ∈ B) : connectedComponentIn (A ∪ B) x = B :=
    union_comm B A ▸ grid_union_component bc ac b dis.symm hx
  ext K
  constructor
  · rintro ⟨x,hx,rfl⟩
    rcases hx with ha | hb
    · exact Or.inl (left x ha)
    · exact Or.inr (right x hb)
  rintro (rfl | h)
  · obtain ⟨x,hx⟩ := a.nonempty
    exact ⟨x,Or.inl hx,left x hx⟩
  obtain rfl := Set.mem_singleton_iff.mp h
  obtain ⟨x,hx⟩ := b.nonempty
  exact ⟨x,Or.inr hx,right x hx⟩

end Geometry

section Counting
variable {X : Type*} [TopologicalSpace X] {L R T : Finset (Set X)} {h : ℕ}

/-- Every other row and column forces its own label in the cover at a fixed
cell of the completed product. -/
private theorem grid_sum (left : L.Nonempty) (right : R.Nonempty) (dis : Disjoint L R)
    (cells : ∀ A ∈ L, ∀ B ∈ R, A ∪ B ∈ T ∧ materialPieces (A ∪ B) = {A,B})
    (labels : Labels T h) : L.card + R.card ≤ h+2 := by
  obtain ⟨A,ha⟩ := left
  obtain ⟨B,hb⟩ := right
  obtain ⟨cell,base⟩ := cells A ha B hb
  obtain ⟨G,cover⟩ := labels _ cell
  have different {A B : Set X} (a : A ∈ L) (b : B ∈ R) : A ≠ B :=
    fun eq => Finset.disjoint_left.mp dis a (eq.symm ▸ b)
  have avoidA : A ∉ G := fun ha' => cover.avoids A ha' (by rw [base]; simp)
  have avoidB : B ∉ G := fun hb' => cover.avoids B hb' (by rw [base]; simp)
  have hit {C E : Set X} (c : C ∈ L) (e : E ∈ R) (ne : C ∪ E ≠ A ∪ B) : C ∈ G ∨ E ∈ G := by
    obtain ⟨inT,parts⟩ := cells C c E e
    rcases cover.covers _ inT ne with ⟨Q,hq,hm⟩ | ⟨_,sing,_⟩
    · rw [parts] at hm
      rcases hm with rfl | eq
      · exact Or.inl hq
      · exact Or.inr ((Set.mem_singleton_iff.mp eq) ▸ hq)
    · unfold Single at sing
      rw [parts,Set.encard_pair (different c e)] at sing
      exact False.elim ((by decide : ¬ (2 : ENat) ≤ 1) sing)
  have leftSub : L.erase A ⊆ G := by
    intro C hc
    obtain ⟨ne,c⟩ := Finset.mem_erase.mp hc
    apply (hit c hb ?_).resolve_right avoidB
    intro eq
    have part : C ∈ materialPieces (C ∪ B) := by rw [(cells C c B hb).2]; simp
    rw [eq,base] at part
    exact part.elim ne (different c hb)
  have rightSub : R.erase B ⊆ G := by
    intro E he
    obtain ⟨ne,e⟩ := Finset.mem_erase.mp he
    apply (hit ha e ?_).resolve_left avoidA
    intro eq
    have part : E ∈ materialPieces (A ∪ E) := by rw [(cells A ha E e).2]; simp
    rw [eq,base] at part
    exact part.elim (different ha e).symm ne
  have both := Finset.card_le_card (Finset.union_subset leftSub rightSub)
  rw [Finset.card_union_of_disjoint (dis.mono (Finset.erase_subset _ _) (Finset.erase_subset _ _))] at both
  have la := Finset.card_erase_add_one ha
  have rb := Finset.card_erase_add_one hb
  have hg := cover.size
  omega

end Counting

section Physical
variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] {r : Data X}
  {W P : Set X} {S : Finset (Set X)} {h : ℕ}

/-- The choices inside and outside the required carrier count all candidates.
The sum of their cardinalities costs at most two more than the local budget. -/
theorem required_grid_bounds (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (hw : W ∈ r.fiber) (hp : P ∈ materialPieces W)
    (required : ∀ J ∈ r.fiber, J ⊆ W → (J ∩ P).Nonempty) (noP : P ∉ r.fiber)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (small : ∀ D ∈ S, Small D) (inside : ∀ D ∈ S, D ⊆ W)
    (cap : ∀ M, Minimal (· ∈ r.fiber) M → M ⊆ W → (inPiece r M W).ncard ≤ h) :
    (singles S).card = 0 ∧
      S.card ≤ (S.image (· ∩ P)).card * (S.image (· \ P)).card ∧
      (S.image (· ∩ P)).card + (S.image (· \ P)).card ≤ h+2 := by
  let L := S.image (· ∩ P)
  let R := S.image (· \ P)
  let T := (L ×ˢ R).image (fun z => z.1 ∪ z.2)
  have outside (D : Set X) (hd : D ∈ S) : (D \ P).Nonempty := by
    apply Set.diff_nonempty.mpr
    intro incl
    have ex := Data.exchange_piece hw (hr.shape W hw) (valid D hd) hw (inside D hd) Subset.rfl hp
    have eq : replace P W D = P := by
      rw [replace,Set.diff_eq_empty.mpr incl,Set.inter_eq_right.mpr (part_le hp),empty_union]
    exact noP (eq ▸ ex)
  have parts (D : Set X) (hd : D ∈ S) := grid_split hp (inside D hd) (small D hd)
    (required D (valid D hd) (inside D hd)) (outside D hd)
  have noSingle (D : Set X) (hd : D ∈ S) : ¬ Single D := by
    have ne : D ∩ P ≠ D \ P := by
      obtain ⟨x,hx⟩ := outside D hd
      exact fun eq => hx.2 (show x ∈ D ∩ P from eq.symm ▸ hx).2
    unfold Single
    rw [parts D hd,Set.encard_pair ne]
    decide
  have emptySingles : singles S = ∅ := by
    apply Finset.eq_empty_iff_forall_notMem.mpr
    intro D hd
    obtain ⟨d,s⟩ := Finset.mem_filter.mp hd
    exact noSingle D d s
  have member (A : Set X) (a : A ∈ L) (B : Set X) (b : B ∈ R) : A ∪ B ∈ T :=
    Finset.mem_image_of_mem _ (Finset.mem_product.mpr ⟨a,b⟩ : (A,B) ∈ L ×ˢ R)
  have sub : S ⊆ T := by
    intro D hd
    have he : (D ∩ P) ∪ (D \ P) = D := by ext x; simp
    exact he ▸ member _ (Finset.mem_image_of_mem _ hd) _ (Finset.mem_image_of_mem _ hd)
  have count : S.card ≤ L.card * R.card := (Finset.card_le_card sub).trans
    (Finset.card_image_le.trans (Finset.card_product L R).le)
  refine ⟨by rw [emptySingles,Finset.card_empty],count,?_⟩
  by_cases ne : S.Nonempty
  case neg => simp [Finset.not_nonempty_iff_eq_empty.mp ne]
  have left (A : Set X) (a : A ∈ L) : A ⊆ P ∧ IsClosed A ∧ IsConnected A := by
    obtain ⟨D,hd,rfl⟩ := Finset.mem_image.mp a
    exact ⟨inter_subset_right, grid_piece_properties (Data.field_spec (valid D hd)).closed
      (by rw [parts D hd]; simp)⟩
  have right (B : Set X) (b : B ∈ R) : Disjoint B P ∧ IsClosed B ∧ IsConnected B := by
    obtain ⟨D,hd,rfl⟩ := Finset.mem_image.mp b
    exact ⟨Set.disjoint_left.mpr (fun _ hx => hx.2),grid_piece_properties (Data.field_spec (valid D hd)).closed
      (by rw [parts D hd]; simp)⟩
  have separate {A B : Set X} (a : A ∈ L) (b : B ∈ R) : Disjoint A B :=
    (right B b).1.symm.mono_left (left A a).1
  have cells (A : Set X) (a : A ∈ L) (B : Set X) (b : B ∈ R) :
      A ∪ B ∈ T ∧ materialPieces (A ∪ B) = {A,B} :=
    ⟨member A a B b,grid_union_pieces (left A a).2.1 (right B b).2.1
      (left A a).2.2 (right B b).2.2 (separate a b)⟩
  have data (K : Set X) (k : K ∈ T) : K ∈ r.fiber ∧ Small K ∧ K ⊆ W := by
    obtain ⟨⟨A,B⟩,ab,rfl⟩ := Finset.mem_image.mp k
    obtain ⟨a,b⟩ := Finset.mem_product.mp ab
    have pieces := (cells A a B b).2
    have nonempty := (left A a).2.2.nonempty
    have diff : A ≠ B := by
      intro eq
      obtain ⟨x,hx⟩ := nonempty
      exact Set.disjoint_left.mp (separate a b) hx (eq ▸ hx)
    have sm : Small (A ∪ B) := ⟨nonempty.mono subset_union_left,by rw [pieces,Set.encard_pair diff]⟩
    obtain ⟨D,hd,rfl⟩ := Finset.mem_image.mp a
    obtain ⟨J,hj,rfl⟩ := Finset.mem_image.mp b
    have ex := Data.exchange_piece hw (hr.shape W hw) (valid J hj) (valid D hd)
      (inside J hj) (inside D hd) hp
    exact ⟨union_comm (J \ P) (D ∩ P) ▸ ex,sm,union_subset
      (inter_subset_left.trans (inside D hd)) (diff_subset.trans (inside J hj))⟩
  have big := Data.field_spec hw
  have seaW : Wᶜ ⊆ sea r.anchor T := big.exterior.subset_connectedComponentIn big.outside
    (fun _ hx K k hy => hx ((data K k).2.2 hy))
  have lab := labels hr hk hf hc (fun K k => (data K k).1) (fun K k => (data K k).2.1)
    (h := h) (by
      intro M hm hsub
      obtain ⟨K,k,mk⟩ := hsub
      apply le_trans _ (cap M hm (mk.trans (data K k).2.2))
      apply Set.ncard_le_ncard _ ((hc M hm.1).subset (fun _ hv => hv.1))
      intro A ha
      exact ⟨ha.1,fun y hy => by_contra fun hn => ha.2 hy (seaW hn)⟩)
  apply grid_sum (ne.image _) (ne.image _) _ cells lab
  exact Finset.disjoint_left.mpr fun A a b => by
    obtain ⟨x,hx⟩ := (left A a).2.2.nonempty
    exact Set.disjoint_left.mp (separate a b) hx hx

/-- The two-sided filling product supplies the terminal constructor in the
weighted quadratic induction, also for the empty family. -/
theorem required_grid_count (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (hw : W ∈ r.fiber) (hp : P ∈ materialPieces W)
    (required : ∀ J ∈ r.fiber, J ⊆ W → (J ∩ P).Nonempty) (noP : P ∉ r.fiber)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (small : ∀ D ∈ S, Small D) (inside : ∀ D ∈ S, D ⊆ W)
    (cap : ∀ M, Minimal (· ∈ r.fiber) M → M ⊆ W → (inPiece r M W).ncard ≤ h) :
    Count h (singles S).card S.card := by
  obtain ⟨zero,prod,sum⟩ := required_grid_bounds hr hk hf hc hw hp required noP valid small inside cap
  rw [zero]
  by_cases ne : S.Nonempty
  · have pos := Finset.card_pos.mpr (ne.image (fun D => D \ P))
    apply Count.terminal (t := (S.image (· ∩ P)).card) (Nat.zero_le _) (by omega)
    exact (Nat.add_le_add_right prod _).trans (by
      rw [← Nat.mul_add, Nat.add_comm]
      exact Nat.mul_le_mul_left _ sum)
  · rw [Finset.not_nonempty_iff_eq_empty.mp ne,Finset.card_empty]
    exact Count.terminal (t:=0) (by omega) (by omega) (by simp)

end Physical
end Schiffer.FiniteList.MaterialGraph
