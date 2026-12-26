import FinitePhysicalTriangle
import FiniteQuarterGraph
import FiniteComponentCover

/-!
# The weighted graph of a two-component list

A material vertex is a whole component, identified across all candidates.
A connected candidate has one edge to each of w+1 auxiliary vertices. A
two-component candidate is represented just once by the pair of its pieces.
The whole candidate is recovered by taking the union of the material ends.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph
open DegreeGraph

abbrev Vertex (X : Type*) := Sum (Set X) ℕ
abbrev Edge (X : Type*) := Finset (Vertex X)

variable {X : Type*} [TopologicalSpace X]
  {D P Q : Set X} {S A : Finset (Set X)} {e : Edge X} {w : ℕ}

/-- The hypothesis includes nonemptiness, so a one-piece row has one
genuine material vertex even at weight zero. -/
def Small (D : Set X) : Prop := D.Nonempty ∧ (materialPieces D).encard ≤ 2

def Single (D : Set X) : Prop := (materialPieces D).encard ≤ 1

def singles (S : Finset (Set X)) := S.filter Single

def row (D : Set X) (w : ℕ) : Finset (Edge X) :=
  if Single D then
    (Finset.range (w+1)).image fun i => {Sum.inl D, Sum.inr i}
  else if h : (materialPieces D).Finite then
    {h.toFinset.image Sum.inl}
  else ∅

def graph (S : Finset (Set X)) (w : ℕ) : Finset (Edge X) :=
  S.biUnion fun D => row D w

theorem union_pieces (D : Set X) : ⋃₀ materialPieces D = D := by
  apply Set.Subset.antisymm
  · intro x hx
    obtain ⟨_,⟨y,_,rfl⟩,hm⟩ := Set.mem_sUnion.mp hx
    exact connectedComponentIn_subset D y hm
  · intro x hx
    exact Set.mem_sUnion.mpr ⟨_,⟨x,hx,rfl⟩,mem_connectedComponentIn hx⟩

theorem single_pieces (h : Small D) (s : Single D) : materialPieces D = {D} := by
  obtain ⟨x,hx⟩ := h.1
  have hx' : connectedComponentIn D x ∈ materialPieces D := ⟨x,hx,rfl⟩
  have eq : materialPieces D = {connectedComponentIn D x} := by
    ext P
    exact ⟨fun hp => Set.mem_singleton_iff.mpr (Set.encard_le_one_iff.mp s P _ hp hx'),
      fun hp => (Set.mem_singleton_iff.mp hp).symm ▸ hx'⟩
  have he := union_pieces D
  rw [eq,Set.sUnion_singleton] at he
  exact eq.trans (congrArg (fun B => ({B} : Set (Set X))) he)

theorem two_pieces (h : Small D) (s : ¬ Single D) :
    ∃ P Q, P ≠ Q ∧ materialPieces D = {P,Q} ∧ P ∪ Q = D := by
  have fin := Set.finite_of_encard_le_coe (k:=2) h.2
  have lt : (1:ℕ) < fin.toFinset.card := by
    apply ENat.coe_lt_coe.mp
    rw [← fin.encard_eq_coe_toFinset_card]
    exact lt_of_not_ge s
  have le : fin.toFinset.card ≤ 2 := by
    apply ENat.coe_le_coe.mp
    rw [← fin.encard_eq_coe_toFinset_card]
    exact h.2
  have eq : (materialPieces D).encard = 2 := by
    rw [fin.encard_eq_coe_toFinset_card,show fin.toFinset.card = 2 by omega]
    rfl
  obtain ⟨P,Q,ne,hpq⟩ := Set.encard_eq_two.mp eq
  have he := union_pieces D
  rw [hpq,Set.sUnion_pair] at he
  exact ⟨P,Q,ne,hpq,he⟩

theorem single_mem (s : Single D) :
    e ∈ row D w ↔ ∃ i ≤ w, e = {Sum.inl D, Sum.inr i} := by
  simp only [row, if_pos s, Finset.mem_image, Finset.mem_range, Nat.lt_succ_iff]
  exact exists_congr fun _ => and_congr_right fun _ => eq_comm

theorem two_row (s : ¬ Single D) (hpq : materialPieces D = {P,Q}) :
    row D w = {{Sum.inl P, Sum.inl Q}} := by
  have fin : (materialPieces D).Finite := by
    rw [hpq]
    exact (Set.finite_singleton Q).insert P
  have he : fin.toFinset = {P,Q} := by
    ext R
    simp [hpq]
  rw [row,if_neg s,dif_pos fin,he]
  simp

/-- The material ends of any copy recover the entire component set. -/
theorem end_iff (h : Small D) (he : e ∈ row D w) :
    Sum.inl P ∈ e ↔ P ∈ materialPieces D := by
  by_cases s : Single D
  · obtain ⟨i,_,rfl⟩ := (single_mem s).mp he
    simp [single_pieces h s]
  obtain ⟨A,B,_,hpq,_⟩ := two_pieces h s
  rw [two_row s hpq,Finset.mem_singleton] at he
  simp [he,hpq]

theorem row_unique {J : Set X} (hd : Small D) (hj : Small J)
    (de : e ∈ row D w) (je : e ∈ row J w) : D = J := by
  have eq : materialPieces D = materialPieces J := by
    ext P
    exact (end_iff hd de).symm.trans (end_iff hj je)
  exact (union_pieces D).symm.trans ((congrArg Set.sUnion eq).trans (union_pieces J))

theorem row_card (h : Small D) (w : ℕ) :
    (row D w).card = 1 + w * (if Single D then 1 else 0) := by
  by_cases s : Single D
  · have inj : Function.Injective (fun i => ({Sum.inl D, Sum.inr i} : Edge X)) := by
      intro i j he
      change ({Sum.inl D, Sum.inr i} : Edge X) = {Sum.inl D, Sum.inr j} at he
      have hi : (Sum.inr i : Vertex X) ∈ ({Sum.inl D, Sum.inr j} : Edge X) := by
        rw [← he]
        simp
      simpa using hi
    rw [row,if_pos s, Finset.card_image_of_injective _ inj]
    simp [s, Nat.add_comm]
  obtain ⟨A,B,_,eq,_⟩ := two_pieces h s
  rw [two_row s eq]
  simp [s]

theorem graph_card (hs : ∀ D ∈ S, Small D) (w : ℕ) :
    (graph S w).card = S.card + w*(singles S).card := by
  have disj : (S : Set (Set X)).PairwiseDisjoint (fun D => row D w) := by
    intro D hd J hj ne
    exact Finset.disjoint_left.mpr fun _ he hf =>
      ne (row_unique (hs D hd) (hs J hj) he hf)
  rw [graph,Finset.card_biUnion disj]
  rw [Finset.sum_congr rfl (fun D hd => row_card (hs D hd) w), Finset.sum_add_distrib,
    ← Finset.mul_sum, ← Finset.card_filter]
  simp [singles]

theorem edge_size (hs : ∀ D ∈ S, Small D) (he : e ∈ graph S w) : e.card = 2 := by
  obtain ⟨D,hd,de⟩ := Finset.mem_biUnion.mp he
  by_cases s : Single D
  · obtain ⟨i,_,rfl⟩ := (single_mem s).mp de
    exact Finset.card_pair (by simp)
  obtain ⟨A,B,ne,hpq,_⟩ := two_pieces (hs D hd) s
  rw [two_row s hpq,Finset.mem_singleton] at de
  exact de.symm ▸ Finset.card_pair (by simp [ne])

theorem material {F : Set (Set X)} (hs : ∀ D ∈ S, Small D) (valid : ∀ D ∈ S, D ∈ F)
    (he : {Sum.inl P, Sum.inl Q} ∈ graph S w) : MaterialPair F P Q := by
  have ne : P ≠ Q := by
    intro h
    have hc := edge_size hs he
    simp [h] at hc
  obtain ⟨D,hd,de⟩ := Finset.mem_biUnion.mp he
  have pq : materialPieces D = {P,Q} := by
    ext A
    rw [← end_iff (hs D hd) de]
    simp
  have eq := union_pieces D
  rw [pq,Set.sUnion_pair] at eq
  refine ⟨ne,eq.symm ▸ valid D hd,?_,?_⟩ <;> rw [eq,pq] <;> simp

theorem dummy {i : ℕ} (hs : ∀ D ∈ S, Small D)
    (he : {Sum.inl P, Sum.inr i} ∈ graph S w) : P ∈ S := by
  obtain ⟨D,hd,de⟩ := Finset.mem_biUnion.mp he
  have hp : materialPieces D = {P} := by
    ext A
    rw [← end_iff (hs D hd) de]
    simp
  have eq := union_pieces D
  rw [hp,Set.sUnion_singleton] at eq
  exact eq.symm ▸ hd

theorem no_dummy_pair (i j : ℕ) (hs : ∀ D ∈ S, Small D) :
    {Sum.inr i, Sum.inr j} ∉ graph S w := by
  intro he
  obtain ⟨D,hd,de⟩ := Finset.mem_biUnion.mp he
  obtain ⟨x,hx⟩ := (hs D hd).1
  have vertex := (end_iff (P:=connectedComponentIn D x) (hs D hd) de).mpr ⟨x,hx,rfl⟩
  simp at vertex

theorem graph_mono (sub : A ⊆ S) (w : ℕ) : graph A w ⊆ graph S w := by
  intro e he
  obtain ⟨D,hd,de⟩ := Finset.mem_biUnion.mp he
  exact Finset.mem_biUnion.mpr ⟨D,sub hd,de⟩

/-- A collection of physical pieces hitting the removed candidates also
hits all the lost edges, including every auxiliary copy. -/
theorem removed_cover (hs : ∀ D ∈ S, Small D)
    {G : Finset (Set X)} (hit : ∀ D ∈ S, D ∉ A → ∃ P ∈ G, P ∈ materialPieces D) (w : ℕ) :
    IsCover (graph S w \ graph A w) (G.image Sum.inl) := by
  intro e he
  obtain ⟨inS,notA⟩ := Finset.mem_sdiff.mp he
  obtain ⟨D,hd,de⟩ := Finset.mem_biUnion.mp inS
  obtain ⟨P,hp,pm⟩ := hit D hd fun ha => notA (Finset.mem_biUnion.mpr ⟨D,ha,de⟩)
  exact ⟨Sum.inl P,Finset.mem_inter.mpr ⟨Finset.mem_image_of_mem _ hp,
    (end_iff (hs D hd) de).mpr pm⟩⟩

/-- Singletons in a two-piece family have exactly the material count
of the one-piece cutoff in the original family. -/
theorem singles_on {F : Set (Set X)} (fin : (membersAtMost F 2).Finite) :
    (singles fin.toFinset).card = (membersAtMost F 1).ncard := by
  have sets : (singles fin.toFinset : Set (Set X)) = membersAtMost F 1 := by
    ext D
    change D ∈ singles fin.toFinset ↔ _
    rw [singles,Finset.mem_filter,fin.mem_toFinset]
    refine ⟨fun hd => ⟨hd.1.1,hd.2⟩,fun hd => ⟨⟨hd.1,?_⟩,hd.2⟩⟩
    exact hd.2.trans (ENat.coe_le_coe.mpr (by decide : (1:ℕ) ≤ 2))
  rw [← sets,Set.ncard_coe_finset]

section Physical

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {T : Finset (Set E)}

/-- The graph of each finite classical sublist is triangle-free. -/
theorem classical (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (hs : ∀ D ∈ T, Small D) (valid : ∀ D ∈ T, D ∈ p.classicalList) (w : ℕ) :
    TriangleFree (graph T w) :=
  p.classical_triangleFree hn _ (fun _ _ he => material hs valid he)
    (fun _ _ he => valid _ (dummy hs he)) (fun i j => no_dummy_pair i j hs)

/-- The open-obstacle version keeps the components of the open sets
as the labels. -/
theorem openClass (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (hs : ∀ D ∈ T, Small D) (valid : ∀ D ∈ T, D ∈ p.openList) (w : ℕ) :
    TriangleFree (graph T w) :=
  p.open_triangleFree hn _ (fun _ _ he => material hs valid he)
    (fun _ _ he => valid _ (dummy hs he)) (fun i j => no_dummy_pair i j hs)

end Physical

end Schiffer.FiniteList.MaterialGraph
