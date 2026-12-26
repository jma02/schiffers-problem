import FiniteMaterialGraph

/-!
# From covers by whole pieces to graph certificates

For a distinguished two-piece candidate a literal single-piece subunion
cannot be hit by a new material label. The geometric argument saves one
slot precisely in this case. Together with the weight this slot pays for
every auxiliary label.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph
open DegreeGraph

variable {X : Type*} [TopologicalSpace X]
  {S A G : Finset (Set X)} {D J P : Set X} {e f : Edge X} {w h : ℕ}

/-- At a singleton there is no exception. At a pair we can leave singleton
rivals uncovered only if at least one unit remains in the budget. -/
structure LabelCover (S : Finset (Set X)) (D : Set X) (h : ℕ) (G : Finset (Set X)) : Prop where
  size : G.card ≤ h
  avoids : ∀ B ∈ G, B ∉ materialPieces D
  covers : ∀ J ∈ S, J ≠ D → (∃ B ∈ G, B ∈ materialPieces J) ∨
    (¬ Single D ∧ Single J ∧ G.card < h)

def Labels (S : Finset (Set X)) (h : ℕ) : Prop :=
  ∀ D ∈ S, ∃ G, LabelCover S D h G

def aux (X : Type*) (w : ℕ) : Finset (Vertex X) :=
  (Finset.range (w+1)).image Sum.inr

theorem aux_card (X : Type*) (w : ℕ) : (aux X w).card = w+1 := by
  rw [aux,Finset.card_image_of_injective _ Sum.inr_injective,Finset.card_range]

theorem single_aux (s : Single D) (de : e ∈ row D w) :
    (aux X w ∩ e).Nonempty := by
  obtain ⟨i,hi,rfl⟩ := (single_mem s).mp de
  exact ⟨Sum.inr i,Finset.mem_inter.mpr ⟨Finset.mem_image_of_mem _
    (Finset.mem_range.mpr (Nat.lt_succ_of_le hi)),by simp⟩⟩

theorem pair_aux (hd : Small D) (ns : ¬ Single D) (de : e ∈ row D w) :
    Disjoint (aux X w) e := by
  obtain ⟨P,Q,_,eq,_⟩ := two_pieces hd ns
  rw [two_row ns eq,Finset.mem_singleton] at de
  apply Finset.disjoint_left.mpr
  intro x hx
  obtain ⟨i,_,rfl⟩ := Finset.mem_image.mp hx
  simp [de]

theorem LabelCover.graphCover (hG : LabelCover S D h G)
    (hs : ∀ J ∈ S, Small J) (hd : D ∈ S) (de : e ∈ row D w) :
    ∃ C : Edge X, C.card ≤ h+w ∧ Disjoint C e ∧
      ∀ f ∈ graph S w, f ≠ e → (C ∩ f).Nonempty := by
  let B : Edge X := G.image Sum.inl
  let Z := if Single D ∨ G.card < h then aux X w \ e else ∅
  have bsize : B.card ≤ G.card := Finset.card_image_le
  have zsub : Z ⊆ aux X w \ e := by
    dsimp [Z]
    split
    · exact Finset.Subset.refl _
    · exact Finset.empty_subset _
  have size : B.card + Z.card ≤ h+w := by
    have g := hG.size
    have total := Finset.card_sdiff_add_card_inter (aux X w) e
    rw [aux_card] at total
    dsimp [Z]
    split
    next hneed =>
      rcases hneed with s | lt
      · have pos := Finset.card_pos.mpr (single_aux s de)
        omega
      · omega
    next => rw [Finset.card_empty]; omega
  refine ⟨B ∪ Z,(Finset.card_union_le _ _).trans size,Finset.disjoint_left.mpr ?_,?_⟩
  · intro x hx he
    rcases Finset.mem_union.mp hx with hb | hz
    · obtain ⟨P,hp,rfl⟩ := Finset.mem_image.mp hb
      exact hG.avoids _ hp ((end_iff (hs D hd) de).mp he)
    · exact (Finset.mem_sdiff.mp (zsub hz)).2 he
  intro f hf ne
  obtain ⟨J,hj,jf⟩ := Finset.mem_biUnion.mp hf
  by_cases same : J = D
  · subst J
    by_cases s : Single D
    · obtain ⟨i,_,rfl⟩ := (single_mem s).mp de
      obtain ⟨j,hj,rfl⟩ := (single_mem s).mp jf
      have ji : j ≠ i := by intro eq; exact ne (by rw [eq])
      refine ⟨Sum.inr j,Finset.mem_inter.mpr ⟨Finset.mem_union_right B ?_,by simp⟩⟩
      simp [Z,aux,s,ji,Nat.lt_succ_of_le hj]
    obtain ⟨P,Q,_,eq,_⟩ := two_pieces (hs D hd) s
    rw [two_row s eq,Finset.mem_singleton] at de jf
    exact False.elim (ne (jf.trans de.symm))
  rcases hG.covers J hj same with ⟨P,hp,pm⟩ | ⟨ns,s,lt⟩
  · exact ⟨Sum.inl P,Finset.mem_inter.mpr ⟨Finset.mem_union_left _
      (Finset.mem_image_of_mem _ hp),(end_iff (hs J hj) jf).mpr pm⟩⟩
  obtain ⟨x,hx⟩ := single_aux s jf
  obtain ⟨ha,he⟩ := Finset.mem_inter.mp hx
  refine ⟨x,Finset.mem_inter.mpr ⟨Finset.mem_union_right B ?_,he⟩⟩
  rw [show Z = aux X w \ e from if_pos (Or.inr lt)]
  exact Finset.mem_sdiff.mpr ⟨ha,Finset.disjoint_left.mp (pair_aux (hs D hd) ns de) ha⟩

theorem Labels.avoiding (lab : Labels S h) (hs : ∀ D ∈ S, Small D) (w : ℕ) :
    HasAvoidingCovers (graph S w) (h+w) := by
  intro e he
  obtain ⟨D,hd,de⟩ := Finset.mem_biUnion.mp he
  obtain ⟨G,hG⟩ := lab D hd
  exact hG.graphCover hs hd de

/-- No graph assumptions remain apart from triangle exclusion. The
cardinalities refer to actual candidates and the components covering the
lost candidates may be chosen before the auxiliary weight is known. -/
theorem crossing {n t : ℕ}
    (hs : ∀ D ∈ S, Small D) (tri : ∀ w, TriangleFree (graph S w))
    (lab : Labels S h) (sub : A ⊆ S) (owners : G.card ≤ t)
    (hit : ∀ D ∈ S, D ∉ A → ∃ P ∈ G, P ∈ materialPieces D)
    (ht : 2 ≤ t) (cost : n+2*t = h+1)
    (child : Count n (singles A).card A.card)
    (hx : (singles S).card ≤ (singles A).card + t)
    (hy : S.card ≤ A.card + t*(h+1-t)) :
    Count h (singles S).card S.card := by
  apply Count.graphCrossing (α:=fun _ => Vertex X) ht cost child hx hy
  intro w
  have ha : ∀ D ∈ A, Small D := fun D hd => hs D (sub hd)
  exact ⟨graph S w,graph A w,G.image Sum.inl,graph_card hs w,fun _ => edge_size hs,
    tri w,lab.avoiding hs w,graph_mono sub w,(graph_card ha w).le,
    Finset.card_image_le.trans owners,removed_cover hs hit w⟩

end Schiffer.FiniteList.MaterialGraph
