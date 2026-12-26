import FiniteGridCount

/-!
# Counts for one required carrier that is itself a match

Restricting a candidate to the required carrier gives another match. When
the candidate also has material outside, both the restriction and the outside
piece are connected. Distinct outside choices can be tested separately over
any matching filling on the carrier.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList
variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] {r : Data X}
  {P : Set X} {S : Finset (Set X)}

/-- Descending from a single connected matching carrier to a nonempty finite
family of proper fillings exposes a new common-fluid point on its wall. -/
theorem proper_fillings_step (hr : Regular r) (hp : P ∈ r.fiber) (conn : IsPreconnected P)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (inside : ∀ D ∈ S, D ⊂ P) (ne : S.Nonempty) :
    Step r {P} S := by
  let T := insert P S
  have p := Data.field_spec hp
  have validT : ∀ D ∈ T, D ∈ r.fiber := by simpa [T] using And.intro hp valid
  have sub (D : Set X) (hd : D ∈ T) : D ⊆ P := by
    rcases Finset.mem_insert.mp hd with rfl | h
    · exact Subset.rfl
    · exact (inside D h).subset
  have pT : P ∈ T := Finset.mem_insert_self _ _
  have seaT : sea r.anchor T = Pᶜ := Subset.antisymm (fun _ h => sea_sub h P pT)
    (p.exterior.subset_connectedComponentIn p.outside (fun _ hx D hd hy => hx (sub D hd hy)))
  have seaP : sea r.anchor {P} = Pᶜ := Subset.antisymm (fun _ h => sea_sub h P (by simp))
    (p.exterior.subset_connectedComponentIn p.outside (fun _ hx D hd => Finset.mem_singleton.mp hd ▸ hx))
  have noP : P ∉ S := fun h => (inside P h).ne rfl
  have n : 1 < T.card := by
    rw [show T = insert P S from rfl,Finset.card_insert_of_notMem noP]
    exact Nat.succ_lt_succ (Finset.card_pos.mpr ne)
  obtain ⟨q,s⟩ := split_exists hr validT n
  have hq := s.front
  rw [seaT,frontier_compl] at hq
  have hqP := p.closed.frontier_subset hq
  have qp : connectedComponentIn P q = P := Subset.antisymm (connectedComponentIn_subset _ _)
    (conn.subset_connectedComponentIn hqP Subset.rfl)
  apply step_at valid (fun D hd => ⟨P,by simp,(inside D hd).subset⟩)
    (q := q) (by simpa [seaP,frontier_compl] using hq)
  intro D hd hqD
  have parts := s.piece hr (mem_owners.mpr ⟨Finset.mem_insert_of_mem hd,hqD⟩)
    (mem_owners.mpr ⟨pT,hqP⟩)
  exact (inside D hd).not_ge ((parts.trans qp) ▸ connectedComponentIn_subset D q)

namespace MaterialGraph

open private grid_split grid_piece_properties grid_union_pieces from FiniteGridCount

def properFillings (S : Finset (Set X)) (P : Set X) : Finset (Set X) :=
  (S.image (· ∩ P)).erase P

def optionalPieces (S : Finset (Set X)) (P : Set X) : Finset (Set X) :=
  (S.image (· \ P)).erase ∅

/-- A projected family, its optional pieces, and the physical exchange tests
used to pay for each optional piece. -/
structure FillingChoices (r : Data X) (W P : Set X) (S : Finset (Set X)) : Prop where
  valid : ∀ D ∈ properFillings S P, D ∈ r.fiber
  small : ∀ D ∈ properFillings S P, Small D
  proper : ∀ D ∈ properFillings S P, D ⊂ P
  sea : Pᶜ ⊆ FiniteList.sea r.anchor (properFillings S P)
  step : (properFillings S P).Nonempty → Step r {P} (properFillings S P)
  pieces : ∀ Q ∈ optionalPieces S P, IsClosed Q ∧ IsConnected Q ∧ Disjoint Q P ∧ Q ⊆ W
  add : ∀ Q ∈ optionalPieces S P, ∀ M ∈ r.fiber, M ⊆ P → M ∪ Q ∈ r.fiber
  pair : ∀ Q ∈ optionalPieces S P, MaterialPair r.fiber P Q
  singles_le : (singles S).card ≤ (singles (properFillings S P)).card + 1
  card_le : S.card ≤ (properFillings S P).card + 1 +
    (optionalPieces S P).card * ((singles (properFillings S P)).card + 1)

omit [NormedSpace ℝ X] in
private theorem single_of_connected {D : Set X} (hd : IsPreconnected D) : Single D := by
  apply Set.encard_le_one_iff.mpr
  have eq (P : Set X) (hp : P ∈ materialPieces D) : P = D := by
    obtain ⟨x,hx,rfl⟩ := hp
    exact Subset.antisymm (connectedComponentIn_subset _ _)
      (hd.subset_connectedComponentIn hx Subset.rfl)
  exact fun A B a b => (eq A a).trans (eq B b).symm

/-- Project a finite physical sublist to its mandatory carrier and record all
nonempty outside choices. The sublist need not contain every possible pair. -/
theorem required_filling_choices {W : Set X} (hr : Regular r) (hw : W ∈ r.fiber)
    (hp : P ∈ materialPieces W) (required : ∀ J ∈ r.fiber, J ⊆ W → (J ∩ P).Nonempty)
    (pMatch : P ∈ r.fiber) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (small : ∀ D ∈ S, Small D) (inside : ∀ D ∈ S, D ⊆ W) : FillingChoices r W P S := by
  let T := properFillings S P
  let R := optionalPieces S P
  have pW := part_le hp
  have shape := hr.shape W hw
  have p := Data.field_spec pMatch
  have projected (D : Set X) (hd : D ∈ S) : D ∩ P ∈ r.fiber := by
    have ex := Data.exchange_piece hw shape pMatch (valid D hd) pW (inside D hd) hp
    simpa [replace] using ex
  have proper (K : Set X) (hk : K ∈ T) : K ⊂ P := by
    obtain ⟨ne,mem⟩ := Finset.mem_erase.mp hk
    obtain ⟨D,_,rfl⟩ := Finset.mem_image.mp mem
    exact lt_of_le_of_ne inter_subset_right ne
  have vT (K : Set X) (hk : K ∈ T) : K ∈ r.fiber := by
    obtain ⟨D,hd,rfl⟩ := Finset.mem_image.mp (Finset.mem_erase.mp hk).2
    exact projected D hd
  have across (D : Set X) (hd : D ∈ S) (out : ¬ D ⊆ P) :
      IsConnected (D ∩ P) ∧ IsClosed (D \ P) ∧ IsConnected (D \ P) := by
    have eq := grid_split hp (inside D hd) (small D hd) (required D (valid D hd) (inside D hd))
      (Set.diff_nonempty.mpr out)
    have c := (Data.field_spec (valid D hd)).closed
    exact ⟨(grid_piece_properties c (by rw [eq]; simp : D ∩ P ∈ materialPieces D)).2,
      grid_piece_properties c (by rw [eq]; simp)⟩
  have ns (D : Set X) (hd : D ∈ S) (out : ¬ D ⊆ P) : ¬ Single D := by
    have eq := grid_split hp (inside D hd) (small D hd) (required D (valid D hd) (inside D hd))
      (Set.diff_nonempty.mpr out)
    have diff : D ∩ P ≠ D \ P := by
      obtain ⟨x,hx⟩ := Set.diff_nonempty.mpr out
      exact fun he => hx.2 (show x ∈ D ∩ P from he.symm ▸ hx).2
    unfold Single
    rw [eq,Set.encard_pair diff]
    decide
  have smT (K : Set X) (hk : K ∈ T) : Small K := by
    obtain ⟨D,hd,rfl⟩ := Finset.mem_image.mp (Finset.mem_erase.mp hk).2
    by_cases sub : D ⊆ P
    · rw [Set.inter_eq_left.mpr sub]
      exact small D hd
    have conn := (across D hd sub).1
    exact ⟨conn.nonempty,(single_of_connected conn.2).trans (by decide : (1:ENat) ≤ 2)⟩
  have pieces (Q : Set X) (hq : Q ∈ R) : IsClosed Q ∧ IsConnected Q ∧ Disjoint Q P ∧ Q ⊆ W := by
    obtain ⟨ne,mem⟩ := Finset.mem_erase.mp hq
    obtain ⟨D,hd,rfl⟩ := Finset.mem_image.mp mem
    have prop := (across D hd fun sub => ne (Set.diff_eq_empty.mpr sub)).2
    exact ⟨prop.1,prop.2,Set.disjoint_left.mpr (fun _ hx => hx.2),diff_subset.trans (inside D hd)⟩
  have adds (Q : Set X) (hq : Q ∈ R) (M : Set X) (hm : M ∈ r.fiber) (sub : M ⊆ P) : M ∪ Q ∈ r.fiber := by
    obtain ⟨D,hd,rfl⟩ := Finset.mem_image.mp (Finset.mem_erase.mp hq).2
    have ex := Data.exchange_piece hw shape (valid D hd) hm (inside D hd) (sub.trans pW) hp
    rwa [replace,Set.inter_eq_left.mpr sub,union_comm] at ex
  have pconn := (grid_piece_properties (Data.field_spec hw).closed hp).2
  have pair (Q : Set X) (hq : Q ∈ R) : MaterialPair r.fiber P Q := by
    obtain ⟨qclosed,qconn,dis,_⟩ := pieces Q hq
    have eq := grid_union_pieces p.closed qclosed pconn qconn dis.symm
    refine ⟨?_,adds Q hq P pMatch Subset.rfl,by rw [eq]; simp,by rw [eq]; simp⟩
    intro same
    obtain ⟨x,hx⟩ := pconn.nonempty
    exact Set.disjoint_left.mp dis (same ▸ hx) hx
  have projMem (D : Set X) (hd : D ∈ S) : D ∩ P = P ∨ D ∩ P ∈ T := by
    by_cases eq : D ∩ P = P
    · exact Or.inl eq
    exact Or.inr (Finset.mem_erase.mpr ⟨eq,Finset.mem_image_of_mem _ hd⟩)
  have singlesSub : singles S ⊆ insert P (singles T) := by
    intro D hd
    obtain ⟨s,sing⟩ := Finset.mem_filter.mp hd
    have sub : D ⊆ P := by_contra fun out => ns D s out sing
    have which := projMem D s
    rw [Set.inter_eq_left.mpr sub] at which
    exact Finset.mem_insert.mpr (which.imp_right (fun ht => Finset.mem_filter.mpr ⟨ht,sing⟩))
  let pairs := (R ×ˢ insert P (singles T)).image (fun z => z.2 ∪ z.1)
  have listSub : S ⊆ insert P T ∪ pairs := by
    intro D hd
    have which := projMem D hd
    by_cases sub : D ⊆ P
    · rw [Set.inter_eq_left.mpr sub] at which
      exact Finset.mem_union_left _ (Finset.mem_insert.mpr which)
    have insideChoice : D ∩ P ∈ insert P (singles T) := Finset.mem_insert.mpr
      (which.imp_right fun h => Finset.mem_filter.mpr ⟨h,single_of_connected (across D hd sub).1.2⟩)
    have outsideChoice : D \ P ∈ R := Finset.mem_erase.mpr
      ⟨(Set.diff_nonempty.mpr sub).ne_empty,Finset.mem_image_of_mem _ hd⟩
    have e : (D ∩ P) ∪ (D \ P) = D := by ext x; simp
    exact Finset.mem_union_right _ (Finset.mem_image.mpr
      ⟨(D \ P,D ∩ P),Finset.mem_product.mpr ⟨outsideChoice,insideChoice⟩,e⟩)
  have pairCount : pairs.card ≤ R.card*((singles T).card+1) := by
    apply Finset.card_image_le.trans
    rw [Finset.card_product]
    exact Nat.mul_le_mul_left _ (Finset.card_insert_le _ _)
  refine ⟨vT,smT,proper,p.exterior.subset_connectedComponentIn p.outside
    (fun _ hx D hd hy => hx ((proper D hd).subset hy)),
    proper_fillings_step hr pMatch pconn.2 vT proper,
    pieces,adds,pair,(Finset.card_le_card singlesSub).trans (Finset.card_insert_le _ _),?_⟩
  exact (Finset.card_le_card listSub).trans ((Finset.card_union_le _ _).trans
    (Nat.add_le_add (Finset.card_insert_le _ _) pairCount))

end MaterialGraph
end Schiffer.FiniteList
