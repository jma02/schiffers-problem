import FiniteVisibleCover

/-!
# Physical degree estimates for the one-wave list

All graphs here are constructed from an actual sublist. Each auxiliary
copy retains its candidate and every mark used in a cover is paid for
by a chamber in one minimal field. We allow arbitrary subfamilies while
taking minimality in the entire admissible class.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph
open DegreeGraph

variable {X : Type*} [TopologicalSpace X]
  {S A R : Finset (Set X)} {h w : ℕ} {P Q : Set X}

/-- The material hypotheses needed at a weighted comparison node. -/
structure Certificate (S : Finset (Set X)) (h : ℕ) : Prop where
  small : ∀ D ∈ S, Small D
  triangle : ∀ w, TriangleFree (graph S w)
  labels : Labels S h

theorem Certificate.degree (c : Certificate S h) (w : ℕ) :
    let T := h+w+2
    let Y := S.card + w*(singles S).card
    let D := maxDegree (graph S w)
    D ≤ T ∧ Y ≤ T*(T-D) ∧ (8 ≤ T → T^2 < 4*Y → 4*(D+1) ≤ 3*T) := by
  dsimp only
  rw [← graph_card c.small w]
  have two : ∀ e ∈ graph S w, e.card = 2 := fun _ he => edge_size c.small he
  have avoid := c.labels.avoiding c.small w
  obtain ⟨a,b⟩ := edge_count_bound two (c.triangle w) avoid
  exact ⟨a,b,dense_degree_drop two (c.triangle w) avoid⟩

theorem material_edge (pair : MaterialPair (S : Set (Set X)) P Q) (w : ℕ) :
    {Sum.inl P, Sum.inl Q} ∈ graph S w := by
  have pq : materialPieces (P ∪ Q) = {P,Q} := by
    ext B
    constructor
    · rintro ⟨x,hx,rfl⟩
      rcases hx with h | h
      · exact Or.inl (pair.component_at h)
      have eq := pair.symm.component_at h
      rw [union_comm Q P] at eq
      exact Or.inr eq
    rintro (rfl | h)
    · exact pair.leftPiece
    have eq := Set.mem_singleton_iff.mp h
    exact eq.symm ▸ pair.rightPiece
  have ns : ¬ Single (P ∪ Q) := fun s => pair.distinct
    (Set.encard_le_one_iff.mp s _ _ pair.leftPiece pair.rightPiece)
  refine Finset.mem_biUnion.mpr ⟨_,pair.valid,?_⟩
  rw [two_row ns pq]
  exact Finset.mem_singleton_self _

theorem singleton_edge (hp : P ∈ singles S) (w : ℕ) :
    {Sum.inl P, Sum.inr 0} ∈ graph S w := by
  obtain ⟨hd,s⟩ := Finset.mem_filter.mp hp
  exact Finset.mem_biUnion.mpr ⟨P,hd,(single_mem s).mpr ⟨0,Nat.zero_le _,rfl⟩⟩

/-- A connected choice and each of its possible single additions account
for distinct neighbors. At the auxiliary end of the same edge every
connected choice is a neighbor. Both sets fit in one cover. -/
theorem Certificate.partners (c : Certificate S h) (hp : P ∈ singles S)
    (additions : ∀ Q ∈ R, MaterialPair (S : Set (Set X)) P Q) :
    R.card + (singles S).card ≤ h+1 ∧ R.card + 1 ≤ maxDegree (graph S 0) := by
  let E := graph S 0
  let x : Vertex X := Sum.inl P
  let y : Vertex X := Sum.inr 0
  have hy : y ∈ neighbors E x := mem_neighbors.mpr ⟨by simp [x,y],singleton_edge hp 0⟩
  have materialSub : R.image Sum.inl ⊆ neighbors E x := by
    apply Finset.image_subset_iff.mpr
    intro Q hq
    exact mem_neighbors.mpr ⟨by simp [x,(additions Q hq).distinct],material_edge (additions Q hq) 0⟩
  have countX : R.card + 1 ≤ (neighbors E x).card := by
    have ad : insert y (R.image Sum.inl) ⊆ neighbors E x :=
      Finset.insert_subset hy materialSub
    have card := Finset.card_le_card ad
    rw [Finset.card_insert_of_notMem (by simp [y]),
      Finset.card_image_of_injective _ Sum.inl_injective] at card
    exact card
  have countY : (singles S).card ≤ (neighbors E y).card := by
    have sub : (singles S).image Sum.inl ⊆ neighbors E y := by
      apply Finset.image_subset_iff.mpr
      intro Q hq
      exact mem_neighbors.mpr ⟨by simp [y],by rw [Finset.pair_comm]; exact singleton_edge hq 0⟩
    have le := Finset.card_le_card sub
    rwa [Finset.card_image_of_injective _ Sum.inl_injective] at le
  obtain ⟨C,cov⟩ := residual_cover (c.triangle 0) (c.labels.avoiding c.small 0) hy
  have total : (neighbors E y).card + (neighbors E x).card ≤ h+0+2 :=
    (Nat.add_le_add_right (Finset.card_le_card cov.adjacent) _).trans cov.budget
  exact ⟨by omega,countX.trans (degree_le_maxDegree E x)⟩

theorem Certificate.crossing (c : Certificate S h) {n t : ℕ} (sub : A ⊆ S)
    (owners : R.card ≤ t) (hit : ∀ D ∈ S, D ∉ A → ∃ P ∈ R, P ∈ materialPieces D)
    (ht : 2 ≤ t) (cost : n+2*t = h+1)
    (child : Count n (singles A).card A.card)
    (hx : (singles S).card ≤ (singles A).card+t) (hy : S.card ≤ A.card+t*(h+1-t)) :
    Count h (singles S).card S.card :=
  MaterialGraph.crossing c.small c.triangle c.labels sub owners hit ht cost child hx hy

end Schiffer.FiniteList.MaterialGraph

namespace Schiffer.FiniteList
open MaterialGraph

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S : Finset (Set X)} {h : ℕ}

theorem WitnessBound.inside (cap : WitnessBound r S h) {M : Set X}
    (hc : (chambers (r.field M)).Finite) (hm : Minimal (· ∈ r.fiber) M)
    (sub : ∃ D ∈ S, M ⊆ D) : (insideChambers r S M).ncard ≤ h := by
  have fin : (insideChambers r S M).Finite := hc.subset fun _ b => b.1
  rw [Set.ncard_eq_toFinset_card _ fin]
  apply cap M _ _ hm
  exact ⟨hm.1,sub,fun _ b => ⟨(fin.mem_toFinset.mp b).1.1,(fin.mem_toFinset.mp b).2⟩⟩

/-- A bound on chamber witnesses supplies all the graph conditions on a
subfamily of one- and two-piece candidates. -/
theorem WitnessBound.graph (cap : WitnessBound r S h)
    (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (hs : ∀ D ∈ S, D ∈ membersAtMost r.fiber 2) : Certificate S h := by
  have valid : ∀ D ∈ S, D ∈ r.fiber := fun D hd => (hs D hd).1
  have small : ∀ D ∈ S, MaterialGraph.Small D :=
    fun D hd => ⟨nonempty D (valid D hd),(hs D hd).2⟩
  refine ⟨small,?_,labels hr hk hf hc valid small (fun M hm => cap.inside (hc M hm.1) hm)⟩
  intro w
  exact physical_triangleFree hr nonempty _ (fun _ _ he => material small valid he)
    (fun _ _ he => valid _ (dummy small he)) (fun i j => no_dummy_pair i j small)

end Schiffer.FiniteList

namespace Schiffer.Wave
open FiniteList MaterialGraph

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- The same physical chamber count supplies the weighted graph certificates
of every subfamily. The chosen minimum can have more than two components. -/
theorem classical_material_graphs (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (ha : p.classicalList.Nonempty) :
    ∃ H u, Minimal (· ∈ p.classicalList) H ∧ p.ClassicalField H u ∧
      (boundedChambers H u).Finite ∧ ∀ S : Finset (Set E),
        (∀ D ∈ S, D ∈ membersAtMost p.classicalList 2) →
        Certificate S (boundedChambers H u).ncard := by
  obtain ⟨r,eq,hr,hk,hf,ne,hc,fields⟩ := p.classical_comparison_data hn ha
  rw [eq] at ha ⊢
  obtain ⟨H,hmin,_,bound⟩ := local_witness_bound hk hf hc Subset.rfl ha
  obtain ⟨hu,he⟩ := fields H hmin.1
  refine ⟨H,r.field H,hmin,hu,?_⟩
  rw [he]
  exact ⟨hc H hmin.1,fun S hs =>
    (bound S fun D hd => (hs D hd).1).graph hr hk hf ne hc hs⟩

/-- Original open C² problem. Use the closed components as the material
labels. Closure preserves both component counts and distinct obstacles. -/
theorem open_material_graphs (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (ha : p.openList.Nonempty) :
    ∃ H u, Minimal (· ∈ p.openList) H ∧ p.ClassicalField (closure H) u ∧
      (boundedChambers (closure H) u).Finite ∧ ∀ S : Finset (Set E),
        (∀ D ∈ S, D ∈ membersAtMost (closure '' p.openList) 2) →
        Certificate S (boundedChambers (closure H) u).ncard := by
  obtain ⟨r,eq,hr,hk,hf,hc,fields⟩ := p.open_comparison_data hn ha
  have sub : closure '' p.openList ⊆ r.fiber := eq.le
  have ne : ∀ D ∈ r.fiber, D.Nonempty := by
    rw [← eq]
    rintro _ ⟨D,hd,rfl⟩
    exact hd.1.nonempty.mono subset_closure
  obtain ⟨K,hmin,_,bound⟩ := local_witness_bound hk hf hc sub (ha.image _)
  obtain ⟨H,hH,rfl⟩ := (show K ∈ closure '' p.openList from eq.symm ▸ hmin.1)
  have hm : Minimal (· ∈ p.openList) H := by
    refine ⟨hH,?_⟩
    intro J hj le
    have incl : closure H ⊆ closure J := hmin.2 (sub ⟨J,hj,rfl⟩) (closure_mono le)
    simpa only [hH.1.regular,hj.1.regular] using interior_mono incl
  obtain ⟨hu,he⟩ := fields (closure H) hmin.1
  refine ⟨H,r.field (closure H),hm,hu,?_⟩
  rw [he]
  refine ⟨hc _ hmin.1,fun S hs => ?_⟩
  apply (bound S fun D hd => (hs D hd).1).graph hr hk hf ne hc
  intro D hd
  exact ⟨sub (hs D hd).1,(hs D hd).2⟩

end Schiffer.Wave
