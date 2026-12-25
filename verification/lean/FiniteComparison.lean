import FiniteFields

/-!
# Every branch can open more fluid immediately

This variant makes the replacements *before* descending the wall branch.
They are made in the same component of every owner and use the same donor,
so the operation is injective on that child. Descendants need not belong to
the original finite subfamily. Induction is on its size, not containment.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList
variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {D J K : Set X} {S T : Finset (Set X)} {q : X}

structure Regular (r : Data X) : Prop where
  shape : ∀ D ∈ r.fiber, Shape D
  contact : ∀ D ∈ r.fiber, ∀ J ∈ r.fiber, Contact r.anchor D J

structure Step (r : Data X) (S T : Finset (Set X)) : Prop where
  valid : ∀ K ∈ T, K ∈ r.fiber
  below : ∀ K ∈ T, ∃ D ∈ S, K ⊆ D
  gain : ∃ q ∈ frontier (sea r.anchor S), q ∈ sea r.anchor T

omit [NormedAddCommGroup X] [NormedSpace ℝ X] in
theorem fluid_below (h : ∀ K ∈ T, ∃ D ∈ S, K ⊆ D) : fluid S ⊆ fluid T := by
  intro x hx K hk hxk
  obtain ⟨D,hd,hle⟩ := h K hk
  exact hx D hd (hle hxk)

theorem Step.extends_sea (h : Step r S T) : sea r.anchor S ⊆ sea r.anchor T :=
  sea_mono _ (fluid_below h.below)

theorem step_at (v : ∀ K ∈ T, K ∈ r.fiber) (le : ∀ K ∈ T, ∃ D ∈ S, K ⊆ D)
    (hq : q ∈ frontier (sea r.anchor S)) (hfree : q ∈ fluid T) : Step r S T :=
  ⟨v,le,q,hq,closure_sea (Data.closed_family v)
    (closure_mono (sea_mono _ (fluid_below le)) (frontier_subset_closure hq)) hfree⟩

theorem free_step (hs : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) : Step r S (free S q) := by
  refine step_at (fun D hd => hs D (mem_free.mp hd).1)
    (fun D hd => ⟨D,(mem_free.mp hd).1,Subset.rfl⟩) hq ?_
  exact fun D hd => (mem_free.mp hd).2

omit [NormedAddCommGroup X] [NormedSpace ℝ X] in
theorem count_split (S : Finset (Set X)) (q : X) :
    (owners S q).card + (free S q).card = S.card := by
  have dis : Disjoint (owners S q) (free S q) := Finset.disjoint_left.mpr
    fun _ hd hd' => (mem_free.mp hd').2 (mem_owners.mp hd).2
  have un : owners S q ∪ free S q = S := by
    ext D
    rw [Finset.mem_union,mem_owners,mem_free,← and_or_left]
    exact iff_of_eq (by simp [Classical.em])
  rw [← Finset.card_union_of_disjoint dis,un]

structure Split (r : Data X) (S : Finset (Set X)) (q : X) : Prop where
  valid : ∀ D ∈ S, D ∈ r.fiber
  front : q ∈ frontier (sea r.anchor S)
  wall : (owners S q).Nonempty
  gap : (free S q).Nonempty
  patch : ∀ D ∈ owners S q, ∀ᶠ y in 𝓝 q, y ∉ D ↔ y ∈ sea r.anchor S

theorem split_exists (hr : Regular r) (hs : ∀ D ∈ S, D ∈ r.fiber) (hn : 1 < S.card) :
    ∃ q, Split r S q := by
  obtain ⟨q,hq,hw,hf,hp⟩ := exposed_patch (fun D hd => hr.shape D (hs D hd))
    (Data.far_fluid hs r.remote) hn
  exact ⟨q,hs,hq,hw,hf,hp⟩

theorem Split.piece (s : Split r S q) (hr : Regular r)
    (hd : D ∈ owners S q) (hj : J ∈ owners S q) :
    connectedComponentIn D q = connectedComponentIn J q := by
  obtain ⟨hd',hqd⟩ := mem_owners.mp hd
  obtain ⟨hj',hqj⟩ := mem_owners.mp hj
  have d := s.valid D hd'
  have j := s.valid J hj'
  have md := Data.field_spec d
  have mj := Data.field_spec j
  have hcl := frontier_subset_closure s.front
  exact same_piece (hr.shape D d) (hr.shape J j) md.outside mj.outside
    (wall_of_owner hd' md.closed hcl hqd) (wall_of_owner hj' mj.closed hcl hqj)
    (localSides_of_patch hd' hj' (s.patch D hd) (s.patch J hj))
    (hr.contact D d J j) (hr.contact J j D d)

/-- The owner branch has the original number of owners. Either removing
the other branch alone opens more fluid, or all owners can be modified at
one common component, exposing the splitting point itself. -/
theorem Split.owner_replacement (s : Split r S q) (hr : Regular r) (hd : D ∈ owners S q) :
    ∃ J, Step r S ((owners S q).image (replace (connectedComponentIn D q) J)) ∧
      ((owners S q).image (replace (connectedComponentIn D q) J)).card = (owners S q).card := by
  have sv := s.valid
  have ow : owners S q ⊆ S := Finset.filter_subset _ _
  have hov : ∀ D ∈ owners S q, D ∈ r.fiber := fun D hd => sv D (ow hd)
  let B := connectedComponentIn D q
  have allB : ∀ K ∈ owners S q, connectedComponentIn K q = B :=
    fun _ hk => s.piece hr hk hd
  have subB (K : Set X) (hk : K ∈ owners S q) : B ⊆ K := by
    rw [← allB K hk]
    exact connectedComponentIn_subset K q
  have incl := sea_anti r.anchor ow
  by_cases same : sea r.anchor S = sea r.anchor (owners S q)
  case neg =>
    -- Retaining the owners already opens fluid. Installing B itself
    -- leaves every owner untouched.
    have ident : ∀ K ∈ owners S q, replace B B K = id K := by
      intro K hk
      refine Subset.antisymm (replace_sub (subB K hk)) ?_
      intro x hx
      by_cases hb : x ∈ B
      · exact Or.inr ⟨hb,hb⟩
      · exact Or.inl ⟨hx,hb⟩
    refine ⟨B,?_⟩
    rw [Finset.image_congr ident, Finset.image_id]
    refine ⟨⟨hov, fun D hd => ⟨D,ow hd,Subset.rfl⟩,?_⟩,rfl⟩
    by_contra hn
    have ha := Data.far_sea sv r.remote
    exact same (Subset.antisymm incl (no_cross sea_conn
      (sea_open _ (Data.closed_family sv)) ⟨_,incl ha,ha⟩
      (fun x hx hx' => hn ⟨x,hx,hx'⟩)))
  obtain ⟨J,hj⟩ := s.gap
  have hcl := frontier_subset_closure s.front
  have collar := outside_collar (fun K hk => hr.shape K (hov K hk)) hd
    (wall_of_owner (ow hd) (Data.field_spec (hov D hd)).closed hcl (mem_owners.mp hd).2)
    (closure_mono incl hcl) allB
  have hj' := (mem_free.mp hj).1
  have hjv := sv J hj'
  have new (K : Set X) (hk : K ∈ owners S q) : replace B J K ∈ r.fiber := by
    have sub : ({K,J} : Finset (Set X)) ⊆ S := by
      intro L hl
      simp only [Finset.mem_insert, Finset.mem_singleton] at hl
      rcases hl with rfl | rfl
      · exact ow hk
      · exact hj'
    have tail : sea r.anchor (owners S q) ⊆ sea r.anchor {K,J} :=
      same ▸ sea_anti r.anchor sub
    exact Data.replacement (hov K hk) hjv (hr.shape K (hov K hk)) (mem_owners.mp hk).2
      (allB K hk) (collar.trans (interior_mono (union_subset_union_right _ tail)))
  have inj : Set.InjOn (replace B J) ↑(owners S q) :=
    fun _ hx _ hy he => replace_inj (subB _ hx) (subB _ hy) he
  refine ⟨J,?_,Finset.card_image_of_injOn inj⟩
  apply step_at _ _ s.front
  · intro T ht
    obtain ⟨K,hk,rfl⟩ := Finset.mem_image.mp ht
    exact replace_free (mem_connectedComponentIn (mem_owners.mp hd).2) (mem_free.mp hj).2
  · intro T ht
    obtain ⟨K,hk,rfl⟩ := Finset.mem_image.mp ht
    exact new K hk
  · intro T ht
    obtain ⟨K,hk,rfl⟩ := Finset.mem_image.mp ht
    exact ⟨K,ow hk,replace_sub (subB K hk)⟩

theorem Split.owner_step (s : Split r S q) (hr : Regular r) :
    ∃ T, Step r S T ∧ T.card = (owners S q).card := by
  obtain ⟨D,hd⟩ := s.wall
  obtain ⟨J,ht,he⟩ := s.owner_replacement hr hd
  exact ⟨_,ht,he⟩

/-- Follow a larger branch. The size can drop by at most a factor of two. -/
theorem binary_step (hr : Regular r) (hs : ∀ D ∈ S, D ∈ r.fiber) (hn : 1 < S.card) :
    ∃ T, Step r S T ∧ T.Nonempty ∧ T.card < S.card ∧ S.card ≤ 2 * T.card := by
  obtain ⟨q,s⟩ := split_exists hr hs hn
  have card := count_split S q
  have hp := s.wall.card_pos
  have hp' := s.gap.card_pos
  by_cases h : (owners S q).card ≤ (free S q).card
  · exact ⟨_,free_step hs s.front,s.gap,by omega,by omega⟩
  obtain ⟨T,ht,he⟩ := s.owner_step hr
  exact ⟨T,ht,Finset.card_pos.mp (by omega),by omega,by omega⟩

/-- With connected material every wall owner equals its shared component. -/
theorem connected_step (hr : Regular r) (hs : ∀ D ∈ S, D ∈ r.fiber)
    (hc : ∀ D ∈ S, IsPreconnected D) (hn : 1 < S.card) :
    ∃ T, Step r S T ∧ T.Nonempty ∧ T ⊆ S ∧ S.card = T.card + 1 := by
  obtain ⟨q,s⟩ := split_exists hr hs hn
  have le : (owners S q).card ≤ 1 := by
    apply Finset.card_le_one.mpr
    intro D hd J hj
    obtain ⟨hd',hqd⟩ := mem_owners.mp hd
    obtain ⟨hj',hqj⟩ := mem_owners.mp hj
    have eq := s.piece hr hd hj
    rwa [(hc D hd').connectedComponentIn hqd,(hc J hj').connectedComponentIn hqj] at eq
  have hsum := count_split S q
  have pos := s.wall.card_pos
  exact ⟨_,free_step hs s.front,s.gap,Finset.filter_subset _ _,by omega⟩

end Schiffer.FiniteList
