import FiniteCompleteHull

/-!
# Connected rivals of a crossing owner

A free singleton enclosed by an owner group permits deletion of its common
nonmatching component. If every free singleton extends outside that enclosure,
exposed fluid steps instead charge one chamber per such singleton.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S G T : Finset (Set X)} {P J M : Set X} {q : X} {k : ℕ}

/-- A connected rival hidden in the owner enclosure gives every owner a distinct
free match by deleting the common component. -/
theorem hidden_single_owner_count (hr : Regular r) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (hq : q ∈ frontier (sea r.anchor S)) (hp : P ∈ ownerPieces S q)
    (hns : P ∉ singles S) (hj : J ∈ singles (free S q))
    (inside : J ⊆ (sea r.anchor (ownerGroup S q P))ᶜ) :
    (ownerGroup S q P).card ≤ (free S q).card := by
  let G := ownerGroup S q P
  obtain ⟨D,hd,eq⟩ := Finset.mem_image.mp hp
  have hdG : D ∈ G := mem_ownerGroup.mpr ⟨hd,eq⟩
  obtain ⟨hdS,hqD⟩ := mem_owners.mp hd
  have shape := hr.shape D (valid D hdS)
  have pieces (K : Set X) (hk : K ∈ G) : connectedComponentIn K q = P := (mem_ownerGroup.mp hk).2
  have sub (K : Set X) (hk : K ∈ G) : P ⊆ K := pieces K hk ▸ connectedComponentIn_subset K q
  have hcl := frontier_subset_closure hq
  have collar : P ⊆ interior (P ∪ sea r.anchor G) := outside_collar
    (fun K hk => hr.shape K (valid K (ownerGroup_sub hk))) hdG
    (wall_of_owner hdS shape.closed hcl hqD) (closure_mono (sea_anti _ ownerGroup_sub) hcl) pieces
  obtain ⟨hjF,one⟩ := Finset.mem_filter.mp hj
  have hjv := valid J (mem_free.mp hjF).1
  have miss : Disjoint J P := by
    apply Set.disjoint_left.mpr
    intro x hxJ hxP
    have eqOn (y : X) (hy : y ∈ J) : y ∈ interior (P ∪ sea r.anchor G) ↔ y ∈ P :=
      ⟨fun h => (interior_subset h).resolve_right (inside hy),fun h => collar h⟩
    have enclosed := propagate one.preconnected isOpen_interior (eq ▸ closed_piece shape.closed hqD)
      hxJ (collar hxP) eqOn
    have jp : J ⊆ P := fun y hy => (eqOn y hy).mp (enclosed hy)
    have matchP := Data.upper_insert hjv (valid D hdS) (jp.trans (sub D hdG)) shape hqD
    rw [eq,Set.union_eq_right.mpr jp] at matchP
    exact hns (Finset.mem_filter.mpr ⟨full.closed_down hdS matchP (sub D hdG),
      Single.of_piece (D:=D) ⟨q,hqD,eq⟩⟩)
  have deletion (K : Set X) : replace P J K = K \ P := by
    simp [replace,Set.disjoint_iff_inter_eq_empty.mp miss]
  have maps : G.image (fun K => K \ P) ⊆ free S q := by
    intro L hl
    obtain ⟨K,hk,rfl⟩ := Finset.mem_image.mp hl
    have hkS := ownerGroup_sub hk
    have hKq := (mem_owners.mp (mem_ownerGroup.mp hk).1).2
    have pair : sea r.anchor G ⊆ sea r.anchor {K,J} := by
      apply sea_conn.subset_connectedComponentIn
        (Data.far_sea (fun E he => valid E (ownerGroup_sub he)) r.remote)
      intro x hx E he
      rcases Finset.mem_insert.mp he with rfl | he
      · exact sea_sub hx _ hk
      obtain rfl := Finset.mem_singleton.mp he
      exact fun hj' => inside hj' hx
    have replaced := Data.replacement (valid K hkS) hjv (hr.shape K (valid K hkS)) hKq
      (pieces K hk) (collar.trans (interior_mono (union_subset_union_right _ pair)))
    rw [deletion] at replaced
    exact mem_free.mpr ⟨full.closed_down hkS replaced diff_subset,
      fun h => h.2 (eq ▸ mem_connectedComponentIn hqD)⟩
  have inj : Set.InjOn (fun K => K \ P) ↑G := by
    intro K hk L hl same
    apply replace_inj (sub K hk) (sub L hl) (J:=J)
    simpa only [deletion] using same
  exact (Finset.card_image_of_injOn inj).ge.trans (Finset.card_le_card maps)

/-- An exposed patch in the sea of the fixed family retains every member
of that family on the free branch. -/
private theorem split_in_fixed_sea (hr : Regular r)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (sub : G ⊆ S) (keep : G.Nonempty)
    (out : ∃ D ∈ S, ¬ D ⊆ (sea r.anchor G)ᶜ) :
    ∃ q ∈ sea r.anchor G, Split r S q := by
  have closed := Data.closed_family valid
  have op := sea_open r.anchor closed
  have vg : ∀ D ∈ G, D ∈ r.fiber := fun D hd => valid D (sub hd)
  have opG := sea_open r.anchor (Data.closed_family vg)
  have start : ∃ x ∈ frontier (sea r.anchor S), x ∈ sea r.anchor G := by
    by_contra none
    have incl : sea r.anchor G ⊆ sea r.anchor S := no_cross sea_conn op
      ⟨r.anchor,Data.far_sea vg r.remote,Data.far_sea valid r.remote⟩
      (fun x hx hg => none ⟨x,hx,hg⟩)
    obtain ⟨D,hd,hn⟩ := out
    exact hn (fun _ hx hs => sea_sub (incl hs) D hd hx)
  obtain ⟨x,hx,hxG⟩ := start
  have ex : ∃ n : ℕ, ∃ y ∈ frontier (sea r.anchor S), y ∈ sea r.anchor G ∧
      (owners S y).card = n := ⟨_,x,hx,hxG,rfl⟩
  obtain ⟨q,hq,hqG,hmin⟩ := Nat.find_spec ex
  have near : ∀ᶠ y in 𝓝 q, y ∈ fluid (free S q) :=
    (fluid_open (fun D hd => closed D (mem_free.mp hd).1)).mem_nhds
      (fun D hd => (mem_free.mp hd).2)
  have stable : ∀ᶠ y in 𝓝 q, y ∈ frontier (sea r.anchor S) → owners S y = owners S q := by
    filter_upwards [near,opG.mem_nhds hqG] with y hy hyG hyf
    apply Finset.eq_of_subset_of_card_le _ (hmin.le.trans (Nat.find_min' ex ⟨y,hyf,hyG,rfl⟩))
    intro D hd
    obtain ⟨hdS,hyD⟩ := mem_owners.mp hd
    exact mem_owners.mpr ⟨hdS,by_contra fun hn => hy D (mem_free.mpr ⟨hdS,hn⟩) hyD⟩
  obtain ⟨K,hK,hqK⟩ := occupied_frontier closed hq
  obtain ⟨J,hJ⟩ := keep
  refine ⟨q,hqG,valid,hq,⟨K,mem_owners.mpr ⟨hK,hqK⟩⟩,
    ⟨J,mem_free.mpr ⟨sub hJ,sea_sub hqG J hJ⟩⟩,?_⟩
  intro D hd
  obtain ⟨hdS,hqD⟩ := mem_owners.mp hd
  have hcl := frontier_subset_closure hq
  have hw := wall_of_owner hdS (closed D hdS) hcl hqD
  obtain ⟨W,hwq,hW,conn⟩ := (hr.shape D (valid D hdS)).localFluid q hw _ stable
  obtain ⟨y,hyw,hys⟩ := mem_closure_iff_nhds.mp hcl W hwq
  have inside : W ∩ Dᶜ ⊆ sea r.anchor S := by
    apply no_cross conn op ⟨y,⟨hyw,sea_sub hys D hdS⟩,hys⟩
    rintro z hz ⟨hzw,hzD⟩
    exact hzD (mem_owners.mp ((hW hzw hz).symm ▸ hd : D ∈ owners S z)).2
  filter_upwards [hwq] with z hz
  exact ⟨fun hn => inside ⟨hz,hn⟩,fun hy => sea_sub hy D hdS⟩

/-- Each protruding singleton pays for a distinct chamber outside the
fixed family. At an exposed patch two singleton owners would coincide. -/
theorem exterior_single_charges (hr : Regular r) (hk : IsCompact r.region)
    (hc : ∀ D ∈ r.fiber, (chambers (r.field D)).Finite)
    (valid : ∀ D ∈ G ∪ T, D ∈ r.fiber) (keep : G.Nonempty)
    (one : ∀ D ∈ T, Single D) (out : ∀ D ∈ T, ¬ D ⊆ (sea r.anchor G)ᶜ)
    (hm : M ∈ r.fiber) (inside : M ⊆ (sea r.anchor G)ᶜ) :
    (inPiece r M (sea r.anchor G)ᶜ).ncard + T.card ≤
      (inPiece r M (sea r.anchor (G ∪ T))ᶜ).ncard := by
  induction n : T.card using Nat.strong_induction_on generalizing T with
  | h n ih =>
    rcases T.eq_empty_or_nonempty with rfl | ⟨J,hJ⟩
    · simp [← n]
    obtain ⟨q,hq,split⟩ := split_in_fixed_sea hr valid Finset.subset_union_left keep
      ⟨J,Finset.mem_union_right _ hJ,out J hJ⟩
    obtain ⟨D,hd⟩ := split.wall
    have inT {K} (hK : K ∈ owners (G ∪ T) q) : K ∈ T :=
      (Finset.mem_union.mp (mem_owners.mp hK).1).resolve_left
        (fun h => sea_sub hq K h (mem_owners.mp hK).2)
    have hD := inT hd
    have unique {K} (hK : K ∈ owners (G ∪ T) q) : K = D := by
      have e := split.piece hr hK hd
      rwa [(one _ (inT hK)).component (mem_owners.mp hK).2,
        (one _ hD).component (mem_owners.mp hd).2] at e
    have child : free (G ∪ T) q = G ∪ T.erase D := by
      ext K
      constructor
      · intro hK
        obtain ⟨hmK,hqK⟩ := mem_free.mp hK
        rcases Finset.mem_union.mp hmK with hg | ht
        · exact Finset.mem_union_left _ hg
        · exact Finset.mem_union_right _ (Finset.mem_erase.mpr
            ⟨fun e => hqK (e ▸ (mem_owners.mp hd).2),ht⟩)
      · intro hK
        rcases Finset.mem_union.mp hK with hg | ht
        · exact mem_free.mpr ⟨Finset.mem_union_left _ hg,sea_sub hq _ hg⟩
        · obtain ⟨hne,ht⟩ := Finset.mem_erase.mp ht
          have inS := Finset.mem_union_right G ht
          exact mem_free.mpr ⟨inS,fun h => hne (unique (mem_owners.mpr ⟨inS,h⟩))⟩
    have step := free_step valid split.front
    rw [child] at step
    have charge := ih (T.erase D).card ((Finset.card_erase_lt_of_mem hD).trans_eq n)
      step.valid (fun K h => one K (Finset.mem_of_mem_erase h))
      (fun K h => out K (Finset.mem_of_mem_erase h)) rfl
    have le := step.strict_budget hr hk hc valid hm
      (inside.trans (compl_subset_compl.mpr (sea_anti _ Finset.subset_union_left)))
    change (inPiece r M (sea r.anchor (G ∪ T.erase D))ᶜ).ncard + 1 ≤
      (inPiece r M (sea r.anchor (G ∪ T))ᶜ).ncard at le
    have eq := Finset.card_erase_add_one hD
    omega

/-- For a nonmatching owner component, a hidden free singleton bounds the group
by the free count. Otherwise the free singletons consume an equal number of
units of the retained budget before the binary count of the owners. -/
theorem owner_group_hidden_or_exterior (hr : Regular r) (hk : IsCompact r.region)
    (hf : r.fiber.Finite) (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (full : Full r S) (hq : q ∈ frontier (sea r.anchor S))
    (hp : P ∈ ownerPieces S q) (hns : P ∉ singles S) (cap : HullBudget r (retain S q P) k) :
    (ownerGroup S q P).card ≤ (free S q).card ∨
      (singles (free S q)).card ≤ k ∧
        (ownerGroup S q P).card ≤ 2^(k-(singles (free S q)).card) := by
  let G := ownerGroup S q P
  let T := singles (free S q)
  by_cases hidden : ∃ J ∈ T, J ⊆ (sea r.anchor G)ᶜ
  · obtain ⟨J,hJ,inside⟩ := hidden
    exact Or.inl (hidden_single_owner_count hr valid full hq hp hns hJ inside)
  have out (J : Set X) (hj : J ∈ T) : ¬ J ⊆ (sea r.anchor G)ᶜ := fun h => hidden ⟨J,hj,h⟩
  have sub : G ∪ T ⊆ retain S q P := Finset.union_subset_union_right (Finset.filter_subset _ _)
  have validGT (D : Set X) (hd : D ∈ G ∪ T) := valid D (retain_sub (sub hd))
  have vg (D : Set X) (hd : D ∈ G) := valid D (ownerGroup_sub hd)
  obtain ⟨D,hd,eq⟩ := Finset.mem_image.mp hp
  have hdG : D ∈ G := mem_ownerGroup.mpr ⟨hd,eq⟩
  have bound := cap.restrict hc (compl_subset_compl.mpr (sea_anti _ sub))
  have mono : (sea r.anchor G)ᶜ ⊆ (sea r.anchor (G ∪ T))ᶜ :=
    compl_subset_compl.mpr (sea_anti _ Finset.subset_union_left)
  have room (M : Set X) (hm : Minimal (· ∈ r.fiber) M) (le : M ⊆ (sea r.anchor G)ᶜ) :
      (inPiece r M (sea r.anchor G)ᶜ).ncard + T.card ≤ k :=
    (exterior_single_charges hr hk hc validGT ⟨D,hdG⟩
      (fun _ h => (Finset.mem_filter.mp h).2) out hm.1 le).trans (bound M hm (le.trans mono))
  obtain ⟨M,_,le,hm⟩ := minimal_below hf (vg D hdG)
  have cost := room M hm (le.trans (enclosed_member hdG))
  exact Or.inr ⟨by change T.card ≤ k; omega,
    inside_binary hr hk hf hc vg (fun K hK hle => Nat.le_sub_of_add_le (room K hK hle))⟩

end Schiffer.FiniteList.MaterialGraph
