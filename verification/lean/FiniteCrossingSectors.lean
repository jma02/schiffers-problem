import FiniteLocalCover

/-!
# The free branch at a crossing

Each pair consisting of one owner and a match inside the free enclosure
defines a filled comparison. Its membership is constant on every chamber
of that match. Thus open material sign patterns at the crossing charge
distinct chambers in the gain of the free branch.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList
open ChamberCost

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S : Finset (Set X)} {q : X} {M D B : Set X}

/-- A zero frontier separates entire nonzero chambers even if the raw
common fluid has pockets disjoint from the anchored sea. -/
theorem chamber_mem_sea_iff (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hm : M ∈ r.fiber) (sub : sea r.anchor S ⊆ Mᶜ) (hb : IsChamber (r.field M) B)
    {x y : X} (hx : x ∈ B) (hy : y ∈ B) :
    x ∈ sea r.anchor S ↔ y ∈ sea r.anchor S := by
  obtain ⟨z,_,rfl⟩ := hb
  have same {v : X} (hv : v ∈ connectedComponentIn {w | r.field M w ≠ 0} z)
      (hs : v ∈ sea r.anchor S) :
      connectedComponentIn {w | r.field M w ≠ 0} z ⊆ sea r.anchor S :=
    no_cross isPreconnected_connectedComponentIn (sea_open _ (Data.closed_family valid))
      ⟨v,hv,hs⟩ (fun w hw hB => (connectedComponentIn_subset _ _ hB)
        (Data.zero_frontier valid (Data.field_spec hm) sub hw))
  exact ⟨fun h => same hx h hy, fun h => same hy h hx⟩

theorem crossing_free_sea_nhds (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) : sea r.anchor (free S q) ∈ 𝓝 q := by
  have v : ∀ D ∈ free S q, D ∈ r.fiber := fun D hd => valid D (mem_free.mp hd).1
  exact (sea_open _ (Data.closed_family v)).mem_nhds
    (closure_sea (Data.closed_family v)
      (closure_mono (sea_anti _ (Finset.filter_subset _ _)) (frontier_subset_closure hq))
      (fun J hj => (mem_free.mp hj).2))

/-- The fluid side of an owner near the contact belongs to the anchored
pair sea. The other member of the pair can be any match in the free
enclosure, including a minimum absent from the original subfamily. -/
theorem crossing_pair_sea_germ (hr : Regular r) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) (hd : D ∈ owners S q)
    (hfree : sea r.anchor (free S q) ⊆ Mᶜ) :
    ∀ᶠ x in 𝓝 q, x ∈ sea r.anchor {M,D} ↔ x ∉ D := by
  obtain ⟨hdS,hqD⟩ := mem_owners.mp hd
  have shape := hr.shape D (valid D hdS)
  obtain ⟨W,hW,hsub,hconn⟩ := shape.localFluid q
    (wall_of_owner hdS shape.closed (frontier_subset_closure hq) hqD)
    _ (crossing_free_sea_nhds valid hq)
  have incl : sea r.anchor S ⊆ sea r.anchor {M,D} := by
    apply sea_conn.subset_connectedComponentIn (Data.far_sea valid r.remote)
    intro x hx K hK
    rcases Finset.mem_insert.mp hK with rfl | hK
    · exact hfree (sea_anti _ (Finset.filter_subset _ _) hx)
    · obtain rfl := Finset.mem_singleton.mp hK
      exact sea_sub hx _ hdS
  obtain ⟨z,hzW,hz⟩ := mem_closure_iff_nhds.mp (frontier_subset_closure hq) _ hW
  have side : W ∩ Dᶜ ⊆ sea r.anchor {M,D} := by
    unfold sea
    rw [connectedComponentIn_eq (incl hz)]
    apply hconn.subset_connectedComponentIn ⟨hzW,sea_sub hz _ hdS⟩
    rintro x ⟨hx,hn⟩ K hK
    rcases Finset.mem_insert.mp hK with rfl | hK
    · exact hfree (hsub hx)
    · obtain rfl := Finset.mem_singleton.mp hK
      exact hn
  exact (show ∀ᶠ x in 𝓝 q, x ∈ W from hW).mono fun x hx => ⟨fun h => sea_sub h D (by simp), fun h => side ⟨hx,h⟩⟩

/-- Every neighborhood of the common wall contains a nonempty open region
on which precisely the owners indexed by `P` contain the point. -/
def CrossingPattern {ι : Type*} (q : X) (wall : ι → Set X) (P : Set ι) : Prop :=
  q ∈ closure (interior {x | ∀ i, x ∈ wall i ↔ i ∈ P})

/-- Charge each distinct material pattern to a different chamber of the same
field. Only the all-fluid pattern must be omitted. -/
theorem accessible_pattern_chambers {ι : Type*} [Finite ι] {wall : ι → Set X}
    {T : Finset (Set X)} (sub : T ⊆ S) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (ownersAt : ∀ i, wall i ∈ owners S q)
    (hm : M ∈ r.fiber) (hfree : sea r.anchor T ⊆ Mᶜ)
    (P : Finset (Set ι)) (hn : ∀ p ∈ P, p.Nonempty)
    (hp : ∀ p ∈ P, CrossingPattern q wall p)
    (access : ∀ p ∈ P, ∀ᶠ x in 𝓝 q, (∀ i, x ∈ wall i ↔ i ∈ p) →
      x ∈ sea r.anchor T ∧ ∀ i, x ∈ sea r.anchor {M, wall i} ↔ x ∉ wall i) :
    ∃ C : Finset (Set X), C.card = P.card ∧ ∀ B ∈ C, IsChamber (r.field M) B ∧
      B ⊆ interior (sea r.anchor S)ᶜ ∩ sea r.anchor T := by
  let child := sea r.anchor T
  let pair := fun i => sea r.anchor {M, wall i}
  have vchild : ∀ D ∈ T, D ∈ r.fiber := fun D hd => valid D (sub hd)
  have vpair (i : ι) : ∀ D ∈ ({M,wall i} : Finset _), D ∈ r.fiber := by
    intro D hd
    simp only [Finset.mem_insert, Finset.mem_singleton] at hd
    rcases hd with rfl | rfl
    · exact hm
    · exact valid _ (mem_owners.mp (ownersAt i)).1
  have pick (p : ↑P) : ∃ B : Set X, IsChamber (r.field M) B ∧
      B ⊆ interior (sea r.anchor S)ᶜ ∩ child ∧
      ∀ y ∈ B, ∀ i, y ∈ pair i ↔ i ∉ p.val := by
    let U := interior {x | (∀ i, x ∈ wall i ↔ i ∈ p.val) →
      x ∈ child ∧ ∀ i, x ∈ pair i ↔ x ∉ wall i}
    let V := interior {x | ∀ i, x ∈ wall i ↔ i ∈ p.val}
    have meet : (U ∩ V).Nonempty := mem_closure_iff.mp (hp p.val p.property)
      U isOpen_interior (mem_interior_iff_mem_nhds.mpr (access p.val p.property))
    have hsub : U ∩ V ⊆ Mᶜ := fun _ h => hfree (interior_subset h.1 (interior_subset h.2)).1
    obtain ⟨x,⟨hxU,hxV⟩,hx⟩ := (Data.field_spec hm).nonzero_in
      (isOpen_interior.inter isOpen_interior) meet hsub
    have near := interior_subset hxU (interior_subset hxV)
    let B := connectedComponentIn {w | r.field M w ≠ 0} x
    have hb : IsChamber (r.field M) B := ⟨x,hx,rfl⟩
    have hxB : x ∈ B := mem_connectedComponentIn hx
    have cst (y) (hy : y ∈ B) (i) : y ∈ pair i ↔ i ∉ p.val :=
      (chamber_mem_sea_iff (vpair i) hm (fun _ h => sea_sub h M (by simp)) hb hy hxB).trans
        ((near.2 i).trans ((interior_subset hxV i).not))
    obtain ⟨i,hi⟩ := hn p.val p.property
    have outside : B ⊆ (sea r.anchor S)ᶜ := by
      intro y hy hs
      have parentSub := sea_anti r.anchor sub
      have hsx := (chamber_mem_sea_iff valid hm (parentSub.trans hfree) hb hy hxB).mp hs
      exact sea_sub hsx _ (mem_owners.mp (ownersAt i)).1 ((interior_subset hxV i).mpr hi)
    exact ⟨B,hb,subset_inter (interior_maximal outside (hb.isOpen (Data.field_spec hm).continuous))
      (fun y hy => (chamber_mem_sea_iff vchild hm hfree hb hxB hy).mp
        near.1),cst⟩
  choose B hB location signs using pick
  have inj : Function.Injective B := by
    intro p s he
    obtain ⟨y,hy⟩ := (hB p).nonempty
    apply Subtype.ext
    ext i
    exact not_iff_not.mp ((signs p y hy i).symm.trans (signs s y (he ▸ hy) i))
  refine ⟨Finset.univ.image B,by simp [Finset.card_image_of_injective _ inj],?_⟩
  intro A hA
  obtain ⟨p,_,rfl⟩ := Finset.mem_image.mp hA
  exact ⟨hB p,location p⟩

/-- In the free branch all nonempty material patterns are accessible. -/
theorem crossing_pattern_chambers {ι : Type*} [Finite ι] {wall : ι → Set X}
    (hr : Regular r) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) (ownersAt : ∀ i, wall i ∈ owners S q)
    (hm : M ∈ r.fiber) (hfree : sea r.anchor (free S q) ⊆ Mᶜ)
    (P : Finset (Set ι)) (hn : ∀ p ∈ P, p.Nonempty)
    (hp : ∀ p ∈ P, CrossingPattern q wall p) :
    ∃ C : Finset (Set X), C.card = P.card ∧ ∀ B ∈ C, IsChamber (r.field M) B ∧
      B ⊆ interior (sea r.anchor S)ᶜ ∩ sea r.anchor (free S q) := by
  refine accessible_pattern_chambers (Finset.filter_subset _ _) valid ownersAt hm hfree P hn hp ?_
  intro p _
  have germ := Filter.eventually_all.mpr fun i =>
    crossing_pair_sea_germ hr valid hq (ownersAt i) hfree
  filter_upwards [crossing_free_sea_nhds valid hq,germ] with x hx hg
  exact fun _ => ⟨hx,hg⟩

/-- Count chambers inside each filled enclosure. This statement is pointwise
in the witness, so a budget quantified over all global minima can be reduced
after descending to the free branch. -/
theorem crossing_pattern_budget {ι : Type*} [Finite ι] {wall : ι → Set X}
    (hr : Regular r) (hk : IsCompact r.region) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) (ownersAt : ∀ i, wall i ∈ owners S q)
    (hm : M ∈ r.fiber) (hfin : (chambers (r.field M)).Finite)
    (hfree : sea r.anchor (free S q) ⊆ Mᶜ)
    (P : Finset (Set ι)) (hn : ∀ p ∈ P, p.Nonempty)
    (hp : ∀ p ∈ P, CrossingPattern q wall p) :
    {B ∈ chambers (r.field M) | B ⊆ (sea r.anchor (free S q))ᶜ}.ncard + P.card ≤
      {B ∈ chambers (r.field M) | B ⊆ (sea r.anchor S)ᶜ}.ncard := by
  obtain ⟨C,hcard,hC⟩ := crossing_pattern_chambers hr valid hq ownersAt hm hfree P hn hp
  let inner := {B ∈ chambers (r.field M) | B ⊆ (sea r.anchor (free S q))ᶜ}
  let outer := {B ∈ chambers (r.field M) | B ⊆ (sea r.anchor S)ᶜ}
  have fi : inner.Finite := hfin.subset (fun _ h => h.1)
  have fo : outer.Finite := hfin.subset (fun _ h => h.1)
  have lift : inner ⊆ outer := fun _ h => ⟨h.1,h.2.trans (compl_subset_compl.mpr
    (sea_anti _ (Finset.filter_subset _ _)))⟩
  have dis : Disjoint fi.toFinset C := by
    apply Finset.disjoint_left.mpr
    intro B hi hc
    obtain ⟨hb,hs⟩ := hC B hc
    obtain ⟨x,hx⟩ := hb.nonempty
    exact (fi.mem_toFinset.mp hi).2 hx (hs hx).2
  change inner.ncard + P.card ≤ outer.ncard
  rw [ncard_eq_toFinset_card _ fi,ncard_eq_toFinset_card _ fo,← hcard,
    ← Finset.card_union_of_disjoint dis]
  apply Finset.card_le_card
  intro B hb
  apply fo.mem_toFinset.mpr
  rcases Finset.mem_union.mp hb with hi | hc
  · exact lift (fi.mem_toFinset.mp hi)
  obtain ⟨hB,hsub⟩ := hC B hc
  have enclosed : B ⊆ (sea r.anchor S)ᶜ := fun _ h => interior_subset (hsub h).1
  have confined : B ⊆ r.region := fun _ h => by_contra fun h' => enclosed h (Data.far_sea valid h')
  exact ⟨⟨hB,hk.of_isClosed_subset isClosed_closure (closure_minimal confined r.closed)⟩,enclosed⟩

end Schiffer.FiniteList
