import FiniteOwnerInduction
import FiniteCrossingSectors

/-!
# Access to chambers after retaining one owner group

Fix a point q on the exterior frontier. Retain all members missing q
and the members with a prescribed component P at q. Near q the common
exterior of this child has exactly the fluid side of P. On that side,
membership in the comparison with any one of the other walls is decided
by the two original walls. This only requires pairwise fluid charts.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph
open ChamberCost

variable {X ι : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S T : Finset (Set X)} {q : X} {D M J P : Set X}

def retain (S : Finset (Set X)) (q : X) (P : Set X) :=
  ownerGroup S q P ∪ free S q

omit [NormedSpace ℝ X] in
theorem retain_sub : retain S q P ⊆ S :=
  Finset.union_subset ownerGroup_sub (Finset.filter_subset _ _)

omit [NormedSpace ℝ X] in
theorem retained (hd : D ∈ owners S q) (eq : connectedComponentIn D q = P) :
    D ∈ retain S q P := Finset.mem_union_left _ (mem_ownerGroup.mpr ⟨hd,eq⟩)

/-- Near q the entire retained family has the same local fluid as D.
Finiteness keeps the other components away from the chosen point. -/
theorem retained_sea (hr : Regular r) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) (hd : D ∈ owners S q)
    (eq : connectedComponentIn D q = P) :
    ∀ᶠ x in 𝓝 q, x ∉ D → x ∈ sea r.anchor (retain S q P) := by
  let T := retain S q P
  obtain ⟨hdS,hqD⟩ := mem_owners.mp hd
  have near : ∀ᶠ x in 𝓝 q, ∀ K ∈ T, x ∉ D → x ∉ K := by
    apply (eventually_all_finset T).mpr
    intro K hk
    rcases Finset.mem_union.mp hk with o | f
    · obtain ⟨hK,same⟩ := mem_ownerGroup.mp o
      obtain ⟨hkS,qk⟩ := mem_owners.mp hK
      filter_upwards [(hr.shape K (valid K hkS)).pieceOpen q qk] with x hx
      exact fun hn hxk => hn (connectedComponentIn_subset D q
        ((same.trans eq.symm) ▸ hx hxk))
    obtain ⟨hkS,qk⟩ := mem_free.mp f
    filter_upwards [(Data.field_spec (valid K hkS)).closed.isOpen_compl.mem_nhds qk] with x hx
    exact fun _ => hx
  have shape := hr.shape D (valid D hdS)
  obtain ⟨W,hw,hwN,co⟩ := shape.localFluid q
    (wall_of_owner hdS shape.closed (frontier_subset_closure hq) hqD) _ near
  obtain ⟨z,hz,hzS⟩ := mem_closure_iff_nhds.mp (frontier_subset_closure hq) _ hw
  have side : W ∩ Dᶜ ⊆ sea r.anchor T := by
    have hzt : z ∈ sea r.anchor T := sea_anti _ retain_sub hzS
    unfold sea
    rw [connectedComponentIn_eq hzt]
    apply co.subset_connectedComponentIn ⟨hz,sea_sub hzS D hdS⟩
    exact fun _ h K hk => hwN h.1 K hk h.2
  exact (show ∀ᶠ x in 𝓝 q, x ∈ W from hw).mono fun x hx hn => side ⟨hx,hn⟩

/-- A local fluid box fitting inside every chosen neighborhood.
The two owners are allowed to be equal. -/
def PairFluid (q : X) (D J : Set X) : Prop :=
  ∀ V ∈ 𝓝 q, ∃ W ∈ 𝓝 q, W ⊆ V ∧ IsPreconnected (W ∩ Dᶜ ∩ Jᶜ)

omit [NormedSpace ℝ X] in
theorem pairFluid_self (shape : Shape D) (hq : q ∈ frontier D) : PairFluid q D D := by
  intro V hv
  obtain ⟨W,hw,sub,co⟩ := shape.localFluid q hq V hv
  exact ⟨W,hw,sub,by rwa [Set.inter_assoc, Set.inter_self]⟩

/-- At a point in the local fluid of the retained owner, comparing
a minimum M with a second owner J sees the original side of J. -/
theorem retained_pair_sea (hr : Regular r) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) (hd : D ∈ owners S q)
    (eq : connectedComponentIn D q = P) (hj : J ∈ owners S q)
    (pair : PairFluid q D J) (inside : sea r.anchor (retain S q P) ⊆ Mᶜ) :
    ∀ᶠ x in 𝓝 q, x ∉ D → (x ∈ sea r.anchor {M,J} ↔ x ∉ J) := by
  have near := retained_sea hr valid hq hd eq
  obtain ⟨W,hw,sub,co⟩ := pair _ near
  have incl : sea r.anchor S ⊆ sea r.anchor {M,J} := by
    apply sea_conn.subset_connectedComponentIn (Data.far_sea valid r.remote)
    intro x hx K hk
    rcases Finset.mem_insert.mp hk with rfl | hk
    · exact inside (sea_anti _ retain_sub hx)
    obtain rfl := Finset.mem_singleton.mp hk
    exact sea_sub hx _ (mem_owners.mp hj).1
  obtain ⟨z,hz,hzS⟩ := mem_closure_iff_nhds.mp (frontier_subset_closure hq) _ hw
  have side : W ∩ Dᶜ ∩ Jᶜ ⊆ sea r.anchor {M,J} := by
    unfold sea
    rw [connectedComponentIn_eq (incl hzS)]
    apply co.subset_connectedComponentIn
      ⟨⟨hz,sea_sub hzS D (mem_owners.mp hd).1⟩,sea_sub hzS J (mem_owners.mp hj).1⟩
    intro x hx K hk
    rcases Finset.mem_insert.mp hk with rfl | hk
    · exact inside (sub hx.1.1 hx.1.2)
    obtain rfl := Finset.mem_singleton.mp hk
    exact hx.2
  exact (show ∀ᶠ x in 𝓝 q, x ∈ W from hw).mono fun x hx hn =>
    ⟨fun h => sea_sub h J (by simp),fun h => side ⟨⟨hx,hn⟩,h⟩⟩

theorem retained_pattern_chambers [Finite ι] {wall : ι → Set X}
    (hr : Regular r) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) (ho : ∀ i, wall i ∈ owners S q)
    (i : ι) (eq : connectedComponentIn (wall i) q = P)
    (pairs : ∀ j, PairFluid q (wall i) (wall j))
    (hm : M ∈ r.fiber) (inside : sea r.anchor (retain S q P) ⊆ Mᶜ)
    (L : Finset (Set ι)) (hn : ∀ p ∈ L, p.Nonempty) (miss : ∀ p ∈ L, i ∉ p)
    (hp : ∀ p ∈ L, CrossingPattern q wall p) :
    ∃ C : Finset (Set X), C.card = L.card ∧ ∀ B ∈ C, IsChamber (r.field M) B ∧
      B ⊆ interior (sea r.anchor S)ᶜ ∩ sea r.anchor (retain S q P) := by
  refine accessible_pattern_chambers retain_sub valid ho hm inside L hn hp ?_
  intro p h
  have all := Filter.eventually_all.mpr fun j =>
    retained_pair_sea hr valid hq (ho i) eq (ho j) (pairs j) inside
  filter_upwards [retained_sea hr valid hq (ho i) eq,all] with x hx hy
  intro signs
  have hD := (signs i).not.mpr (miss p h)
  exact ⟨hx hD,fun j => hy j hD⟩

end Schiffer.FiniteList.MaterialGraph
