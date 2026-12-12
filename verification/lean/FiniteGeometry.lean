import Mathlib.Topology.Connected.LocallyConnected
import Mathlib.Data.Finset.Card
import Mathlib.Data.Finset.Max
import Mathlib.Order.Filter.Finite

/-!
# Exposed walls and the common exterior

We anchor every component at the same point in the far fluid. Material is
closed, and its complement is the physical fluid. The proof below finds a
split by minimizing the number of walls through a frontier point. There is
no compactness assumption on the family of obstacles.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList
variable {X : Type*} [TopologicalSpace X] {a q : X} {D J B U V : Set X}
  {S T : Finset (Set X)}

/-- Geometric consequences of one-sided regular walls and connected fluid.
The two piece hypotheses say components are relatively open and have
connected boundary. They are independent of any scattering field. -/
structure Shape (D : Set X) : Prop where
  closed : IsClosed D
  regular : D ⊆ closure (interior D)
  exterior : IsPreconnected Dᶜ
  localFluid : ∀ x ∈ frontier D, ∀ N ∈ 𝓝 x,
    ∃ W ∈ 𝓝 x, W ⊆ N ∧ IsPreconnected (W ∩ Dᶜ)
  pieceOpen : ∀ x ∈ D, ∀ᶠ y in 𝓝 x, y ∈ D → y ∈ connectedComponentIn D x
  pieceFrontier : ∀ x ∈ D, IsPreconnected (frontier (connectedComponentIn D x))

def fluid (S : Finset (Set X)) : Set X := {x | ∀ D ∈ S, x ∉ D}

def sea (a : X) (S : Finset (Set X)) : Set X := connectedComponentIn (fluid S) a

theorem fluid_open (h : ∀ D ∈ S, IsClosed D) : IsOpen (fluid S) := by
  refine isOpen_iff_mem_nhds.mpr fun x hx => ?_
  change ∀ᶠ y in 𝓝 x, ∀ D ∈ S, y ∉ D
  exact (eventually_all_finset S).2 fun D hD => (h D hD).isOpen_compl.mem_nhds (hx D hD)

theorem sea_sub : sea a S ⊆ fluid S := connectedComponentIn_subset _ _

theorem sea_conn : IsPreconnected (sea a S) := isPreconnected_connectedComponentIn

theorem sea_anchor (ha : a ∈ fluid S) : a ∈ sea a S := mem_connectedComponentIn ha

theorem sea_mono (a : X) (h : fluid S ⊆ fluid T) : sea a S ⊆ sea a T :=
  connectedComponentIn_mono a h

theorem sea_anti (a : X) (h : T ⊆ S) : sea a S ⊆ sea a T :=
  sea_mono a (fun _ hx D hd => hx D (h hd))

theorem closed_piece (hc : IsClosed D) (hx : q ∈ D) :
    IsClosed (connectedComponentIn D q) := by
  apply closure_eq_iff_isClosed.mp
  refine Subset.antisymm ?_ subset_closure
  exact isPreconnected_connectedComponentIn.closure.subset_connectedComponentIn
    (subset_closure (mem_connectedComponentIn hx))
    (closure_minimal (connectedComponentIn_subset _ _) hc)

theorem no_cross (hV : IsPreconnected V) (ho : IsOpen U)
    (hmeet : (V ∩ U).Nonempty) (havoid : ∀ x ∈ frontier U, x ∉ V) : V ⊆ U := by
  apply hV.subset_of_closure_inter_subset ho hmeet
  rintro x ⟨hx, hv⟩
  by_contra hn
  exact havoid x (by rw [ho.frontier_eq]; exact ⟨hx, hn⟩) hv

theorem avoids_interior (h : U ⊆ Dᶜ) (hx : q ∈ closure U) : q ∉ interior D := by
  intro hq
  obtain ⟨x, xi, xu⟩ := mem_closure_iff.mp hx _ isOpen_interior hq
  exact h xu (interior_subset xi)

theorem wall_of_owner (hD : D ∈ S) (hc : IsClosed D) (hq : q ∈ closure (sea a S))
    (h : q ∈ D) : q ∈ frontier D := by
  rw [hc.frontier_eq]
  exact ⟨h, avoids_interior (fun _ hx => sea_sub hx D hD) hq⟩

variable [LocallyConnectedSpace X]

theorem sea_open (a : X) (h : ∀ D ∈ S, IsClosed D) : IsOpen (sea a S) :=
  (fluid_open h).connectedComponentIn

theorem closure_sea (h : ∀ D ∈ S, IsClosed D) (hx : q ∈ closure (sea a S))
    (hf : q ∈ fluid S) : q ∈ sea a S := by
  obtain ⟨y, hy, hy'⟩ := mem_closure_iff_nhds.mp hx _
    (connectedComponentIn_mem_nhds ((fluid_open h).mem_nhds hf))
  unfold sea at *
  rw [connectedComponentIn_eq hy', ← connectedComponentIn_eq hy]
  exact mem_connectedComponentIn hf

theorem occupied_frontier (h : ∀ D ∈ S, IsClosed D) (hq : q ∈ frontier (sea a S)) :
    ∃ D ∈ S, q ∈ D := by
  by_contra hn
  rw [(sea_open a h).frontier_eq] at hq
  exact hq.2 (closure_sea h hq.1 (fun D hD hqD => hn ⟨D,hD,hqD⟩))

theorem exposed_point (h : ∀ D ∈ S, Shape D) (ha : a ∈ fluid S) (hs : 1 < S.card) :
    ∃ q ∈ frontier (sea a S), ∃ J ∈ S, q ∉ J := by
  by_contra hn
  have ho := sea_open a (S := S) (fun D hd => (h D hd).closed)
  have eq (D : Set X) (hd : D ∈ S) : Dᶜ = sea a S :=
    Subset.antisymm (no_cross (h D hd).exterior ho ⟨a, ha D hd, sea_anchor ha⟩
      (fun x hx hxD => hn ⟨x,hx,D,hd,hxD⟩)) (fun _ hx => sea_sub hx D hd)
  obtain ⟨D,hd⟩ := Finset.card_pos.mp (lt_trans Nat.zero_lt_one hs)
  obtain ⟨J,hj,hne⟩ := Finset.exists_mem_ne hs D
  exact hne (compl_injective ((eq J hj).trans (eq D hd).symm))

def owners (S : Finset (Set X)) (q : X) := S.filter (q ∈ ·)

def free (S : Finset (Set X)) (q : X) := S.filter (q ∉ ·)

omit [TopologicalSpace X] [LocallyConnectedSpace X] in
theorem mem_owners : D ∈ owners S q ↔ D ∈ S ∧ q ∈ D := Finset.mem_filter

omit [TopologicalSpace X] [LocallyConnectedSpace X] in
theorem mem_free : D ∈ free S q ↔ D ∈ S ∧ q ∉ D := Finset.mem_filter

/-- The frontier near q belongs to every owner, since moving a short
distance cannot gain an owner, and q minimizes their number. -/
theorem exposed_patch (h : ∀ D ∈ S, Shape D) (ha : a ∈ fluid S) (hs : 1 < S.card) :
    ∃ q ∈ frontier (sea a S), (owners S q).Nonempty ∧ (free S q).Nonempty ∧
      ∀ D ∈ owners S q, ∀ᶠ y in 𝓝 q, y ∉ D ↔ y ∈ sea a S := by
  have hc : ∀ D ∈ S, IsClosed D := fun D hd => (h D hd).closed
  obtain ⟨p,hp,J,hj,hpj⟩ := exposed_point h ha hs
  have ex : ∃ n : ℕ, ∃ x ∈ frontier (sea a S), (owners S x).card = n :=
    ⟨_,p,hp,rfl⟩
  obtain ⟨q,hq,hmin⟩ := Nat.find_spec ex
  have low (y : X) (hy : y ∈ frontier (sea a S)) :
      (owners S q).card ≤ (owners S y).card := hmin.le.trans (Nat.find_min' ex ⟨y,hy,rfl⟩)
  obtain ⟨K,hk,hqk⟩ := occupied_frontier hc hq
  have existsFree : (free S q).Nonempty := by
    by_contra hem
    have le : S ⊆ owners S q := fun D hd => mem_owners.mpr ⟨hd, by
      by_contra hn
      exact hem ⟨_, mem_free.mpr ⟨hd, hn⟩⟩⟩
    have hh := Finset.eq_of_subset_of_card_le (show owners S p ⊆ S from Finset.filter_subset _ _)
      ((Finset.card_le_card le).trans (low p hp))
    exact hpj (mem_owners.mp (hh.symm ▸ hj : J ∈ owners S p)).2
  refine ⟨q,hq,⟨K,mem_owners.mpr ⟨hk,hqk⟩⟩,existsFree,?_⟩
  have nh : ∀ᶠ y in 𝓝 q, ∀ D ∈ S, y ∈ D → q ∈ D := by
    refine (eventually_all_finset S).mpr ?_
    intro D hd
    by_cases hqD : q ∈ D
    · exact Eventually.of_forall fun _ _ => hqD
    filter_upwards [(hc D hd).isOpen_compl.mem_nhds hqD] with y hy
    exact fun h => (hy h).elim
  intro D hd
  obtain ⟨hdS,hqD⟩ := mem_owners.mp hd
  have hcl := frontier_subset_closure hq
  have hw := wall_of_owner hdS (hc D hdS) hcl hqD
  obtain ⟨W,hwq,hWN,hW⟩ := (h D hdS).localFluid q hw _ nh
  obtain ⟨y,hyw,hys⟩ := mem_closure_iff_nhds.mp hcl W hwq
  have inside : W ∩ Dᶜ ⊆ sea a S := by
    refine no_cross hW (sea_open a hc) ⟨y,⟨hyw,sea_sub hys D hdS⟩,hys⟩ ?_
    rintro z hz ⟨hzw,hzd⟩
    have sub : owners S z ⊆ owners S q := by
      intro J hjz
      obtain ⟨hJ,hzJ⟩ := mem_owners.mp hjz
      exact mem_owners.mpr ⟨hJ,hWN hzw J hJ hzJ⟩
    have he := Finset.eq_of_subset_of_card_le sub (low z hz)
    exact hzd (mem_owners.mp (he.symm ▸ hd : D ∈ owners S z)).2
  filter_upwards [hwq] with z hz
  exact ⟨fun hn => inside ⟨hz,hn⟩, fun hy => sea_sub hy D hdS⟩

end Schiffer.FiniteList
