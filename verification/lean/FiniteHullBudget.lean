import FinitePhysicalGraph

/-!
# Counting chambers inside a changing enclosure

An enclosure need not itself be a candidate. The budget applies to all
global minima in the enclosure, including minima contained in no individual
member of the current subfamily. This lets us pass to subfamilies built
by filling parts of a larger matching obstacle independently.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList
open ChamberCost

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S T R : Finset (Set X)} {M P Q W V : Set X} {h n : ℕ}

/-- Only the chambers contained in W are counted. -/
def EnclosureBound (r : Data X) (W : Set X) (h : ℕ) : Prop :=
  ∀ M, Minimal (· ∈ r.fiber) M → M ⊆ W → (inPiece r M W).ncard ≤ h

abbrev HullBudget (r : Data X) (S : Finset (Set X)) (h : ℕ) : Prop :=
  EnclosureBound r (sea r.anchor S)ᶜ h

omit [NormedSpace ℝ X] in
theorem enclosed_member {a : X} (hd : W ∈ S) : W ⊆ (sea a S)ᶜ :=
  fun _ hx hy => sea_sub hy _ hd hx

omit [NormedSpace ℝ X] in
theorem enclosed_iff {a : X} : M ⊆ (sea a S)ᶜ ↔ sea a S ⊆ Mᶜ :=
  ⟨fun le _ hy hx => le hx hy,fun le _ hy hx => le hx hy⟩

theorem enclosed_family {a : X} (hw : W ∈ r.fiber) (ha : a ∉ W)
    (inside : ∀ D ∈ S, D ⊆ W) : (sea a S)ᶜ ⊆ W := by
  have outside : Wᶜ ⊆ sea a S :=
    (Data.field_spec hw).exterior.subset_connectedComponentIn ha
      (fun _ hx D hd hD => hx (inside D hd hD))
  exact fun _ hx => by_contra fun h => hx (outside h)

theorem single_enclosure (hp : P ∈ r.fiber) : (sea r.anchor {P})ᶜ = P :=
  Set.Subset.antisymm
    (enclosed_family hp (Data.field_spec hp).outside (by simp))
    (enclosed_member (by simp))

theorem inPiece_mono (fin : (chambers (r.field M)).Finite) (sub : V ⊆ W) :
    (inPiece r M V).ncard ≤ (inPiece r M W).ncard :=
  Set.ncard_le_ncard (fun _ b => ⟨b.1,b.2.trans sub⟩) (fin.subset fun _ b => b.1)

theorem EnclosureBound.restrict (cap : EnclosureBound r W h)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite) (sub : V ⊆ W) :
    EnclosureBound r V h :=
  fun M hm le => (inPiece_mono (hc M hm.1) sub).trans (cap M hm (le.trans sub))

theorem greatest_minimal_budget (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite) (hne : r.fiber.Nonempty) :
    ∃ H, Minimal (· ∈ r.fiber) H ∧ ∀ W, EnclosureBound r W (chambers (r.field H)).ncard := by
  let A := {M | Minimal (· ∈ r.fiber) M}
  have fin : A.Finite := hf.subset fun _ h => h.1
  obtain ⟨M,hm⟩ := hf.exists_minimal hne
  obtain ⟨H,hH,hmax⟩ := Set.exists_max_image A (fun K => (chambers (r.field K)).ncard)
    fin ⟨M,hm⟩
  exact ⟨H,hH,fun _ K hK _ =>
    (Set.ncard_le_ncard (fun _ b => b.1) (hc K hK.1)).trans (hmax K hK)⟩

theorem EnclosureBound.witness (cap : HullBudget r S h) (hk : IsCompact r.region)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (valid : ∀ D ∈ S, D ∈ r.fiber) : WitnessBound r S h := by
  intro M C w hm
  obtain ⟨D,hd,le⟩ := w.below
  apply le_trans _ (cap M hm (le.trans (enclosed_member hd)))
  rw [← Set.ncard_coe_finset C]
  apply Set.ncard_le_ncard _ ((hc M hm.1).subset fun _ b => b.1)
  intro B hb
  obtain ⟨ch,sub⟩ := w.compact_region valid B hb
  exact ⟨⟨ch,hk.of_isClosed_subset isClosed_closure sub⟩,(w.trapped B hb).2⟩

/-- Remove some chambers contained in the parent enclosure that meet the
outside of the child enclosure. -/
theorem charge_gain (hk : IsCompact r.region) (fin : (chambers (r.field M)).Finite)
    (conf : W ⊆ r.region) (le : V ⊆ W) {C : Finset (Set X)}
    (gain : ∀ B ∈ C, IsChamber (r.field M) B ∧ B ⊆ W ∧ ¬ B ⊆ V) :
    (inPiece r M V).ncard + C.card ≤ (inPiece r M W).ncard := by
  have fi : (inPiece r M V).Finite := fin.subset fun _ b => b.1
  have dis : Disjoint (inPiece r M V) (C : Set (Set X)) :=
    Set.disjoint_left.mpr fun B hb hb' => (gain B hb').2.2 hb.2
  rw [← Set.ncard_coe_finset C,← Set.ncard_union_eq dis fi (Finset.finite_toSet C)]
  apply Set.ncard_le_ncard _ (fin.subset fun _ b => b.1)
  rintro B (hb|hb)
  · exact ⟨hb.1,hb.2.trans le⟩
  obtain ⟨ch,sub,_⟩ := gain B hb
  exact ⟨⟨ch,hk.of_isClosed_subset isClosed_closure
    (closure_minimal (sub.trans conf) r.closed)⟩,sub⟩

theorem hull_confined (valid : ∀ D ∈ S, D ∈ r.fiber) : (sea r.anchor S)ᶜ ⊆ r.region :=
  fun _ hx => by_contra fun h => hx (Data.far_sea valid h)

theorem Step.strict_budget (step : Step r S T) (hr : Regular r)
    (hk : IsCompact r.region) (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (hm : M ∈ r.fiber)
    (le : M ⊆ (sea r.anchor T)ᶜ) :
    (insideChambers r T M).ncard + 1 ≤ (insideChambers r S M).ncard := by
  obtain ⟨B,ch,inside,loc⟩ := step.chamber hr valid hm (enclosed_iff.mp le)
  obtain ⟨x,hx⟩ := ch.nonempty
  have bound := charge_gain hk (hc M hm) (hull_confined valid)
    (compl_subset_compl.mpr step.extends_sea) (C := {B}) (by
      intro A ha
      obtain rfl := Finset.mem_singleton.mp ha
      exact ⟨ch,loc,fun h => h hx (inside hx)⟩)
  rw [Finset.card_singleton] at bound
  exact bound

/-- A collection of distinct optional pieces forces distinct external
marks in the reference cover of P. Every one comes from a chamber
outside P and inside W, leaving the budget inside P available. -/
theorem optional_charge (hr : Regular r) (hk : IsCompact r.region)
    (fin : (chambers (r.field M)).Finite) (hm : M ∈ r.fiber) (le : M ⊆ P)
    (hw : W ∈ r.fiber) (hp : P ∈ r.fiber) (pw : P ⊆ W)
    (pairs : ∀ Q ∈ R, MaterialPair r.fiber P Q) (inside : ∀ Q ∈ R, Q ⊆ W) :
    R.card + (inPiece r M P).ncard ≤ (inPiece r M W).ncard := by
  let L := insert P (R.image fun Q => P ∪ Q)
  have valid : ∀ D ∈ L, D ∈ r.fiber := by
    intro D hd
    rcases Finset.mem_insert.mp hd with rfl | h
    · exact hp
    obtain ⟨Q,hq,rfl⟩ := Finset.mem_image.mp h
    exact (pairs Q hq).valid
  have sub : (sea r.anchor L)ᶜ ⊆ W := by
    apply enclosed_family hw (Data.field_spec hw).outside
    intro D hd
    rcases Finset.mem_insert.mp hd with rfl | h
    · exact pw
    obtain ⟨Q,hq,rfl⟩ := Finset.mem_image.mp h
    exact Set.union_subset pw (inside Q hq)
  have start : P ∈ L := Finset.mem_insert_self _ _
  obtain ⟨C,G,w,cost,marks,cover⟩ := reference_cover_witness hr valid start
  have forced : R ⊆ G := by
    intro Q hq
    have e := pairs Q hq
    have hD : P ∪ Q ∈ L := Finset.mem_insert_of_mem
      (Finset.mem_image.mpr ⟨Q,hq,rfl⟩)
    have beyond : ¬ P ∪ Q ⊆ P := by
      obtain ⟨y,hy,eq⟩ := e.rightPiece
      have hyQ : y ∈ Q := eq ▸ mem_connectedComponentIn hy
      exact fun a => Set.disjoint_left.mp e.disjoint (a hy) hyQ
    obtain ⟨B,hB,x,hx,rfl⟩ := cover _ ⟨hD,beyond⟩
    rcases hx with hx | hx
    · exact ((marks _ hB).1 (e.component_at hx).subset).elim
    have eq := e.symm.component_at hx
    rw [union_comm Q P] at eq
    rwa [eq] at hB
  have bound := w.split_charges valid start hk fin hm le (P:=P) (Q:=∅) (by simp) (by simp)
  rw [inPiece_empty,Set.ncard_empty,Nat.add_zero] at bound
  exact (Nat.add_le_add_right ((Finset.card_le_card forced).trans cost) _).trans
    (bound.trans (inPiece_mono fin sub))

end Schiffer.FiniteList
