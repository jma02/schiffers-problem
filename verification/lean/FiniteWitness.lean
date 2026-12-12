import FiniteComparison
import FiniteChamberCost

/-!
# Distinct chambers in one actual matching field

A new chamber is chosen only *after* the induction has selected the final
solid. This avoids transporting chambers between unrelated fields. The
terminal matching solid may be made inclusion-minimal when the entire
fiber has already been proved finite.
-/

namespace Schiffer.FiniteList
open Set Filter Topology ChamberCost
open scoped Classical
noncomputable section

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S T C : Finset (Set X)} {H K : Set X}

/-- The chamber lies in the gain of this very step. The final match H
need only be contained in a child, and its field can be used all along
the path. -/
theorem Step.chamber (step : Step r S T) (hr : Regular r)
    (hs : ∀ D ∈ S, D ∈ r.fiber) (hh : H ∈ r.fiber) (sub : sea r.anchor T ⊆ Hᶜ) :
    ∃ A, IsChamber (r.field H) A ∧ A ⊆ sea r.anchor T ∧ A ⊆ (sea r.anchor S)ᶜ := by
  obtain ⟨q,hq,hqt⟩ := step.gain
  obtain ⟨D,hd,hqd⟩ := occupied_frontier (Data.closed_family hs) hq
  have ho := sea_open r.anchor (Data.closed_family step.valid)
  have hd' := hr.shape D (hs D hd)
  have meet := mem_closure_iff.mp (hd'.regular hqd) _ ho hqt
  have mh := Data.field_spec hh
  obtain ⟨x,⟨hxt,hxd⟩,hn⟩ := mh.nonzero_in (ho.inter isOpen_interior) meet
    (inter_subset_left.trans sub)
  let A := connectedComponentIn {y | r.field H y ≠ 0} x
  have hxa : x ∈ A := mem_connectedComponentIn hn
  have ac : IsPreconnected A := isPreconnected_connectedComponentIn
  have nz : ∀ y ∈ A, r.field H y ≠ 0 := fun _ hy => connectedComponentIn_subset _ _ hy
  have trap {U : Finset (Set X)} (hu : ∀ D ∈ U, D ∈ r.fiber)
      (inside : sea r.anchor U ⊆ Hᶜ) (hit : (A ∩ sea r.anchor U).Nonempty) :
      A ⊆ sea r.anchor U :=
    no_cross ac (sea_open _ (Data.closed_family hu)) hit
      (fun y hy ha => nz y ha (Data.zero_frontier hu mh inside hy))
  refine ⟨A,⟨x,hn,rfl⟩,trap step.valid sub ⟨x,hxa,hxt⟩,?_⟩
  intro y hy hys
  have e := trap hs (step.extends_sea.trans sub) ⟨y,hy,hys⟩ hxa
  exact sea_sub e D hd (interior_subset hxd)

structure Witness (r : Data X) (S : Finset (Set X)) (H : Set X)
    (C : Finset (Set X)) : Prop where
  valid : H ∈ r.fiber
  below : ∃ D ∈ S, H ⊆ D
  trapped : ∀ A ∈ C, IsChamber (r.field H) A ∧ A ⊆ (sea r.anchor S)ᶜ

theorem Witness.compact_region (w : Witness r S H C)
    (hs : ∀ D ∈ S, D ∈ r.fiber) : ∀ A ∈ C, IsChamber (r.field H) A ∧ closure A ⊆ r.region := by
  intro A ha
  have ht := w.trapped A ha
  exact ⟨ht.1,closure_minimal (fun _ hx => by_contra fun h => ht.2 hx (Data.far_sea hs h))
    r.closed⟩

theorem Witness.add_step (w : Witness r T H C) (hr : Regular r)
    (hs : ∀ D ∈ S, D ∈ r.fiber) (st : Step r S T) :
    ∃ C', Witness r S H C' ∧ C'.card = C.card + 1 := by
  obtain ⟨K,hk,hhk⟩ := w.below
  obtain ⟨D,hd,hkd⟩ := st.below K hk
  obtain ⟨A,ha,ht,hout⟩ := st.chamber hr hs w.valid
    (fun _ hy hx => sea_sub hy K hk (hhk hx))
  obtain ⟨x,hx⟩ := ha.nonempty
  have new : A ∉ C := fun h => (w.trapped A h).2 hx (ht hx)
  refine ⟨insert A C,⟨w.valid,⟨D,hd,hhk.trans hkd⟩,?_⟩,Finset.card_insert_of_notMem new⟩
  intro B hb
  rcases Finset.mem_insert.mp hb with rfl | hb
  · exact ⟨ha,hout⟩
  · exact ⟨(w.trapped B hb).1,(w.trapped B hb).2.trans (compl_subset_compl.mpr st.extends_sea)⟩

/-- Two independent choices in the induction: which branch to follow,
and which matching solid below the final leaf to use. -/
theorem follow (hr : Regular r) (P Q : Set X → Prop) (bound : ℕ → ℕ)
    (one : 1 ≤ bound 0)
    (leaf : ∀ D ∈ r.fiber, P D → ∃ H ∈ r.fiber, H ⊆ D ∧ Q H)
    (branch : ∀ L : Finset (Set X), (∀ D ∈ L, D ∈ r.fiber) → (∀ D ∈ L, P D) →
      1 < L.card → ∃ T, Step r L T ∧ T.Nonempty ∧ T.card < L.card ∧
        (∀ K ∈ T, P K) ∧ ∀ n, T.card ≤ bound n → L.card ≤ bound (n+1))
    (hs : ∀ D ∈ S, D ∈ r.fiber) (hp : ∀ D ∈ S, P D) (hn : S.Nonempty) :
    ∃ H C, Witness r S H C ∧ Q H ∧ S.card ≤ bound C.card := by
  induction i : S.card using Nat.strong_induction_on generalizing S with
  | h i ih =>
    by_cases small : S.card ≤ 1
    · obtain ⟨D,hd⟩ := hn
      obtain ⟨H,hh,hs',hq⟩ := leaf D (hs D hd) (hp D hd)
      exact ⟨H,∅,⟨hh,⟨D,hd,hs'⟩,by simp⟩,hq,by rw [← i]; exact small.trans one⟩
    obtain ⟨T,st,ht,hlt,hpt,hb⟩ := branch S hs hp (lt_of_not_ge small)
    obtain ⟨H,C,w,hq,hcard⟩ := ih T.card (hlt.trans_eq i) st.valid hpt ht rfl
    obtain ⟨C',w',hC'⟩ := w.add_step hr hs st
    exact ⟨H,C',w',hq,by rw [hC',← i]; exact hb _ hcard⟩

theorem binary_witness (hr : Regular r) (Q : Set X → Prop)
    (leaf : ∀ D ∈ r.fiber, ∃ H ∈ r.fiber, H ⊆ D ∧ Q H)
    (hs : ∀ D ∈ S, D ∈ r.fiber) (hn : S.Nonempty) :
    ∃ H C, Witness r S H C ∧ Q H ∧ S.card ≤ 2 ^ C.card := by
  refine follow hr (fun _ => True) Q (fun n => 2^n) (by decide)
    (fun D hd _ => leaf D hd) ?_ hs (by simp) hn
  intro L hl _ h
  obtain ⟨T,st,ht,hlt,hc⟩ := binary_step hr hl h
  refine ⟨T,st,ht,hlt,by simp,?_⟩
  intro n hle
  dsimp at hle ⊢
  rw [pow_succ, mul_comm]
  exact hc.trans (Nat.mul_le_mul_left _ hle)

theorem connected_witness (hr : Regular r) (hs : ∀ D ∈ S, D ∈ r.fiber)
    (hp : ∀ D ∈ S, IsConnected D) (hn : S.Nonempty) :
    ∃ H C, Witness r S H C ∧ IsConnected H ∧ S.card ≤ C.card + 1 := by
  refine follow hr IsConnected IsConnected (fun n => n+1) le_rfl
    (fun D hd he => ⟨D,hd,Subset.rfl,he⟩) ?_ hs hp hn
  intro L hl hc h
  obtain ⟨T,st,ht,sub,hcount⟩ := connected_step hr hl (fun D hd => (hc D hd).isPreconnected) h
  exact ⟨T,st,ht,by omega,fun _ hk => hc _ (sub hk),fun n x => by dsimp at *; omega⟩

end
end Schiffer.FiniteList
