import FiniteSeparatedFillings
import FiniteReferenceCover

/-!
# An avoiding cover inside one whole upper component

Exchange the filling only in the selected component P. All reference-cover
tests then lie inside the matching solid M ∪ P. Their charged chambers are
nonzero for M, and so must lie in P. The full test spends a label on P itself,
which can be erased when counting proper fillings.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

section Components
variable {X : Type*} [TopologicalSpace X] {D P K J B : Set X}

private theorem component_of_piece (hp : P ∈ materialPieces D) {x : X} (hx : x ∈ P) :
    connectedComponentIn D x = P := by
  obtain ⟨y,_,eq⟩ := hp
  exact (connectedComponentIn_eq (eq.symm ▸ hx)).symm.trans eq

private theorem piece_has_point (hB : B ∈ materialPieces K) : B.Nonempty := by
  obtain ⟨x,hx,rfl⟩ := hB
  exact ⟨x,mem_connectedComponentIn hx⟩

private theorem piece_subset_upper (hB : B ∈ materialPieces K) (hKD : K ⊆ D)
    (hP : P ∈ materialPieces D) {x : X} (hxB : x ∈ B) (hxP : x ∈ P) : B ⊆ P := by
  rw [← component_of_piece hB hxB,← component_of_piece hP hxP]
  exact connectedComponentIn_mono x hKD

private theorem transfer_piece (hP : P ∈ materialPieces D) (hK : K ⊆ D) (hJ : J ⊆ D)
    (agree : ∀ x ∈ P, x ∈ K ↔ x ∈ J) (hB : B ∈ materialPieces K) (hBP : B ⊆ P) :
    B ∈ materialPieces J := by
  obtain ⟨x,hx,eq⟩ := hB
  have hxP := hBP (eq ▸ mem_connectedComponentIn hx)
  have hxJ := (agree x hxP).mp hx
  have le (T : Set X) (sub : T ⊆ D) : connectedComponentIn T x ⊆ P :=
    (component_of_piece hP hxP) ▸ connectedComponentIn_mono x sub
  refine ⟨x,hxJ,Eq.trans (le_antisymm ?_ ?_) eq⟩
  · apply isPreconnected_connectedComponentIn.subset_connectedComponentIn
      (mem_connectedComponentIn hxJ)
    exact fun z hz => (agree z (le J hJ hz)).mpr (connectedComponentIn_subset _ _ hz)
  · apply isPreconnected_connectedComponentIn.subset_connectedComponentIn
      (mem_connectedComponentIn hx)
    exact fun z hz => (agree z (le K hK hz)).mp (connectedComponentIn_subset _ _ hz)

end Components

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {M D P : Set X}

/-- A reference cover restricted to exchanges on P. Every recorded label
extends beyond M and lies in P. A filling extending beyond M on P is hit. -/
theorem piece_reference_cover (hr : Regular r) (hk : IsCompact r.region)
    (hf : r.fiber.Finite) (hc : (chambers (r.field M)).Finite)
    (hd : D ∈ r.fiber) (hm : M ∈ r.fiber) (hMD : M ⊆ D) (hP : P ∈ materialPieces D) :
    ∃ G : Finset (Set X),
      G.card ≤ {A ∈ chambers (r.field M) | A ⊆ P}.ncard ∧
      (∀ B ∈ G, B ⊆ P ∧ ¬ B ⊆ M) ∧
      ∀ J ∈ r.fiber, J ⊆ D → ¬ J ∩ P ⊆ M → ∃ B ∈ G, B ∈ materialPieces J := by
  let S := hf.toFinset.filter fun K => K ⊆ D ∧ ∀ x ∉ P, x ∈ K ↔ x ∈ M
  have valid : ∀ K ∈ S, K ∈ r.fiber := fun _ hs => hf.mem_toFinset.mp (Finset.mem_filter.mp hs).1
  have base : M ∈ S := Finset.mem_filter.mpr ⟨hf.mem_toFinset.mpr hm,hMD,by simp⟩
  have shape := hr.shape D hd
  have hPD : P ⊆ D := by obtain ⟨x,_,rfl⟩ := hP; exact connectedComponentIn_subset _ _
  have test {J : Set X} (hj : J ∈ r.fiber) (sub : J ⊆ D) : replace P J M ∈ S := by
    refine Finset.mem_filter.mpr ⟨hf.mem_toFinset.mpr
      (Data.exchange_piece hd shape hm hj hMD sub hP),union_subset (diff_subset.trans hMD)
      (inter_subset_left.trans sub),?_⟩
    intro x hx
    simp [replace,hx]
  have full : M ∪ P ∈ r.fiber := by
    have eq : replace P D M = M ∪ P := by
      ext x
      by_cases hx : x ∈ P
      · simp [replace,hx,hPD hx]
      · simp [replace,hx]
    exact eq ▸ valid _ (test hd Subset.rfl)
  have inside {K} (hK : K ∈ S) : K ⊆ M ∪ P := by
    intro x hx
    by_cases hxP : x ∈ P
    · exact Or.inr hxP
    · exact Or.inl (((Finset.mem_filter.mp hK).2.2 x hxP).mp hx)
  obtain ⟨C,G,w,cost,labels,cover⟩ := reference_cover_witness hr valid base
  have wfull := Data.field_spec full
  have seaFull : (M ∪ P)ᶜ ⊆ sea r.anchor S := wfull.exterior.subset_connectedComponentIn
    wfull.outside (fun _ hx K hK hk => hx (inside hK hk))
  have bound : C.card ≤ {A ∈ chambers (r.field M) | A ⊆ P}.ncard := by
    rw [← Set.ncard_coe_finset C]
    apply Set.ncard_le_ncard _ (hc.subset fun _ h => h.1)
    intro A hA
    have trapped := w.trapped A hA
    have compact := w.compact_region valid A hA
    refine ⟨⟨compact.1,hk.of_isClosed_subset isClosed_closure compact.2⟩,?_⟩
    intro x hx
    have both : x ∈ M ∪ P := by_contra fun hn => trapped.2 hx (seaFull hn)
    apply both.resolve_left
    obtain ⟨y,_,eq⟩ := trapped.1
    exact fun hxM => (connectedComponentIn_subset {z | r.field M z ≠ 0} y (eq ▸ hx))
      ((Data.field_spec hm).zero x hxM)
  have marked {B : Set X} (hb : B ∈ G) : B ⊆ P ∧ ¬ B ⊆ M := by
    obtain ⟨outside,K,hK,hB⟩ := labels B hb
    obtain ⟨x,hx,hn⟩ := Set.not_subset.mp outside
    have hxK : x ∈ K := by
      obtain ⟨y,_,eq⟩ := hB
      exact connectedComponentIn_subset K y (eq.symm ▸ hx)
    exact ⟨piece_subset_upper hB (Finset.mem_filter.mp hK).2.1 hP hx
      ((inside hK hxK).resolve_left hn),outside⟩
  refine ⟨G,cost.trans bound,fun _ h => marked h,?_⟩
  intro J hj sub beyond
  have kt := test hj sub
  have outside : ¬ replace P J M ⊆ M := fun h => beyond (fun _ hx => h (Or.inr hx))
  obtain ⟨B,hB,bK⟩ := cover _ ⟨kt,outside⟩
  exact ⟨B,hB,transfer_piece hP (Finset.mem_filter.mp kt).2.1 sub
    (fun x hx => by simp [replace,hx]) bK (marked hB).1⟩

/-- The selected labels cover every proper nonempty filling, avoid P, and use
one fewer label than the local chamber budget if M omits P. -/
theorem interior_piece_cover (hr : Regular r) (hk : IsCompact r.region)
    (hf : r.fiber.Finite) (hc : (chambers (r.field M)).Finite)
    (hd : D ∈ r.fiber) (hm : Minimal (· ∈ r.fiber) M) (hMD : M ⊆ D)
    (hP : P ∈ materialPieces D) :
    ∃ G : Finset (Set X), (∀ B ∈ G, B ⊆ P ∧ B ≠ P) ∧
      (∀ J ∈ r.fiber, J ⊆ D → (J ∩ P).Nonempty → P ∉ materialPieces J →
        ∃ B ∈ G, B ∈ materialPieces J) ∧
      G.card + (if Disjoint M P then 1 else 0) ≤ {A ∈ chambers (r.field M) | A ⊆ P}.ncard := by
  have hPD : P ⊆ D := by obtain ⟨x,_,rfl⟩ := hP; exact connectedComponentIn_subset _ _
  have unchanged {J : Set X} (hj : J ∈ r.fiber) (sub : J ⊆ D) (small : J ∩ P ⊆ M) :
      ∀ x ∈ P, x ∈ M ↔ x ∈ J := by
    have match' := Data.exchange_piece hd (hr.shape D hd) hm.1 hj hMD sub hP
    have lower : replace P J M ⊆ M := union_subset diff_subset small
    have restore : M ⊆ replace P J M := hm.2 match' lower
    intro x hx
    refine ⟨fun h => ?_,fun h => small ⟨h,hx⟩⟩
    rcases restore h with h | h
    · exact False.elim (h.2 hx)
    · exact h.1
  by_cases full : P ⊆ M
  · obtain ⟨x,hx⟩ := piece_has_point hP
    have meets : ¬ Disjoint M P := fun h => Set.disjoint_left.mp h (full hx) hx
    refine ⟨∅,by simp,?_,by simp [meets]⟩
    intro J hj sub _ proper
    have agree := unchanged hj sub (inter_subset_right.trans full)
    exact False.elim (proper (transfer_piece hP Subset.rfl sub
      (fun y hy => ⟨fun _ => (agree y hy).mp (full hy),fun _ => hPD hy⟩) hP Subset.rfl))
  obtain ⟨G,count,labels,cover⟩ := piece_reference_cover hr hk hf hc hd hm.1 hMD hP
  have whole : P ∈ G := by
    obtain ⟨B,hB,bd⟩ := cover D hd Subset.rfl (fun h => full (fun _ hx => h ⟨hPD hx,hx⟩))
    obtain ⟨x,hx⟩ := piece_has_point bd
    have eq : B = P := (component_of_piece bd hx).symm.trans
      (component_of_piece hP ((labels B hB).1 hx))
    exact eq ▸ hB
  have cost := Finset.card_erase_add_one whole
  have mark {B : Set X} (hB : B ∈ G.erase P) : B ⊆ P ∧ B ≠ P :=
    ⟨(labels B (Finset.mem_erase.mp hB).2).1,(Finset.mem_erase.mp hB).1⟩
  have hit {J : Set X} (hj : J ∈ r.fiber) (sub : J ⊆ D) (beyond : ¬ J ∩ P ⊆ M)
      (proper : P ∉ materialPieces J) : ∃ B ∈ G.erase P, B ∈ materialPieces J := by
    obtain ⟨B,hB,hjB⟩ := cover J hj sub beyond
    exact ⟨B,Finset.mem_erase.mpr ⟨fun eq => proper (eq ▸ hjB),hB⟩,hjB⟩
  by_cases miss : Disjoint M P
  · refine ⟨G.erase P,fun _ h => mark h,?_,by simpa [miss,cost] using count⟩
    intro J hj sub nonempty proper
    obtain ⟨x,hJ,hxP⟩ := nonempty
    exact hit hj sub (fun small => Set.disjoint_left.mp miss (small ⟨hJ,hxP⟩) hxP) proper
  · obtain ⟨x,hxM,hxP⟩ := Set.not_disjoint_iff.mp miss
    let B := connectedComponentIn M x
    have bM : B ∈ materialPieces M := ⟨x,hxM,rfl⟩
    have bp : B ⊆ P := piece_subset_upper bM hMD hP (mem_connectedComponentIn hxM) hxP
    have ne : B ≠ P := fun eq => full (eq ▸ connectedComponentIn_subset M x)
    refine ⟨insert B (G.erase P),?_,?_,?_⟩
    · intro W hW
      rcases Finset.mem_insert.mp hW with rfl | h
      · exact ⟨bp,ne⟩
      · exact mark h
    · intro J hj sub _ proper
      by_cases small : J ∩ P ⊆ M
      · exact ⟨B,Finset.mem_insert_self _ _,transfer_piece hP hMD sub (unchanged hj sub small) bM bp⟩
      · obtain ⟨W,hW,hJ⟩ := hit hj sub small proper
        exact ⟨W,Finset.mem_insert_of_mem hW,hJ⟩
    · simp only [if_neg miss,Nat.add_zero]
      exact (Finset.card_insert_le _ _).trans (cost ▸ count)

end Schiffer.FiniteList
