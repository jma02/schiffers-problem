import FiniteTotalAttachments

/-!
# The smooth step for the total list

A required component of the filled union contains every connected match.
Restoring this component over each outside filling lets the attachment
bound encode all complements. The proper fillings use the chambers left
after charging those attachments and the descent from the full component.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph

open private piece_restrict from FiniteTotalAttachments

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]

private theorem total_filling_product {r : Data X} {S : Finset (Set X)}
    {W P : Set X} {R : Finset (Set X)}
    (hw : W ∈ r.fiber) (shape : Shape W) (hp : P ∈ materialPieces W) (pm : P ∈ r.fiber)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (inside : ∀ D ∈ S, D ⊆ W)
    (complete : ∀ D ∈ r.fiber, D ⊆ W → D ∈ S)
    (code : ∀ D ∈ S, P ∈ materialPieces D →
      D \ P ∈ R.powerset.image (fun L : Finset (Set X) => ⋃₀ (L : Set (Set X)))) :
    S.card ≤ ((S.filter fun J => J ⊂ P).card+1)*2^R.card := by
  let T := S.filter fun J => J ⊂ P
  let C := R.powerset.image (fun L : Finset (Set X) => ⋃₀ (L : Set (Set X)))
  have pW := part_le hp
  have left (D : Set X) (hd : D ∈ S) : D ∩ P ∈ insert P T := by
    by_cases eq : D ∩ P = P
    · exact Finset.mem_insert.mpr (Or.inl eq)
    have matched := Data.exchange_piece hw shape pm (valid D hd) pW (inside D hd) hp
    have projected : D ∩ P ∈ r.fiber := by simpa [replace] using matched
    exact Finset.mem_insert_of_mem (Finset.mem_filter.mpr
      ⟨complete _ projected (inter_subset_right.trans pW),lt_of_le_of_ne inter_subset_right eq⟩)
  have right (D : Set X) (hd : D ∈ S) : D \ P ∈ C := by
    let K := (D \ P) ∪ P
    have matched := Data.exchange_piece hw shape (valid D hd) pm (inside D hd) pW hp
    have installed : K ∈ r.fiber := by simpa [K,replace] using matched
    have sub : K ⊆ W := union_subset (diff_subset.trans (inside D hd)) pW
    have stored := code K (complete K installed sub) (piece_restrict hp subset_union_right sub)
    have recover : K \ P = D \ P := by
      ext x
      by_cases hx : x ∈ P <;> simp [K,hx]
    exact recover ▸ stored
  have union_eq (D : Set X) : (D ∩ P) ∪ (D \ P) = D := by ext x; simp
  have covered : S ⊆ ((insert P T) ×ˢ C).image (fun z => z.1 ∪ z.2) := by
    intro D hd
    exact Finset.mem_image.mpr ⟨(D ∩ P,D \ P),Finset.mem_product.mpr ⟨left D hd,right D hd⟩,union_eq D⟩
  calc
    S.card ≤ ((insert P T) ×ˢ C).card := (Finset.card_le_card covered).trans Finset.card_image_le
    _ = (insert P T).card * C.card := Finset.card_product _ _
    _ ≤ (T.card+1)*2^R.card := Nat.mul_le_mul (Finset.card_insert_le _ _)
      (Finset.card_image_le.trans (Finset.card_powerset R).le)

variable {r : Data X} {S : Finset (Set X)} {h : ℕ}

/-- With whole owners and at least two connected matches, descent to the
proper fillings loses exactly one connected match. Each optional component
costs one chamber and contributes at most one binary choice. If all proper
fillings are connected, projection onto the required carrier supplies a
connected matching component of each original member. -/
theorem total_smooth_step (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h) (ne : 2 ≤ (singles S).card)
    (same : WholeOwners r.anchor S) :
    ∃ (T : Finset (Set X)) (d : ℕ), (∀ D ∈ T, D ∈ r.fiber) ∧ Full r T ∧
      (singles T).card + 1 = (singles S).card ∧ d + (singles S).card ≤ h + 1 ∧
      HullBudget r T (h-d-1) ∧ S.card ≤ (T.card+1)*2^d ∧
      (T.card ≤ (singles T).card → ∀ D ∈ S, ∃ A ∈ singles S, A ∈ materialPieces D) := by
  obtain ⟨A,ha⟩ := Finset.card_pos.mp (show 0 < (singles S).card by omega)
  have aS : A ∈ S := (Finset.mem_filter.mp ha).1
  let W := (sea r.anchor S)ᶜ
  have hw : W ∈ r.fiber := Data.whole_owner_hull valid
    (fun D hd => hr.shape D (valid D hd)) ⟨A,aS⟩ same
  have inside (D : Set X) (hd : D ∈ S) : D ⊆ W := enclosed_member hd
  obtain ⟨P,hp,required⟩ := Data.exists_mandatory_piece hw (hr.shape W hw) nonempty
  obtain ⟨c,cW,cP⟩ := hp
  have hp : P ∈ materialPieces W := ⟨c,cW,cP⟩
  have pw := part_le hp
  have singlesInside (D : Set X) (hd : D ∈ singles S) : D ⊆ P := by
    obtain ⟨d,one⟩ := Finset.mem_filter.mp hd
    obtain ⟨x,xd,xp⟩ := required D (valid D d) (inside D d)
    have eq : connectedComponentIn W x = P :=
      (connectedComponentIn_eq (cP.symm ▸ xp)).symm.trans cP
    rw [← eq]
    exact one.preconnected.subset_connectedComponentIn xd (inside D d)
  have pm : P ∈ r.fiber := by
    have ins := Data.upper_insert (valid A aS) hw (inside A aS) (hr.shape W hw) cW
    rwa [cP,Set.union_eq_right.mpr (singlesInside A ha)] at ins
  have pSingle := Single.of_piece hp
  have pS : P ∈ singles S := Finset.mem_filter.mpr ⟨full P pm pw,pSingle⟩
  let T := S.filter fun D => D ⊂ P
  have validT (D : Set X) (hd : D ∈ T) : D ∈ r.fiber := valid D (Finset.mem_filter.mp hd).1
  have proper (D : Set X) (hd : D ∈ T) : D ⊂ P := (Finset.mem_filter.mp hd).2
  have singlesT : singles T = (singles S).erase P := by
    ext D
    constructor
    · intro hd
      obtain ⟨ht,hs⟩ := Finset.mem_filter.mp hd
      exact Finset.mem_erase.mpr ⟨(proper D ht).ne,
        Finset.mem_filter.mpr ⟨(Finset.mem_filter.mp ht).1,hs⟩⟩
    intro hd
    obtain ⟨diff,ds⟩ := Finset.mem_erase.mp hd
    obtain ⟨ds',one⟩ := Finset.mem_filter.mp ds
    exact Finset.mem_filter.mpr ⟨Finset.mem_filter.mpr
      ⟨ds',lt_of_le_of_ne (singlesInside D ds) diff⟩,one⟩
  have countT : (singles T).card + 1 = (singles S).card := by
    rw [singlesT,Finset.card_erase_add_one pS]
  have neT := (Finset.card_pos.mp (show 0 < (singles T).card by omega)).mono
    (show singles T ⊆ T from Finset.filter_subset _ _)
  have step := proper_fillings_step hr pm pSingle.preconnected validT proper neT
  have hullT : (sea r.anchor T)ᶜ ⊆ P := enclosed_family pm (Data.field_spec pm).outside
    (fun D hd => (proper D hd).subset)
  have fullT : Full r T := by
    obtain ⟨q,front,free⟩ := step.gain
    obtain ⟨D,hD,hq⟩ := occupied_frontier (Data.closed_family (r := r) (by simpa using pm)) front
    have qP : q ∈ P := Finset.mem_singleton.mp hD ▸ hq
    intro J hj sub
    exact Finset.mem_filter.mpr ⟨full J hj ((sub.trans hullT).trans pw),
      lt_of_le_of_ne (sub.trans hullT) (fun eq => sub (eq.symm ▸ qP) free)⟩
  obtain ⟨R,lim,pairs,code⟩ := attachment_bound hr hk hf hc nonempty valid full cap pS
  refine ⟨T,R.card,validT,fullT,countT,lim,?_,?_,?_⟩
  · intro M hm sub
    have mp := sub.trans hullT
    have opt := (optional_charge hr hk (hc M hm.1) hm.1 mp hw pm pw
      (fun Q hQ => (pairs Q hQ).1) (fun Q hQ => (pairs Q hQ).2)).trans (cap M hm (mp.trans pw))
    have loss := step.strict_budget hr hk hc (by simpa using pm) hm.1 sub
    change (inPiece r M (sea r.anchor T)ᶜ).ncard + 1 ≤
      (inPiece r M (sea r.anchor {P})ᶜ).ncard at loss
    rw [single_enclosure pm] at loss
    omega
  · exact total_filling_product hw (hr.shape W hw) hp pm valid inside full code
  intro filled D hd
  have only : singles T = T := Finset.eq_of_subset_of_card_le (Finset.filter_subset _ _) filled
  have matched : D ∩ P ∈ r.fiber := by
    simpa [replace] using Data.exchange_piece hw (hr.shape W hw) pm (valid D hd) pw (inside D hd) hp
  have listed := full.closed_down hd matched inter_subset_left
  have one : Single (D ∩ P) := by
    by_cases eq : D ∩ P = P
    · exact eq.symm ▸ pSingle
    have child : D ∩ P ∈ T := Finset.mem_filter.mpr ⟨listed,lt_of_le_of_ne inter_subset_right eq⟩
    exact (Finset.mem_filter.mp (show D ∩ P ∈ singles T by rw [only]; exact child)).2
  obtain ⟨x,xd,xp⟩ := nonempty _ matched
  have cx : connectedComponentIn W x = P :=
    (connectedComponentIn_eq (cP.symm ▸ xp)).symm.trans cP
  refine ⟨_,Finset.mem_filter.mpr ⟨listed,one⟩,x,xd,Set.Subset.antisymm ?_ ?_⟩
  · exact subset_inter (connectedComponentIn_subset D x)
      ((connectedComponentIn_mono x (inside D hd)).trans cx.le)
  · exact one.preconnected.subset_connectedComponentIn ⟨xd,xp⟩ inter_subset_left

end Schiffer.FiniteList.MaterialGraph
