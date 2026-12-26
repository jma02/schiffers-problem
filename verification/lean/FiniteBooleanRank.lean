import FiniteTotalAttachments

/-!
# Exact component counts for anchored families

Choosing a connected member inside each candidate gives an injective code
by that member and the labels of the remaining material components.
Equality in the total bound fills every layer of the resulting powersets.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph

variable {X : Type*} [TopologicalSpace X]

/-- Every candidate contains a connected member of the list as a whole component. -/
def Anchored (S : Finset (Set X)) : Prop :=
  ∀ D ∈ S, ∃ P ∈ singles S, P ∈ materialPieces D

private theorem encode_roster {S R : Finset (Set X)} {P : Set X} {k : ℕ}
    (room : R.card ≤ k) (fresh : P ∉ R)
    (all : ∀ D ∈ S, P ∈ materialPieces D → ∀ B ∈ materialPieces D, P ≠ B → B ∈ R) :
    ∃ f : Set X → Finset (Fin k),
      Set.InjOn f {D ∈ (S : Set (Set X)) | P ∈ materialPieces D} ∧
      ∀ D ∈ S, P ∈ materialPieces D → (materialPieces D).encard = ↑((f D).card+1) := by
  let label : R ↪ Fin k := R.equivFin.toEmbedding.trans (Fin.castLEEmb room)
  let rest (D : Set X) := R.attach.filter fun B => B.val ∈ materialPieces D
  let pieces (D : Set X) := (rest D).image Subtype.val
  have recover (D) (hd : D ∈ S) (pd : P ∈ materialPieces D) :
      materialPieces D = ↑(insert P (pieces D)) := by
    ext B
    constructor
    · intro bd
      by_cases eq : B = P
      · exact Finset.mem_insert.mpr (Or.inl eq)
      have br := all D hd pd B bd (Ne.symm eq)
      exact Finset.mem_insert.mpr (Or.inr (Finset.mem_image.mpr
        ⟨⟨B,br⟩,Finset.mem_filter.mpr ⟨Finset.mem_attach _ _,bd⟩,rfl⟩))
    intro hb
    rcases Finset.mem_insert.mp hb with rfl | hb
    · exact pd
    obtain ⟨C,hC,rfl⟩ := Finset.mem_image.mp hb
    exact (Finset.mem_filter.mp hC).2
  refine ⟨fun D => (rest D).map label,?_,?_⟩
  · intro D hd J hj eq
    have same := Finset.map_injective label eq
    rw [← union_pieces D,← union_pieces J,recover D hd.1 hd.2,recover J hj.1 hj.2]
    simp only [pieces,same]
  intro D hd pd
  have new : P ∉ pieces D := by
    intro hp
    obtain ⟨B,_,eq⟩ := Finset.mem_image.mp hp
    exact fresh (eq ▸ B.property)
  rw [recover D hd pd,Set.encard_coe_eq_coe_finsetCard,Finset.card_insert_of_notMem new,
    Finset.card_map,Finset.card_image_of_injective _ Subtype.val_injective]

private theorem count_code_layers {S : Finset (Set X)} {k : ℕ}
    (f : Set X → Set X × Finset (Fin k)) (inj : Set.InjOn f (↑S))
    (owner : ∀ D ∈ S, (f D).1 ∈ singles S)
    (rank : ∀ D ∈ S, (materialPieces D).encard = ↑((f D).2.card+1))
    (j : ℕ) :
    let n := (S.filter fun D => (materialPieces D).encard = ↑(j+1 : ℕ)).card
    n ≤ (singles S).card * k.choose j ∧
      (S.card = (singles S).card * 2^k → n = (singles S).card * k.choose j) := by
  let layer := S.filter fun D => (materialPieces D).encard = ↑(j+1 : ℕ)
  let U : Finset (Fin k) := Finset.univ
  let T := singles S ×ˢ U.powerset
  let L := singles S ×ˢ U.powersetCard j
  have image_sub : S.image f ⊆ T := by
    rintro y hy
    obtain ⟨D,hd,rfl⟩ := Finset.mem_image.mp hy
    exact Finset.mem_product.mpr ⟨owner D hd,Finset.mem_powerset.mpr (Finset.subset_univ _)⟩
  have layer_iff (D) (hd : D ∈ S) :
      D ∈ layer ↔ (f D).2.card = j := by
    simp only [layer,Finset.mem_filter,hd,true_and,rank D hd,ENat.coe_inj,Nat.add_right_cancel_iff]
  have layer_sub : layer.image f ⊆ L := by
    intro y hy
    obtain ⟨D,hD,rfl⟩ := Finset.mem_image.mp hy
    have hd : D ∈ S := (Finset.mem_filter.mp hD).1
    exact Finset.mem_product.mpr ⟨owner D hd,Finset.mem_powersetCard.mpr
      ⟨Finset.subset_univ _,(layer_iff D hd).mp hD⟩⟩
  have size : (layer.image f).card = layer.card :=
    Finset.card_image_of_injOn (inj.mono (Finset.filter_subset _ _))
  have count : L.card = (singles S).card * k.choose j := by
    simp [L,U,Finset.card_powersetCard]
  change layer.card ≤ _ ∧ (_ → layer.card = _)
  rw [← size,← count]
  refine ⟨Finset.card_le_card layer_sub,fun sat => ?_⟩
  have onto : S.image f = T := by
    apply Finset.eq_of_subset_of_card_le image_sub
    simp [T,U,Finset.card_image_of_injOn inj,sat]
  apply congrArg Finset.card (Finset.Subset.antisymm layer_sub ?_)
  intro y hy
  obtain ⟨ha,hj⟩ := Finset.mem_product.mp hy
  have small := Finset.mem_powersetCard.mp hj
  have mem : y ∈ S.image f := by
    rw [onto]
    exact Finset.mem_product.mpr ⟨ha,Finset.mem_powerset.mpr small.1⟩
  obtain ⟨D,hd,rfl⟩ := Finset.mem_image.mp mem
  exact Finset.mem_image.mpr ⟨D,(layer_iff D hd).mpr small.2,rfl⟩

variable {Y : Type*} [NormedAddCommGroup Y] [NormedSpace ℝ Y]
  {r : Data Y} {S : Finset (Set Y)} {h : ℕ}

private theorem anchored_layers (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h) (anchor : Anchored S) (j : ℕ) :
    let k := h+1-(singles S).card
    let n := (S.filter fun D => (materialPieces D).encard = ↑(j+1 : ℕ)).card
    n ≤ (singles S).card * k.choose j ∧
      (S.card = (singles S).card * 2^k → n = (singles S).card * k.choose j) := by
  let k := h+1-(singles S).card
  have localCodes (P : Set Y) : ∃ f : Set Y → Finset (Fin k), P ∈ singles S →
      Set.InjOn f {D ∈ (S : Set (Set Y)) | P ∈ materialPieces D} ∧
      ∀ D ∈ S, P ∈ materialPieces D → (materialPieces D).encard = ↑((f D).card+1) := by
    by_cases hp : P ∈ singles S
    · obtain ⟨R,lim,pairs,all⟩ := attachment_roster hr hk hf hc nonempty valid full cap hp
      have fresh : P ∉ R := fun mem => (pairs P mem).1.distinct rfl
      obtain ⟨f,prop⟩ := encode_roster (k:=k) (by dsimp [k]; omega) fresh all
      exact ⟨f,fun _ => prop⟩
    exact ⟨fun _ => ∅,fun mem => False.elim (hp mem)⟩
  choose code spec using localCodes
  let a (D : Set Y) := if hd : D ∈ S then (anchor D hd).choose else ∅
  have owner (D) (hd : D ∈ S) : a D ∈ singles S ∧ a D ∈ materialPieces D := by
    simpa only [a,dif_pos hd] using (anchor D hd).choose_spec
  let f (D : Set Y) := (a D,code (a D) D)
  apply count_code_layers f _ (fun D hd => (owner D hd).1) _ j
  · intro D hd J hj eq
    have key : a D = a J := congrArg Prod.fst eq
    have rest : code (a D) D = code (a J) J := congrArg Prod.snd eq
    rw [← key] at rest
    exact (spec (a D) (owner D hd).1).1 ⟨hd,(owner D hd).2⟩
      ⟨hj,key ▸ (owner J hj).2⟩ rest
  · intro D hd
    exact (spec (a D) (owner D hd).1).2 D hd (owner D hd).2

/-- An anchored family has at most the binomial number of candidates in each layer. -/
theorem anchored_profile_le (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h) (anchor : Anchored S) (j : ℕ) :
    (S.filter fun D => (materialPieces D).encard = ↑(j+1 : ℕ)).card ≤
      (singles S).card * (h+1-(singles S).card).choose j :=
  (anchored_layers hr hk hf hc nonempty valid full cap anchor j).1

/-- Saturation of the total bound fills every component-count layer. -/
theorem anchored_profile (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h) (anchor : Anchored S)
    (sat : S.card = (singles S).card * 2^(h+1-(singles S).card)) :
    ∀ j : ℕ, (S.filter fun D => (materialPieces D).encard = ↑(j+1 : ℕ)).card =
      (singles S).card * (h+1-(singles S).card).choose j :=
  fun j => (anchored_layers hr hk hf hc nonempty valid full cap anchor j).2 sat

end Schiffer.FiniteList.MaterialGraph
