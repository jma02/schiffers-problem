import FiniteFillingChoices
import FiniteHullBudget
import FiniteSmoothHull

/-!
# The smooth comparison in the weighted square bound

If every point of the outer frontier has a single component owner, the
filled union is a match. A required carrier either needs a second carrier
or is itself a match. Each optional outside piece and the descent to proper
fillings use different chambers of the same field in the latter case.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph
open DegreeGraph

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S : Finset (Set X)} {P W : Set X} {h : ℕ}

/-- Induct on the chamber budget. The next family can contain new matches
assembled by exchange. -/
def SmallerCounts (r : Data X) (h : ℕ) : Prop :=
  ∀ n, n < h → ∀ T : Finset (Set X), (∀ D ∈ T, D ∈ r.fiber) →
    (∀ D ∈ T, Small D) → HullBudget r T n → Count n (singles T).card T.card

theorem FillingChoices.count (f : FillingChoices r W P S)
    (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (hw : W ∈ r.fiber) (hp : P ∈ r.fiber) (le : P ⊆ W)
    (cap : EnclosureBound r W h) (ih : SmallerCounts r h) :
    Count h (singles S).card S.card := by
  let T := properFillings S P
  let t := (optionalPieces S P).card
  have opt : ∀ M, Minimal (· ∈ r.fiber) M → M ⊆ P → t + (inPiece r M P).ncard ≤ h :=
    fun M hm sub => (optional_charge hr hk (hc M hm.1) hm.1 sub hw hp le f.pair
      (fun Q hQ => (f.pieces Q hQ).2.2.2)).trans (cap M hm (sub.trans le))
  have hx : (singles S).card ≤ (singles T).card + 1 := f.singles_le
  have hy : S.card ≤ T.card + 1 + t*((singles T).card + 1) := f.card_le
  by_cases ne : T.Nonempty
  · have strict : ∀ M, Minimal (· ∈ r.fiber) M → M ⊆ (FiniteList.sea r.anchor T)ᶜ →
        (inPiece r M (FiniteList.sea r.anchor T)ᶜ).ncard + 1 + t ≤ h := by
      intro M hm sub
      have step := f.step ne
      have c := step.strict_budget hr hk hc (by simpa using hp) hm.1 sub
      change (inPiece r M (FiniteList.sea r.anchor T)ᶜ).ncard + 1 ≤
        (inPiece r M (FiniteList.sea r.anchor {P})ᶜ).ncard at c
      rw [single_enclosure hp] at c
      have inside : (FiniteList.sea r.anchor T)ᶜ ⊆ P :=
        enclosed_family hp (Data.field_spec hp).outside (fun D hd => (f.proper D hd).subset)
      have b := opt M hm (sub.trans inside)
      omega
    obtain ⟨D,hd⟩ := ne
    obtain ⟨M,_,md,hm⟩ := minimal_below hf (f.valid D hd)
    have room := strict M hm (md.trans (enclosed_member hd))
    let n := h - (1 + t)
    have next : HullBudget r T n := fun L hl sub =>
      Nat.le_sub_of_add_le (by rw [← Nat.add_assoc]; exact strict L hl sub)
    have child := ih n (by dsimp [n]; omega) T f.valid f.small next
    have result := Count.smooth (t:=t) child hx hy
    rwa [show n+1+t=h by dsimp [n]; omega] at result
  · obtain ⟨M,_,mp,hm⟩ := minimal_below hf hp
    have room := opt M hm mp
    rw [Finset.not_nonempty_iff_eq_empty.mp ne] at hx hy
    simp [singles] at hx hy
    exact Count.terminal (t:=1) hx (by omega) (by omega)

theorem smooth_count (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (small : ∀ D ∈ S, Small D)
    (same : WholeOwners r.anchor S) (cap : HullBudget r S h) (ih : SmallerCounts r h) :
    Count h (singles S).card S.card := by
  by_cases ne : S.Nonempty
  · let W := (FiniteList.sea r.anchor S)ᶜ
    have hw : W ∈ r.fiber := Data.whole_owner_hull valid
      (fun D hd => hr.shape D (valid D hd)) ne same
    obtain ⟨P,hp,required⟩ := Data.exists_mandatory_piece hw (hr.shape W hw) nonempty
    have inside : ∀ D ∈ S, D ⊆ W := fun _ hd => enclosed_member hd
    by_cases full : P ∈ r.fiber
    · exact (required_filling_choices hr hw hp required full valid small inside).count
        hr hk hf hc hw full (part_le hp) cap ih
    exact required_grid_count hr hk hf hc hw hp required full valid small inside cap
  · rw [Finset.not_nonempty_iff_eq_empty.mp ne]
    exact Count.terminal (t:=0) (by simp [singles]) (by omega) (by simp)

end Schiffer.FiniteList.MaterialGraph
