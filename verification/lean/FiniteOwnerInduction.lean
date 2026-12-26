import FiniteOwnerCount
import FiniteSmoothCount

/-!
# Chamber-budget induction for two-component families

With localized chamber costs at each crossing, every subfamily has
a numerical certificate for all weights. At a frontier with a single
component owner everywhere, the separated filling theorem supplies
the induction step.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph
open DegreeGraph

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {S : Finset (Set X)} {q : X} {h : ℕ}

/-- Costs at a crossing, before the last owner replacement. The common
free branch is retained alongside each owner group in its enclosure. -/
structure CrossingCosts (r : Data X) (S : Finset (Set X)) (q : X) (h : ℕ) : Prop where
  owner : ∀ P ∈ ownerPieces S q, HullBudget r (ownerGroup S q P ∪ free S q)
    (h+1-(ownerPieces S q).card)
  room : (ownerPieces S q).card ≤ h+1
  free_cost : (free S q).Nonempty → 2*(ownerPieces S q).card ≤ h+1 ∧
    HullBudget r (free S q) (h+1-2*(ownerPieces S q).card)

/-- Apply the crossing comparisons at this enclosure, using the graph of
this subfamily at each weight. -/
theorem CrossingCosts.count (costs : CrossingCosts r S q h)
    (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (small : ∀ D ∈ S, Small D) (hq : q ∈ frontier (FiniteList.sea r.anchor S))
    (ht : 2 ≤ (ownerPieces S q).card) (cap : HullBudget r S h) (ih : SmallerCounts r h) :
    Count h (singles S).card S.card := by
  let t := (ownerPieces S q).card
  have room : t ≤ h+1 := costs.room
  by_cases gap : (free S q).Nonempty
  · obtain ⟨enough,freeCap⟩ := costs.free_cost gap
    let n := h+1-2*t
    have eq : n+2*t = h+1 := Nat.sub_add_cancel enough
    have lt : n < h := by change 2 ≤ t at ht; omega
    have sub : free S q ⊆ S := Finset.filter_subset _ _
    have child := ih n lt (free S q) (fun D hd => valid D (sub hd))
      (fun D hd => small D (sub hd)) freeCap
    have group (P : Set X) (hp : P ∈ ownerPieces S q) :=
      owner_group_count_with_free hr hk hf hc valid small hq gap (costs.owner P hp)
    obtain ⟨hx,hy⟩ := owner_counts_of_group_bound small group
    have graph := (cap.witness hk hc valid).graph hr hk hf nonempty hc
      (fun D hd => ⟨valid D hd,(small D hd).2⟩)
    exact graph.crossing sub le_rfl (fun _ hd hn => ownerPieces_hit hd hn) ht eq child hx hy
  · have empty := Finset.not_nonempty_iff_eq_empty.mp gap
    have group (P : Set X) (hp : P ∈ ownerPieces S q) :
        (ownerGroup S q P).card ≤ h+1-t+1 := by
      apply owner_group_count hr hk hf hc valid small
      simpa [empty,t] using costs.owner P hp
    obtain ⟨hx,hy⟩ := owner_counts_of_group_bound small group
    simp [empty,singles] at hx hy
    change S.card ≤ t*(h+1-t+1) at hy
    apply Count.terminal (t:=t) hx room
    calc
      S.card + t*t ≤ t*(h+1-t+1) + t*t := Nat.add_le_add_right hy _
      _ = t*((h+1-t+1)+t) := (Nat.mul_add _ _ _).symm
      _ = t*(h+2) := by congr 1; omega

omit [NormedSpace ℝ X] in
/-- If whole ownership fails, the two unequal components give two
different elements of the finite set of owner components. -/
theorem crossing_of_not_wholeOwners (different : ¬ WholeOwners r.anchor S) :
    ∃ q ∈ frontier (FiniteList.sea r.anchor S), 2 ≤ (ownerPieces S q).card := by
  by_contra! none
  apply different
  intro q hq D hd J hj
  have le : (ownerPieces S q).card ≤ 1 := by have := none q hq; omega
  exact Finset.card_le_one.mp le _ (Finset.mem_image_of_mem _ hd)
    _ (Finset.mem_image_of_mem _ hj)

/-- Strong induction on the enclosure budget, allowing new matches
assembled by exchange in the smooth case. -/
theorem count_of_crossing_costs (hr : Regular r) (hk : IsCompact r.region)
    (hf : r.fiber.Finite) (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty)
    (crossing : ∀ T : Finset (Set X), (∀ D ∈ T, D ∈ r.fiber) →
      ∀ q ∈ frontier (FiniteList.sea r.anchor T), 2 ≤ (ownerPieces T q).card →
      ∀ n, HullBudget r T n → CrossingCosts r T q n)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (small : ∀ D ∈ S, Small D)
    (cap : HullBudget r S h) : Count h (singles S).card S.card := by
  induction h using Nat.strong_induction_on generalizing S with
  | h h ih =>
    have smaller : SmallerCounts r h := fun n hn T v s c => ih n hn v s c
    by_cases same : WholeOwners r.anchor S
    · exact smooth_count hr hk hf hc nonempty valid small same cap smaller
    obtain ⟨q,hq,ht⟩ := crossing_of_not_wholeOwners same
    exact (crossing S valid q hq ht h cap).count hr hk hf hc nonempty valid small hq ht cap smaller

end Schiffer.FiniteList.MaterialGraph
