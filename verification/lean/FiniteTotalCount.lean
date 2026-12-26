import FiniteTotalGroups
import FiniteTotalSmooth
import FiniteGapArithmetic
import FiniteBooleanRank
import FiniteCrossingBudget

/-!
# The full list at a given number of connected matches

Every connected member forces one fewer possible single addition at
each of its connected rivals. At a crossing the nonsingleton groups
can be charged to the connected choices away from the crossing, using
the hidden-rival alternative or an exterior chamber for each rival.
No bound on the number of material components is imposed.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList.MaterialGraph

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] {r : Data X}
  {S : Finset (Set X)} {q : X} {h : ℕ}

/-- Above the half-block threshold every match contains a connected
match as a whole component. -/
def TotalAndGap (S : Finset (Set X)) (h : ℕ) : Prop :=
  S.card ≤ (singles S).card * 2^(h+1-(singles S).card) ∧
    (2 ≤ (singles S).card →
      (2*(singles S).card-1) * 2^(h+1-(singles S).card) < 2*S.card → Anchored S)

omit [NormedSpace ℝ X] in
private theorem TotalAndGap.of_small
    (small : 2*S.card ≤ (2*(singles S).card-1) * 2^(h+1-(singles S).card)) :
    TotalAndGap S h := by
  have upper := small.trans (Nat.mul_le_mul_right _ (Nat.sub_le (2*(singles S).card) 1))
  rw [Nat.mul_assoc] at upper
  exact ⟨by omega, fun _ large => False.elim (large.not_ge small)⟩

/-- The induction hypothesis is needed only for full enclosures with
at least one connected match. -/
def SmallerTotals (r : Data X) (h : ℕ) : Prop :=
  ∀ n, n < h → ∀ T : Finset (Set X), (∀ D ∈ T, D ∈ r.fiber) → Full r T →
    HullBudget r T n → 1 ≤ (singles T).card → T.card ≤ (singles T).card * 2^(n+1-(singles T).card)

theorem CrossingCosts.total (costs : CrossingCosts r S q h)
    (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h) (two : 2 ≤ (singles S).card)
    (hq : q ∈ frontier (sea r.anchor S)) (ht : 2 ≤ (ownerPieces S q).card)
    (ih : SmallerTotals r h) :
    TotalAndGap S h := by
  let t := (ownerPieces S q).card
  let m := (owners (singles S) q).card
  let F := free S q
  let z := (singles F).card
  have fm : m ≤ t := Finset.card_le_card singleton_owners_sub
  have sum : (singles S).card = m + z := singleton_owners_eq S q
  have room : t ≤ h+1 := costs.room
  have vf : ∀ D ∈ F, D ∈ r.fiber := fun D hd => valid D (mem_free.mp hd).1
  change 2 ≤ t at ht
  by_cases gap : F.Nonempty
  · obtain ⟨hcst,budget⟩ := costs.free_cost gap
    change 2*t ≤ h+1 at hcst
    let n := h+1-2*t
    have nlt : n < h := by dsimp [n]; omega
    apply TotalAndGap.of_small
    have size (P) (hp : P ∈ ownerPieces S q) : (ownerGroup S q P).card ≤ 2^(h-t) := by
      have cost := total_owner_with_free hr hk hf hc valid hq gap (costs.owner P hp)
      rw [show h+1-(ownerPieces S q).card-1 = h-t by dsimp [t]; omega] at cost
      exact cost
    have freeRoom : z ≤ n+1 := inside_connected hr hk hf hc vf budget
    by_cases one : 1 ≤ z
    · have use := ih n nlt F vf (full.free_group valid hq) budget one
      have eq : n+1-z = h+2-2*t-z := by dsimp [n]; omega
      change F.card ≤ z*2^(n+1-z) at use
      rw [eq] at use
      refine gap_free_singletons (l:=t-m) two ht sum (by omega) one (by dsimp [n] at freeRoom; omega)
        use (min_le_left _ _) (min_le_right _ _) (group_count_two ?_ ?_)
      · intro P hp
        refine le_min (owner_bound_at_singleton hr hk hf hc nonempty valid full cap hp q) ?_
        rcases (ownerGroup S q P).eq_empty_or_nonempty with e | ⟨D,hd⟩
        · simp [e]
        obtain ⟨own,eq⟩ := mem_ownerGroup.mp hd
        exact size P (Finset.mem_image.mpr ⟨D,own,eq⟩)
      intro P hp ns
      have alt := owner_group_hidden_or_exterior hr hk hf hc valid full hq hp ns (costs.owner P hp)
      exact alt.elim (fun le => le.trans (le_max_left _ _))
        (fun right => right.2.trans (le_max_right _ _))
    · have bound : F.card ≤ 2^(h+1-2*t) := inside_binary hr hk hf hc vf budget
      exact gap_free_zero two (by omega : (singles S).card ≤ t) hcst
        ((group_count_all size).trans (Nat.add_le_add_right bound _))
  · have empty : free S q = ∅ := Finset.not_nonempty_iff_eq_empty.mp gap
    have none : z = 0 := by simp [z,F,empty,singles]
    have size (P) (hp : P ∈ ownerPieces S q) : (ownerGroup S q P).card ≤ 2^(h+1-t) := by
      have v : ∀ D ∈ ownerGroup S q P, D ∈ r.fiber := fun D hd => valid D (ownerGroup_sub hd)
      apply inside_binary hr hk hf hc v
      simpa only [empty,Finset.union_empty,t] using costs.owner P hp
    have count : S.card ≤ t * 2^(h+1-t) := by
      simpa only [empty,Finset.card_empty,Nat.zero_add,t] using group_count_all size
    by_cases lt : (singles S).card < t
    · exact TotalAndGap.of_small (gap_all_owners two lt room count)
    have owners_eq : owners (singles S) q = ownerPieces S q :=
      Finset.eq_of_subset_of_card_le singleton_owners_sub (show t ≤ m by omega)
    refine ⟨total_all_owners two (by omega) room count,?_⟩
    intro _ _ D hd
    have qd : q ∈ D := by
      by_contra miss
      have f : D ∈ free S q := mem_free.mpr ⟨hd,miss⟩
      simp [empty] at f
    have part : connectedComponentIn D q ∈ owners (singles S) q := by
      rw [owners_eq]
      exact Finset.mem_image_of_mem _ (mem_owners.mpr ⟨hd,qd⟩)
    exact ⟨_,(mem_owners.mp part).1,q,qd,rfl⟩

theorem total_with_gap (hr : Regular r) (hk : IsCompact r.region)
    (hf : r.fiber.Finite) (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty)
    (crossing : ∀ T : Finset (Set X), (∀ D ∈ T, D ∈ r.fiber) →
      ∀ q ∈ frontier (sea r.anchor T), 2 ≤ (ownerPieces T q).card →
      ∀ n, HullBudget r T n → CrossingCosts r T q n)
    (valid : ∀ D ∈ S, D ∈ r.fiber) (full : Full r S)
    (cap : HullBudget r S h) (one : 1 ≤ (singles S).card) :
    TotalAndGap S h := by
  induction h using Nat.strong_induction_on generalizing S with
  | h h ih =>
    have smaller : SmallerTotals r h :=
      fun n hn T v f c pos => (ih n hn v f c pos).1
    by_cases two : 2 ≤ (singles S).card
    · by_cases same : WholeOwners r.anchor S
      · obtain ⟨T,d,v,f,eq,cost,budget,size,project⟩ :=
          total_smooth_step hr hk hf hc nonempty valid full cap two same
        have child := smaller (h-d-1) (by omega) T v f budget (by omega)
        rw [show h-d-1+1-(singles T).card = h+1-d-(singles S).card by omega,
          show (singles T).card = (singles S).card-1 by omega] at child
        by_cases lt : d+(singles S).card < h+1
        · exact TotalAndGap.of_small (gap_smooth two lt child size)
        refine ⟨total_smooth two cost child size, fun _ _ => project ?_⟩
        rw [show h+1-d-(singles S).card = 0 by omega,pow_zero,mul_one] at child
        omega
      obtain ⟨q,hq,ht⟩ := crossing_of_not_wholeOwners same
      exact (crossing S valid q hq ht h cap).total hr hk hf hc nonempty valid full cap two hq ht smaller
    · refine ⟨?_,fun ge => False.elim (two ge)⟩
      rw [show (singles S).card = 1 by omega,Nat.add_sub_cancel,Nat.one_mul]
      exact inside_binary hr hk hf hc valid cap

end Schiffer.FiniteList.MaterialGraph
