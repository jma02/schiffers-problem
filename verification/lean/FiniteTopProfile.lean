import FiniteTotalCount
import FiniteRosterCounts
import FiniteRosterSum

/-!
# List sizes and material components near the maximum

Here r counts the connected matches and k = h+1-r. In the top half of
the last block of size 2^k, every candidate extends a connected match.
The excess above that threshold is a power of two. At the maximum all
layers of the binomial profile are filled.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

variable {X : Type*} [TopologicalSpace X]

/-- Count candidates with exactly j+1 material components. -/
def exactLayer (F : Set (Set X)) (j : ℕ) : ℕ :=
  {D ∈ F | (materialPieces D).encard = ↑(j+1 : ℕ)}.ncard

/-- Each member has exactly one whole material component that is itself a match. -/
def HasMatchingPiece (F : Set (Set X)) : Prop :=
  ∀ D ∈ F, ∃! P, P ∈ F ∧ P ∈ materialPieces D

/-- The doubled form of the threshold also makes sense for k = 0. -/
structure UpperProfile (r k N : ℕ) (L : ℕ → ℕ) (covered : Prop) : Prop where
  piece : covered
  layer : ∀ j : ℕ, L j ≤ r * k.choose j
  equality : N = r * 2^k → ∀ j : ℕ, L j = r * k.choose j
  sizes : 1 ≤ k → ∃ j : ℕ, j < k ∧ 2*N = (2*r-1) * 2^k + 2^(j+1)

def TopProfile (h : ℕ) (F : Set (Set X)) : Prop :=
  let r := (membersAtMost F 1).ncard
  let k := h+1-r
  2 ≤ r → (2*r-1) * 2^k < 2*F.ncard →
    UpperProfile r k F.ncard (exactLayer F) (HasMatchingPiece F)

theorem TopProfile.equality {h : ℕ} {F : Set (Set X)} (top : TopProfile h F)
    (two : 2 ≤ (membersAtMost F 1).ncard)
    (sat : F.ncard = (membersAtMost F 1).ncard * 2^(h+1-(membersAtMost F 1).ncard)) :
    HasMatchingPiece F ∧ ∀ j : ℕ,
      exactLayer F j = (membersAtMost F 1).ncard * (h+1-(membersAtMost F 1).ncard).choose j := by
  have big : (2*(membersAtMost F 1).ncard-1) * 2^(h+1-(membersAtMost F 1).ncard) < 2*F.ncard := by
    rw [sat,← Nat.mul_assoc]
    exact Nat.mul_lt_mul_of_pos_right (by omega) (by positivity)
  exact ⟨(top two big).piece,(top two big).equality sat⟩

namespace MaterialGraph

variable {Y : Type*} [NormedAddCommGroup Y] [NormedSpace ℝ Y] {r : Data Y}
  {S : Finset (Set Y)} {h : ℕ}

/-- Count all attainable subset codes in the top part of the range. -/
theorem profile_of_anchor (hr : Regular r) (hk : IsCompact r.region)
    (hf : r.fiber.Finite) (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (nonempty : ∀ D ∈ r.fiber, D.Nonempty) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (full : Full r S) (cap : HullBudget r S h) (anchor : Anchored S)
    (big : (2*(singles S).card-1) * 2^(h+1-(singles S).card) < 2*S.card) :
    UpperProfile (singles S).card (h+1-(singles S).card) S.card
      (exactLayer (S : Set (Set Y))) (HasMatchingPiece (S : Set (Set Y))) := by
  have eq (j : ℕ) : exactLayer (S : Set (Set Y)) j =
      (S.filter fun D => (materialPieces D).encard = ↑(j+1 : ℕ)).card := by
    rw [exactLayer,← Set.ncard_coe_finset]
    congr 1
    ext D
    simp
  constructor
  · intro D hd
    obtain ⟨P,hp,pd⟩ := anchor D hd
    exact ⟨P,⟨(Finset.mem_filter.mp hp).1,pd⟩,fun _ hq =>
      unique_extension_piece hr hk hf hc nonempty valid full cap hp hq.1 hd pd hq.2⟩
  · intro j
    rw [eq]
    exact anchored_profile_le hr hk hf hc nonempty valid full cap anchor j
  · intro sat j
    rw [eq]
    exact anchored_profile hr hk hf hc nonempty valid full cap anchor sat j
  · intro pos
    rw [anchored_sum hr hk hf hc nonempty valid full cap anchor] at big ⊢
    exact sum_gaps (singles S) (fun P => (extensions S P).card) _ pos
      (fun P hp => extension_gap hr hk hf hc nonempty valid full cap hp) big

end MaterialGraph
end Schiffer.FiniteList
