import FiniteCountFree
import FiniteCountProduct
import FiniteTwoComponents

/-!
# All component cutoffs at once

The comparison argument has three operations. A crossing fixes a whole
component in each owner group. A smooth outer wall contributes one
connected filling. A collection of separate carriers can be bounded by
optional components using its ordinary binary code.

The last two operations can be pushed past all crossings. Thus a
single sequence of crossing multiplicities and a terminal choice
dominate the actual counts at every cutoff simultaneously. This
module proves the reduction and its consequences, given the numeric
costs of the geometric operations.
-/

namespace Schiffer.FiniteList

/-- Choose one of t pieces and up to s−1 of r optional pieces. -/
def terminalCounts (t r : ℕ) : ℕ → ℕ
  | 0 => 0
  | s+1 => t * binomBound r s

/-- Each free step costs 2t−1 from the chamber budget. Each of its t
owner groups costs t, with one fewer available material component. -/
inductive Profile : ℕ → (ℕ → ℕ) → Prop
  | terminal (r t : ℕ) (ht : 1 ≤ t) :
      Profile (r+t-1) (terminalCounts t r)
  | crossing {n : ℕ} {c : ℕ → ℕ} (t : ℕ) (ht : 2 ≤ t) (child : Profile n c) :
      Profile (n+2*t-1) (terminalCounts t (n+t-1) + c)

/-- One and the same profile dominates the entire count sequence. -/
def ProfileBound (h : ℕ) (a : ℕ → ℕ) : Prop :=
  ∃ c, Profile h c ∧ ∀ s, a s ≤ c s

variable {h : ℕ} {a c : ℕ → ℕ}

theorem Profile.zero (p : Profile h c) : c 0 = 0 := by
  induction p with
  | terminal => rfl
  | crossing _ _ _ ih => simp [terminalCounts, ih]

lemma addSlot_terminal (t r : ℕ) :
    addSlot (terminalCounts t r) = terminalCounts t (r+1) := by
  funext s
  match s with
  | 0 => rfl
  | 1 => simp [addSlot,terminalCounts,binomBound]
  | s+2 => simp [addSlot,terminalCounts,binomBound_step,Nat.mul_add,add_comm]

lemma addSlot_sum (a b : ℕ → ℕ) : addSlot (a+b) = addSlot a + addSlot b := by
  funext s
  cases s with
  | zero => rfl
  | succ s => simp only [addSlot,Pi.add_apply]; omega

/-- Adding an optional component increases each owner budget and
the terminal slot budget by one. -/
theorem Profile.add_slot (p : Profile h c) : Profile (h+1) (addSlot c) := by
  induction p with
  | terminal r t ht =>
    rw [addSlot_terminal,show r+t-1+1 = r+1+t-1 by omega]
    exact .terminal _ _ ht
  | @crossing n c t ht _ ih =>
    rw [addSlot_sum,addSlot_terminal,show n+t-1+1 = n+1+t-1 by omega,
      show n+2*t-1+1 = n+1+2*t-1 by omega]
    exact .crossing _ ht ih

theorem Profile.add_slots (p : Profile h c) (r : ℕ) :
    Profile (h+r) (addSlot^[r] c) := by
  induction r with
  | zero => exact p
  | succ r ih =>
    rw [Function.iterate_succ_apply']
    exact ih.add_slot

/-- The smooth choice can be deferred to the terminal group. -/
theorem Profile.peel (p : Profile h c) :
    ∃ d, Profile (h+1) d ∧ ∀ s, c (s+1)+1 ≤ d (s+1) := by
  induction p with
  | terminal r t ht =>
    rw [show r+t-1+1 = r+(t+1)-1 by omega]
    refine ⟨_,.terminal r (t+1) (by omega),?_⟩
    intro s
    simp only [terminalCounts, Nat.add_mul, Nat.one_mul]
    exact Nat.add_le_add_left (binomBound_pos r s) _
  | @crossing n c t ht _ ih =>
    obtain ⟨d,hd,le⟩ := ih
    rw [show n+2*t-1+1 = n+1+2*t-1 by omega]
    refine ⟨_,.crossing t ht hd,?_⟩
    intro s
    simp only [Pi.add_apply,terminalCounts,Nat.add_assoc]
    exact Nat.add_le_add (Nat.mul_le_mul_left t (binomBound_mono (by omega) s)) (le s)

theorem ProfileBound.terminal {r t : ℕ} (ht : 1 ≤ t) (h0 : a 0 = 0)
    (ha : ∀ s, a (s+1) ≤ t*binomBound r s) : ProfileBound (r+t-1) a := by
  refine ⟨_,.terminal r t ht,?_⟩
  rintro (_|s)
  · exact h0.le
  · exact ha s

theorem ProfileBound.crossing {t : ℕ} (ht : 2 ≤ t) (hc : ProfileBound h c)
    (h0 : a 0 = 0) (ha : ∀ s, a (s+1) ≤ t*binomBound (h+t-1) s + c (s+1)) :
    ProfileBound (h+2*t-1) a := by
  obtain ⟨d,hd,le⟩ := hc
  refine ⟨_,.crossing t ht hd,?_⟩
  rintro (_|s)
  · rw [h0]; exact Nat.zero_le _
  · exact (ha s).trans (Nat.add_le_add_left (le _) _)

theorem ProfileBound.smooth (hc : ProfileBound h c) (h0 : a 0 = 0)
    (ha : ∀ s, a (s+1) ≤ c (s+1)+1) : ProfileBound (h+1) a := by
  obtain ⟨d,hd,le⟩ := hc
  obtain ⟨e,he,peel⟩ := hd.peel
  refine ⟨e,he,?_⟩
  rintro (_|s)
  · rw [h0]; exact Nat.zero_le _
  · exact (ha s).trans ((Nat.add_le_add_right (le _) _).trans (peel s))

/-- The other factors need only obey the cumulative binary bound.
No inclusion of the empty filling in those factors is required. -/
theorem ProfileBound.product {α : Type*} (hc : ProfileBound h c)
    (mono : Monotone c) (S : Finset α) (cost : α → ℕ) (r : ℕ)
    (hs : ∀ j, (S.filter fun x => cost x ≤ j).card ≤ binomBound r j)
    (ha : ∀ s, a s ≤ ∑ x ∈ S, c (s-cost x)) :
    ProfileBound (h+r) a := by
  obtain ⟨d,hd,le⟩ := hc
  have hz : c 0 = 0 := Nat.eq_zero_of_le_zero ((le 0).trans hd.zero.le)
  have more (k : ℕ) : ∀ j, (addSlot^[k] c) j ≤ (addSlot^[k] d) j := by
    induction k with
    | zero => exact le
    | succ k ih =>
      rw [Function.iterate_succ_apply',Function.iterate_succ_apply']
      rintro (_|j)
      · exact le_rfl
      · exact Nat.add_le_add (ih _) (ih _)
  exact ⟨_,hd.add_slots r,fun s => (ha s).trans
    ((slot_product_bound S cost r c hz mono hs s).trans (more r s))⟩

end Schiffer.FiniteList
