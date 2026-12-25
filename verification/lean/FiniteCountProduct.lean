import FiniteComponentCodes

namespace Schiffer.FiniteList

/-- One optional component may be absent or consume one unit of budget.
At zero budget the required component cannot be present. -/
def addSlot (c : ℕ → ℕ) : ℕ → ℕ
  | 0 => 0
  | j + 1 => c (j + 1) + c j

lemma iterate_addSlot_zero (c : ℕ → ℕ) (h0 : c 0 = 0) (r : ℕ) :
    (addSlot^[r] c) 0 = 0 := by
  cases r with
  | zero => exact h0
  | succ r => rw [Function.iterate_succ_apply']; rfl

private lemma noSlots (j : ℕ) : binomBound 0 j = 1 := by
  simp [binomBound, Finset.sum_range_succ']

private lemma zeroBudget (r : ℕ) : binomBound r 0 = 1 := by simp [binomBound]

private lemma increments_sum (c : ℕ → ℕ) (h0 : c 0 = 0) (hc : Monotone c) (s : ℕ) :
    ∑ k ∈ Finset.range s, (c (k+1) - c k) = c s := by
  induction s with
  | zero => simpa using h0.symm
  | succ s ih =>
    rw [Finset.sum_range_succ, ih]
    change c s + (c (s+1) - c s) = c (s+1)
    have h : c s ≤ c (s+1) := hc (Nat.le_succ s)
    omega

private lemma envelope_sum (c : ℕ → ℕ) (h0 : c 0 = 0) (hc : Monotone c) (r s : ℕ) :
    (addSlot^[r] c) (s+1) =
      ∑ k ∈ Finset.range (s+1), (c (k+1) - c k) * binomBound r (s-k) := by
  induction r generalizing s with
  | zero => simpa [noSlots] using (increments_sum c h0 hc (s+1)).symm
  | succ r ih =>
    rw [Function.iterate_succ_apply', addSlot]
    cases s with
    | zero => simp [ih, iterate_addSlot_zero _ h0, binomBound]
    | succ s =>
      rw [ih (s+1), ih s]
      rw [Finset.sum_range_succ (f := fun k => (c (k+1) - c k) * binomBound r (s+1-k)),
          Finset.sum_range_succ (f := fun k => (c (k+1) - c k) * binomBound (r+1) (s+1-k))]
      simp only [Nat.sub_self, zeroBudget, mul_one]
      rw [add_right_comm, ← Finset.sum_add_distrib]
      congr 1
      apply Finset.sum_congr rfl
      intro k hk
      have hk' := Finset.mem_range.mp hk
      have e : s+1-k = (s-k)+1 := by omega
      rw [e, binomBound_step, Nat.mul_add, add_comm]

/-- A cumulative bound on the choices in each budget controls their product
with every nondecreasing remaining count that vanishes at zero. -/
theorem slot_product_bound {α : Type*} (S : Finset α) (cost : α → ℕ) (r : ℕ)
    (c : ℕ → ℕ) (h0 : c 0 = 0) (hc : Monotone c)
    (ht : ∀ j, (S.filter (fun a => cost a ≤ j)).card ≤ binomBound r j) (s : ℕ) :
    (∑ a ∈ S, c (s - cost a)) ≤ (addSlot^[r] c) s := by
  cases s with
  | zero => simp [h0, iterate_addSlot_zero _ h0]
  | succ s =>
    let d := fun k => c (k+1) - c k
    have expand (a : α) : c (s+1-cost a) =
        ∑ k ∈ Finset.range (s+1), if cost a ≤ s-k then d k else 0 := by
      rw [← Finset.sum_filter]
      have e : (Finset.range (s+1)).filter (fun k => cost a ≤ s-k) =
          Finset.range (s+1-cost a) := by
        ext k
        simp only [Finset.mem_filter, Finset.mem_range]
        omega
      exact e ▸ (increments_sum c h0 hc _).symm
    simp_rw [expand]
    rw [Finset.sum_comm, envelope_sum c h0 hc]
    apply Finset.sum_le_sum
    intro k _
    rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul, Nat.mul_comm]
    exact Nat.mul_le_mul_left _ (ht _)

/-- With a fixed number of terminal choices, one required component leaves
the remaining budget available for the optional slots. -/
theorem slot_terminal (r s t : ℕ) :
    (addSlot^[r] (fun j => if j = 0 then 0 else t)) (s+1) = t * binomBound r s := by
  induction r generalizing s with
  | zero => simp [noSlots]
  | succ r ih =>
    rw [Function.iterate_succ_apply', addSlot]
    cases s with
    | zero =>
      simp [ih, iterate_addSlot_zero (fun j => if j = 0 then 0 else t) (by simp), zeroBudget]
    | succ s => rw [ih (s+1), ih s, binomBound_step, Nat.mul_add, add_comm]

end Schiffer.FiniteList
