import FiniteComponentCodes

/-!
# Strict savings from two distinguished slots

Pascal's identity counts the words that occupy both distinguished slots
in addition to the words that occupy at most one of the new slots.
-/

namespace Schiffer.FiniteList

private lemma choose_le_bound (n j : ℕ) : n.choose j ≤ binomBound n j := by
  unfold binomBound
  rw [Finset.sum_range_succ]
  omega

private lemma bound_next (n s : ℕ) :
    binomBound n (s + 1) = binomBound n s + n.choose (s + 1) := by
  unfold binomBound
  rw [Finset.sum_range_succ (n := s + 1)]

private lemma single_slots (m k j : ℕ) :
    binomBound m (j + 2) + k * binomBound m (j + 1) ≤ binomBound (m + k) (j + 2) := by
  induction k with
  | zero => simp
  | succ k ih =>
    have hm := binomBound_mono (Nat.le_add_right m k) (j + 1)
    rw [Nat.succ_mul, ← Nat.add_assoc m k 1, binomBound_step (m + k) (j + 1)]
    simp only [Nat.add_assoc, Nat.reduceAdd] at *
    omega

private lemma two_slots (m k j : ℕ) :
    binomBound m (j + 2) + (k + 2) * binomBound m (j + 1) + binomBound (m + k) j ≤
      binomBound (m + k + 2) (j + 2) := by
  have h := single_slots m k j
  have hm := binomBound_mono (Nat.le_add_right m k) (j + 1)
  rw [binomBound_step (m + k + 1) (j + 1), binomBound_step (m + k) j,
    binomBound_step (m + k) (j + 1), Nat.add_mul]
  simp only [Nat.add_assoc, Nat.reduceAdd] at *
  omega

private lemma choose_two_more (a r j : ℕ) (h : a + 2 ≤ r) :
    a.choose j ≤ r.choose (j + 2) := by
  apply le_trans _ (Nat.choose_le_choose (j + 2) h)
  rw [Nat.choose_succ_succ (a + 1) (j + 1), Nat.choose_succ_succ a j]
  omega

theorem strict_terminal (t r j : ℕ) (ht : 1 ≤ t) (hh : 3 ≤ r + t - 1) :
    t * binomBound r (j + 1) + (r + t - 1 - 3).choose j ≤ binomBound (r + t - 1) (j + 2) := by
  obtain _ | t := t
  · omega
  obtain _ | t := t
  · simp only [Nat.zero_add, one_mul, Nat.add_sub_cancel] at *
    rw [bound_next r (j + 1)]
    have h := choose_two_more (r - 3) r j (by omega)
    simpa only [Nat.add_assoc, Nat.reduceAdd] using Nat.add_le_add_left h (binomBound r (j + 1))
  obtain _ | t := t
  · rw [show r + 2 - 1 = r + 1 by omega, binomBound_step r (j + 1), bound_next r (j + 1)]
    have h := choose_two_more (r + 1 - 3) r j (by omega)
    simp only [Nat.add_assoc, Nat.reduceAdd] at *
    omega
  · have h := two_slots r t j
    have hlast := bound_next r (j + 1)
    have hc := (Nat.choose_le_choose j (show r + t + 2 - 3 ≤ r + t by omega)).trans
      (choose_le_bound (r + t) j)
    rw [show r + (t + 3) - 1 = r + t + 2 by omega, Nat.succ_mul (t + 2)]
    simp only [Nat.add_assoc, Nat.reduceAdd] at *
    omega

theorem strict_free (n t j : ℕ) (ht : 2 ≤ t) :
    t * binomBound (n + t - 1) (j + 1) + binomBound n (j + 2) +
        (n + 2 * t - 1 - 3).choose j ≤ binomBound (n + 2 * t - 1) (j + 2) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le ht
  let m := n + (2 + k) - 1
  have h := two_slots m k j
  have hm := binomBound_mono (show n ≤ m by dsimp [m]; omega) (j + 2)
  have hc := (Nat.choose_le_choose j (show m + k + 2 - 3 ≤ m + k by omega)).trans
    (choose_le_bound (m + k) j)
  change (2 + k) * binomBound m (j + 1) + _ + _ ≤ _
  rw [show n + 2 * (2 + k) - 1 = m + k + 2 by dsimp [m]; omega, Nat.add_comm 2 k]
  omega

end Schiffer.FiniteList
