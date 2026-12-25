import FiniteComponentCodes

namespace Schiffer.FiniteList

private lemma binomBound_spread (a b s : ℕ) (h : a ≤ b) :
    binomBound (a + 1) s + binomBound b s ≤
      binomBound a s + binomBound (b + 1) s := by
  cases s with
  | zero => simp [binomBound]
  | succ s =>
    rw [binomBound_step, binomBound_step]
    have := binomBound_mono h s
    omega

private lemma binomBound_midpoint (n k s : ℕ) :
    2 * binomBound (n + k) s ≤ binomBound n s + binomBound (n + 2 * k) s := by
  induction k generalizing n with
  | zero => simp [two_mul]
  | succ k ih =>
    have inner := ih (n + 1)
    have outer := binomBound_spread n (n + 1 + 2 * k) s (by omega)
    rw [show n + 1 + k = n + (k + 1) by omega] at inner
    rw [show n + 1 + 2 * k + 1 = n + 2 * (k + 1) by omega] at outer
    exact inner.trans outer

/-- Sum Pascal's increments across an odd interval. Each pair of increments
equidistant from its middle contributes at least twice the middle increment. -/
private lemma binomBound_odd_interval (n k s : ℕ) :
    (2 * k + 1) * binomBound (n + k) s + binomBound n (s + 1) ≤
      binomBound (n + 2 * k + 1) (s + 1) := by
  induction k generalizing n with
  | zero => simp [binomBound_step]
  | succ k ih =>
    have inner := ih (n + 1)
    have ends := binomBound_midpoint n (k + 1) s
    rw [show n + 1 + k = n + (k + 1) by omega, binomBound_step n s,
      show n + 1 + 2 * k + 1 = n + 2 * (k + 1) by omega] at inner
    rw [show 2 * (k + 1) + 1 = (2 * k + 1) + 2 by omega, Nat.add_mul,
      binomBound_step (n + 2 * (k + 1)) s]
    omega

/-- The cost of the free child and its crossing terms fits within the
budget obtained by restoring the consumed chambers. -/
theorem free_count_step (n t s : ℕ) (ht : 2 ≤ t) :
    3 * t * binomBound (n + t - 1) s + 2 * binomBound n (s + 1) ≤
      2 * binomBound (n + 2 * t - 1) (s + 1) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (show t ≠ 0 by omega)
  have interval := binomBound_odd_interval n k s
  have coeff := Nat.mul_le_mul_right (binomBound (n + k) s)
    (show 3 * (k + 1) ≤ 2 * (2 * k + 1) by omega)
  rw [Nat.mul_assoc 2 (2 * k + 1)] at coeff
  rw [Nat.succ_eq_add_one, show n + (k + 1) - 1 = n + k by omega,
    show n + 2 * (k + 1) - 1 = n + 2 * k + 1 by omega]
  omega

end Schiffer.FiniteList
