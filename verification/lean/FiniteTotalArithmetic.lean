import Mathlib.Data.Nat.Basic
import Mathlib.Tactic.Ring

/-!
# Total filling counts with a prescribed singleton count

The crossing bounds use the inequality `l + 1 ≤ 2^l` to pay for the free
group and the `l` nonsingleton owner groups. The separated-carrier bound
restores the full carrier and multiplies by the optional choices.
-/

namespace Schiffer.FiniteList.MaterialGraph

/-- Charge the nonsingleton owners and the free group to the free singletons. -/
theorem total_free_singletons {h r t m z l b y : ℕ} (_hr : 2 ≤ r) (ht : 2 ≤ t)
    (rr : r = m + z) (tt : t = m + l) (hz : 1 ≤ z) (enough : 2*t + z ≤ h+2)
    (child : b ≤ z * 2^(h+2-2*t-z))
    (count : y ≤ b + m * 2^(h+1-r) + l * max b (2^(h+1-t-z))) :
    y ≤ r * 2^(h+1-r) := by
  let n := h+1-t-z
  have budget : n + l = h+1-r := by dsimp [n]; omega
  have free : b ≤ z * 2^n := child.trans (Nat.mul_le_mul_left z
    (Nat.pow_le_pow_right (by decide) (by dsimp [n]; omega)))
  have owner : max b (2^n) ≤ z * 2^n :=
    max_le free (Nat.le_mul_of_pos_left _ hz)
  have groups : b + l * max b (2^n) ≤ z * 2^(h+1-r) := calc
    b + l * max b (2^n) ≤ z * 2^n + l * (z * 2^n) :=
      Nat.add_le_add free (Nat.mul_le_mul_left l owner)
    _ = (z * 2^n) * (l+1) := by ring
    _ ≤ (z * 2^n) * 2^l := Nat.mul_le_mul_left _ Nat.lt_two_pow_self
    _ = z * 2^(h+1-r) := by rw [← budget, pow_add, Nat.mul_assoc]
  calc
    y ≤ m * 2^(h+1-r) + (b + l * max b (2^n)) := by simpa only [Nat.add_left_comm,
      Nat.add_assoc] using count
    _ ≤ m * 2^(h+1-r) + z * 2^(h+1-r) := Nat.add_le_add_left groups _
    _ = r * 2^(h+1-r) := by rw [rr, Nat.add_mul]

/-- When every filling has an owner, each excess owner costs a binary choice. -/
theorem total_all_owners {h r t y : ℕ} (hr : 2 ≤ r) (rt : r ≤ t) (th : t ≤ h+1)
    (count : y ≤ t * 2^(h+1-t)) : y ≤ r * 2^(h+1-r) := by
  have coeff : t ≤ r * 2^(t-r) := calc
    t = r + (t-r) := by omega
    _ ≤ r + r * (t-r) := Nat.add_le_add_left (Nat.le_mul_of_pos_left _ (by omega)) _
    _ = r * ((t-r)+1) := by ring
    _ ≤ r * 2^(t-r) := Nat.mul_le_mul_left _ Nat.lt_two_pow_self
  calc
    y ≤ t * 2^(h+1-t) := count
    _ ≤ (r * 2^(t-r)) * 2^(h+1-t) := Nat.mul_le_mul_right _ coeff
    _ = r * 2^(h+1-r) := by
      rw [Nat.mul_assoc, ← pow_add, show t-r + (h+1-t) = h+1-r by omega]

/-- With zero free singletons, the extra charge on each owner pays for the free group. -/
theorem total_free_zero {h r t y : ℕ} (hr : 2 ≤ r) (rt : r ≤ t) (enough : 2*t ≤ h+1)
    (count : y ≤ 2^(h+1-2*t) + t * 2^(h-t)) : y ≤ r * 2^(h+1-r) := by
  have free : 2^(h+1-2*t) ≤ t * 2^(h-t) :=
    (Nat.pow_le_pow_right (by decide) (by omega : h+1-2*t ≤ h-t)).trans
      (Nat.le_mul_of_pos_left _ (by omega))
  apply total_all_owners hr rt (by omega)
  calc
    y ≤ 2^(h+1-2*t) + t * 2^(h-t) := count
    _ ≤ t * 2^(h-t) + t * 2^(h-t) := Nat.add_le_add_right free _
    _ = t * 2^(h+1-t) := by rw [show h+1-t = (h-t)+1 by omega, pow_succ]; ring

/-- Restore the whole carrier to the child list and count the optional pieces. -/
theorem total_smooth {h r d b y : ℕ} (hr : 2 ≤ r) (dh : d+r ≤ h+1)
    (child : b ≤ (r-1) * 2^(h+1-d-r)) (count : y ≤ (b+1) * 2^d) :
    y ≤ r * 2^(h+1-r) := by
  have product : 2^(h+1-d-r) * 2^d = 2^(h+1-r) := by
    rw [← pow_add, show h+1-d-r+d = h+1-r by omega]
  calc
    y ≤ (b+1) * 2^d := count
    _ ≤ ((r-1) * 2^(h+1-d-r) + 1) * 2^d := Nat.mul_le_mul_right _ (Nat.add_le_add_right child 1)
    _ = (r-1) * 2^(h+1-r) + 2^d := by rw [Nat.add_mul, Nat.mul_assoc, product, Nat.one_mul]
    _ ≤ (r-1) * 2^(h+1-r) + 2^(h+1-r) :=
      Nat.add_le_add_left (Nat.pow_le_pow_right (by decide) (by omega)) _
    _ = r * 2^(h+1-r) := by rw [← Nat.succ_mul, show (r-1).succ = r by omega]

end Schiffer.FiniteList.MaterialGraph
