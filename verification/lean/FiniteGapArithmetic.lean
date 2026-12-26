import FiniteTotalArithmetic

/-!
# Gaps in the total filling counts

In each case the count saves at least half of one singleton's binary choices.
-/

namespace Schiffer.FiniteList.MaterialGraph

private theorem twice_pow_le {i j : ℕ} (lt : i < j) : 2 * (2:ℕ)^i ≤ 2^j := calc
  2 * 2^i = 2^(i+1) := by rw [pow_succ, Nat.mul_comm]
  _ ≤ 2^j := Nat.pow_le_pow_right (by decide) lt

/-- The free group or one of the singleton owners saves half of a binary block. -/
theorem gap_free_singletons {h r t m z l b a y : ℕ} (hr : 2 ≤ r) (ht : 2 ≤ t)
    (rr : r = m + z) (tt : t = m + l) (hz : 1 ≤ z) (enough : 2*t + z ≤ h+2)
    (child : b ≤ z * 2^(h+2-2*t-z))
    (cap : a ≤ 2^(h+1-r)) (owner : a ≤ 2^(h-t))
    (count : y ≤ b + m * a + l * max b (2^(h+1-t-z))) :
    (2*r-1) * 2^(h+1-r) ≥ 2*y := by
  let n := h+1-t-z
  let K := 2^(h+1-r)
  have budget : n+l = h+1-r := by dsimp [n]; omega
  change y ≤ b + m*a + l * max b (2^n) at count
  change (2*r-1)*K ≥ 2*y
  have target : (2*r-1)*K + K = 2*(r*K) := by
    rw [← Nat.succ_mul, show (2*r-1).succ = 2*r by omega, Nat.mul_assoc]
  suffices 2*y + K ≤ 2*(r*K) by omega
  by_cases single : z = 1 ∧ 1 ≤ l
  · have full : b + m*K + l * max b (2^n) ≤ r*K :=
      total_free_singletons hr ht rr tt hz enough child le_rfl
    have half : 2*a ≤ K := (Nat.mul_le_mul_left 2 owner).trans
      (twice_pow_le (by omega : h-t < h+1-r))
    have saved : 2*(m*a) + K ≤ 2*(m*K) := calc
      2*(m*a) + K = m*(2*a) + K := by ring
      _ ≤ m*K + m*K := Nat.add_le_add (Nat.mul_le_mul_left m half)
        (Nat.le_mul_of_pos_left _ (by omega))
      _ = 2*(m*K) := by ring
    omega
  · have free : 2*b ≤ z * 2^n := calc
      2*b ≤ 2*(z * 2^(h+2-2*t-z)) := Nat.mul_le_mul_left _ child
      _ = z*(2 * 2^(h+2-2*t-z)) := by ring
      _ ≤ z*2^n := Nat.mul_le_mul_left _ (twice_pow_le (by dsimp [n]; omega))
    have owners : 2*(l * max b (2^n)) ≤ l*(z*2^n) := by
      by_cases zero : l = 0
      · simp [zero]
      · have half : 2 * max b (2^n) ≤ z*2^n := by
          rcases le_total b (2^n) with below | above
          · rw [max_eq_right below]
            exact Nat.mul_le_mul_right _ (by omega)
          · rw [max_eq_left above]
            exact free
        calc
          2*(l * max b (2^n)) = l*(2 * max b (2^n)) := by ring
          _ ≤ l*(z*2^n) := Nat.mul_le_mul_left _ half
    have groups : 2*(b + l * max b (2^n)) ≤ z*K := calc
      2*(b + l * max b (2^n)) ≤ z*2^n + l*(z*2^n) := by omega
      _ = (z*2^n)*(l+1) := by ring
      _ ≤ (z*2^n)*2^l := Nat.mul_le_mul_left _ Nat.lt_two_pow_self
      _ = z*K := by dsimp [K]; rw [← budget, pow_add, Nat.mul_assoc]
    have owned : m*a ≤ m*K := Nat.mul_le_mul_left _ cap
    have pay : K ≤ z*K := Nat.le_mul_of_pos_left _ hz
    have split : r*K = m*K + z*K := by rw [rr, Nat.add_mul]
    omega

/-- An excess owner reduces the binary exponent at least once. -/
theorem gap_all_owners {h r t y : ℕ} (hr : 2 ≤ r) (rt : r < t) (th : t ≤ h+1)
    (count : y ≤ t * 2^(h+1-t)) : (2*r-1) * 2^(h+1-r) ≥ 2*y := by
  have reduced : y ≤ (r+1) * 2^(h+1-(r+1)) :=
    total_all_owners (by omega) rt th count
  calc
    2*y ≤ 2*((r+1) * 2^(h+1-(r+1))) := Nat.mul_le_mul_left _ reduced
    _ = (r+1) * (2 * 2^(h+1-(r+1))) := by ring
    _ ≤ (r+1) * 2^(h+1-r) := Nat.mul_le_mul_left _ (twice_pow_le (by omega))
    _ ≤ (2*r-1) * 2^(h+1-r) := Nat.mul_le_mul_right _ (by omega)

/-- With zero free singletons the free group costs at most one extra owner. -/
theorem gap_free_zero {h r t y : ℕ} (hr : 2 ≤ r) (rt : r ≤ t) (enough : 2*t ≤ h+1)
    (count : y ≤ 2^(h+1-2*t) + t * 2^(h-t)) : (2*r-1) * 2^(h+1-r) ≥ 2*y := by
  apply gap_all_owners hr (t := t+1) (by omega) (by omega)
  rw [show h+1-(t+1) = h-t by omega, Nat.succ_mul]
  have free : (2:ℕ)^(h+1-2*t) ≤ 2^(h-t) := Nat.pow_le_pow_right (by decide) (by omega)
  omega

/-- With an unused binary choice the restored carrier costs at most half a block. -/
theorem gap_smooth {h r d b y : ℕ} (hr : 2 ≤ r) (dh : d+r < h+1)
    (child : b ≤ (r-1) * 2^(h+1-d-r)) (count : y ≤ (b+1) * 2^d) :
    (2*r-1) * 2^(h+1-r) ≥ 2*y := by
  have children : b * 2^d ≤ (r-1) * 2^(h+1-r) := calc
    b * 2^d ≤ ((r-1) * 2^(h+1-d-r)) * 2^d := Nat.mul_le_mul_right _ child
    _ = (r-1) * 2^(h+1-r) := by
      rw [Nat.mul_assoc, ← pow_add, show h+1-d-r+d = h+1-r by omega]
  have carrier : 2 * (2:ℕ)^d ≤ 2^(h+1-r) := twice_pow_le (by omega)
  rw [Nat.succ_mul] at count
  calc
    2*y ≤ 2*((r-1) * 2^(h+1-r)) + 2^(h+1-r) := by omega
    _ = (2*r-1) * 2^(h+1-r) := by
      rw [← Nat.mul_assoc, ← Nat.succ_mul, show (2*(r-1)).succ = 2*r-1 by omega]

end Schiffer.FiniteList.MaterialGraph
