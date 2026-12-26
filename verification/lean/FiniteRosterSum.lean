import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.Ring.Nat

/-! # Sums of counts near a binary maximum -/

namespace Schiffer.FiniteList.MaterialGraph

/-- Above the half-block threshold, at most one summand can fall short of its
maximum. The excess of the doubled sum over the threshold is a power of two. -/
theorem sum_gaps {α : Type*} (S : Finset α) (f : α → ℕ) (k : ℕ) (pos : 1 ≤ k)
    (bound : ∀ x ∈ S, f x ≤ 2^k ∧
      (1 ≤ k → 2^k < 2*f x → ∃ j : ℕ, j < k ∧ f x = 2^(k-1) + 2^j))
    (big : (2*S.card-1) * 2^k < 2 * ∑ x ∈ S, f x) :
    ∃ j : ℕ, j < k ∧ 2 * ∑ x ∈ S, f x = (2*S.card-1) * 2^k + 2^(j+1) := by
  classical
  cases k with
  | zero => omega
  | succ n =>
    have nonempty : S.Nonempty := by
      by_contra h
      simp [Finset.not_nonempty_iff_eq_empty.mp h] at big
    have card_pos := Finset.card_pos.mpr nonempty
    have threshold : (2*S.card-1) * 2^(n+1) + 2^(n+1) = 2*(S.card*2^(n+1)) := by
      rw [← Nat.succ_mul, show (2*S.card-1).succ = 2*S.card by omega, Nat.mul_assoc]
    have block : (2:ℕ)^(n+1) = 2 * 2^n := by rw [pow_succ, Nat.mul_comm]
    let d := fun x => 2^(n+1) - f x
    have account : (∑ x ∈ S, d x) + ∑ x ∈ S, f x = S.card * 2^(n+1) := by
      rw [← Finset.sum_add_distrib]
      exact Finset.sum_const_nat fun x hx => Nat.sub_add_cancel (bound x hx).1
    have small : ∑ x ∈ S, d x < 2^n := by omega
    have local_gap (x : α) (hx : x ∈ S) : ∃ j ≤ n, d x + 2^j = 2^n := by
      have single := Finset.single_le_sum (f := d) (fun _ _ => Nat.zero_le _) hx
      have balance : d x + f x = 2^(n+1) := Nat.sub_add_cancel (bound x hx).1
      obtain ⟨j, hj, value⟩ := (bound x hx).2 pos (by omega)
      simp only [Nat.succ_sub_one] at value
      exact ⟨j, by omega, by omega⟩
    have loss (x : α) (hx : x ∈ S) (h : d x ≠ 0) : 2^n ≤ 2*d x := by
      obtain ⟨j, hj, eq⟩ := local_gap x hx
      have lt : j < n := lt_of_le_of_ne hj (fun e => by subst j; omega)
      have half : (2:ℕ)^(j+1) ≤ 2^n := Nat.pow_le_pow_right (by decide) lt
      rw [pow_succ] at half
      omega
    suffices ∃ j ≤ n, (∑ x ∈ S, d x) + 2^j = 2^n by
      obtain ⟨j, hj, eq⟩ := this
      refine ⟨j, by omega, ?_⟩
      rw [pow_succ (n := j)]
      omega
    by_cases full : ∀ x ∈ S, d x = 0
    · exact ⟨n, le_rfl, by rw [Finset.sum_eq_zero full, Nat.zero_add]⟩
    · push_neg at full
      obtain ⟨x, hx, dx⟩ := full
      have split := Finset.sum_erase_add S d hx
      have dx_large := loss x hx dx
      have rest : ∑ y ∈ S.erase x, d y = 0 := by
        apply Finset.sum_eq_zero
        intro y hy
        by_contra dy
        have dy_large := loss y (Finset.mem_of_mem_erase hy) dy
        have single := Finset.single_le_sum (f := d) (fun _ _ => Nat.zero_le _) hy
        omega
      rw [rest, Nat.zero_add] at split
      rw [← split]
      exact local_gap x hx

end Schiffer.FiniteList.MaterialGraph
