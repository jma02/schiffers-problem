import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Zify

/-!
# A weighted quadratic bound for the two-component count

The variables `x` and `y` count connected candidates and the whole list,
respectively. A weight `w` supplies that many outside partners for each
connected candidate. At a crossing the graph of that weighted comparison
bounds the contributions of its owner groups.
-/

namespace Schiffer.DegreeGraph

/-- Numerical certificate for the terminal, crossing, and smooth comparisons. -/
inductive Count : ℕ → ℕ → ℕ → Prop
  | terminal {h x y t : ℕ} (hx : x ≤ t) (ht : t ≤ h+1)
      (hy : y+t*t ≤ t*(h+2)) : Count h x y
  | crossing {h x y n a b t : ℕ} (ht : 2 ≤ t) (cost : n+2*t = h+1)
      (child : Count n a b) (hx : x ≤ a+t) (hy : y ≤ b+t*(h+1-t))
      (graph : ∀ w : ℕ, let T := h+w+2; let Y := y+w*x
        8 ≤ T → T^2 < 4*Y → ∃ D : ℕ, 4*(D+1) ≤ 3*T ∧ Y ≤ b+w*a+t*D) :
      Count h x y
  | smooth {n a b x y t : ℕ} (child : Count n a b)
      (hx : x ≤ a+1) (hy : y ≤ b+1+t*(a+1)) : Count (n+1+t) x y

/-- A square is zero or one modulo four. -/
private theorem square_round {T Y : ℕ} (h : 4*Y ≤ T^2+1) : 4*Y ≤ T^2 := by
  let k := T/2
  have parity : T = 2*k ∨ T = 2*k+1 := by dsimp [k]; omega
  rcases parity with he | ho
  · have sq : T^2 = 4*k^2 := by rw [he]; ring
    omega
  · have sq : T^2 = 4*(k^2+k)+1 := by rw [ho]; ring
    omega

/-- The chamber charge suffices for T ≤ 4t. Above that threshold,
the maximum degree of a putative violating graph bounds the owner charge. -/
private theorem crossing_step {T N t B Y : ℕ}
    (ht : 2 ≤ t) (cost : N+2*t = T+1)
    (child : 4*B ≤ N^2) (chambers : Y+t*(t+1) ≤ B+t*T)
    (graph : 8 ≤ T → T^2 < 4*Y → ∃ D : ℕ, 4*(D+1) ≤ 3*T ∧ Y ≤ B+t*D) :
    4*Y ≤ T^2 := by
  apply square_round
  have hN : (N:ℤ) = T+1-2*(t:ℤ) := by omega
  by_cases small : T ≤ 4*t
  · zify at small chambers child ⊢
    rw [hN] at child
    nlinarith only [child, chambers, small]
  by_cases done : 4*Y ≤ T^2
  · omega
  obtain ⟨D, cap, owners⟩ := graph (by omega) (by omega)
  have charge := Nat.mul_le_mul_left t cap
  have slack := mul_nonneg (show 0 ≤ (t:ℤ)-2 by omega)
    (show 0 ≤ (T:ℤ)-4*t by omega)
  zify at owners charge child ⊢
  rw [hN] at child
  nlinarith only [child, charge, owners, slack]

private theorem smooth_step {n a b k : ℕ} (ha : a ≤ n+1)
    (child : ∀ w : ℕ, 4*(b+w*a) ≤ (n+w+2)^2) :
    4*(b+k*a+k+1) ≤ (n+k+3)^2 := by
  by_cases small : k ≤ n
  · nlinarith only [child k, small]
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le (show n ≤ k by omega)
  have sum : b+(n+d)*a+(n+d)+1 ≤ (n+2)*(n+d+1) := by
    nlinarith only [child n, Nat.mul_le_mul_left d ha]
  zify at sum ⊢
  nlinarith only [sum, sq_nonneg ((d:ℤ)-1)]

/-- Uniform bound for the connected count and for every weighted list. -/
theorem Count.quarter {h x y : ℕ} (c : Count h x y) :
    x ≤ h+1 ∧ ∀ w : ℕ, 4*(y+w*x) ≤ (h+w+2)^2 := by
  induction c with
  | @terminal h x y t hx ht hy =>
    refine ⟨hx.trans ht, fun w => ?_⟩
    have hw := Nat.mul_le_mul_left w hx
    zify at hw hy ⊢
    nlinarith only [hw, hy, sq_nonneg ((h:ℤ)+w+2-2*t)]
  | @crossing h x y n a b t ht cost _ hx hy graph ih =>
    obtain ⟨ha, child⟩ := ih
    refine ⟨by omega, fun w => ?_⟩
    have room : t ≤ h+1 := by omega
    have hmul := congrArg (fun z : ℕ => t*z) (Nat.sub_add_cancel room)
    apply crossing_step (T := h+w+2) (N := n+w+2) (B := b+w*a) ht
      (by omega) (child w) _ (graph w)
    nlinarith only [hy, Nat.mul_le_mul_left w hx, hmul]
  | @smooth n a b x y t _ hx hy ih =>
    obtain ⟨ha, child⟩ := ih
    refine ⟨by omega, fun w => ?_⟩
    have bound := smooth_step (k := w+t) ha child
    nlinarith only [bound, hy, Nat.mul_le_mul_left w hx]

end Schiffer.DegreeGraph
