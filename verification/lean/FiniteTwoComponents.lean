import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Zify

/-!
# Two material components

Here h bounds the number of chambers still available, x counts the
connected candidates and y counts those with at most two components.
This file verifies the discrete part of the two-component theorem.
The geometric decomposition at a crossing or into disjoint carriers
is an input, proved separately in the manuscript.
-/

namespace Schiffer.TwoComponents

/-- The cases allowed by the geometric argument. Writing all costs as
sums avoids truncated subtraction in the chamber budget. -/
inductive Counts : ℕ → ℕ → ℕ → Prop
  /-- No free group, two required carriers, or a terminal smooth case. -/
  | terminal {h x y t : ℕ} (hx : x ≤ t) (ht : t ≤ h + 1)
      (hy : y + t*t ≤ t*(h+2)) : Counts h x y
  /-- At a crossing the free group costs at least 2t−1 chambers.
  Each of the t other groups has at most one connected candidate. -/
  | crossing {h x y n a b t : ℕ} (ht : 2 ≤ t) (cost : n + 2*t = h + 1)
      (child : Counts n a b) (hx : x ≤ a+t)
      (hy : y + t*t ≤ b + t*(h+1)) : Counts h x y
  /-- One required carrier. Each connected filling can be paired with
  any of t optional components. The outermost filling is connected. -/
  | smooth {n a b x y t : ℕ} (hn : 2 ≤ n) (child : Counts n a b)
      (hx : x ≤ a+1) (hy : y ≤ b+1+t*(a+1)) : Counts (n+1+t) x y

/-- The auxiliary integer is at least the number of connected choices.
The smooth step needs this lower bound, even though the conclusion
only involves the two-component count. -/
theorem Counts.certificate {h x y : ℕ} (c : Counts h x y) :
    ∃ m : ℕ, x ≤ m ∧ m ≤ h+1 ∧ 4*y + 3*m^2 ≤ 9+(4*h+2)*m := by
  induction c with
  | @terminal h x y t hx ht hy =>
      refine ⟨t, hx, ht, ?_⟩
      zify at *
      nlinarith [sq_nonneg ((t:ℤ)-3)]
  | @crossing h x y n a b t ht cost _ hx hy ih =>
      obtain ⟨m,ha,hm,hb⟩ := ih
      refine ⟨m+t, by omega, by omega, ?_⟩
      zify at *
      have nonneg := mul_nonneg (sub_nonneg.mpr ht)
        (show (0:ℤ) ≤ t+2*m by omega)
      nlinarith [congrArg (fun z : ℤ => z * m) cost]
  | @smooth n a b x y t hn _ hx hy ih =>
      obtain ⟨m,ha,hm,hb⟩ := ih
      refine ⟨m+1, by omega, by omega, ?_⟩
      nlinarith [Nat.mul_le_mul_left t ha]

/-- Optimizing the quadratic gives a sharp bound for this recurrence. -/
theorem Counts.bound {h x y : ℕ} (c : Counts h x y) :
    y ≤ (h^2+h+7)/3 := by
  obtain ⟨m,_,_,ha⟩ := c.certificate
  apply (Nat.le_div_iff_mul_le (by decide : 0 < 3)).mpr
  zify at *
  nlinarith [sq_nonneg (3*(m:ℤ) - (2*h+1))]

/-- Above the vertex of the quadratic, a high connected count further
limits the number of two-component members. -/
theorem Counts.many_connected {h x y : ℕ} (c : Counts h x y)
    (hx : 2*h+1 ≤ 3*x) :
    4*y + 3*x^2 ≤ 9+(4*h+2)*x := by
  obtain ⟨m,hm,_,ha⟩ := c.certificate
  zify at *
  nlinarith [mul_nonneg (sub_nonneg.mpr hm)
    (show (0:ℤ) ≤ 3*(m+x)-(4*h+2) by omega)]

/-- Equality in the abstract recurrence at every h ≥ 2. This is a
statement about counts, with no assertion of a scattering realization. -/
theorem recurrence_attained (h : ℕ) (hh : 2 ≤ h) :
    ∃ x, Counts h x ((h^2+h+7)/3) := by
  induction h using Nat.strong_induction_on with
  | h h ih =>
    by_cases small : h < 5
    · have cases : h = 2 ∨ h = 3 ∨ h = 4 := by omega
      rcases cases with rfl | rfl | rfl
      · exact ⟨2, .terminal (t := 2) le_rfl (by decide) (by decide)⟩
      · exact ⟨3, .terminal (t := 3) le_rfl (by decide) (by decide)⟩
      · exact ⟨3, .terminal (t := 3) le_rfl (by decide) (by decide)⟩
    obtain ⟨n,rfl⟩ : ∃ n, h = n+3 := ⟨h-3, by omega⟩
    obtain ⟨x,c⟩ := ih n (by omega) (by omega)
    refine ⟨x+2, .crossing (t := 2) (by decide) (by omega) c le_rfl ?_⟩
    have eq : (n+3)^2+(n+3)+7 = n^2+n+7+3*(2*n+4) := by nlinarith
    rw [eq]
    omega

end Schiffer.TwoComponents
