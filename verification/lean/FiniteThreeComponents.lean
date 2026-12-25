import FiniteTwoComponents
import Mathlib.Data.Nat.Choose.Cast

/-!
# Three material components

The constructors record the chamber charges, component counts and product estimates
of the geometric decomposition of a compulsory family. They contain no cubic bounds.
The two-component input is the discrete recurrence in `FiniteTwoComponents`.
-/

namespace Schiffer.ThreeComponents

/-- Number of ordinary code words with at most two entries. -/
def code₂ (r : ℕ) := 1 + r + r.choose 2

/-- The geometric cases for the budget and the number of choices. -/
inductive Counts : ℕ → ℕ → Prop
  | singleton {h l : ℕ} (count : l ≤ 1) : Counts h l
  | enlarge {n h l : ℕ} (child : Counts n l) (budget : n ≤ h) : Counts h l
  | smooth {n l u : ℕ} (child : Counts n u) (count : l ≤ u + 1) : Counts (n+1) l
  | owners {h t k l : ℕ} (ht : 2 ≤ t) (budget : k+t = h+1)
      (count : l ≤ t * code₂ k) : Counts h l
  | free {h t k n l u : ℕ} (ht : 2 ≤ t) (ownersBudget : k+t = h)
      (freeBudget : n+2*t = h+1) (child : Counts n u)
      (count : l ≤ u + t * code₂ k) : Counts h l
  | optional {H q x y u l : ℕ} (core : TwoComponents.Counts H x y)
      (child : Counts H u) (count : l ≤ u + q*y + q.choose 2*x) : Counts (H+q) l
  | compulsory {H r x y z₁ z₂ l : ℕ} (core : TwoComponents.Counts H x y)
      (zeroBudget : H = 0 → x ≤ 1 ∧ y ≤ 1)
      (one : z₁ ≤ r+1) (two : z₁+z₂ ≤ code₂ r)
      (count : l ≤ z₁*y + z₂*x) : Counts (H+r) l

private def cubic (h : ℚ) := 1 + 20*h/9 + h^3/9
private def quadratic (H m : ℚ) := (9 + (4*H+2)*m - 3*m^2)/4

private theorem cast_code (k : ℕ) : (code₂ k : ℚ) = 1 + k + k*(k-1)/2 := by
  simp [code₂, Nat.cast_choose_two]

private theorem certificate {H x y : ℕ} (core : TwoComponents.Counts H x y) :
    ∃ m : ℚ, 0 ≤ m ∧ (x : ℚ) ≤ m ∧ m ≤ H+1 ∧ (y : ℚ) ≤ quadratic H m := by
  obtain ⟨m, hx, hm, hy⟩ := core.certificate
  have hy' : 4*(y:ℚ) + 3*(m:ℚ)^2 ≤ 9+(4*(H:ℚ)+2)*m := by exact_mod_cast hy
  exact ⟨m, by positivity, by exact_mod_cast hx, by exact_mod_cast hm, by
    unfold quadratic
    linarith⟩

private theorem owners_estimate {h t : ℚ} (ht : 2 ≤ t) (budget : t ≤ h+1) :
    t*(1+(h+1-t)+(h+1-t)*(h-t)/2) ≤ cubic h := by
  have large : 0 ≤ 4*(h+3/2)-3*t := by linarith
  have hh : 0 ≤ h := by linarith
  have slack : 0 ≤ h*(h-9/2)^2/27 + (h-1)/8 - h/36 := by
    by_cases small : h ≤ 2
    · have sq : 1 ≤ (h-9/2)^2 := by
        nlinarith only [mul_self_le_mul_self (show (0:ℚ) ≤ 1 by decide)
          (show 1 ≤ 9/2-h by linarith)]
      nlinarith only [mul_le_mul_of_nonneg_left sq hh, ht, budget]
    · nlinarith only [mul_nonneg hh (sq_nonneg (h-9/2)), small]
  unfold cubic
  nlinarith only [mul_nonneg large (sq_nonneg (h+3/2-3*t)), slack, budget]

private theorem free_estimate {n t : ℚ} (ht : 2 ≤ t) :
    cubic n + t*(1+(n+t-1)+(n+t-1)*(n+t-2)/2) ≤ cubic (n+2*t-1) := by
  have hd : 0 ≤ 2*t-1 := by linarith
  unfold cubic
  nlinarith only [mul_nonneg (sub_nonneg.mpr ht) (sq_nonneg (n+t-1/2)),
    mul_nonneg hd (sq_nonneg (2*t-1)), ht]

private theorem optional_estimate {H q m : ℚ} (hq : q = 0 ∨ 1 ≤ q) :
    cubic H + q*quadratic H m + q*(q-1)/2*m ≤ cubic (H+q) := by
  unfold cubic quadratic
  rcases hq with rfl | hq
  · simp
  · have pos : 0 ≤ q := by linarith
    nlinarith only [mul_nonneg pos (sq_nonneg (3*m-2*H-q)),
      mul_nonneg (mul_nonneg pos (sub_nonneg.mpr hq)) (show 0 ≤ q+1 by linarith)]

private theorem certificate_dominates {H m : ℚ} (hm : 0 ≤ m) (hH : m ≤ H+1) :
    m ≤ quadratic H m := by
  unfold quadratic
  nlinarith only [mul_nonneg hm (sub_nonneg.mpr hH), sq_nonneg (m-3)]

/-- A positive-budget core paired with a compulsory rest. Here H = a+1 and r = q−1. -/
private theorem compulsory_estimate {a q m : ℚ} (ha : 0 ≤ a) (hq : 1 ≤ q) :
    q*quadratic (a+1) m + (q-1)*(q-2)/2*m ≤ cubic (a+q) := by
  have tail : 0 ≤ q^4/36 - 13*q^2/36 + q - 1/3 := by
    by_cases small : q ≤ 5/3
    · nlinarith only [hq, mul_nonneg (show 0 ≤ q by linarith) (sub_nonneg.mpr small),
        sq_nonneg (q^2)]
    · nlinarith only [small, sq_nonneg (q^2-13/2)]
  have hq' : 0 < q := by linarith
  apply le_of_mul_le_mul_left (a := q) _ hq'
  unfold cubic quadratic
  nlinarith only [sq_nonneg (3*q*m - (2*a*q+q^2+2)), tail,
    mul_nonneg (mul_nonneg ha hq'.le) (sq_nonneg a), mul_nonneg ha hq'.le]

private theorem code_le_cubic (r : ℕ) : (code₂ r : ℚ) ≤ cubic r := by
  rw [cast_code]
  unfold cubic
  have hr : (0 : ℚ) ≤ r := by positivity
  nlinarith only [mul_nonneg hr (sq_nonneg (4*(r:ℚ)-9)), hr]

private theorem bound_rational {h l : ℕ} (c : Counts h l) : (l : ℚ) ≤ cubic h := by
  induction c with
  | @singleton h l count =>
    have hl : (l : ℚ) ≤ 1 := by exact_mod_cast count
    unfold cubic
    linarith [show (0 : ℚ) ≤ h by positivity, show (0 : ℚ) ≤ (h:ℚ)^3 by positivity]
  | @enlarge n h l _ budget ih =>
    have inc : (n : ℚ) ≤ h := by exact_mod_cast budget
    unfold cubic at *
    linarith [pow_le_pow_left₀ (show (0 : ℚ) ≤ n by positivity) inc 3]
  | @smooth n l u _ count ih =>
    have hl : (l : ℚ) ≤ u+1 := by exact_mod_cast count
    push_cast
    unfold cubic at *
    nlinarith [show (0 : ℚ) ≤ n by positivity, sq_nonneg (n:ℚ)]
  | @owners h t k l ht budget count =>
    have ht' : (2 : ℚ) ≤ t := by exact_mod_cast ht
    have budget' : (k : ℚ)+t = h+1 := by exact_mod_cast budget
    have h₁ : (k : ℚ) = h+1-t := by linarith
    have h₂ : (t : ℚ) ≤ h+1 := by linarith [show (0 : ℚ) ≤ k by positivity]
    have hl : (l : ℚ) ≤ t*(code₂ k : ℚ) := by exact_mod_cast count
    rw [cast_code, h₁] at hl
    linarith [owners_estimate ht' h₂]
  | @free h t k n l u ht ownersBudget freeBudget _ count ih =>
    have ht' : (2 : ℚ) ≤ t := by exact_mod_cast ht
    have budget₁ : (k : ℚ)+t = h := by exact_mod_cast ownersBudget
    have budget₂ : (n : ℚ)+2*t = h+1 := by exact_mod_cast freeBudget
    have hk : (k : ℚ) = n+t-1 := by linarith
    have hh : (h : ℚ) = n+2*t-1 := by linarith
    have hl : (l : ℚ) ≤ u+t*(code₂ k : ℚ) := by exact_mod_cast count
    rw [cast_code, hk] at hl
    rw [hh]
    linarith [free_estimate (n := n) ht']
  | @optional H q x y u l core _ count ih =>
    obtain ⟨m, _, hx, _, hy⟩ := certificate core
    have hl : (l : ℚ) ≤ u+(q : ℚ)*y+(q.choose 2 : ℚ)*x := by exact_mod_cast count
    have hq : (0 : ℚ) ≤ q := by positivity
    have cap := add_le_add (add_le_add ih (mul_le_mul_of_nonneg_left hy hq))
      (mul_le_mul_of_nonneg_left hx (show (0:ℚ) ≤ q.choose 2 by positivity))
    rw [Nat.cast_choose_two] at cap
    rw [Nat.cast_choose_two] at hl
    push_cast
    have discrete : (q : ℚ) = 0 ∨ 1 ≤ (q : ℚ) := by
      exact_mod_cast (show q = 0 ∨ 1 ≤ q by omega)
    exact hl.trans (cap.trans (optional_estimate discrete))
  | @compulsory H r x y z₁ z₂ l core zeroBudget one two count =>
    cases H with
    | zero =>
      obtain ⟨hx, hy⟩ := zeroBudget rfl
      have cap : l ≤ code₂ r := by
        calc l ≤ z₁*y + z₂*x := count
             _ ≤ z₁*1 + z₂*1 := Nat.add_le_add (Nat.mul_le_mul_left _ hy) (Nat.mul_le_mul_left _ hx)
             _ ≤ code₂ r := by simpa using two
      simpa using (show (l : ℚ) ≤ cubic r from (by exact_mod_cast cap : (l : ℚ) ≤ code₂ r).trans
        (code_le_cubic r))
    | succ a =>
      obtain ⟨m, hm, hx, hH, hy⟩ := certificate core
      push_cast at hH hy ⊢
      have h₁ : (z₁ : ℚ) ≤ r+1 := by exact_mod_cast one
      have h₂ : (z₁ : ℚ)+z₂ ≤ code₂ r := by exact_mod_cast two
      have hl : (l : ℚ) ≤ (z₁ : ℚ)*y+(z₂ : ℚ)*x := by exact_mod_cast count
      have joint := add_le_add
        (mul_le_mul_of_nonneg_left hy (show (0 : ℚ) ≤ z₁ by positivity))
        (mul_le_mul_of_nonneg_left hx (show (0 : ℚ) ≤ z₂ by positivity))
      have split := add_le_add
        (mul_le_mul_of_nonneg_right h₁ (sub_nonneg.mpr (certificate_dominates hm hH)))
        (mul_le_mul_of_nonneg_right h₂ hm)
      rw [cast_code] at split
      have rest := compulsory_estimate (m := m) (show (0 : ℚ) ≤ a by positivity)
        (show (1 : ℚ) ≤ r+1 by linarith [show (0 : ℚ) ≤ r by positivity])
      rw [show (a : ℚ)+1+r = a+(r+1) by ring]
      exact (hl.trans joint).trans (le_trans (by linarith only [split]) rest)

/-- The integer part of 1 + 20h/9 + h³/9 bounds the number of choices. -/
theorem Counts.bound {h l : ℕ} (c : Counts h l) : l ≤ (9+20*h+h^3)/9 := by
  apply (Nat.le_div_iff_mul_le (by decide : 0 < 9)).mpr
  have cert := bound_rational c
  unfold cubic at cert
  exact_mod_cast (show (l : ℚ)*9 ≤ 9+20*h+(h:ℚ)^3 by linarith)

/-- The version with linear coefficient 9/4 follows as well. -/
theorem Counts.note_bound {h l : ℕ} (c : Counts h l) : l ≤ (36+81*h+4*h^3)/36 := by
  apply (Nat.le_div_iff_mul_le (by decide : 0 < 36)).mpr
  have cap := (Nat.le_div_iff_mul_le (by decide : 0 < 9)).mp c.bound
  omega

end Schiffer.ThreeComponents
