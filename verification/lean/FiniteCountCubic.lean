import FiniteCountBounds

/-!
# The sharp cubic bound at cutoff three

A crossing of multiplicity two adds exactly the increment of the cubic
numerator over three budget units. Three terminal profiles attain the
bound at budgets five, six and seven, and these crossings extend them to
every larger budget.
-/

namespace Schiffer.FiniteList

/-- The constant term depends on the budget modulo three. -/
def cubicCorrection (h : ℕ) : ℕ :=
  match h % 3 with
  | 0 => 63
  | 1 => 68
  | _ => 58

def cubicNumerator (h : ℕ) : ℕ := h^3 + 3*h + cubicCorrection h

def cubicBound (h : ℕ) : ℕ := cubicNumerator h / 9

private lemma cubicCorrection_bounds (h : ℕ) :
    58 ≤ cubicCorrection h ∧ cubicCorrection h ≤ 68 := by
  unfold cubicCorrection
  split <;> decide

private lemma twice_quadratic (r : ℕ) :
    2 * binomBound r 2 = r^2 + r + 2 := by
  have eq := numerator_zero r
  have : numerator r 0 = 2 * binomBound r 2 + 5 := by
    simp [numerator, show binomBound r 0 = 1 by simp [binomBound]]
  omega

private lemma cubic_step_two (n : ℕ) :
    cubicNumerator (n+3) = cubicNumerator n + 9*(2*binomBound (n+1) 2) := by
  have period : cubicCorrection (n+3) = cubicCorrection n := by
    unfold cubicCorrection
    rw [show (n+3)%3 = n%3 by omega]
  rw [twice_quadratic]
  unfold cubicNumerator
  rw [period]
  ring

/-- Polynomial comparison for a terminal profile with multiplicity k+1. -/
private lemma cubic_terminal_poly (r k : ℕ) :
    9 * ((k+1) * (r^2+r+2)) ≤ 2 * cubicNumerator (r+k) := by
  by_cases hr : r < 7
  · by_cases hk : k < 6
    · have small : ∀ i j : Fin 7, 9 * ((j.val+1) * (i.val^2+i.val+2)) ≤
          2 * cubicNumerator (i.val+j.val) := by decide
      exact small ⟨r, hr⟩ ⟨k, by omega⟩
    · obtain ⟨v, rfl⟩ : ∃ v, k = v+6 := ⟨k-6, by omega⟩
      unfold cubicNumerator
      have lo := (cubicCorrection_bounds (r+(v+6))).1
      interval_cases r <;> ring_nf at * <;> omega
  · by_cases hk : k < 6
    · obtain ⟨u, rfl⟩ : ∃ u, r = u+7 := ⟨r-7, by omega⟩
      unfold cubicNumerator
      have lo := (cubicCorrection_bounds (u+7+k)).1
      interval_cases k <;> ring_nf at * <;> omega
    · -- Above the small square, order the two variables before expanding.
      by_cases le : k+1 ≤ r
      · obtain ⟨u, rfl⟩ : ∃ u, k = u+6 := ⟨k-6, by omega⟩
        obtain ⟨v, rfl⟩ : ∃ v, r = u+7+v := ⟨r-(u+7), by omega⟩
        unfold cubicNumerator
        have lo := (cubicCorrection_bounds (u+7+v+(u+6))).1
        ring_nf at *
        omega
      · obtain ⟨u, rfl⟩ : ∃ u, r = u+7 := ⟨r-7, by omega⟩
        obtain ⟨v, rfl⟩ : ∃ v, k = u+6+v := ⟨k-(u+6), by omega⟩
        unfold cubicNumerator
        have lo := (cubicCorrection_bounds (u+7+(u+6+v))).1
        ring_nf at *
        omega

private lemma cubic_terminal (r t : ℕ) (ht : 1 ≤ t) :
    9 * (t * binomBound r 2) ≤ cubicNumerator (r+t-1) := by
  obtain ⟨k, rfl⟩ : ∃ k, t = k+1 := ⟨t-1, by omega⟩
  have bound := cubic_terminal_poly r k
  rw [← twice_quadratic] at bound
  rw [show r+(k+1)-1 = r+k by omega]
  have eq : 9*((k+1)*(2*binomBound r 2)) = 2*(9*((k+1)*binomBound r 2)) := by ring
  omega

/-- Crossings of multiplicity at least three have enough slack to cover
the change of residue between the child budget and its parent. -/
private lemma cubic_step_large (n t : ℕ) (ht : 3 ≤ t) :
    9*(t*binomBound (n+t-1) 2) + cubicNumerator n ≤ cubicNumerator (n+2*t-1) := by
  obtain ⟨v, rfl⟩ : ∃ v, t = v+3 := ⟨t-3, by omega⟩
  rw [show n+(v+3)-1 = n+v+2 by omega, show n+2*(v+3)-1 = n+2*v+5 by omega]
  let r := n+v+2
  have scaled : 9*((v+3)*(r^2+r+2)) + 2*cubicNumerator n ≤
      2*cubicNumerator (n+2*v+5) := by
    dsimp [r, cubicNumerator]
    have hi := (cubicCorrection_bounds n).2
    have lo := (cubicCorrection_bounds (n+2*v+5)).1
    ring_nf at *
    omega
  rw [← twice_quadratic] at scaled
  have eq : 9*((v+3)*(2*binomBound r 2)) = 2*(9*((v+3)*binomBound r 2)) := by ring
  rw [eq] at scaled
  change 9*((v+3)*binomBound r 2) + _ ≤ _
  omega

theorem Profile.cubic_numerator {h : ℕ} {c : ℕ → ℕ} (p : Profile h c) :
    9*c 3 ≤ cubicNumerator h := by
  induction p with
  | terminal r t ht => exact cubic_terminal r t ht
  | @crossing n c t ht child ih =>
    simp only [Pi.add_apply,terminalCounts,Nat.mul_add]
    by_cases two : t = 2
    · subst t
      rw [show n+2*2-1 = n+3 by omega, show n+2-1 = n+1 by omega, cubic_step_two]
      omega
    · exact (Nat.add_le_add_left ih _).trans (cubic_step_large n t (by omega))

theorem ProfileBound.cubic {h : ℕ} {a : ℕ → ℕ} (p : ProfileBound h a) :
    a 3 ≤ cubicBound h := by
  obtain ⟨c, hc, le⟩ := p
  unfold cubicBound
  have bound := hc.cubic_numerator
  have := le 3
  omega

/-- The bound is attained by a terminal profile at each of the three base
budgets. A crossing of multiplicity two then advances the budget by three. -/
theorem cubicNumerator_attained (h : ℕ) (hh : 5 ≤ h) :
    ∃ c, Profile h c ∧ 9*c 3 = cubicNumerator h := by
  induction h using Nat.strong_induction_on with
  | h h ih =>
    by_cases small : h < 8
    · interval_cases h
      · exact ⟨_, Profile.terminal 4 2 (by decide), by decide⟩
      · exact ⟨_, Profile.terminal 4 3 (by decide), by decide⟩
      · exact ⟨_, Profile.terminal 5 3 (by decide), by decide⟩
    · let n := h-3
      have eq : n+3 = h := by dsimp [n]; omega
      obtain ⟨c, hc, he⟩ := ih n (by omega) (by omega)
      rw [← eq]
      refine ⟨_, Profile.crossing 2 (by decide) hc, ?_⟩
      rw [cubic_step_two]
      change 9*(2*binomBound (n+1) 2 + c 3) = _
      omega

/-- The four binary budgets and the exceptional value at budget four
complete the exact maximum for all chamber budgets. -/
def cubicMaximum (h : ℕ) : ℕ :=
  if h < 4 then 2^h else if h = 4 then 14 else cubicBound h

theorem ProfileBound.cubic_maximum {h : ℕ} {a : ℕ → ℕ} (p : ProfileBound h a) :
    a 3 ≤ cubicMaximum h := by
  by_cases small : h < 4
  · rw [cubicMaximum, if_pos small]
    obtain ⟨c, hc, le⟩ := p
    exact (le 3).trans ((hc.binary 1).trans (by interval_cases h <;> decide))
  · rw [cubicMaximum, if_neg small]
    split
    · subst h
      obtain ⟨c, hc, le⟩ := p
      have hs := hc.strict_saving (by decide) 1
      have b : binomBound 4 (1+2) = 15 := by decide
      have ch : (4-3).choose 1 = 1 := by decide
      rw [b, ch] at hs
      change c 3 + 1 ≤ 15 at hs
      exact (le 3).trans (by omega)
    · exact p.cubic

theorem cubicMaximum_attained (h : ℕ) :
    ∃ c, Profile h c ∧ c 3 = cubicMaximum h := by
  by_cases large : 5 ≤ h
  · obtain ⟨c, hc, eq⟩ := cubicNumerator_attained h large
    refine ⟨c, hc, ?_⟩
    rw [cubicMaximum, if_neg (by omega), if_neg (by omega), cubicBound, ← eq]
    omega
  · interval_cases h
    · exact ⟨_, Profile.terminal 0 1 (by decide), by decide⟩
    · exact ⟨_, Profile.terminal 0 2 (by decide), by decide⟩
    · exact ⟨_, Profile.terminal 1 2 (by decide), by decide⟩
    · exact ⟨_, Profile.terminal 2 2 (by decide), by decide⟩
    · exact ⟨_, Profile.terminal 3 2 (by decide), by decide⟩

end Schiffer.FiniteList
