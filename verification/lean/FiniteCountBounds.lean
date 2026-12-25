import FiniteCountProfile
import FiniteCountStrict
import FiniteComponentCover

/-!
# A strict saving for every intermediate component cutoff

The input is a comparison profile, as described in FiniteCountProfile.
A single such profile controls all cutoffs. No analytic results about
joint corners or carrier decompositions are assumed to be formalized.
-/

namespace Schiffer.FiniteList

/-- Three times the majorant at cutoff j+2. -/
def numerator (h j : ℕ) :=
  2 * binomBound h (j+2) + binomBound h j + 4 * h.choose j

lemma numerator_step (h j : ℕ) :
    numerator (h+1) (j+1) = numerator h j + numerator h (j+1) := by
  unfold numerator
  rw [binomBound_step h (j+2), binomBound_step h j, Nat.choose_succ_succ']
  simp only [Nat.add_assoc,Nat.reduceAdd]
  omega

lemma numerator_eq (h j : ℕ) :
    numerator h j + (h+1).choose (j+2) =
    3*binomBound h (j+2) + 4*h.choose j := by
  unfold numerator
  rw [Nat.choose_succ_succ' h (j+1),binomBound_last h (j+1),binomBound_last h j]
  omega

lemma bound_one (h : ℕ) : binomBound h 1 = h + 1 := by
  simp [binomBound, Finset.sum_range_succ, add_comm]

lemma numerator_zero (h : ℕ) : numerator h 0 = h^2+h+7 := by
  induction h with
  | zero => decide
  | succ h ih =>
    have eq (n : ℕ) : numerator n 0 = 2*binomBound n 2 + 5 := by
      simp [numerator, show binomBound n 0 = 1 by simp [binomBound]]
    rw [eq,binomBound_step h 1,bound_one]
    rw [eq] at ih
    nlinarith

private lemma terminal_two (r t : ℕ) (ht : 1 ≤ t) :
    3 * (t * binomBound r 1) ≤ numerator (r+t-1) 0 := by
  rw [numerator_zero,bound_one]
  have h : r+t-1+1 = r+t := by omega
  generalize r+t-1 = k at *
  zify at *
  nlinarith [sq_nonneg (2*(r:ℤ)-t-1), sq_nonneg ((t:ℤ)-3),
    congrArg (fun x : ℤ => x^2) h]

private lemma le_more (h j : ℕ) : h + 1 ≤ binomBound h (j+1) := by
  induction j with
  | zero => exact (bound_one h).ge
  | succ j ih =>
    rw [binomBound_last h (j+1)]
    exact ih.trans (Nat.le_add_right _ _)

theorem terminal_numerator (r t : ℕ) (ht : 1 ≤ t) (j : ℕ) :
    3 * (t * binomBound r (j+1)) ≤ numerator (r+t-1) j := by
  induction r generalizing j with
  | zero =>
    cases j with
    | zero => exact terminal_two 0 t ht
    | succ j =>
      have e : binomBound 0 (j+2) = 1 := by simp [binomBound, Finset.sum_range_succ']
      rw [e,Nat.mul_one]
      unfold numerator
      have a := le_more (0+t-1) j
      have b := le_more (0+t-1) (j+2)
      simp only [Nat.add_assoc,Nat.reduceAdd] at b ⊢
      omega
  | succ r ih =>
    cases j with
    | zero => exact terminal_two (r+1) t ht
    | succ j =>
      rw [show r+1+t-1 = (r+t-1)+1 by omega, numerator_step,
        binomBound_step r (j+1), Nat.mul_add, Nat.mul_add]
      exact Nat.add_le_add (ih j) (ih (j+1))

variable {h : ℕ} {a c : ℕ → ℕ}

theorem Profile.numerator_bound (p : Profile h c) (j : ℕ) :
    3*c (j+2) ≤ numerator h j := by
  induction p with
  | terminal r t ht => exact terminal_numerator r t ht j
  | @crossing n c t ht child ih =>
    have step := free_count_step n t (j+1) ht
    have le : n ≤ n + 2*t - 1 := by omega
    have b := binomBound_mono le j
    have ch := Nat.choose_le_choose j le
    unfold numerator at *
    rw [Pi.add_apply,terminalCounts,Nat.mul_add,← Nat.mul_assoc]
    simp only [Nat.add_assoc,Nat.reduceAdd] at step
    omega

theorem Profile.two (p : Profile h c) :
    Schiffer.TwoComponents.Counts h (c 1) (c 2) := by
  have b0 (r : ℕ) : binomBound r 0 = 1 := by simp [binomBound]
  induction p with
  | terminal r t ht =>
    simp only [terminalCounts,b0,bound_one,mul_one]
    apply Schiffer.TwoComponents.Counts.terminal (t:=t) le_rfl (by omega)
    rw [show r+t-1+2 = r+t+1 by omega]
    nlinarith
  | @crossing n c t ht _ ih =>
    simp only [Pi.add_apply,terminalCounts,b0,bound_one,mul_one]
    refine .crossing ht (by omega) ih (by omega) ?_
    rw [show n+t-1+1 = n+t by omega,show n+2*t-1+1 = n+2*t by omega]
    nlinarith

private lemma terminal_binary (r k j : ℕ) :
    (k+1)*binomBound r (j+1) ≤ binomBound (r+k) (j+2) := by
  induction k with
  | zero =>
    rw [Nat.zero_add,one_mul]
    exact (Nat.le_add_right _ _).trans (binomBound_last r (j+1)).ge
  | succ k ih =>
    rw [Nat.succ_mul,← Nat.add_assoc r k 1,binomBound_step (r+k) (j+1),Nat.add_comm]
    exact Nat.add_le_add (binomBound_mono (Nat.le_add_right r k) _) ih

theorem Profile.binary (p : Profile h c) (j : ℕ) : c (j+2) ≤ binomBound h (j+2) := by
  induction p with
  | terminal r t ht =>
    obtain ⟨k,rfl⟩ := Nat.exists_eq_succ_of_ne_zero (show t ≠ 0 by omega)
    rw [show r+k.succ-1 = r+k by omega]
    exact terminal_binary r k j
  | @crossing n c t ht child ih =>
    simp only [Pi.add_apply,terminalCounts]
    exact (Nat.add_le_add_left ih _).trans
      ((Nat.le_add_right _ _).trans (strict_free n t j ht))

theorem Profile.strict_saving (p : Profile h c) (hh : 3 ≤ h) (j : ℕ) :
    c (j+2) + (h-3).choose j ≤ binomBound h (j+2) := by
  cases p with
  | terminal r t ht => exact strict_terminal t r j ht hh
  | @crossing n c t ht child =>
    simp only [Pi.add_apply,terminalCounts]
    exact (Nat.add_le_add_right (Nat.add_le_add_left (child.binary j) _) _).trans
      (strict_free n t j ht)

/-- Both improvements hold at the same time. At j+2<h the second
one removes at least one term from the ordinary binary bound. -/
theorem ProfileBound.all_counts (p : ProfileBound h a) (j : ℕ) :
    3*a (j+2)+(h+1).choose (j+2) ≤ 3*binomBound h (j+2)+4*h.choose j ∧
    (3 ≤ h → a (j+2)+(h-3).choose j ≤ binomBound h (j+2)) := by
  obtain ⟨c,hc,le⟩ := p
  constructor
  · rw [← numerator_eq]
    exact Nat.add_le_add_right ((Nat.mul_le_mul_left 3 (le _)).trans
      (hc.numerator_bound j)) _
  · intro hh
    exact (Nat.add_le_add_right (le _) _).trans (hc.strict_saving hh j)

end Schiffer.FiniteList
