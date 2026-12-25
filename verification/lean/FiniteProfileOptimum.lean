import FiniteCountCubic

/-!
# The exact pointwise maximum over counting profiles

At each positive component cutoff we maximize over the size of the terminal
group or the first crossing. The remaining budget strictly decreases at a
crossing. The maximizing profile may depend on the cutoff.
-/

namespace Schiffer.FiniteList

private def profileScore (h s t : ℕ) (child : (n : ℕ) → n < h → ℕ) : ℕ :=
  let terminal := t * binomBound (h+1-t) s
  if ht : 2 ≤ t ∧ 2*t-1 ≤ h then
    max terminal (t * binomBound (h-t) s + child (h+1-2*t) (by omega))
  else terminal

/-- The largest count of a profile with chamber budget `h` at cutoff `s`. -/
def profileMax (h s : ℕ) : ℕ :=
  match s with
  | 0 => 0
  | k+1 => (Finset.Icc 1 (h+1)).sup fun t =>
      profileScore h k t fun n _ => profileMax n (k+1)
termination_by h

@[simp] theorem profileMax_zero (h : ℕ) : profileMax h 0 = 0 := by
  rw [profileMax]

/-- At a fixed multiplicity, take the better of the terminal choice and
the crossing when its cost fits the chamber budget. -/
theorem profileMax_succ (h s : ℕ) :
    profileMax h (s+1) = (Finset.Icc 1 (h+1)).sup (fun t =>
      if 2 ≤ t ∧ 2*t-1 ≤ h then
        max (t * binomBound (h+1-t) s) (t * binomBound (h-t) s + profileMax (h+1-2*t) (s+1))
      else t * binomBound (h+1-t) s) := by
  rw [profileMax]
  simp only [profileScore, dite_eq_ite]

private theorem terminal_le_score (h s t : ℕ) (child : (n : ℕ) → n < h → ℕ) :
    t * binomBound (h+1-t) s ≤ profileScore h s t child := by
  unfold profileScore
  split
  · exact le_max_left _ _
  · exact le_rfl

/-- Every profile lies below the pointwise optimum. -/
theorem Profile.le_profileMax {h : ℕ} {p : ℕ → ℕ} (hp : Profile h p) (s : ℕ) :
    p s ≤ profileMax h s := by
  induction hp with
  | terminal r t ht =>
    cases s with
    | zero => simp [terminalCounts]
    | succ s =>
      let h := r+t-1
      have hr : h+1-t = r := by dsimp [h]; omega
      have hm : t ∈ Finset.Icc 1 (h+1) := Finset.mem_Icc.mpr ⟨ht, by dsimp [h]; omega⟩
      change t * binomBound r s ≤ profileMax h (s+1)
      rw [profileMax, ← hr]
      exact Finset.le_sup_of_le hm (terminal_le_score _ _ _ _)
  | @crossing n c t ht hc ih =>
    cases s with
    | zero => simp [terminalCounts, hc.zero]
    | succ s =>
      let h := n+2*t-1
      have hh : 2 ≤ t ∧ 2*t-1 ≤ h := ⟨ht, by dsimp [h]; omega⟩
      have hm : t ∈ Finset.Icc 1 (h+1) := Finset.mem_Icc.mpr ⟨by omega, by dsimp [h]; omega⟩
      change t * binomBound (n+t-1) s + c (s+1) ≤ profileMax h (s+1)
      rw [profileMax]
      apply Finset.le_sup_of_le hm
      simp only [profileScore, dif_pos hh]
      apply le_trans _ (le_max_right _ _)
      rw [show h-t = n+t-1 by dsimp [h]; omega, show h+1-2*t = n by dsimp [h]; omega]
      exact Nat.add_le_add_left ih _

/-- The recurrence bounds every count sequence dominated by a profile. -/
theorem ProfileBound.le_profileMax {h : ℕ} {c : ℕ → ℕ} (hc : ProfileBound h c) (s : ℕ) :
    c s ≤ profileMax h s := by
  obtain ⟨p, hp, hle⟩ := hc
  exact (hle s).trans (hp.le_profileMax s)

private theorem terminalProfile {h t : ℕ} (ht : t ∈ Finset.Icc 1 (h+1)) :
    Profile h (terminalCounts t (h+1-t)) := by
  obtain ⟨hpos, hle⟩ := Finset.mem_Icc.mp ht
  have p := Profile.terminal (h+1-t) t hpos
  rwa [show h+1-t+t-1 = h by omega] at p

/-- For each cutoff, some profile attains the recurrence exactly. -/
theorem profileMax_attained (h s : ℕ) :
    ∃ p, Profile h p ∧ p s = profileMax h s := by
  induction h using Nat.strong_induction_on with
  | h h ih =>
    cases s with
    | zero =>
      refine ⟨_, terminalProfile (t := 1) (Finset.mem_Icc.mpr ⟨le_rfl, by omega⟩), ?_⟩
      simp [terminalCounts]
    | succ s =>
      let score := fun t => profileScore h s t fun n _ => profileMax n (s+1)
      have hne : (Finset.Icc 1 (h+1)).Nonempty :=
        ⟨1, Finset.mem_Icc.mpr ⟨le_rfl, by omega⟩⟩
      obtain ⟨t, ht, he⟩ := Finset.exists_mem_eq_sup _ hne score
      rw [profileMax]
      change ∃ p, Profile h p ∧ p (s+1) = (Finset.Icc 1 (h+1)).sup score
      rw [he]
      dsimp only [score, profileScore]
      split
      next hcross =>
        rcases le_total (t * binomBound (h-t) s + profileMax (h+1-2*t) (s+1))
            (t * binomBound (h+1-t) s) with hterm | hfree
        · rw [max_eq_left hterm]
          exact ⟨_, terminalProfile ht, rfl⟩
        · rw [max_eq_right hfree]
          obtain ⟨c, hc, heq⟩ := ih (h+1-2*t) (by omega)
          have p := Profile.crossing t hcross.1 hc
          rw [show h+1-2*t+2*t-1 = h by omega,
            show h+1-2*t+t-1 = h-t by omega] at p
          exact ⟨_, p, by simp only [Pi.add_apply, terminalCounts, heq]⟩
      next => exact ⟨_, terminalProfile ht, rfl⟩

/-- Enlarging the chamber budget cannot lower the optimum at a fixed cutoff. -/
theorem profileMax_mono (s : ℕ) : Monotone fun h => profileMax h s := by
  apply monotone_nat_of_le_succ
  intro h
  obtain ⟨p, hp, he⟩ := profileMax_attained h s
  rw [← he]
  have hle := hp.add_slot.le_profileMax s
  cases s with
  | zero => simp [hp.zero]
  | succ s => exact (Nat.le_add_right _ _).trans hle

theorem profileMax_one (h : ℕ) : profileMax h 1 = h+1 := by
  obtain ⟨p, hp, he⟩ := profileMax_attained h 1
  obtain ⟨m, lo, hi, _⟩ := hp.two.certificate
  have ht := (Profile.terminal 0 (h+1) (by omega)).le_profileMax 1
  rw [show 0+(h+1)-1 = h by omega] at ht
  simp only [terminalCounts, show binomBound 0 0 = 1 by decide, mul_one] at ht
  omega

private theorem quadratic_attained (h : ℕ) (hh : 2 ≤ h) :
    ∃ p, Profile h p ∧ p 2 = (h^2+h+7)/3 := by
  induction h using Nat.strong_induction_on with
  | h h ih =>
    by_cases small : h < 5
    · interval_cases h
      · exact ⟨_, Profile.terminal 1 2 (by decide), by decide⟩
      · exact ⟨_, Profile.terminal 1 3 (by decide), by decide⟩
      · exact ⟨_, Profile.terminal 2 3 (by decide), by decide⟩
    obtain ⟨n,rfl⟩ : ∃ n, h = n+3 := ⟨h-3, by omega⟩
    obtain ⟨p,hp,he⟩ := ih n (by omega) (by omega)
    refine ⟨_, Profile.crossing 2 (by decide) hp, ?_⟩
    change 2*binomBound (n+1) 1 + p 2 = _
    rw [bound_one, he, show (n+3)^2+(n+3)+7 = n^2+n+7+3*(2*n+4) by ring]
    omega

theorem profileMax_two (h : ℕ) :
    profileMax h 2 = if h < 2 then h+1 else (h^2+h+7)/3 := by
  obtain ⟨p, hp, he⟩ := profileMax_attained h 2
  split
  · have lo := (Profile.terminal 0 (h+1) (by omega)).le_profileMax 2
    rw [show 0+(h+1)-1 = h by omega] at lo
    simp only [terminalCounts, show binomBound 0 1 = 1 by decide, mul_one] at lo
    exact le_antisymm (he ▸ (hp.binary 0).trans (by interval_cases h <;> decide)) lo
  · obtain ⟨q,hq,eq⟩ := quadratic_attained h (by omega)
    exact le_antisymm (he ▸ hp.two.bound) (eq ▸ hq.le_profileMax 2)

theorem profileMax_three (h : ℕ) : profileMax h 3 = cubicMaximum h := by
  obtain ⟨p,hp,he⟩ := profileMax_attained h 3
  obtain ⟨q,hq,eq⟩ := cubicMaximum_attained h
  have ub : ProfileBound h p := ⟨p,hp,fun _ => le_rfl⟩
  exact le_antisymm (he ▸ ub.cubic_maximum) (eq ▸ hq.le_profileMax 3)

end Schiffer.FiniteList
