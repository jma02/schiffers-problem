import Lean

/-!
Two finite deductions used in the research ledger. Check with Lean 4.8 core.
Neither theorem models a Helmholtz field or constructs a geometric enclosure.
-/
namespace SchifferReview

/-- For a monomial with a positive and b conjugate factors, j and h are the
numbers of factors taken from the outgoing wave and its conjugate. -/
def phaseLabel (a b j h : Nat) : Int × Int :=
  ((j : Int) - h, ((a : Int) - b) - ((j : Int) - h))

/-- A largest monomial of a signed degree is the unique contributor to its
positive extreme phase. Maximality is required only within its signed degree. -/
theorem positiveExtreme {a b A B j h : Nat}
    (maximal : (A : Int) - B = (a : Int) - b → A ≤ a)
    (avail : j ≤ A)
    (same : phaseLabel A B j h = phaseLabel a b a 0) :
    A = a ∧ B = b ∧ j = a ∧ h = 0 := by
  have p := congrArg Prod.fst same
  have q := congrArg Prod.snd same
  simp [phaseLabel] at p q
  have balance : (A : Int) - B = (a : Int) - b := by omega
  have upper := maximal balance
  omega

/-- The negative extreme uses all conjugate outgoing factors. -/
theorem negativeExtreme {a b A B j h : Nat}
    (maximal : (A : Int) - B = (a : Int) - b → B ≤ b)
    (avail : h ≤ B)
    (same : phaseLabel A B j h = phaseLabel a b 0 b) :
    A = a ∧ B = b ∧ j = 0 ∧ h = b := by
  have p := congrArg Prod.fst same
  have q := congrArg Prod.snd same
  simp [phaseLabel] at p q
  have balance : (A : Int) - B = (a : Int) - b := by omega
  have upper := maximal balance
  omega

/-- Candidates already have the measured pattern. The enclosure theorem is an
input. The missing geometric assertion must produce its third candidate inside
the filled join of the same pair. -/
theorem singleton_iff_third_inside_join {Candidate Region : Type}
    (join : Candidate → Candidate → Region) (inside : Candidate → Region → Prop)
    (isolate : ∀ a b : Candidate, a ≠ b → ∃ u v : Candidate,
      u ≠ v ∧ ∀ x, inside x (join u v) → x = u ∨ x = v) :
    (∀ a b : Candidate, a = b) ↔
      (∀ a b : Candidate, a ≠ b → ∃ x, inside x (join a b) ∧ x ≠ a ∧ x ≠ b) := by
  constructor
  · intro unique a b different
    exact False.elim (different (unique a b))
  · intro third a b
    by_cases equal : a = b
    · exact equal
    · obtain ⟨u, v, distinct, only⟩ := isolate a b equal
      obtain ⟨x, lies, nu, nv⟩ := third u v distinct
      exact False.elim ((only x lies).elim nu nv)

end SchifferReview
