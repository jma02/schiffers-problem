import Lean

namespace SchifferJet

/-- If jet ranks start positive and increase at each order before attaining
the dimension of the function space, order m suffices in dimension m+1. -/
theorem fullRankByOrder (m : Nat) (rank : Nat → Nat)
    (initial : 1 ≤ rank 0) (bounded : ∀ s, rank s ≤ m + 1)
    (monotone : ∀ s, rank s ≤ rank (s + 1))
    (growth : ∀ s, rank s < m + 1 → rank s < rank (s + 1)) :
    rank m = m + 1 := by
  have lower : ∀ s, s ≤ m → s + 1 ≤ rank s := by
    intro s
    induction s with
    | zero => exact fun _ => initial
    | succ s ih =>
      intro hs
      have h := ih (by omega)
      by_cases below : rank s < m + 1
      · have g := growth s below
        omega
      · have h' := monotone s
        omega
  have lo := lower m (Nat.le_refl m)
  have hi := bounded m
  omega

/-- A simultaneous test. A matching jet erases each directional residual;
the detector for each residual works for all directions. The step going
from globally zero residuals to the prescribed plane is an explicit input. -/
theorem detectAllDirections {Direction Field Axis : Type}
    (matchesJet : Direction → Field → Prop) (isPlane : Direction → Field → Prop)
    (zeroJet zeroField : Axis → Direction → Field → Prop)
    (differentiate : ∀ d f, matchesJet d f → ∀ j, zeroJet j d f)
    (injectiveJet : ∀ j d f, zeroJet j d f → zeroField j d f)
    (integrate : ∀ d f, matchesJet d f → (∀ j, zeroField j d f) → isPlane d f) :
    ∀ d f, matchesJet d f → isPlane d f := by
  intro d f h
  exact integrate d f h (fun j => injectiveJet j d f (differentiate d f h j))

end SchifferJet
