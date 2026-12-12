import Lean

/-!
# Counting the obstacles in a comparison tree

From the repository root, run `lean verification/lean/finite_list_count.lean`.
This file uses only Lean core. It was written for 4.8.0 and also checked with 4.24.0.

In the manuscript each leaf labels one member of a finite subfamily. Geometry
provides the tree and the correspondence between its leaves and that subfamily.
The type `α` consists of admissible obstacles with the prescribed far field,
so a chamber witness may be outside the chosen subfamily. Geometry constructs
one glued witness below each terminal candidate. Its surviving chambers from
strict exterior growth and from component replacements supply `ChamberCharges`.
The chamber-cost estimate supplies the upper bound on each witness.
-/

namespace Schiffer

abbrev Injective {α β : Type} (f : α → β) := ∀ ⦃i j⦄, f i = f j → i = j

/-- Remove an unused chamber index and close the gap in the numbering. -/
private def closeGap {n : Nat} (hole x : Fin (n + 1)) (unused : x ≠ hole) : Fin n :=
  ⟨if x.val < hole.val then x.val else x.val - 1, by
    have unequal : x.val ≠ hole.val := fun e => unused (Fin.ext e)
    have := hole.isLt
    have := x.isLt
    split <;> omega⟩

private theorem closeGap_injective {n : Nat} (hole x y : Fin (n + 1))
    (hx : x ≠ hole) (hy : y ≠ hole) (e : closeGap hole x hx = closeGap hole y hy) :
    x = y := by
  have u : x.val ≠ hole.val := fun e => hx (Fin.ext e)
  have v : y.val ≠ hole.val := fun e => hy (Fin.ext e)
  have he := congrArg Fin.val e
  simp only [closeGap] at he
  apply Fin.ext
  split at he <;> split at he <;> omega

/-- An injection from the edges into the numbered chambers bounds the path length. -/
theorem fin_injection_bound {h b : Nat} (f : Fin h → Fin b) (inj : Injective f) : h ≤ b := by
  induction h generalizing b with
  | zero => exact Nat.zero_le _
  | succ h ih =>
    cases b with
    | zero => exact Fin.elim0 (f 0)
    | succ b =>
      have unused (i : Fin h) : f i.succ ≠ f 0 := by
        intro e
        have eq := congrArg Fin.val (inj e)
        simp at eq
      let g (i : Fin h) := closeGap (f 0) (f i.succ) (unused i)
      have g_inj : Injective g := by
        intro i j e
        have eq := closeGap_injective (f 0) _ _ (unused i) (unused j) e
        exact Fin.ext (Nat.succ.inj (congrArg Fin.val (inj eq)))
      exact Nat.succ_le_succ (ih g g_inj)

inductive EdgeKind where
  | growth
  | replacement

/-- Edges index bounded chambers of one glued witness. Strict gains lie in
disjoint growth regions of the old exterior. Fixed-exterior edges give
chambers in separate replaced components, all inside the old material.
Geometry proves that these chamber identities persist after gluing. -/
structure ChamberCharges (h b : Nat) where
  kind : Fin h → EdgeKind
  chamber : Fin h → Fin b
  growthDistinct : ∀ i j, kind i = .growth → kind j = .growth →
    chamber i = chamber j → i = j
  replacementDistinct : ∀ i j, kind i = .replacement → kind j = .replacement →
    chamber i = chamber j → i = j
  separated : ∀ i j, kind i = .growth → kind j = .replacement →
    chamber i ≠ chamber j

theorem ChamberCharges.pathBound {h b : Nat} (c : ChamberCharges h b) : h ≤ b := by
  apply fin_injection_bound c.chamber
  intro i j e
  cases hi : c.kind i <;> cases hj : c.kind j
  · exact c.growthDistinct i j hi hj e
  · exact False.elim (c.separated i j hi hj e)
  · exact False.elim (c.separated j i hj hi e.symm)
  · exact c.replacementDistinct i j hi hj e

inductive Tree (α : Type) where
  | leaf (candidate : α)
  | split (owners fluid : Tree α)

namespace Tree

variable {α : Type}

def leafCount : Tree α → Nat
  | .leaf _ => 1
  | .split owners fluid => leafCount owners + leafCount fluid

def height : Tree α → Nat
  | .leaf _ => 0
  | .split owners fluid => (max (height owners) (height fluid)) + 1

/-- A path of exactly the given number of edges ending at the given obstacle. -/
inductive Path : Tree α → α → Nat → Prop where
  | stop (d : α) : Path (.leaf d) d 0
  | owners : Path l d h → Path (.split l r) d (h + 1)
  | fluid : Path r d h → Path (.split l r) d (h + 1)

theorem longestPath (t : Tree α) : ∃ d, Path t d t.height := by
  induction t with
  | leaf d => exact ⟨d, .stop d⟩
  | split l r il ir =>
    cases Nat.le_total l.height r.height with
    | inl h =>
      obtain ⟨d, p⟩ := ir
      rw [height, Nat.max_eq_right h]
      exact ⟨d, .fluid p⟩
    | inr h =>
      obtain ⟨d, p⟩ := il
      rw [height, Nat.max_eq_left h]
      exact ⟨d, .owners p⟩

theorem leafCount_le_pow_height (t : Tree α) : t.leafCount ≤ 2 ^ t.height := by
  induction t with
  | leaf _ => exact Nat.le_refl 1
  | split l r il ir =>
    let h := max l.height r.height
    have hl : l.leafCount ≤ 2 ^ h :=
      Nat.le_trans il (Nat.pow_le_pow_right (by decide) (Nat.le_max_left ..))
    have hr : r.leafCount ≤ 2 ^ h :=
      Nat.le_trans ir (Nat.pow_le_pow_right (by decide) (Nat.le_max_right ..))
    change l.leafCount + r.leafCount ≤ 2 ^ (h + 1)
    rw [Nat.pow_succ, Nat.mul_two]
    exact Nat.add_le_add hl hr

/-- A single obstacle realizes enough chambers for the entire leaf count.
    The inequality with a power of two expresses the ceiling-logarithm bound. -/
theorem generalWitness (t : Tree α) (chambers : α → Nat) (below : α → α → Prop)
    (witness : ∀ d h, Path t d h → ∃ w, below w d ∧ Nonempty (ChamberCharges h (chambers w))) :
    ∃ d w, Path t d t.height ∧ below w d ∧ t.leafCount ≤ 2 ^ chambers w := by
  obtain ⟨d, p⟩ := longestPath t
  obtain ⟨w, hd, ⟨charges⟩⟩ := witness d _ p
  exact ⟨d, w, p, hd, Nat.le_trans (leafCount_le_pow_height t)
    (Nat.pow_le_pow_right (by decide) charges.pathBound)⟩

theorem generalBound (t : Tree α) (chambers : α → Nat) (below : α → α → Prop)
    (witness : ∀ d h, Path t d h → ∃ w, below w d ∧ Nonempty (ChamberCharges h (chambers w)))
    (m : Nat) (cost : ∀ w, chambers w ≤ m) : t.leafCount ≤ 2 ^ m := by
  obtain ⟨_, w, _, _, hw⟩ := generalWitness t chambers below witness
  exact Nat.le_trans hw (Nat.pow_le_pow_right (by decide) (cost w))

/-- For connected obstacles the wall owners form a singleton. Following the
    fluid child therefore removes one leaf and makes one strict exterior gain.
    The index records how many such edges lead to the terminal candidate. -/
inductive ConnectedSpine : Tree α → α → Nat → Prop where
  | stop (d : α) : ConnectedSpine (.leaf d) d 0
  | step (owner : α) : ConnectedSpine r d h →
      ConnectedSpine (.split (.leaf owner) r) d (h + 1)

theorem spineCount {t : Tree α} {d : α} {h : Nat} (s : ConnectedSpine t d h) :
    t.leafCount = h + 1 := by
  induction s with
  | stop => rfl
  | step _ _ ih => simp [leafCount, ih, Nat.add_comm]

/-- The strict-gain chambers belong to the terminal connected obstacle itself. -/
theorem connectedBound {t : Tree α} {d : α} {h m : Nat}
    (s : ConnectedSpine t d h) (chambers : α → Nat)
    (growthChamber : Fin h → Fin (chambers d)) (distinct : Injective growthChamber)
    (cost : chambers d ≤ m) :
    t.leafCount - 1 ≤ chambers d ∧ t.leafCount ≤ m + 1 := by
  rw [spineCount s]
  have gains := fin_injection_bound growthChamber distinct
  exact ⟨gains, Nat.succ_le_succ (Nat.le_trans gains cost)⟩

end Tree

/-- Distinct entries encode finite subfamilies without assuming an ordering. -/
def Distinct {α : Type} : List α → Prop
  | [] => True
  | x :: xs => x ∉ xs ∧ Distinct xs

/-- A uniform bound for every finite subfamily gives a finite exhaustive list.
    This also applies to an empty family. -/
theorem finite_of_uniform_bound {α : Type} (n : Nat)
    (bound : ∀ xs : List α, Distinct xs → xs.length ≤ n) :
    ∃ xs : List α, Distinct xs ∧ xs.length ≤ n ∧ ∀ x, x ∈ xs := by
  have extend (fuel : Nat) (xs : List α) (hd : Distinct xs)
      (size : xs.length + fuel = n) :
      ∃ ys : List α, Distinct ys ∧ ys.length ≤ n ∧ ∀ x, x ∈ ys := by
    induction fuel generalizing xs with
    | zero =>
      refine ⟨xs, hd, bound xs hd, ?_⟩
      intro x
      by_cases hx : x ∈ xs
      · exact hx
      · have impossible := bound (x :: xs) ⟨hx, hd⟩
        simp at impossible
        omega
    | succ fuel ih =>
      by_cases full : ∀ x, x ∈ xs
      · exact ⟨xs, hd, bound xs hd, full⟩
      · have missing : ∃ x, x ∉ xs := Classical.not_forall.mp full
        obtain ⟨x, hx⟩ := missing
        exact ih (x :: xs) ⟨hx, hd⟩ (by simp; omega)
  exact extend n [] trivial (by simp)

end Schiffer
