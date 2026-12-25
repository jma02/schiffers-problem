import FiniteQuarter
import FiniteDegreeDrop

/-!
# Finite graph certificates for the weighted crossing bound

At weight `w`, deleting the crossing vertices leaves at most the child's
weighted count. The degrees of the deleted vertices bound the edge loss.
-/

namespace Schiffer.DegreeGraph

/-- Deleting edges covered by a set of vertices loses at most the size of
that set times the maximum degree of the original graph. -/
theorem card_le_after_removal {α : Type*} [DecidableEq α]
    {E F : Finset (Finset α)} {S : Finset α}
    (two : ∀ e ∈ E, e.card = 2) (sub : F ⊆ E) (hit : IsCover (E \ F) S) :
    E.card ≤ F.card + S.card * maxDegree E := by
  have degree (v : α) : (neighbors (E \ F) v).card ≤ maxDegree E := by
    apply le_trans (Finset.card_le_card (t := neighbors E v) ?_) (degree_le_maxDegree E v)
    intro u hu
    obtain ⟨ne, edge⟩ := mem_neighbors.mp hu
    exact mem_neighbors.mpr ⟨ne, (Finset.mem_sdiff.mp edge).1⟩
  have removed : (E \ F).card ≤ S.card * maxDegree E := calc
    _ ≤ ∑ v ∈ S, (neighbors (E \ F) v).card :=
      cover_sum (fun e he => two e (Finset.mem_sdiff.mp he).1) hit
    _ ≤ ∑ _v ∈ S, maxDegree E := Finset.sum_le_sum (fun v _ => degree v)
    _ = _ := Finset.sum_const_nat (fun _ _ => rfl)
  have partition := Finset.card_sdiff_add_card_eq_card sub
  omega

/-- A crossing certificate from one finite graph at every weight. The retained
subgraph may include edges incident to the crossing vertices, provided those
vertices meet every discarded edge. -/
theorem Count.graphCrossing {α : ℕ → Type*} [∀ w, DecidableEq (α w)]
    {h x y n a b t : ℕ} (ht : 2 ≤ t) (cost : n + 2*t = h+1)
    (child : Count n a b) (hx : x ≤ a+t) (hy : y ≤ b+t*(h+1-t))
    (graphs : ∀ w : ℕ, ∃ (E F : Finset (Finset (α w))) (S : Finset (α w)),
      E.card = y+w*x ∧ (∀ e ∈ E, e.card = 2) ∧ TriangleFree E ∧
      HasAvoidingCovers E (h+w) ∧ F ⊆ E ∧ F.card ≤ b+w*a ∧
      S.card ≤ t ∧ IsCover (E \ F) S) : Count h x y := by
  apply Count.crossing ht cost child hx hy
  intro w
  dsimp only
  intro large dense
  obtain ⟨E, F, S, size, two, tri, avoid, sub, kept, owners, hit⟩ := graphs w
  refine ⟨maxDegree E, dense_degree_drop two tri avoid large (by simpa [size] using dense), ?_⟩
  rw [← size]
  exact (card_le_after_removal two sub hit).trans
    (Nat.add_le_add kept (Nat.mul_le_mul_right _ owners))

/-- For at least half as many connected candidates as the shifted budget,
the optimal nonnegative integer weight is `2*x - (h+2)`. -/
theorem Count.optimized {h x y : ℕ} (c : Count h x y) (half : h+2 ≤ 2*x) :
    y ≤ x*(h+2-x) := by
  obtain ⟨hx, weighted⟩ := c.quarter
  let w := 2*x - (h+2)
  have eq : h+w+2 = 2*x := by dsimp [w]; omega
  have bound := weighted w
  rw [eq] at bound
  have split : w + (h+2-x) = x := by omega
  have product := congrArg (fun a : ℕ => a*x) split
  nlinarith only [bound, product]

end Schiffer.DegreeGraph
