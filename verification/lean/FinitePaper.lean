import FiniteLocal
import FiniteDiniImplicit
import FiniteAdaptive

/-!
# The one-wave list for graph walls with a Dini modulus

This version uses the integral Dini condition directly in the candidate
class. The witnesses therefore have that graph regularity as well.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

open FiniteList
namespace Wave

abbrev graphCandidates (p : Wave E) := p.candidatesWith GraphAt

theorem graphCandidates_subset (p : Wave E) : p.graphCandidates ⊆ p.candidates :=
  p.candidatesWith_subset (fun _ _ h => h.diniAt)

/-- The chart and regular defining-function formulations give exactly the
same family, even when the input pattern is unattainable. -/
theorem graphCandidates_eq (p : Wave E) : p.graphCandidates = p.candidates := by
  refine Subset.antisymm p.graphCandidates_subset ?_
  rintro D ⟨hne,hd,h⟩
  exact ⟨hne,hd.compact,hd.regular,hd.exterior,fun x hx => (hd.wall x hx).graphAt,h⟩

theorem graph_list (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    ∃ (u : Set E → E → ℂ) (m : ℕ), (∀ D ∈ p.graphCandidates, p.Solves D (u D)) ∧
      ListResult p.graphCandidates u m :=
  p.finite_list_with hn (by intro D J x he h; exact h.congr he) (fun _ _ h => h.diniAt)

/-- Theorem 1. Nat.clog 2 L is the least integer n with L ≤ 2^n. -/
theorem one_wave_graph (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    p.graphCandidates.Finite ∧
      (p.graphCandidates.Nonempty → ∃ H u, Minimal (· ∈ p.graphCandidates) H ∧
        p.Solves H u ∧ (chambers u).Finite ∧
        Nat.clog 2 p.graphCandidates.ncard ≤ (chambers u).ncard) ∧
      ((connectedMembers p.graphCandidates).Nonempty →
        ∃ J ∈ connectedMembers p.graphCandidates, ∃ u, p.Solves J u ∧ (chambers u).Finite ∧
          (connectedMembers p.graphCandidates).ncard - 1 ≤ (chambers u).ncard) := by
  obtain ⟨u,m,hu,h⟩ := p.graph_list hn
  refine ⟨h.finite,?_,?_⟩
  · intro hne
    obtain ⟨H,hH,hb⟩ := h.minimal hne
    exact ⟨H,u H,hH,hu _ hH.1,(h.capacity _ hH.1).1,(Nat.clog_le_iff_le_pow (by decide)).mpr hb⟩
  · intro hne
    obtain ⟨J,hJ,hb⟩ := h.spine hne
    exact ⟨J,hJ,u J,hu _ hJ.1,(h.capacity _ hJ.1).1,by omega⟩

/-- For a prescribed first measurement, the second direction can avoid
a finite set which is independent of the second pattern. -/
theorem two_waves_graph (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    ∃ S ⊆ sphere (0:E) 1, S.Finite ∧ ∀ q : Wave E, q.k = p.k → q.d ∉ S →
      (p.graphCandidates ∩ q.graphCandidates).Subsingleton := by
  obtain ⟨S,hs,hf,h⟩ := p.two_waves hn
  refine ⟨S,hs,hf,?_⟩
  intro q hk hd D hD J hJ
  exact h q hk hd ⟨p.graphCandidates_subset hD.1,q.graphCandidates_subset hD.2⟩
    ⟨p.graphCandidates_subset hJ.1,q.graphCandidates_subset hJ.2⟩

end Wave
end Schiffer
