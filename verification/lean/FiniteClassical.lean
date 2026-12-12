import WaveClassical

/-! # Theorem 1 stated with classical exterior fields

The values of u inside a closed solid D are unspecified. Its chambers
are the bounded connected components of the set of nonzero fluid values.
Extension by zero therefore leaves this set unchanged.
-/

open Set Schiffer.FiniteList
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

namespace Wave

def boundedChambers (D : Set E) (u : E → ℂ) := chambers (Dᶜ.indicator u)

theorem boundedChambers_eq {p : Wave E} {D : Set E} {u : E → ℂ} (hu : p.Solves D u) :
    boundedChambers D u = chambers u := by
  have he : Dᶜ.indicator u = u := by
    funext x
    by_cases hx : x ∈ D
    · simp [hx,hu.zero x hx]
    · simp [hx]
  rw [boundedChambers,he]

/-- The one-wave list. All wall charts and classical fields are quantified
individually. The witnesses need no preassigned enclosure. -/
theorem classical_list (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    p.classicalList.Finite ∧
      (p.classicalList.Nonempty → ∃ H u, Minimal (· ∈ p.classicalList) H ∧
        p.ClassicalField H u ∧ (boundedChambers H u).Finite ∧
        Nat.clog 2 p.classicalList.ncard ≤ (boundedChambers H u).ncard) ∧
      ((connectedMembers p.classicalList).Nonempty →
        ∃ J ∈ connectedMembers p.classicalList, ∃ u, p.ClassicalField J u ∧
          (boundedChambers J u).Finite ∧
          (connectedMembers p.classicalList).ncard - 1 ≤ (boundedChambers J u).ncard) := by
  rw [p.classicalList_eq hn]
  obtain ⟨fin,minimal,linear⟩ := p.measured_list hn
  refine ⟨fin,?_,?_⟩
  · intro ha
    obtain ⟨H,u,hm,hu,hr,hf,hb⟩ := minimal ha
    refine ⟨H,u,hm,hu.classicalField hm.1.2.1.compact.isClosed hr,?_⟩
    rw [boundedChambers_eq hu]
    exact ⟨hf,hb⟩
  · intro hc
    obtain ⟨J,hJ,u,hu,hr,hf,hb⟩ := linear hc
    refine ⟨J,hJ,u,hu.classicalField hJ.1.2.1.compact.isClosed hr,?_⟩
    rw [boundedChambers_eq hu]
    exact ⟨hf,hb⟩

end Wave

/-- The far-field map has precisely the classical exterior formulation. -/
theorem Incidence.classical_iff (a : Incidence E) (hn : 2 ≤ Module.finrank ℝ E) (D : a.domain)
    (F : E → ℂ) :
    D.val ∈ (a.record F).classicalList ↔
      a.farField D = (Metric.sphere (0:E) 1).restrict F := by
  rw [(a.record F).classicalList_eq hn]
  exact a.mem_measured_iff D F

end Schiffer
