import WaveRellichConclusion
import FiniteFarField

/-! # An observation-independent bounded region with zero boundary trace -/

open Set Filter Metric Topology
open scoped Classical
noncomputable section

namespace Schiffer

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- All experiments shared by a pair impose a zero Dirichlet trace for the
first total field on the boundary of this fixed open region of its fluid. -/
structure AgreementDomain (D J Ω : Set E) : Prop where
  isOpen : IsOpen Ω
  nonempty : Ω.Nonempty
  bounded : Bornology.IsBounded Ω
  subset : Ω ⊆ Dᶜ
  boundary : ∀ (p : Wave E) (u v : E → ℂ), p.Solves D u → p.Solves J v →
    ∀ x ∈ frontier Ω, u x = 0

private theorem agreementDomain_of_not_subset {D J : Set E}
    (hn : 2 ≤ Module.finrank ℝ E) (hD : Solid D) (hJ : Solid J) (hne : ¬ J ⊆ D) :
    ∃ Ω : Set E, AgreementDomain D J Ω := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  have cd := hD.compact.isClosed
  have cj := hJ.compact.isClosed
  obtain ⟨r,hbound⟩ := (hD.compact.union hJ.compact).isBounded.subset_closedBall (0:E)
  let R := max r 1
  let B := closedBall (0:E) R
  have hBR : D ∪ J ⊆ B := hbound.trans (closedBall_subset_closedBall (le_max_left ..))
  let O := (D ∪ J)ᶜ
  have ho : IsOpen O := (cd.union cj).isOpen_compl
  obtain ⟨a,ha⟩ := nonempty_compl.mpr (isCompact_closedBall (0:E) R).ne_univ
  let G := connectedComponentIn O a
  have hgo : IsOpen G := ho.connectedComponentIn
  have hgo' : G ⊆ O := connectedComponentIn_subset _ _
  have hB : Bᶜ ⊆ G := (Wave.outside_ball hn (show 0<R from zero_lt_one.trans_le (le_max_right ..))).subset_connectedComponentIn
    ha (compl_subset_compl.mpr hBR)
  let Ω := Dᶜ \ closure G
  have hop : IsOpen Ω := cd.isOpen_compl.sdiff isClosed_closure
  have hωB : Ω ⊆ B := by
    intro x hx
    by_contra h
    exact hx.2 (subset_closure (hB h))
  have hJ' : ¬ interior J ⊆ D := fun h ↦ hne (hJ.regular.trans (closure_minimal h cd))
  obtain ⟨x,hxJ,hxD⟩ := not_subset.mp hJ'
  have hneΩ : Ω.Nonempty := by
    refine ⟨x,hxD,?_⟩
    intro hx
    obtain ⟨y,hyJ,hyG⟩ := mem_closure_iff.mp hx _ isOpen_interior hxJ
    exact hgo' hyG (Or.inr (interior_subset hyJ))
  refine ⟨Ω,hop,hneΩ,(isBounded_closedBall).subset hωB,fun x hx ↦ hx.1,?_⟩
  intro p u v hu hv
  have hag := p.rellich hn D J u v hD hJ hu hv
  obtain ⟨K,hK,hfar⟩ := mem_cocompact.mp hag
  obtain ⟨z,hzB,hzK⟩ := (show ∀ᶠ x in cocompact E, x ∈ Bᶜ ∧ x ∈ Kᶜ from inter_mem
    (isCompact_closedBall (0:E) R).compl_mem_cocompact hK.compl_mem_cocompact).exists
  have he : u =ᶠ[𝓝 z] v := by
    filter_upwards [hK.isClosed.isOpen_compl.mem_nhds hzK] with x hx using hfar hx
  have huG : G ⊆ Dᶜ := fun x hx hh ↦ hgo' hx (Or.inl hh)
  have hvG : G ⊆ Jᶜ := fun x hx hh ↦ hgo' hx (Or.inr hh)
  have hg := (hu.analytic.mono huG).eqOn_of_preconnected_of_eventuallyEq (hv.analytic.mono hvG)
    isPreconnected_connectedComponentIn (hB hzB) he
  intro x hx
  by_cases hxD : x ∈ D
  · exact hu.zero x hxD
  have hnot : x ∉ Ω := by simpa [hop.interior_eq] using hx.2
  have hcl : x ∈ closure G := not_not.mp fun hh ↦ hnot ⟨hxD,hh⟩
  have hxJ : x ∈ J := by
    by_contra hh
    have hxO : x ∈ O := fun h ↦ h.elim hxD hh
    obtain ⟨y,hyx,hyG⟩ := mem_closure_iff_nhds.mp hcl _ (connectedComponentIn_mem_nhds (ho.mem_nhds hxO))
    have hxG : x ∈ G := by
      dsimp [G] at hyG ⊢
      rw [connectedComponentIn_eq hyG,← connectedComponentIn_eq hyx]
      exact mem_connectedComponentIn hxO
    obtain ⟨w,hwG,hwΩ⟩ := mem_closure_iff.mp hx.1 _ hgo hxG
    exact hwΩ.2 (subset_closure hwG)
  exact (hg.closure hu.continuous hv.continuous hcl).trans (hv.zero x hxJ)

/-- Distinct regular solids enclose such a region in at least one orientation.
The choice precedes every incident wave and both solution fields. -/
theorem exists_agreementDomain {D J : Set E} (hn : 2 ≤ Module.finrank ℝ E)
    (hD : Solid D) (hJ : Solid J) (hne : D ≠ J) :
    (∃ Ω : Set E, AgreementDomain D J Ω) ∨ (∃ Ω : Set E, AgreementDomain J D Ω) := by
  by_cases h : J ⊆ D
  · exact Or.inr (agreementDomain_of_not_subset hn hJ hD (fun hh ↦ hne (Subset.antisymm hh h)))
  · exact Or.inl (agreementDomain_of_not_subset hn hD hJ h)

end Schiffer
