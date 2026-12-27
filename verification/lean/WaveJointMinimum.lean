import OneWaveCompactList

/-! # The least compact support shared by two fixed total fields -/

noncomputable section
open Set Filter

namespace Schiffer.Wave

/-- Compact obstacles with preconnected exterior on which the two fixed
zero-extended fields solve their respective scattering problems. -/
def JointSupports (p r : Wave ℂ) (v f : ℂ → ℂ) : Set (Set ℂ) :=
  {J | IsCompact J ∧ IsPreconnected Jᶜ ∧ p.Solves J v ∧ r.Solves J f}

variable {p r : Wave ℂ} {v f : ℂ → ℂ} {J K : Set ℂ}

/-- The intersection is itself a support. Its exterior is a union of
preconnected exteriors with a common point where the first field is nonzero. -/
theorem jointSupports_isLeast (h : (JointSupports p r v f).Nonempty) :
    IsLeast (JointSupports p r v f) (⋂₀ JointSupports p r v f) := by
  classical
  let S := JointSupports p r v f
  obtain ⟨D,hD⟩ := h
  have closed : IsClosed (⋂₀ S) := isClosed_sInter fun J (hJ : J ∈ S) => hJ.1.isClosed
  have compact := hD.1.of_isClosed_subset closed (sInter_subset_of_mem hD)
  obtain ⟨x,hx⟩ := hD.2.2.1.far.nonzero.exists
  have conn : IsPreconnected (⋂₀ S)ᶜ := by
    rw [compl_sInter]
    apply isPreconnected_sUnion x
    · rintro _ ⟨J,hJ,rfl⟩
      exact fun hin => hx (hJ.2.2.1.zero x hin)
    · rintro _ ⟨J,hJ,rfl⟩
      exact hJ.2.1
  have outside {y : ℂ} (hy : y ∉ ⋂₀ S) : ∃ J ∈ S, y ∉ J := by
    by_contra! all
    exact hy (mem_sInter.mpr all)
  have solves {q : Wave ℂ} {u : ℂ → ℂ} (both : ∀ J ∈ S, q.Solves J u) :
      q.Solves (⋂₀ S) u := by
    have d := both D hD
    refine ⟨d.continuous,fun y hy => d.zero y (sInter_subset_of_mem hD hy),?_,?_,d.far⟩
    · intro y hy
      obtain ⟨J,hJ,hout⟩ := outside hy
      exact (both J hJ).analytic y hout
    · intro y hy
      obtain ⟨J,hJ,hout⟩ := outside hy
      exact (both J hJ).pde y hout
  exact ⟨⟨compact,conn,solves (fun _ hJ => hJ.2.2.1),solves (fun _ hJ => hJ.2.2.2)⟩,
    fun _ hJ => sInter_subset_of_mem hJ⟩

/-- A compact enlargement with preconnected exterior supports the same two
fields exactly when all the added material lies in their common zero set. -/
theorem jointSupports_superset_iff (hJ : J ∈ JointSupports p r v f) (sub : J ⊆ K) :
    K ∈ JointSupports p r v f ↔ IsCompact K ∧ IsPreconnected Kᶜ ∧
      ∀ x ∈ K \ J, v x = 0 ∧ f x = 0 := by
  constructor
  · exact fun hK => ⟨hK.1,hK.2.1,fun x hx => ⟨hK.2.2.1.zero x hx.1,hK.2.2.2.zero x hx.1⟩⟩
  · rintro ⟨compact,conn,added⟩
    have zero (x : ℂ) (hx : x ∈ K) : v x = 0 ∧ f x = 0 := by
      by_cases hin : x ∈ J
      · exact ⟨hJ.2.2.1.zero x hin,hJ.2.2.2.zero x hin⟩
      · exact added x ⟨hx,hin⟩
    exact ⟨compact,conn,hJ.2.2.1.nodal_enlargement sub (fun x hx => (zero x hx).1),
      hJ.2.2.2.nodal_enlargement sub (fun x hx => (zero x hx).2)⟩

/-- With the prescribed far-field expansions every joint support is a
classical compact rival for each incidence. -/
theorem jointSupports_subset_compactList (pv : p.FarExpansion v) (rf : r.FarExpansion f) :
    JointSupports p r v f ⊆ p.compactList ∩ r.compactList := by
  intro J hJ
  exact ⟨⟨hJ.1,hJ.2.1,v,hJ.2.2.1.classicalField hJ.1.isClosed pv⟩,
    ⟨hJ.1,hJ.2.1,f,hJ.2.2.2.classicalField hJ.1.isClosed rf⟩⟩

end Schiffer.Wave
