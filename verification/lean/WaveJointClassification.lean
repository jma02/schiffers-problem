import WaveJointMinimum
import OneWaveCompactDeletion

/-!
# What two determined total fields say about compact obstacles

If a pair of full measurements determines the two zero-extended fields,
the intersection of its compact competitors is itself a competitor. The
remaining freedom consists exactly of compact enlargements on common zeros
that leave the exterior connected.
-/

open Set Metric
noncomputable section
namespace Schiffer.Wave

/-- Uniqueness of the fields on the entire plane, including on the material.
Here a solution need only have a vanishing demodulated error at infinity. -/
def JointDetermination (p r : Wave ℂ) : Prop :=
  ∀ ⦃J K : Set ℂ⦄ ⦃v w f g : ℂ → ℂ⦄,
    J ∈ JointSupports p r v f → K ∈ JointSupports p r w g → v = w ∧ f = g

variable {p r : Wave ℂ} {J K : Set ℂ}

theorem JointDetermination.interiors (det : JointDetermination p r)
    {v w f g : ℂ → ℂ} (j : J ∈ JointSupports p r v f) (k : K ∈ JointSupports p r w g) :
    interior J = interior K := by
  rw [←j.2.2.1.interior_zero_set j.1 j.2.1,←k.2.2.1.interior_zero_set k.1 k.2.1,(det j k).1]

theorem JointDetermination.unique (det : JointDetermination p r) :
    (p.candidates ∩ r.candidates).Subsingleton := by
  rintro J ⟨⟨_,hj,v,hv⟩,_,_,f,hf⟩ K ⟨⟨_,hk,w,hw⟩,_,_,g,hg⟩
  have eq := det.interiors (v:=v) (w:=w) (f:=f) (g:=g) (J:=J) (K:=K)
    ⟨hj.compact,hj.exterior,hv,hf⟩ ⟨hk.compact,hk.exterior,hw,hg⟩
  exact Subset.antisymm (hj.regular.trans (closure_minimal
    (eq.symm ▸ interior_subset) hk.compact.isClosed)) (hk.regular.trans
      (closure_minimal (eq ▸ interior_subset) hj.compact.isClosed))

theorem JointDetermination.unique_open (det : JointDetermination p r) :
    (p.openList ∩ r.openList).Subsingleton := by
  rintro D ⟨dp,dr⟩ E ⟨ep,er⟩
  apply dp.1.eq_of_closure_eq ep.1
  have dim : 2 ≤ Module.finrank ℝ ℂ := by simp
  exact det.unique
    ⟨p.measured_subset (closure_mem_measured dim dp),r.measured_subset (closure_mem_measured dim dr)⟩
    ⟨p.measured_subset (closure_mem_measured dim ep),r.measured_subset (closure_mem_measured dim er)⟩

private theorem compact_joint (h : J ∈ p.compactList ∩ r.compactList) :
    ∃ v f, J ∈ JointSupports p r v f ∧ p.FarExpansion v ∧ r.FarExpansion f := by
  obtain ⟨⟨hj,conn,u,hu⟩,_,_,z,hz⟩ := h
  obtain ⟨hv,pv⟩ := hu.extend (by simp) hj
  obtain ⟨hf,rf⟩ := hz.extend (by simp) hj
  exact ⟨_,_,⟨hj,conn,hv,hf⟩,pv,rf⟩

theorem JointDetermination.same_interior (det : JointDetermination p r)
    (j : J ∈ p.compactList ∩ r.compactList) (k : K ∈ p.compactList ∩ r.compactList) :
    interior J = interior K := by
  obtain ⟨_,_,vj,_⟩ := compact_joint j
  obtain ⟨_,_,wk,_⟩ := compact_joint k
  exact det.interiors vj wk

theorem JointDetermination.unique_regular (det : JointDetermination p r) :
    (p.regularCompactList ∩ r.compactList).Subsingleton := by
  rintro J ⟨⟨jp,jreg⟩,jr⟩ K ⟨⟨kp,kreg⟩,kr⟩
  exact jreg.trans ((congrArg closure (det.same_interior ⟨jp,jr⟩ ⟨kp,kr⟩)).trans kreg.symm)

/-- Exact classification whenever the two observations are jointly attained.
It does not assume that the generating compact has a smooth boundary, or
that it is the closure of its interior. -/
theorem JointDetermination.classify (det : JointDetermination p r)
    (hne : (p.compactList ∩ r.compactList).Nonempty) :
    let S := p.compactList ∩ r.compactList
    let L := ⋂₀ S
    IsLeast S L ∧ ∃ v f, p.Solves L v ∧ r.Solves L f ∧ p.FarExpansion v ∧ r.FarExpansion f ∧
      (∀ J ∈ S, interior J = interior L) ∧
      ∀ J, J ∈ S ↔ IsCompact J ∧ IsPreconnected Jᶜ ∧ L ⊆ J ∧
        ∀ x ∈ J \ L, v x = 0 ∧ f x = 0 := by
  dsimp only
  obtain ⟨J,hJ⟩ := hne
  obtain ⟨v,f,j,hv,hf⟩ := compact_joint hJ
  have all : p.compactList ∩ r.compactList = JointSupports p r v f := by
    apply Subset.antisymm _ (jointSupports_subset_compactList hv hf)
    intro K hK
    obtain ⟨w,g,k,_⟩ := compact_joint hK
    obtain ⟨rfl,rfl⟩ := det j k
    exact k
  rw [all]
  have least := jointSupports_isLeast (show (JointSupports p r v f).Nonempty from ⟨J,j⟩)
  refine ⟨least,v,f,least.1.2.2.1,least.1.2.2.2,hv,hf,fun _ hk => det.interiors hk least.1,?_⟩
  intro K
  constructor
  · intro hK
    exact ⟨hK.1,hK.2.1,least.2 hK,fun x hx => ⟨hK.2.2.1.zero x hx.1,hK.2.2.2.zero x hx.1⟩⟩
  · rintro ⟨hK,conn,sub,zero⟩
    exact (jointSupports_superset_iff least.1 sub).mpr ⟨hK,conn,zero⟩

end Schiffer.Wave
