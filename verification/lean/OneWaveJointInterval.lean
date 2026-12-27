import OneWaveJointFields

/-!
# The full interval of compact matches for two observations

The common zero set of the two determined fields is itself an admissible
obstacle. In particular adding any closed portion of the remaining common
zeros cannot surround and isolate any fluid.
-/

open Set Metric Filter Topology
open private Schiffer.Wave.component_frontier from WaveTwoLocal
noncomputable section

namespace Schiffer.Wave
variable {q : ℕ} {p r : Wave ℂ} {U : Set (Fin q) ↪o Set ℂ} {u : ℂ → ℂ}

/-- A new bounded component cut off by common zeros would be a Dirichlet
gap for both waves. Each such component fits inside one small site. -/
theorem ClassifiesCompact.no_joint_hole (classify : p.ClassifiesCompact U u)
    (obs : ∀ t, OpenObstacle (U t)) (top : p.ClassicalField (closure (U univ)) u)
    (empty : boundedChambers (closure (U univ)) u = ∅)
    (gaps : OneWave.Many.SmallGaps p.k U) (hk : r.k = p.k) (hd : r.d ≠ p.d)
    {J K : Set ℂ} {v f : ℂ → ℂ} (j : J ∈ JointSupports p r v f)
    (closed : IsClosed K) (sub : J ⊆ K) (zero : ∀ x ∈ K, v x = 0 ∧ f x = 0) :
    IsPreconnected Kᶜ := by
  have dim : 2 ≤ Module.finrank ℝ ℂ := by simp
  obtain ⟨hj,cj,hv,hf⟩ := j
  obtain ⟨t,mat,_⟩ := classify J v hj cj hv
  have base : closure (U ∅) ⊆ J :=
    closure_minimal ((U.monotone (empty_subset t)).trans (mat ▸ interior_subset)) hj.isClosed
  have nonempty : (interior J).Nonempty := mat.symm ▸ (obs t).nonempty
  let N := exteriorNonzero (U univ) u
  have pre : IsPreconnected N := (top.exterior_preconnected_iff_no_boundedChambers dim
    (obs univ)).mpr empty
  have ext := top.exterior_agreement_compact dim (obs univ) empty hj hv
  have free : N ⊆ Kᶜ := fun x hx hK => hx.2 ((ext hx.1).symm.trans (zero x hK).1)
  obtain ⟨a,ha,_⟩ := top.exterior_chamber dim (obs univ)
  have common := pre.subset_connectedComponentIn ha free
  suffices all : Kᶜ ⊆ connectedComponentIn Kᶜ a by
    rw [Subset.antisymm all (connectedComponentIn_subset _ _)]
    exact isPreconnected_connectedComponentIn
  intro x hx
  by_contra diff
  let O := connectedComponentIn Kᶜ x
  have op : IsOpen O := closed.isOpen_compl.connectedComponentIn
  have ne : O.Nonempty := ⟨x,mem_connectedComponentIn hx⟩
  have subO : O ⊆ Jᶜ := (connectedComponentIn_subset _ _).trans (compl_subset_compl.mpr sub)
  have inside : O ⊆ closure (U univ) := by
    intro z hz
    by_contra out
    obtain ⟨y,hy,hyN⟩ := mem_closure_iff.mp (top.exteriorNonzero_dense dim (obs univ) out)
      _ op hz
    apply diff
    rw [connectedComponentIn_eq (common hyN),← connectedComponentIn_eq hy]
    exact mem_connectedComponentIn hx
  have interiorTop : O ⊆ U univ := (obs univ).regular ▸ interior_maximal inside op
  have boundary (z : ℂ) (hz : z ∈ frontier O) : v z = 0 ∧ f z = 0 := by
    have wall := Schiffer.Wave.component_frontier closed.isOpen_compl x hz
    rw [frontier_compl] at wall
    exact zero z (closed.frontier_subset wall)
  obtain ⟨W,pieces,apart,small,cover⟩ := gaps
  exact hv.no_small_two_gap hf hj cj nonempty hk hd subO op ne boundary W pieces apart small
    (fun _ h => cover ⟨interiorTop h,fun e => subO h (base e)⟩)

/-- For attained measurements the full compact list is an interval of
closed sets. Its least member is their intersection, its greatest member
the common zero set. All intermediate closed sets have connected complement. -/
def JointInterval (p r : Wave ℂ) : Prop :=
  let S := p.compactList ∩ r.compactList
  let L := ⋂₀ S
  S.Nonempty → IsLeast S L ∧
    ∃ v f : ℂ → ℂ, p.Solves L v ∧ r.Solves L f ∧ p.FarExpansion v ∧ r.FarExpansion f ∧
      let Z := {x | v x = 0 ∧ f x = 0}
      IsGreatest S Z ∧ (∀ J ∈ S, interior J = interior L) ∧
      (∀ J, J ∈ S ↔ IsClosed J ∧ L ⊆ J ∧ J ⊆ Z) ∧
      (S.Subsingleton ↔ L = Z)

theorem ClassifiesCompact.interval (classify : p.ClassifiesCompact U u)
    (obs : ∀ t, OpenObstacle (U t)) (top : p.ClassicalField (closure (U univ)) u)
    (empty : boundedChambers (closure (U univ)) u = ∅)
    (gaps : OneWave.Many.SmallGaps p.k U) (hk : r.k = p.k) (hd : r.d ≠ p.d) :
    JointInterval p r := by
  let S := p.compactList ∩ r.compactList
  let L := ⋂₀ S
  intro hne
  have det := classify.joint obs top empty gaps hk hd
  obtain ⟨least,v,f,hv,hf,pv,rf,same,rule⟩ := det.classify hne
  have material : L ∈ S := least.1
  have joint : L ∈ JointSupports p r v f := ⟨material.1.1,material.1.2.1,hv,hf⟩
  let Z := {x | v x = 0 ∧ f x = 0}
  have lz : L ⊆ Z := fun x hx => ⟨hv.zero x hx,hf.zero x hx⟩
  have closed : IsClosed Z :=
    (isClosed_eq hv.continuous continuous_const).inter (isClosed_eq hf.continuous continuous_const)
  have compact : IsCompact Z := by
    obtain ⟨K,hK,off⟩ := mem_cocompact.mp hv.far.nonzero
    exact hK.of_isClosed_subset closed (fun x hx => by_contra fun out => off out hx.1)
  have interval (K : Set ℂ) : K ∈ S ↔ IsClosed K ∧ L ⊆ K ∧ K ⊆ Z := by
    unfold S
    rw [rule K]
    constructor
    · rintro ⟨c,_,sub,add⟩
      refine ⟨c.isClosed,sub,fun x hx => ?_⟩
      by_cases hl : x ∈ L
      · exact lz hl
      · exact add x ⟨hx,hl⟩
    · rintro ⟨cl,sub,inside⟩
      have conn := classify.no_joint_hole obs top empty gaps hk hd joint cl sub (fun _ h => inside h)
      exact ⟨compact.of_isClosed_subset cl inside,conn,sub,fun _ h => inside h.1⟩
  have greatest : IsGreatest S Z :=
    ⟨(interval Z).mpr ⟨closed,lz,Subset.rfl⟩,fun K hK => ((interval K).mp hK).2.2⟩
  refine ⟨least,v,f,hv,hf,pv,rf,greatest,same,interval,fun h => h material greatest.1,?_⟩
  intro eq J hj K hK
  have squeeze (A : Set ℂ) (h : A ∈ S) : A = L :=
    Subset.antisymm ((greatest.2 h : A ⊆ Z).trans (show Z ⊆ L from eq.symm.subset)) (least.2 h)
  exact (squeeze J hj).trans (squeeze K hK).symm

end Schiffer.Wave
