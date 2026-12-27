import FiniteAgreementDomain
import WaveOpenObstacle
import Mathlib.LinearAlgebra.Complex.FiniteDimensional

/-! # A common Dirichlet comparison region inside a prescribed enclosure -/

open Set Filter Metric Topology
open scoped Classical
noncomputable section

namespace Schiffer
namespace Wave

/-- One open comparison region works simultaneously for all experiments
and all compact enclosures of the second obstacle whose joint exterior
with the first obstacle is preconnected. -/
theorem comparison_enclosures {D E : Set ℂ} (hD : OpenObstacle D) (hE : OpenObstacle E)
    (diff : ¬ E ⊆ closure D) :
    ∃ O, AgreementDomain (closure D) (closure E) O ∧
      ∀ K : Set ℂ, IsCompact K → E ⊆ K → IsPreconnected (closure D ∪ K)ᶜ → O ⊆ K := by
  obtain ⟨R,hR,encl⟩ := (hD.solid.compact.union hE.solid.compact).isBounded.exists_pos_norm_le
  let B := closedBall (0:ℂ) R
  have allIn : closure D ∪ closure E ⊆ B := fun x hx => mem_closedBall_zero_iff.mpr (encl x hx)
  have far : ∀ᶠ x in cocompact ℂ, x ∈ Bᶜ := (isCompact_closedBall _ _).compl_mem_cocompact
  obtain ⟨a,ha⟩ := far.exists
  let fluid := (closure D ∪ closure E)ᶜ
  let G := connectedComponentIn fluid a
  have op : IsOpen fluid := (isClosed_closure.union isClosed_closure).isOpen_compl
  have reaches : Bᶜ ⊆ G := (outside_ball (by simp) hR).subset_connectedComponentIn ha
    (compl_subset_compl.mpr allIn)
  have inFluid : G ⊆ fluid := connectedComponentIn_subset _ _
  let O := (closure D)ᶜ \ closure G
  have openO : IsOpen O := isClosed_closure.isOpen_compl.sdiff isClosed_closure
  have bound : O ⊆ B := fun x hx => by_contra fun h => hx.2 (subset_closure (reaches h))
  have confined (K : Set ℂ) (hk : IsCompact K) (sub : E ⊆ K)
      (conn : IsPreconnected (closure D ∪ K)ᶜ) : O ⊆ K := by
    have outer : ∀ᶠ x in cocompact ℂ, x ∈ (closure D ∪ K)ᶜ :=
      (hD.solid.compact.union hk).compl_mem_cocompact
    obtain ⟨z,hz,hzB⟩ := (outer.and far).exists
    have inc : (closure D ∪ K)ᶜ ⊆ fluid := compl_subset_compl.mpr
      (union_subset_union_right _ (closure_minimal sub hk.isClosed))
    have reachesK := conn.subset_connectedComponentIn hz inc
    rw [← connectedComponentIn_eq (reaches hzB)] at reachesK
    intro x hx
    by_contra h
    exact hx.2 (subset_closure (reachesK (fun h' => h'.elim hx.1 h)))
  have occurs : O.Nonempty := by
    obtain ⟨x,hx,hD'⟩ := not_subset.mp diff
    refine ⟨x,hD',?_⟩
    intro hz
    obtain ⟨y,hy,hG⟩ := mem_closure_iff.mp hz _ hE.isOpen hx
    exact inFluid hG (Or.inr (subset_closure hy))
  refine ⟨O,⟨openO,occurs,isBounded_closedBall.subset bound,fun _ h => h.1,?_⟩,confined⟩
  intro p u v hu hv
  obtain ⟨L,hL,eq⟩ := mem_cocompact.mp (p.rellich_compact (by simp) hD.solid.compact
    hE.solid.compact hu hv)
  obtain ⟨z,hz,hzL⟩ := (far.and hL.compl_mem_cocompact).exists
  have germ : u =ᶠ[𝓝 z] v :=
    mem_of_superset (hL.isClosed.isOpen_compl.mem_nhds hzL) (fun _ h => eq h)
  have same : EqOn u v G := (hu.analytic.mono (fun x hx hd => inFluid hx (Or.inl hd)))
    |>.eqOn_of_preconnected_of_eventuallyEq (hv.analytic.mono (fun x hx he => inFluid hx (Or.inr he)))
      isPreconnected_connectedComponentIn (reaches hz) germ
  intro x hx
  by_cases hd : x ∈ closure D
  · exact hu.zero x hd
  have cl : x ∈ closure G := by
    by_contra out
    exact hx.2 (openO.interior_eq.symm ▸ (show x ∈ O from ⟨hd,out⟩))
  have he : x ∈ closure E := by
    by_contra out
    have fx : x ∈ fluid := fun h => h.elim hd out
    obtain ⟨y,hy,hyG⟩ := mem_closure_iff_nhds.mp cl _
      (connectedComponentIn_mem_nhds (op.mem_nhds fx))
    have hxG : x ∈ G := by
      dsimp [G] at hyG ⊢
      rw [connectedComponentIn_eq hyG,← connectedComponentIn_eq hy]
      exact mem_connectedComponentIn fx
    obtain ⟨w,hwG,hwO⟩ := mem_closure_iff.mp hx.1 _ op.connectedComponentIn hxG
    exact hwO.2 (subset_closure hwG)
  exact (same.closure hu.continuous hv.continuous cl).trans (hv.zero x he)

/-- Only the second obstacle must lie in the given enclosure when its
union with the first obstacle has preconnected exterior. -/
theorem comparison_in_compact {D E K : Set ℂ} (hD : OpenObstacle D) (hE : OpenObstacle E)
    (diff : ¬ E ⊆ closure D) (hk : IsCompact K) (sub : E ⊆ K)
    (conn : IsPreconnected (closure D ∪ K)ᶜ) :
    ∃ O, AgreementDomain (closure D) (closure E) O ∧ O ⊆ K := by
  obtain ⟨O,domain,bound⟩ := comparison_enclosures hD hE diff
  exact ⟨O,domain,bound K hk sub conn⟩

/-- Enclosing both obstacles in one closed disk gives a comparison region
in that very disk, common to all matching incidences. -/
theorem comparison_in_closedBall {D E : Set ℂ} {c : ℂ} {R : ℝ}
    (hD : OpenObstacle D) (hE : OpenObstacle E) (diff : ¬ E ⊆ closure D)
    (subD : closure D ⊆ closedBall c R) (subE : E ⊆ closedBall c R) :
    ∃ O, AgreementDomain (closure D) (closure E) O ∧ O ⊆ closedBall c R := by
  apply comparison_in_compact hD hE diff (isCompact_closedBall c R) subE
  rw [union_eq_right.mpr subD]
  have ins : E ⊆ interior (closedBall c R) := hE.isOpen.subset_interior_iff.mpr subE
  have connected := OneWaveExterior.isPathConnected_compl_biUnion ({()} : Finset Unit)
    (fun _ => closedBall c R) (Module.one_lt_rank_of_one_lt_finrank (by simp : 1 < Module.finrank ℝ ℂ))
    (fun _ _ => isCompact_closedBall c R) (fun _ _ => convex_closedBall c R)
    (fun _ _ => hE.nonempty.mono ins)
    (by intro i _ j _ h; exact (h (Subsingleton.elim _ _)).elim)
  simpa [iInter_const] using connected.isConnected.isPreconnected

/-- Both physical fields of the first obstacle have zero trace on the
boundary of one nonempty open subset of its fluid inside the disk. -/
theorem two_comparison {D E : Set ℂ} {p r : Wave ℂ} {c : ℂ} {R : ℝ}
    (hD : OpenObstacle D) (ep : E ∈ p.openList) (er : E ∈ r.openList)
    (diff : ¬ E ⊆ closure D) (subD : closure D ⊆ closedBall c R) (subE : E ⊆ closedBall c R) :
    ∃ O : Set ℂ, O ⊆ (closure D)ᶜ ∧ IsOpen O ∧ O.Nonempty ∧ O ⊆ closedBall c R ∧
      ∀ u v : ℂ → ℂ, p.ClassicalField (closure D) u → r.ClassicalField (closure D) v →
        ∀ x ∈ frontier O, (closure D)ᶜ.indicator u x = 0 ∧ (closure D)ᶜ.indicator v x = 0 := by
  obtain ⟨O,ho,small⟩ := comparison_in_closedBall hD ep.1 diff subD subE
  obtain ⟨w,hw⟩ := ep.2
  obtain ⟨z,hz⟩ := er.2
  refine ⟨O,ho.subset,ho.isOpen,ho.nonempty,small,?_⟩
  intro u v hu hv x hx
  exact ⟨ho.boundary p _ _ (hu.extend (by simp) hD.solid.compact).1
    (hw.extend (by simp) ep.1.solid.compact).1 x hx,
    ho.boundary r _ _ (hv.extend (by simp) hD.solid.compact).1
    (hz.extend (by simp) er.1.solid.compact).1 x hx⟩

end Wave
end Schiffer
