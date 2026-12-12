import WaveClassical
import Mathlib.Analysis.Calculus.LocalExtr.Basic

/-! # The original bounded open obstacles and their solid closures

The one-sided wall condition on an open set uses a strict inequality.
A nonvanishing differential rules out a local extremum at level zero.
This converts strict sublevel sets to regular closed solids and back, so
taking the closure preserves distinct candidates.
-/

open Set Metric Filter Topology
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  {D J : Set E} {x : E}

def OpenC2At (D : Set E) (x : E) : Prop :=
  ∃ g : E → ℝ, ContDiffAt ℝ 2 g x ∧ g x = 0 ∧ fderiv ℝ g x ≠ 0 ∧
    ∀ᶠ y in 𝓝 x, y ∈ D ↔ g y < 0

private theorem closure_iff {g : E → ℝ} (hc : ContinuousAt g x) (hd : fderiv ℝ g x ≠ 0)
    (he : ∀ᶠ y in 𝓝 x, y ∈ D ↔ g y < 0) : x ∈ closure D ↔ g x ≤ 0 := by
  constructor
  · intro hx
    by_contra! pos
    apply mem_closure_iff_frequently.mp hx
    filter_upwards [he,hc.eventually (lt_mem_nhds pos)] with z hz hp
    exact fun h => (hz.mp h).not_ge (le_of_lt hp)
  · intro hx
    by_contra hn
    have hmin : IsLocalMin g x := by
      filter_upwards [he,isClosed_closure.isOpen_compl.mem_nhds hn] with z hz h
      exact hx.trans (le_of_not_gt (fun hp => h (subset_closure (hz.mpr hp))))
    exact hd hmin.fderiv_eq_zero

private theorem interior_iff {g : E → ℝ} (hc : ContinuousAt g x) (hd : fderiv ℝ g x ≠ 0)
    (he : ∀ᶠ y in 𝓝 x, y ∈ D ↔ g y ≤ 0) : x ∈ interior D ↔ g x < 0 := by
  rw [mem_interior_iff_mem_nhds]
  constructor
  · intro hx
    by_contra! hn
    have hmax : IsLocalMax g x := by
      filter_upwards [he,hx] with z hz h
      exact (hz.mp h).trans hn
    exact hd hmax.fderiv_eq_zero
  · intro hx
    filter_upwards [he,hc.eventually (gt_mem_nhds hx)] with z hz h
    exact hz.mpr (le_of_lt h)

theorem OpenC2At.closure (h : OpenC2At D x) : C2At (closure D) x := by
  obtain ⟨g,hg,h0,hd,he⟩ := h
  refine ⟨g,hg,h0,hd,?_⟩
  have hder := (hg.fderiv_right (m:=1) (by decide)).continuousAt.eventually_ne hd
  filter_upwards [hg.eventually (by decide),hder,he.eventually_nhds] with y hy hn hy'
  exact closure_iff hy.continuousAt hn hy'

theorem C2At.interior (h : C2At D x) : OpenC2At (interior D) x := by
  obtain ⟨g,hg,h0,hd,he⟩ := h
  refine ⟨g,hg,h0,hd,?_⟩
  have hder := (hg.fderiv_right (m:=1) (by decide)).continuousAt.eventually_ne hd
  filter_upwards [hg.eventually (by decide),hder,he.eventually_nhds] with y hy hn hy'
  exact interior_iff hy.continuousAt hn hy'

/-- The sound-soft obstacle class in Problem 1, allowing several pieces. -/
structure OpenObstacle (D : Set E) : Prop where
  isOpen : IsOpen D
  nonempty : D.Nonempty
  bounded : Bornology.IsBounded D
  exterior : IsConnected (closure D)ᶜ
  wall : ∀ x ∈ frontier D, OpenC2At D x

theorem OpenObstacle.regular (h : OpenObstacle D) : interior (closure D) = D := by
  refine Subset.antisymm ?_ (h.isOpen.subset_interior_iff.mpr subset_closure)
  intro z hz
  by_contra hn
  have hf : z ∈ frontier D := ⟨interior_subset hz,fun hi => hn (interior_subset hi)⟩
  obtain ⟨g,hg,h0,hd,he⟩ := (h.wall z hf).closure
  exact h0.not_lt ((interior_iff hg.continuousAt hd he).mp hz)

theorem OpenObstacle.eq_of_closure_eq (h : OpenObstacle D) (j : OpenObstacle J)
    (he : closure D = closure J) : D = J :=
  h.regular.symm.trans ((congrArg interior he).trans j.regular)

variable [FiniteDimensional ℝ E]

theorem OpenObstacle.solid (h : OpenObstacle D) : Solid (closure D) := by
  refine ⟨h.bounded.isCompact_closure,?_,h.exterior.2,fun x hx =>
    (h.wall x (frontier_closure_subset hx)).closure.diniAt⟩
  rw [h.regular]

namespace Wave

/-- Only the open set and an exterior field are quantified here. -/
def openList (p : Wave E) : Set (Set E) :=
  {D | OpenObstacle D ∧ ∃ u, p.ClassicalField (closure D) u}

variable {p : Wave E}

theorem closure_mem_measured (hn : 2 ≤ Module.finrank ℝ E) (h : D ∈ p.openList) :
    closure D ∈ p.measured := by
  obtain ⟨hD,u,hu⟩ := h
  exact ⟨hD.nonempty.mono subset_closure,hD.solid,_,hu.extend hn hD.solid.compact⟩

theorem openList_finite (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) : p.openList.Finite :=
  (p.measured_list hn).1.of_injOn (f:=closure) (fun _ h => closure_mem_measured hn h)
    (fun _ hD _ hJ => hD.1.eq_of_closure_eq hJ.1)

private theorem unique_open_inter {q : Wave E} (hn : 2 ≤ Module.finrank ℝ E)
    (h : (p.candidates ∩ q.candidates).Subsingleton) : (p.openList ∩ q.openList).Subsingleton := by
  intro D hD J hJ
  exact hD.1.1.eq_of_closure_eq hJ.1.1 (h
    ⟨p.measured_subset (closure_mem_measured hn hD.1),q.measured_subset (closure_mem_measured hn hD.2)⟩
    ⟨p.measured_subset (closure_mem_measured hn hJ.1),q.measured_subset (closure_mem_measured hn hJ.2)⟩)

theorem open_two_waves (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    ∃ S ⊆ sphere (0:E) 1, S.Finite ∧ ∀ q : Wave E, q.k = p.k → q.d ∉ S →
      (p.openList ∩ q.openList).Subsingleton := by
  obtain ⟨S,hs,hf,h⟩ := p.two_waves hn
  exact ⟨S,hs,hf,fun q hk hd => unique_open_inter hn (h q hk hd)⟩

/-- Given the first observation and any tolerance on the change of
direction, choose a second direction before its observation is known. -/
theorem open_adaptive (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) {δ : ℝ} (hδ : 0 < δ) :
    ∃ d : E, ‖d‖ = 1 ∧ 0 < dist d p.d ∧ dist d p.d < δ ∧
      ∀ q : Wave E, q.k = p.k → q.d = d → (p.openList ∩ q.openList).Subsingleton := by
  obtain ⟨d,hd,hnz,ht,h⟩ := p.adaptive_second_wave hn hδ
  exact ⟨d,hd,hnz,ht,fun q hk he => unique_open_inter hn (h q hk he)⟩

end Wave
end Schiffer
