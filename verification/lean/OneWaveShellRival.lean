import WaveNestedPair

/-! # A competing obstacle at an exposed zero-free shell

A common field is defined outside the inner obstacle and again outside the
top obstacle. At an exposed outer wall point missed by the rival, agreement
on the top exterior continues across the wall into the shell. The nonzero
field then keeps the entire connected open shell outside the rival.
-/

open Set Metric Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.Wave
open FiniteList

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {p : Wave E} {M U D A W : Set E} {u : E → ℂ}

/-- A compact rival with preconnected exterior either contains the outer piece
or agrees with the physical field on the entire shell. The agreement on the top
exterior seeds continuation across any exposed outer wall point. -/
theorem ClassicalField.shell_rival_compact (hn : 2 ≤ Module.finrank ℝ E)
    (hM : OpenObstacle M) (hU : OpenObstacle U) (huM : p.ClassicalField (closure M) u)
    {J : Set E} {v : E → ℂ} (hJ : IsCompact J) (connJ : IsPreconnected Jᶜ)
    (hv : p.Solves J v) (common : EqOn v u (closure U)ᶜ) (compact : IsCompact W)
    (regular : W ⊆ closure (interior W)) (closedA : IsClosed A)
    (inside : A ⊆ interior W) (wall : frontier W ⊆ frontier U)
    (outerFluid : frontier W ⊆ (closure M)ᶜ) (shellFluid : interior W \ A ⊆ (closure M)ᶜ)
    (conn : IsPreconnected (interior W \ A)) (nonzero : ∀ x ∈ interior W \ A, u x ≠ 0) :
    W ⊆ J ∨ EqOn v u (interior W \ A) := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  by_cases all : frontier W ⊆ J
  · left
    obtain ⟨a,ha⟩ := nonempty_compl.mpr (hJ.union compact).ne_univ
    apply compl_subset_compl.mp
    apply no_cross connJ compact.isClosed.isOpen_compl
      ⟨a,fun h => ha (Or.inl h),fun h => ha (Or.inr h)⟩
    simpa only [frontier_compl] using fun x hx => not_not_intro (all hx)
  right
  obtain ⟨z,hz,hzJ⟩ := not_subset.mp all
  have hzA : z ∉ A := fun h => hz.2 (inside h)
  let f := (closure M)ᶜ.indicator u
  have hf : p.Solves (closure M) f := (huM.extend hn hM.solid.compact).1
  have op : IsOpen ((closure M)ᶜ ∩ Jᶜ ∩ Aᶜ) :=
    (isClosed_closure.isOpen_compl.inter hJ.isClosed.isOpen_compl).inter closedA.isOpen_compl
  obtain ⟨r,hr,ballSub⟩ := Metric.mem_nhds_iff.mp (op.mem_nhds ⟨⟨outerFluid hz,hzJ⟩,hzA⟩)
  have hzExt : z ∈ closure (closure U)ᶜ := by
    rw [closure_compl,hU.regular]
    simpa only [hU.isOpen.interior_eq] using (wall hz).2
  obtain ⟨b,hbB,hbU⟩ := mem_closure_iff.mp hzExt _ isOpen_ball (mem_ball_self hr)
  have germ : f =ᶠ[𝓝 b] v := by
    filter_upwards [isOpen_ball.mem_nhds hbB,isClosed_closure.isOpen_compl.mem_nhds hbU] with y hy hyU
    simpa only [f,indicator_of_mem (ballSub hy).1.1] using (common hyU).symm
  have eq : EqOn f v (ball z r) :=
    (hf.analytic.mono (fun _ hy => (ballSub hy).1.1)).eqOn_of_preconnected_of_eventuallyEq
      (hv.analytic.mono (fun _ hy => (ballSub hy).1.2)) (convex_ball z r).isPreconnected hbB germ
  obtain ⟨a,haB,haW⟩ := mem_closure_iff.mp (regular (compact.isClosed.frontier_subset hz))
    _ isOpen_ball (mem_ball_self hr)
  have nz (x : E) (hx : x ∈ interior W \ A) : f x ≠ 0 := by
    simpa only [f,indicator_of_mem (shellFluid hx)] using nonzero x hx
  have agree := (hf.extend_agreement hv hJ.isClosed (isOpen_interior.sdiff closedA) conn shellFluid nz
    ⟨haW,(ballSub haB).2⟩ (ballSub haB).1.2
    (mem_of_superset (isOpen_ball.mem_nhds haB) fun _ hy => eq hy)).2
  intro x hx
  simpa only [f,indicator_of_mem (shellFluid hx)] using (agree hx).symm

/-- A rival contained in the top obstacle either contains the entire outer
piece in its closure, or its closure misses the connected zero-free shell. -/
theorem ClassicalField.shell_rival (hn : 2 ≤ Module.finrank ℝ E)
    (hM : OpenObstacle M) (hU : OpenObstacle U)
    (huM : p.ClassicalField (closure M) u) (huU : p.ClassicalField (closure U) u)
    (hD : D ∈ p.openList) (sub : D ⊆ U) (compact : IsCompact W)
    (regular : W ⊆ closure (interior W)) (closedA : IsClosed A)
    (inside : A ⊆ interior W) (wall : frontier W ⊆ frontier U)
    (outerFluid : frontier W ⊆ (closure M)ᶜ) (shellFluid : interior W \ A ⊆ (closure M)ᶜ)
    (conn : IsPreconnected (interior W \ A)) (nonzero : ∀ x ∈ interior W \ A, u x ≠ 0) :
    W ⊆ closure D ∨ Disjoint (interior W \ A) (closure D) := by
  obtain ⟨obstacle,v,hv⟩ := hD
  have common : EqOn v u (closure U)ᶜ := by
    by_cases eq : D = U
    · subst D
      exact (huU.unique hn hU.solid hv rfl rfl).1.symm
    exact (hv.nested hn obstacle hU (sub.ssubset_of_ne eq) huU).1
  let g := (closure D)ᶜ.indicator v
  have hg : p.Solves (closure D) g := (hv.extend hn obstacle.solid.compact).1
  have agree : EqOn g u (closure U)ᶜ := fun _ hx => by
    rw [show g _ = _ from indicator_of_mem ((compl_subset_compl.mpr (closure_mono sub)) hx) v]
    exact common hx
  rcases huM.shell_rival_compact hn hM hU obstacle.solid.compact obstacle.exterior.2 hg agree
    compact regular closedA inside wall outerFluid shellFluid conn nonzero with full | shell
  · exact Or.inl full
  · exact Or.inr (disjoint_left.mpr fun x hx hD => nonzero x hx ((shell hx).symm.trans (hg.zero x hD)))

end Schiffer.Wave
