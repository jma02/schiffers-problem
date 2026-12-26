import OneWaveWindowDomain
import OneWaveSquareGuard

/-! # A connected fluid domain joining the exterior and the central controls -/

open Set Metric Topology MeasureTheory
open scoped Classical ENNReal
noncomputable section

namespace OneWave.Many
open DiskGeometry

namespace ArraySetup
variable {q : ℕ} {h L a : ℝ} (D : ArraySetup q h L a)

private theorem site_remote_gap (i : Fin q) (w : ↥D.A.centers) : L + 2 < dist (D.s i) w.val := by
  rw [dist_comm, dist_eq_norm]
  linarith only [D.hB,D.inside i,D.A.remote w.val w.property,norm_sub_norm_le w.val (D.s i)]

theorem reporting_annulus (w : ↥D.A.centers) :
    SquareGuard.annulus w.val ⊆ windowDomain L D.s D.A.centers := by
  intro x hx
  have near := mem_ball.mp hx.1
  refine mem_windowDomain_iff.mpr ⟨?_,?_⟩
  · intro i
    rw [← dist_eq_norm,dist_comm x (D.s i)]
    linarith only [D.site_remote_gap i w,dist_triangle (D.s i) x w.val,near]
  · intro v
    rw [← dist_eq_norm]
    by_cases eq : v = w
    · subst v; exact lt_of_not_ge hx.2
    · have apart := D.A.apart w.val w.property v.val v.property (fun h => eq (Subtype.ext h.symm))
      rw [dist_comm x w.val] at near
      linarith only [apart,dist_triangle w.val x v.val,near]

theorem windowDomain_subset_fluid {r : ℝ} (hr : h ≤ r) :
    windowDomain r D.s D.A.centers ⊆ D.solidsᶜ := by
  intro x hx
  have hw := mem_windowDomain_iff.mp hx
  rintro (hc | hd)
  · obtain ⟨i,hi⟩ := mem_iUnion.mp hc
    exact (hw.1 i).not_ge (by simpa only [dist_eq_norm] using (mem_closedBall.mp hi).trans hr)
  · obtain ⟨d,hd,hm⟩ := mem_iUnion₂.mp hd
    have near := (mem_closedBall.mp hm).trans (D.A.config.property.1 d hd).2.1.le
    exact (hw.2 ⟨d.center,D.A.included d hd⟩).not_ge (by simpa only [dist_eq_norm] using near)

private def otherWindows (i : Fin q) : Set ℂ :=
  (⋃ j : {j : Fin q // j ≠ i}, closedBall (D.s j) L) ∪ ⋃ w : ↥D.A.centers, closedBall w.val 1

private theorem other_closed (i : Fin q) : IsClosed (D.otherWindows i) :=
  (isClosed_iUnion_of_finite (fun _ => isClosed_closedBall)).union
    (isClosed_iUnion_of_finite (fun _ => isClosed_closedBall))

private theorem other_avoid {i : Fin q} {x : ℂ} (hx : x ∈ closedBall (D.s i) L) :
    x ∉ D.otherWindows i := by
  have hi := mem_closedBall.mp hx
  rw [dist_comm x (D.s i)] at hi
  rintro (site|report)
  · obtain ⟨j,hj⟩ := mem_iUnion.mp site
    linarith only [D.sep i j (Ne.symm j.property),dist_triangle (D.s i) x (D.s j),hi,mem_closedBall.mp hj]
  · obtain ⟨w,hw⟩ := mem_iUnion.mp report
    linarith only [D.site_remote_gap i w,dist_triangle (D.s i) x w.val,hi,mem_closedBall.mp hw]

private theorem mem_domain_of_avoid {i : Fin q} {r : ℝ} (hr : r ≤ L) {x : ℂ}
    (self : x ∉ closedBall (D.s i) r) (other : x ∉ D.otherWindows i) :
    x ∈ windowDomain r D.s D.A.centers := by
  rintro (site|report)
  · obtain ⟨j,hj⟩ := mem_iUnion.mp site
    by_cases eq : j = i
    · exact self (eq ▸ hj)
    · exact other (Or.inl (mem_iUnion.mpr ⟨⟨j,eq⟩, closedBall_subset_closedBall hr hj⟩))
  · exact other (Or.inr report)

/-- At the reporting circle, exterior fluid approaches from outside its own
disk while retaining clearance from the finitely many other windows. -/
theorem reporting_sphere_closure (i : Fin q) :
    sphere (D.s i) L ⊆ closure (windowDomain L D.s D.A.centers) := by
  intro x hx
  have hball := sphere_subset_closedBall hx
  have exposed : x ∈ closure (closedBall (D.s i) L)ᶜ := by
    rw [← frontier_closedBall (D.s i) D.hL.ne', frontier_eq_closure_inter_closure] at hx
    exact hx.2
  refine mem_closure_iff.mpr (fun U op hu => ?_)
  obtain ⟨y,⟨hy,other⟩,out⟩ := mem_closure_iff.mp exposed (U ∩ (D.otherWindows i)ᶜ)
    (op.inter (D.other_closed i).isOpen_compl) ⟨hu,D.other_avoid hball⟩
  exact ⟨y,hy,D.mem_domain_of_avoid le_rfl out other⟩

/-- Kept portions of the central windows and the unbounded admissible source region
belong to the same open fluid. All zeros in that fluid lie in the source region. -/
structure FluidDomain (r : ℝ) (u : ℂ → ℂ) (K : Fin q → Set ℂ) (Ω : Set ℂ) : Prop where
  isOpen : IsOpen Ω
  connected : IsConnected Ω
  exterior : windowDomain L D.s D.A.centers ⊆ Ω
  windows : Ω ⊆ windowDomain r D.s D.A.centers
  fluid : Ω ⊆ D.solidsᶜ
  sites : ∀ i z, z ∈ K i → D.s i + z ∈ Ω
  zeros : ∀ z ∈ Ω, u z = 0 → z ∈ windowDomain L D.s D.A.centers
  guards : ∀ w : ↥D.A.centers, SquareGuard.annulus w.val ⊆ Ω ∩ windowDomain L D.s D.A.centers

theorem fluidDomain_exists {r : ℝ} (hr : h < r) (small : r < L) {u : ℂ → ℂ}
    (cont : ContinuousOn u D.solidsᶜ) (K : Fin q → Set ℂ)
    (pre : ∀ i, IsPreconnected (K i)) (localBound : ∀ i, K i ⊆ closedBall (0:ℂ) L \ closedBall 0 r)
    (nonzero : ∀ i z, z ∈ K i → u (D.s i + z) ≠ 0)
    (sphereK : ∀ i, sphere (0:ℂ) L ⊆ K i) :
    ∃ Ω, D.FluidDomain r u K Ω := by
  let O := windowDomain L D.s D.A.centers
  let V := windowDomain r D.s D.A.centers
  let M := O ∪ (V ∩ {z | u z ≠ 0})
  have opV : IsOpen V :=
    ((isClosed_iUnion_of_finite (fun _ => isClosed_closedBall)).union
      (isClosed_iUnion_of_finite (fun _ => isClosed_closedBall))).isOpen_compl
  have source := D.windowDomain_exterior
  have sub : O ⊆ V := fun z hz => mem_windowDomain_iff.mpr
    ⟨fun i => small.trans ((mem_windowDomain_iff.mp hz).1 i), (mem_windowDomain_iff.mp hz).2⟩
  have toFluid := D.windowDomain_subset_fluid hr.le
  have openM : IsOpen M := source.isOpen.union
    ((cont.mono toFluid).isOpen_inter_preimage opV (isOpen_compl_singleton (x := (0:ℂ))))
  have inclM : M ⊆ V := union_subset sub inter_subset_left
  obtain ⟨a₀,ha₀⟩ := source.pathConnected.isConnected.nonempty
  let Ω := connectedComponentIn M a₀
  have outside : O ⊆ Ω := source.pathConnected.isConnected.isPreconnected.subset_connectedComponentIn ha₀ subset_union_left
  have inside : Ω ⊆ V := (connectedComponentIn_subset M a₀).trans inclM
  refine ⟨Ω,openM.connectedComponentIn,⟨⟨a₀,outside ha₀⟩,isPreconnected_connectedComponentIn⟩,
    outside,inside,inside.trans toFluid,?_,?_,?_⟩
  · intro i
    let P := (fun z => D.s i + z) '' K i
    have pM : P ⊆ M := by
      rintro _ ⟨z,hz,rfl⟩
      have disk (t : ℝ) : D.s i + z ∈ closedBall (D.s i) t ↔ z ∈ closedBall 0 t := by
        simp only [mem_closedBall,dist_eq_norm,add_sub_cancel_left,sub_zero]
      have bounds := localBound i hz
      exact Or.inr ⟨D.mem_domain_of_avoid small.le (fun he => bounds.2 ((disk r).mp he))
        (D.other_avoid ((disk L).mpr bounds.1)),nonzero i z hz⟩
    let z : ℂ := L
    have onSphere : z ∈ sphere (0:ℂ) L := by simp [z,D.hL.le]
    let t := D.s i + z
    have ht : t ∈ P := ⟨z,sphereK i onSphere,rfl⟩
    have hclose : t ∈ closure O := D.reporting_sphere_closure i (by
      simpa only [t,mem_sphere,dist_eq_norm,add_sub_cancel_left,sub_zero] using onSphere)
    have joined : IsPreconnected (insert t O) := source.pathConnected.isConnected.isPreconnected.subset_closure
      (subset_insert ..) (insert_subset hclose subset_closure)
    have inΩ : t ∈ Ω := joined.subset_connectedComponentIn (mem_insert_of_mem _ ha₀)
      (insert_subset (pM ht) subset_union_left) (mem_insert _ _)
    have pConn : IsPreconnected P := (pre i).image _ (continuous_const.add continuous_id).continuousOn
    intro x hx
    rw [show Ω = connectedComponentIn M t from connectedComponentIn_eq inΩ]
    exact pConn.subset_connectedComponentIn ht pM ⟨x,hx,rfl⟩
  · intro z hz zero
    rcases connectedComponentIn_subset M a₀ hz with outside | nz
    · exact outside
    · exact (nz.2 zero).elim
  · exact fun w z hz => ⟨outside (D.reporting_annulus w hz), D.reporting_annulus w hz⟩

variable {D}

/-- The only uncovered points outside the deleted disks lie in translated local
remainders. The area estimate also applies to nonmeasurable control sets. -/
theorem FluidDomain.missing_volume_le {r r₀ : ℝ} {u : ℂ → ℂ} {K : Fin q → Set ℂ} {Ω : Set ℂ}
    (d : D.FluidDomain r u K Ω) :
    volume (windowDomain r₀ D.s D.A.centers \ Ω) ≤
      ∑ i, volume (closedBall (0:ℂ) L \ (closedBall 0 r₀ ∪ K i)) := by
  let gap (i : Fin q) := closedBall (0:ℂ) L \ (closedBall 0 r₀ ∪ K i)
  let shifted (i : Fin q) := (fun x => x - D.s i) ⁻¹' gap i
  have cover : windowDomain r₀ D.s D.A.centers \ Ω ⊆ ⋃ i, shifted i := by
    intro x hx
    have fluid := mem_windowDomain_iff.mp hx.1
    have outside : x ∉ windowDomain L D.s D.A.centers := fun h => hx.2 (d.exterior h)
    have hit : ∃ i, ¬ L < ‖x - D.s i‖ := by
      by_contra! far
      exact outside (mem_windowDomain_iff.mpr ⟨far,fluid.2⟩)
    obtain ⟨i,hi⟩ := hit
    refine mem_iUnion.mpr ⟨i,mem_closedBall_zero_iff.mpr (le_of_not_gt hi),?_⟩
    rintro (core|kept)
    · exact (fluid.1 i).not_ge (mem_closedBall_zero_iff.mp core)
    · exact hx.2 (by simpa only [add_sub_cancel] using d.sites i _ kept)
  calc
    _ ≤ volume (⋃ i, shifted i) := measure_mono cover
    _ ≤ ∑ i, volume (shifted i) := measure_iUnion_fintype_le _ _
    _ = _ := by simp only [shifted, sub_eq_add_neg, measure_preimage_add_right, gap]

theorem FluidDomain.missing_volume_lt {r r₀ ε : ℝ} {u : ℂ → ℂ} {K : Fin q → Set ℂ} {Ω : Set ℂ}
    (d : D.FluidDomain r u K Ω) (pos : 0 < ε)
    (localArea : ∀ i, volume (closedBall (0:ℂ) L \ (closedBall 0 r₀ ∪ K i)) ≤
      ENNReal.ofReal (ε / (q+1))) :
    volume (windowDomain r₀ D.s D.A.centers \ Ω) < ENNReal.ofReal ε := by
  calc
    _ ≤ ∑ i, volume (closedBall (0:ℂ) L \ (closedBall 0 r₀ ∪ K i)) := d.missing_volume_le
    _ ≤ ∑ _ : Fin q, ENNReal.ofReal (ε / (q+1)) := Finset.sum_le_sum fun i _ => localArea i
    _ = ENNReal.ofReal ((q : ℝ) * (ε / (q+1))) := by
      rw [ENNReal.ofReal_mul (by positivity : 0 ≤ (q:ℝ))]
      simp [nsmul_eq_mul]
    _ < _ := (ENNReal.ofReal_lt_ofReal_iff pos).mpr (by
      rw [← mul_div_assoc, div_lt_iff₀ (by positivity : 0 < (q:ℝ)+1)]
      nlinarith)

/-- The constructed domain directly supplies the exception and annulus premises
of the guarded access theorem. -/
theorem FluidDomain.guarded_access {r : ℝ} {u : ℂ → ℂ} {K : Fin q → Set ℂ} {Ω : Set ℂ}
    (d : D.FluidDomain r u K Ω) (analytic : AnalyticOnNhd ℝ u Ω) {anchor : ℂ}
    (inside : anchor ∈ Ω) (nz : u anchor ≠ 0) (R : ℝ) {ε : ℝ} (pos : 0 < ε) :
    ∃ A : AccessPlan Ω (windowDomain L D.s D.A.centers) u anchor R ε,
      ∀ w : ↥D.A.centers, closedBall w.val 1 ⊆ guarded A.paths anchor 1 := by
  apply SquareGuard.prepare_guarded_access Subtype.val d.isOpen d.connected.isPreconnected analytic
    _ inside nz d.guards R pos
  apply Set.Countable.mono _ countable_empty
  exact fun _ hz => (hz.2.2 (d.zeros _ hz.1 hz.2.1)).elim

/-- A refitted solid containing the smaller central cores and guards covering
the old reporting windows pay only for the local remainders in the growth test. -/
theorem FluidDomain.guarded_growth {r r₀ ε : ℝ} {u : ℂ → ℂ} {K : Fin q → Set ℂ} {Ω : Set ℂ}
    (d : D.FluidDomain r u K Ω) (pos : 0 < ε)
    (localArea : ∀ i, volume (closedBall (0:ℂ) L \ (closedBall 0 r₀ ∪ K i)) ≤
      ENNReal.ofReal (ε / (q+1))) {material guards : Set ℂ}
    (covered : ∀ i, closedBall (D.s i) r₀ ⊆ material)
    (guardedWindows : ∀ w : ↥D.A.centers, closedBall w.val 1 ⊆ guards) :
    volume ((materialᶜ \ guards) \ Ω) < ENNReal.ofReal ε := by
  apply lt_of_le_of_lt (measure_mono _) (d.missing_volume_lt pos localArea)
  intro x hx
  refine ⟨?_,hx.2⟩
  rintro (site|win)
  · obtain ⟨i,hi⟩ := mem_iUnion.mp site
    exact hx.1.1 (covered i hi)
  · obtain ⟨w,hw⟩ := mem_iUnion.mp win
    exact hx.1.2 (guardedWindows w hw)

end ArraySetup
end OneWave.Many
