import OneWaveExternalResponse
import OneWaveProductWindows
import OneWaveWindowDomain

/-!
# The physical variation produced by a single new disk

The direct term is the logarithmically singular outgoing cylindrical
wave. All changes in the old emitters are represented by their derivative
in the finite product of receiving windows. The resulting correction is
analytic in the center variable on the entire complement of the windows.
-/

open Set Metric Filter Topology Real
open scoped Classical
noncomputable section
set_option maxHeartbeats 1200000
set_option synthInstance.maxHeartbeats 150000

namespace OneWave.Many.ArraySetup
open DiskGeometry Observation Hankel

variable {q : ℕ} {h L a : ℝ} (D : ArraySetup q h L a) {M : Single}

abbrev outside := windowDomain L D.s D.A.centers

theorem outside_solids (hl : h ≤ L) : D.outside ⊆ D.solidsᶜ := by
  intro y hy
  obtain ⟨central,reports⟩ := mem_windowDomain_iff.mp hy
  rintro (hi|hd)
  · obtain ⟨i,hi⟩ := mem_iUnion.mp hi
    exact (central i).not_ge ((dist_eq_norm y (D.s i)).symm.trans_le
      ((mem_closedBall.mp hi).trans hl))
  · obtain ⟨d,hd,hy⟩ := mem_iUnion₂.mp hd
    exact (reports ⟨d.center,D.A.included d hd⟩).not_ge ((dist_eq_norm y d.center).symm.trans_le
      ((mem_closedBall.mp hy).trans (D.A.config.property.1 _ hd).2.1.le))

theorem analytic (v : D.State) : AnalyticOnNhd ℝ (D.field v) D.solidsᶜ :=
  fun z hz => ((experiment a 0).plane_analytic z |>.congr
    (Eventually.of_forall (congrFun (experiment_plane a 0)))).add ((D.emitted v).analytic z hz)

/-- Domain of the old emitters, kept fixed in the first variation. -/
def refitted (C : D.Data → Inputs q) (z : D.Data) := D.state (C z) z

def initial (C : D.Data → Inputs q) := D.field (D.refitted C 0)

def variationInput (C : D.Data → Inputs q) (y : ℂ) : D.Data :=
  (monopoleScale * D.initial C y) • windowSource L D.s D.A.centers y

def variationState (C : D.Data → Inputs q) (y : ℂ) : D.State :=
  fderiv ℝ (D.refitted C) 0 (D.variationInput C y)

def variation (C : D.Data → Inputs q) (y x : ℂ) : ℂ :=
  monopoleScale * D.initial C y * H 0 ‖y-x‖ + D.scatter (D.variationState C y) x

theorem response (hl : h ≤ L) (C : D.Data → Inputs q) {x : ℂ} (hx : x ∈ D.outside) :
    DiskResponseAt D.outside (D.initial C) (D.variation C) x := by
  have old : AnalyticOnNhd ℝ (D.initial C) D.outside :=
    (D.analytic _).mono (D.outside_solids hl)
  apply diskResponseAt_direct (B := fun y => D.scatter (D.variationState C y)) hx old
  obtain ⟨A,hA⟩ := D.linear x (D.outside_solids hl hx)
  simp only [←hA]
  intro y hy
  obtain ⟨hi,hw⟩ := mem_windowDomain_iff.mp hy
  have hv : AnalyticAt ℝ (D.variationInput C) y :=
    (analyticAt_const.fun_mul (old y hy)).fun_smul (windowSource_analytic hi hw)
  exact (A.analyticAt _).comp (((fderiv ℝ (D.refitted C) 0).analyticAt _).comp hv)

theorem variation_continuous (C : D.Data → Inputs q) (y : ℂ) :
    ContinuousOn (D.variation C y) (D.solidsᶜ ∩ {x | 1 ≤ dist x y}) := by
  intro x hx
  have pos : 0 < ‖y-x‖ := norm_pos_iff.mpr (sub_ne_zero.mpr
    (dist_pos.mp (lt_of_lt_of_le zero_lt_one hx.2)).symm)
  have ha : ContinuousAt (fun x : ℂ => realH 0 ‖y-x‖) x :=
    (real_analytic 0 pos).continuousAt.comp (f := fun z : ℂ => ‖y-z‖)
      (continuousAt_const.sub continuousAt_id).norm
  have hb := ((D.emitted (D.variationState C y)).analytic x hx.1).continuousAt
  have hc : ContinuousAt (fun _ : ℂ => monopoleScale * D.initial C y) x := continuousAt_const
  exact ((hc.mul ha).add hb).continuousWithinAt

/-- Sufficient clearance for a disk, including the margins in the
uniform operator estimates. -/
structure Clearance (y : ℂ) : Prop where
  remote : 2*D.B+3 ≤ ‖y‖
  central : ∀ i, L+2 < ‖y-D.s i‖
  reports : ∀ w : ↥D.A.centers, 3 < ‖y-w.val‖

variable {D} {y : ℂ}

theorem Clearance.window (hy : D.Clearance y) : closedBall y 1 ⊆ D.outside := by
  intro x hx
  have cmp (c : ℂ) : ‖y-c‖ ≤ 1 + ‖x-c‖ := by
    rw [←dist_eq_norm,←dist_eq_norm]
    exact (dist_triangle y x c).trans
      (add_le_add_right ((dist_comm y x).trans_le (mem_closedBall.mp hx)) _)
  exact mem_windowDomain_iff.mpr
    ⟨fun i => by linarith only [hy.central i,cmp (D.s i)],
     fun w => by linarith only [hy.reports w,cmp w.val]⟩

theorem Clearance.new_readout (hy : D.Clearance y) (hl : h ≤ L) :
    ∃ m : D.State →L[ℝ] Input, ∀ v x, x ∈ closedBall y 1 →
      Regular.value (plane 1 y a + m v) (x-y) = D.field v x := by
  have sub := hy.window.trans (D.outside_solids hl)
  obtain ⟨m,hm⟩ := operator_exists D.scatter
    (fun v => near_of_emitted D.compact_solids.isClosed sub (D.emitted v))
    (fun x hx => D.linear x (sub hx))
  refine ⟨m,fun v x hx => ?_⟩
  change Regular.eval 1 (x-y) (_ + _) = _
  rw [map_add]
  change Regular.value (plane 1 y a) (x-y) + Regular.value (m v) (x-y) = _
  rw [plane_value a (relative_mem hx),hm v _ (relative_mem hx),add_sub_cancel]
  rfl

variable (D)

theorem far_clearance : ∃ R > 0, ∀ y : ℂ, R < ‖y‖ → D.Clearance y := by
  obtain ⟨R,_,bound⟩ := (D.A.centers.finite_toSet.isCompact).isBounded.exists_pos_norm_le
  refine ⟨max (2*D.B+3) (R+3),by have := D.hB; positivity,fun y hy => ?_⟩
  have rem := (le_max_left ..).trans hy.le
  refine ⟨rem,fun i => ?_,fun w => ?_⟩
  · linarith only [D.inside i,D.hB,rem,norm_sub_norm_le y (D.s i)]
  · linarith only [bound w.val w.property,(le_max_right ..).trans_lt hy,norm_sub_norm_le y w.val]

def shrink (y : ℂ) (t : ℝ) : Disk := ⟨y,exp (-t⁻¹)⟩

theorem shrink_radius {t : ℝ} (ht : 0 < t) :
    0 < (shrink y t).radius ∧ (shrink y t).radius < 1 :=
  ⟨exp_pos _,exp_lt_one_iff.mpr (neg_neg_of_pos (inv_pos.mpr ht))⟩

def adjusted (M : Single) (C : D.Data → Inputs q) (y : ℂ) (t : ℝ)
    (z : D.Data) (f : Input) : ℂ → ℂ :=
  incidentPhase a + (D.scatter (D.refitted C z) + M.scatter (shrink y t) f)

/-- The equations on the old input windows and the new input window hold
simultaneously. Their solution yields the displayed physical variation. -/
structure RefitAt (m : Isolated M) (C : D.Data → Inputs q) (y : ℂ) where
  z : ℝ → D.Data
  f : ℝ → Input
  small : Tendsto z (𝓝[>] 0) (𝓝 0)
  old : ∀ᶠ t in 𝓝[>] 0, z t = windowEmit m L D.s D.A.centers (shrink y t) (f t)
  fresh : ∀ t x, x ∈ closedBall y 1 → Regular.value (f t) (x-y) = D.field (D.refitted C (z t)) x
  first : TendstoUniformlyOn
    (fun t x => t⁻¹ • (D.adjusted M C y t (z t) (f t) x - D.initial C x))
    (D.variation C y) (𝓝[>] 0) (D.solidsᶜ ∩ {x | 1 ≤ dist x y})
  fields : TendstoUniformlyOn (fun t => D.adjusted M C y t (z t) (f t))
    (D.initial C) (𝓝[>] 0) (D.solidsᶜ ∩ {x | 1 ≤ dist x y})

theorem physical_variation (m : Isolated M) (hl : h ≤ L)
    {C : D.Data → Inputs q} (hc : ContDiffAt ℝ 1 C 0) (hy : D.Clearance y) :
    Nonempty (D.RefitAt m C y) := by
  obtain ⟨read,hread⟩ := hy.new_readout hl
  let f₀ := plane 1 y a + read (D.refitted C 0)
  have base : Regular.value f₀ 0 = D.initial C y := by
    simpa only [sub_self] using hread (D.refitted C 0) y (mem_closedBall_self zero_le_one)
  have limit := scaled_windowEmit_tendsto m hy.central hy.reports
  have smooth : ContDiffAt ℝ 1 (D.refitted C) 0 := D.state_smooth hc
  obtain ⟨z,hz,root,hf,hd⟩ := external_refit smooth (plane 1 y a) read limit
  let f (t : ℝ) := plane 1 y a + read (D.refitted C (z t))
  have dir : windowDerivative L D.s D.A.centers y f₀ = D.variationInput C y := by
    rw [windowDerivative_apply,base]
    rfl
  have deriv : Tendsto (fun t => t⁻¹ • (D.refitted C (z t) - D.refitted C 0))
      (𝓝[>] 0) (𝓝 (D.variationState C y)) := by
    unfold variationState
    rw [←dir]
    exact hd
  have vary := combined_limits m y zero_lt_one D.linear D.emitted deriv
    (show Tendsto f (𝓝[>] 0) (𝓝 f₀) from hf) (incidentPhase a)
  dsimp only at vary
  rw [base] at vary
  exact ⟨z,f,hz,root,fun t => hread (D.refitted C (z t)),vary.1,vary.2⟩

end OneWave.Many.ArraySetup
