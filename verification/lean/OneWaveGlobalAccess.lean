import OneWaveDiskInstallation
import OneWaveFarAccess
import OneWaveExactCriterion

/-!
# From stable local passages to a full measurement fiber

One open fluid region suffices for choosing finitely many paths and
compact sets before the additional disk is located. A uniform estimate
on the omitted area allows the walls to move in all subsequent fits.
-/

open Set Metric Filter Topology MeasureTheory Schiffer
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry Observation ChamberCost

/-- One unit-frequency installation supplies matching experiments at
all positive wave numbers by spatial rescaling. -/
def AllScales (q : ℕ) (a : ℝ) : Prop :=
  ∀ k : ℝ, ∀ hk : 0 < k, ∃ G, ExactCube q (Scale.wave (experiment a G) k hk)

namespace ArraySetup

variable {q : ℕ} {h L a r₀ r R ε : ℝ} {D : ArraySetup q h L a}
  {M : Single} {m : Isolated M} {C : D.Data → Inputs q} {y x : ℂ}
  {K : Fin q → Set ℂ} {Ω : Set ℂ}

/-- Input requirements of the fixed local branch. -/
def Prepared (D : ArraySetup q h L a) (C : D.Data → Inputs q) (r₀ r ε : ℝ) : Prop :=
  ∀ᶠ z in 𝓝 0, ∀ i,
    Nonempty (SitePassage h L r₀ r (ε / (q+1)) (C z i) (D.localInput (C z) z i))

def AreaBound (L r₀ ε : ℝ) (K : Fin q → Set ℂ) : Prop :=
  ∀ i, volume (closedBall (0:ℂ) L \ (closedBall 0 r₀ ∪ K i)) ≤ ENNReal.ofReal (ε / (q+1))

theorem Prepared.domain (data : D.Prepared C r₀ r ε) (hr : h < r) (sl : r < L) :
    ∃ K Ω, D.FluidDomain r (D.initial C) K Ω ∧ AreaBound L r₀ ε K := by
  let P := fun i => (data.self_of_nhds i).some
  let K := fun i => (P i).K
  have nz (i : Fin q) (z : ℂ) (hz : z ∈ K i) : D.initial C (D.s i+z) ≠ 0 := by
    have he := D.site (C 0) 0 i z ((P i).shell hz).1
    have zero : Regular.value ((0:D.Data).1 i) z = 0 := (Regular.eval L z).map_zero
    rw [zero,add_zero] at he
    exact fun h => (P i).clear z hz (he.trans h)
  obtain ⟨Ω,fluid⟩ := D.fluidDomain_exists hr sl (D.analytic _).continuousOn K
    (fun i => (P i).pre) (fun i => (P i).shell) nz (fun i => (P i).edge)
  exact ⟨K,Ω,fluid,fun i => (P i).area⟩

/-- Every sufficiently small positive disk on this branch supplies
a classical experiment with the required exterior and area bounds. -/
theorem RefitAt.stage (j : D.RefitAt m C y) (hq : 0 < q) (low : r < 4)
    (hy : D.Clearance y) (he : 0 < ε)
    (budget : ε ≤ rayleighVolume (volume : Measure ℂ) 1)
    (data : D.Prepared C r₀ r ε) (fluid : D.FluidDomain r (D.initial C) K Ω)
    (area : AreaBound L r₀ ε K) (far : D.FarRadius (D.refitted C 0) R)
    (A : AccessPlan Ω D.outside (D.initial C) x R ε)
    (guards : ∀ w : ↥D.A.centers, closedBall w.val 1 ⊆ guarded A.paths x 1)
    (apart : R+2 < ‖y‖) (avoid : closedBall y 1 ⊆ A.Kᶜ)
    (anchor : x ∈ (closedBall (0:ℂ) R ∪ closedBall y 1)ᶜ) :
    A.StageWitness y (D.variation C y) (fun _ => AllScales q a) := by
  have sub : A.K ⊆ D.solidsᶜ ∩ {z | 1 ≤ dist z y} := by
    intro z hz
    exact ⟨fluid.fluid (A.inside hz),le_of_not_gt fun lt =>
      avoid (mem_closedBall.mpr lt.le) hz⟩
  have disty : R+1 < dist (0:ℂ) y := by rw [dist_zero_left]; linarith only [apart]
  refine ⟨j.totalField,(D.variation_continuous C y).mono sub,j.first.mono sub,
    1,one_pos,disty,?_⟩
  let good (t : ℝ) (v : (ℂ → ℂ) × Set ℂ) := D.Installed y r₀ r (j.totalField t) v.1 v.2
  let selected (t : ℝ) := Classical.epsilon (good t)
  have chosen : ∀ᶠ t in 𝓝[>] 0, good t (selected t) := by
    filter_upwards [j.installed hq low hy data] with t ht
    obtain ⟨F,T,h⟩ := ht
    exact Classical.epsilon_spec ⟨(F,T),h⟩
  have ext := far.exterior_of_uniform (T := fun t => (selected t).2)
    (y:=y) (f := j.totalField) (chosen.mono fun _ fit => fit.support) j.fields
  filter_upwards [chosen,ext] with t fit outside
  refine ⟨experiment a (selected t).1,(selected t).2,
    ⟨fit.obstacle,fit.field,?_,?_,anchor,outside,?_,budget⟩,fit.exhaust⟩
  · intro z hz hs
    exact (fit.upper hs).elim (fun h => h (fluid.windows (A.inside hz))) (fun h => avoid h hz)
  · exact fluid.guarded_growth he area fit.lower guards
  · change (1:ℝ) * 1 < Real.pi / 2
    linarith [Real.pi_gt_three]

/-- The only location choice is made after the old field and its finite
network of paths have been fixed. -/
theorem Prepared.allScales (data : D.Prepared C r₀ r ε) (hq : 0 < q) (low : r < 4)
    (hr : h < r) (sl : r < L) (hc : ContDiffAt ℝ 1 C 0) (he : 0 < ε)
    (budget : ε ≤ rayleighVolume (volume : Measure ℂ) 1) : AllScales q a := by
  obtain ⟨K,Ω,fluid,area⟩ := data.domain hr sl
  obtain ⟨R,far⟩ := D.farRadius_exists (D.refitted C 0)
  obtain ⟨x,hx,_,nz,anchor⟩ := far.anchor
  have hu : AnalyticOnNhd ℝ (D.initial C) Ω := (D.analytic _).mono fluid.fluid
  obtain ⟨A,guards⟩ := fluid.guarded_access hu (fluid.exterior hx) nz R he
  obtain ⟨c,op,conn,dis,source⟩ := far.source_ball A.compact 0
  have ext := D.windowDomain_exterior
  have hd : (experiment a 0).d ≠ 0 :=
    norm_ne_zero_iff.mp (by rw [(experiment a 0).unit]; norm_num)
  have sub : ball c 1 ⊆ D.outside := by
    intro y hy
    obtain ⟨_,_,_,_,_,sub⟩ := source y hy
    exact (sub (mem_closedBall_self zero_le_one)).1
  apply A.conclusion_of_stages (V:=D.variation C) hu fluid.exterior ext.isOpen
    ext.pathConnected.isConnected.isPreconnected (fun z hz => (ext.punctured z hz).isConnected.isPreconnected)
    (ext.ray hd) (D.field_ray (D.refitted C 0)) far.positive he op conn sub dis
  · intro e h x hx hz
    exact D.response (hr.trans sl).le C (A.zeros e h x hx hz)
  · intro y hy
    obtain ⟨_,apart,remote,central,reports,avoid⟩ := source y hy
    have clear : D.Clearance y := ⟨remote,central,reports⟩
    obtain ⟨M,m⟩ := single_of_series all_series_radiate
    obtain ⟨j⟩ := D.physical_variation m (hr.trans sl).le hc clear
    exact j.stage hq low clear he budget data fluid area far A guards apart
      (avoid.trans inter_subset_right) (anchor y apart)

end ArraySetup

theorem LocalBranch.allScales {q : ℕ} {a ε : ℝ} (hq : 0 < q) (he : 0 < ε)
    (budget : ε ≤ rayleighVolume (volume : Measure ℂ) 1)
    (b : LocalBranch q a (ε / (q+1))) : AllScales q a := by
  obtain ⟨D,C,hc,data⟩ := b.install
  exact ArraySetup.Prepared.allScales (D:=D) (C:=C) (ε:=ε)
    (r₀:=b.r₀) (r:=b.r) data hq b.r_lt_four (b.lower.trans b.gap) b.upper hc he budget

end OneWave.Many
