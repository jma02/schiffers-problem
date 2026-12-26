import OneWaveTrace
import OneWaveDiskResponse
import OneWaveDerivative
import FiniteTheorem

/-!
# Joining the response of one finite array to two moving walls

The selected array carries a physical field for every central coefficient
sequence. Its central value and its traces on the remote disks concern the
same function. The conditional result below isolates the remaining analytic
inputs without assuming an obstacle pair or equality of measurements.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric Schiffer
open scoped Classical RealInnerProductSpace ComplexConjugate NNReal
noncomputable section

namespace OneWave.DiskGeometry
open Derivative

/-- The two regions of material are closed. Removing their interiors
from consideration on the fluid side gives the usual analytic walls. -/
def Pair (L a : ℝ) : Prop :=
  ∃ (S : Configuration L) (K W : Set ℂ), Nested L K W ∧
    Matching a (material S K) (material S W)

theorem Pair.two_candidates {L a : ℝ} (h : Pair L a) :
    ∃ F, 2 ≤ (experiment a F).candidates.ncard ∧ (experiment a F).candidates.Finite := by
  obtain ⟨S,K,W,nest,hm⟩ := h
  have hd := (material_solid S nest.inner (nest.strict.1.trans nest.bound)).1
  have hj := (material_solid S nest.outer nest.bound).1
  obtain ⟨F,hD,hJ,hne⟩ := hm.ambiguity hd hj ⟨0,Or.inl (interior_subset nest.origin)⟩
  have hf := (experiment a F).candidates_finite (by rw [Complex.finrank_real_complex])
  refine ⟨F,?_,hf⟩
  have sub : ({material S K,material S W} : Set (Set ℂ)) ⊆ (experiment a F).candidates := by
    intro D hD'
    rcases hD' with rfl|hD'
    · exact hD
    · obtain rfl := mem_singleton_iff.mp hD'
      exact hJ
  simpa [Set.ncard_pair hne] using Set.ncard_le_ncard sub hf

variable {X P U : Type} [NormedAddCommGroup X] [NormedSpace ℝ X]
  [NormedAddCommGroup P] [NormedSpace ℝ P]
  [NormedAddCommGroup U] [NormedSpace ℝ U]
  {a : ℝ} {plane : P} {D : DiskSystem X P U} {f : DiskFields D a}

def DiskFields.localTotal (f : DiskFields D a) (x : X × P) : ℂ → ℂ :=
  f.centralValue x.2 + f.outgoingInput x.1

/-- These assumptions concern only a single disk and the central emitter.
They do not refer to any multiple scattering solution. -/
structure Sources (f : DiskFields D a) (r : ℝ) : Prop where
  central : ∀ x, Emitted (closedBall (0:ℂ) r) (f.outgoingInput x)
  single : ∀ d : Disk, 0 < d.radius → d.radius < 1 →
    ∀ v, Emitted (closedBall d.center d.radius) (f.scatter d v)

theorem Response.emitted (i : Response f plane) {r : ℝ} (hs : Sources f r) (x : X) :
    Emitted (closedBall (0:ℂ) r ∪ disksOf i.configuration)
      (f.outgoingInput x + i.correction x) := by
  have hc : IsCompact (disksOf i.configuration) :=
    i.configuration.val.isCompact_biUnion fun _ _ => isCompact_closedBall ..
  have hd : Emitted (disksOf i.configuration) (i.correction x) := by
    apply emitted_of_span hc _ (i.span x)
    rintro _ ⟨d,hd,v,rfl⟩
    have h := i.configuration.property.1 d hd
    exact (hs.single d h.1 h.2.1 v).restrict (fun _ hz => mem_iUnion₂.mpr ⟨d,hd,hz⟩)
  exact ((hs.central x).restrict subset_union_left).add (hd.restrict subset_union_right)
    ((isCompact_closedBall ..).union hc)

theorem Response.agree (i : Response f plane) (x : X) :
    EqOn (f.localTotal (x,i.background + i.returned x))
      (incidentPhase a + (f.outgoingInput x + i.correction x)) (closedBall 0 D.L) := by
  intro z hz
  simp only [DiskFields.localTotal,Pi.add_apply,i.central x z hz]
  abel

theorem Response.matching (i : Response f plane) {r : ℝ} (hs : Sources f r) (x : X)
    {K W : Set ℂ} (nest : Nested D.L K W) (core : closedBall 0 r ⊆ interior K)
    (hz : ∀ z ∈ frontier K, f.localTotal (x,i.background + i.returned x) z = 0)
    (hw : ∀ z ∈ frontier W, f.localTotal (x,i.background + i.returned x) z = 0) :
    Matching a (material i.configuration K) (material i.configuration W) := by
  have hd := (material_solid i.configuration nest.inner (nest.strict.1.trans nest.bound)).1
  have hj := (material_solid i.configuration nest.outer nest.bound).1
  have edge (Z : Set ℂ) (hc : IsClosed Z) (hzL : Z ⊆ closedBall 0 D.L)
      (hZ : ∀ z ∈ frontier Z, f.localTotal (x,i.background + i.returned x) z = 0)
      (z : ℂ) (hm : z ∈ frontier (material i.configuration Z)) :
      (incidentPhase a + (f.outgoingInput x + i.correction x)) z = 0 := by
    rcases material_frontier _ _ hm with h | ⟨d,hd',hdz⟩
    · rw [← i.agree x (hzL (hc.frontier_subset h)),hZ z h]
    · simp only [Pi.add_apply,i.wall x d hd' z hdz]
      abel
  exact ((i.emitted hs x).restrict (union_subset_union (core.trans interior_subset)
    (Subset.refl _))).matching a hd.compact hj.compact (material_strict _ nest.bound nest.strict)
    (edge K nest.inner.compact.isClosed (nest.strict.1.trans nest.bound) hz)
    (edge W nest.outer.compact.isClosed nest.bound hw)


/-- The central identity holds on an open set. It transfers the PDE and
differentiability to the actual field between the two central walls. -/
theorem Response.local_pde (i : Response f plane) {r : ℝ} (hs : Sources f r) (x : X)
    {K W : Set ℂ} (nest : Nested D.L K W) (core : closedBall 0 r ⊆ interior K)
    (hw : W ⊆ ball 0 D.L) (z : ℂ) (hz : z ∈ closure (wallGap K W)) :
    let u := f.localTotal (x,i.background + i.returned x)
    ContDiffAt ℝ 2 u z ∧ laplacian u z = -u z := by
  have hzW := closure_minimal (show wallGap K W ⊆ W from fun _ h => interior_subset h.1)
    nest.outer.compact.isClosed hz
  have hzK := closure_minimal (show wallGap K W ⊆ (interior K)ᶜ from
    fun _ h hi => h.2 (interior_subset hi)) isOpen_interior.isClosed_compl hz
  have out : z ∉ closedBall (0:ℂ) r ∪ disksOf i.configuration := by
    rintro (hc|hc)
    · exact hzK (core hc)
    exact Set.disjoint_left.mp (disjoint_center i.configuration) (nest.bound hzW) hc
  let w := f.outgoingInput x + i.correction x
  let p := experiment a 0
  have ha : AnalyticAt ℝ (incidentPhase a) z := experiment_plane a 0 ▸ p.plane_analytic z
  have hh := i.emitted hs x
  have hb : AnalyticAt ℝ w z := hh.analytic _ out
  have he : f.localTotal (x,i.background + i.returned x) =ᶠ[𝓝 z] (incidentPhase a + w) := by
    filter_upwards [isOpen_ball.mem_nhds (hw hzW)] with y hy
    exact i.agree x (ball_subset_closedBall hy)
  have hp : laplacian (incidentPhase a) z = -(incidentPhase a z) := by
    simpa only [experiment_plane,show p.k = 1 from rfl,one_pow,neg_smul,one_smul,p] using p.plane_pde z
  have hl : laplacian (f.localTotal (x,i.background + i.returned x)) z =
      laplacian (incidentPhase a + w) z := by
    simp only [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,
      (he.iteratedFDeriv ℝ 2).self_of_nhds]
  exact ⟨((ha.add hb).congr he.symm).contDiffAt,by
    rw [hl,he.self_of_nhds,(ha.contDiffAt (n:=2)).laplacian_add hb.contDiffAt,
      hp,show laplacian w z = -w z from hh.pde z out,Pi.add_apply,neg_add]⟩

/-- The reduced equation records precisely the two negative projections
and the inner constant. The last real coordinate fixes a gauge. -/
structure Readout (h : ℝ≥0) (A B : ℤ → ℂ) (y : Residual) : Prop where
  inner : ∀ n : ℕ, y.1.1 n = (h:ℂ) ^ (Int.negSucc n) * A (Int.negSucc n)
  outer : ∀ n : ℕ, y.1.2 n = (h:ℂ) ^ (Int.negSucc n) * B (Int.negSucc n)
  mean : y.2.1 = (A 0).re

/-- Local regular levels, trace series, and the test for the outer scalar.
This predicate can be checked for a whole neighborhood of inputs before
the choice of the array. The projections are allowed to be nonzero. -/
def LocalLevelsAt (L r : ℝ) (h R : ℝ≥0) (u : ℂ → ℂ) (y : Residual) (K W : Set ℂ) : Prop :=
  ∃ A B χ, Nested L K W ∧ closedBall 0 r ⊆ interior K ∧
    Trace R u K A ∧ Trace R u W B ∧ Readout h A B y ∧
    ContDiff ℝ 2 χ ∧ (∀ z ∈ frontier K, χ ‖z‖ = 0) ∧
    (∀ z ∈ frontier W, χ ‖z‖ = 1) ∧ Factor u K W χ ≠ 0

def LocalLevels (L r : ℝ) (h R : ℝ≥0) (u : ℂ → ℂ) (y : Residual) : Prop :=
  ∃ K W, LocalLevelsAt L r h R u y K W

theorem Response.pair_of_zero (i : Response f plane) (x : X)
    {h R : ℝ≥0} {r : ℝ} (hh : 0 < h) (hL : (R:ℝ) ≤ D.L) (hs : Sources f r)
    (lev : LocalLevels D.L r h R (f.localTotal (x,i.background + i.returned x)) 0) :
    Pair D.L a := by
  obtain ⟨K,W,A,B,χ,nest,core,ta,tb,read,reg,h₁,h₂,hne⟩ := lev
  have pde := i.local_pde hs x nest core (tb.bound.trans (ball_subset_ball hL))
  have ha : NegativeZero h A := fun n => (read.inner n).symm
  have hb : NegativeZero h B := fun n => (read.outer n).symm
  obtain ⟨hz,hw⟩ := both_zero nest ta tb hh ha hb read.mean.symm
    (fun z h => (pde z h).1) (fun z h => (pde z (subset_closure h)).2) reg h₁ h₂ hne
  exact ⟨i.configuration,K,W,nest,i.matching hs x nest core hz hw⟩

variable [CompleteSpace P]

/-- An exact solution of the return equation for a finite physical array
gives the two distinct bodies, with a common field in the larger exterior.
Every hypothesis is about local maps, individual sources or approximations. -/
theorem pair_of_local_data {r : ℝ} {h R : ℝ≥0} (hh : 0 < h) (hL : (R:ℝ) ≤ D.L)
    (hs : Sources f r) {target : P} {c : X} [CompleteSpace X]
    (arrays : Realization.ArrayFamily plane target
      (Response.background (fields := f) (plane := plane)) Response.returned)
    {F : X × P → Residual} {dF : X × P →L[ℝ] Residual}
    (hf : HasStrictFDerivAt F dF (c,target)) (hz : F (c,target) = 0)
    (surj : ∀ y, ∃ x, dF (x,0) = y)
    (localData : ∀ᶠ x in 𝓝 (c,target), LocalLevels D.L r h R (f.localTotal x) (F x)) :
    Pair D.L a := by
  obtain ⟨i,x,hx,he⟩ := Realization.exact_finite_configuration arrays hf hz surj
    (show {x | LocalLevels D.L r h R (f.localTotal x) (F x)} ∈ 𝓝 (c,target) from localData)
  apply i.pair_of_zero x hh hL hs
  rw [← he]
  exact hx

end OneWave.DiskGeometry
