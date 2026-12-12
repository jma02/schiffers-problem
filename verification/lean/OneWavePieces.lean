import FiniteDiniStar
import OneWaveExterior
import OneWaveDiskPhysical
import Mathlib.LinearAlgebra.Complex.FiniteDimensional
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.Convex.Topology
import Mathlib.Analysis.InnerProductSpace.Convex

/-!
# Two central regions with a common finite array of disks

A configuration has real physical centers and radii. We use the same
disks for each central region, and check the hypotheses on both solids.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric Schiffer
open scoped Classical RealInnerProductSpace
noncomputable section

namespace OneWave.DiskGeometry

/-- A regular real analytic local defining function with the inward side
given by its nonpositive set. -/
def AnalyticWall (K : Set ℂ) (x : ℂ) : Prop :=
  ∃ g : ℂ → ℝ, AnalyticAt ℝ g x ∧ g x = 0 ∧ fderiv ℝ g x ≠ 0 ∧
    ∀ᶠ y in 𝓝 x, y ∈ K ↔ g y ≤ 0

structure Piece (K : Set ℂ) : Prop where
  compact : IsCompact K
  convex : StrictConvex ℝ K
  inside : (interior K).Nonempty
  wall : ∀ x ∈ frontier K, AnalyticWall K x

variable {K J : Set ℂ} {L : ℝ}

theorem AnalyticWall.c2At {x : ℂ} (h : AnalyticWall K x) : C2At K x := by
  obtain ⟨g,hg,h0,h1,hh⟩ := h
  exact ⟨g,hg.contDiffAt,h0,h1,hh⟩

theorem Piece.regular (h : Piece K) : closure (interior K) = K :=
  (h.convex.convex.closure_interior_eq_closure_of_nonempty_interior h.inside).trans
    h.compact.isClosed.closure_eq

theorem Piece.closedDisk (c : ℂ) {r : ℝ} (hr : 0 < r) : Piece (closedBall c r) := by
  refine ⟨isCompact_closedBall ..,strictConvex_closedBall ℝ c r,
    ⟨c,ball_subset_interior_closedBall (mem_ball_self hr)⟩,?_⟩
  intro x hx
  have he : ‖x-c‖ = r := by
    rw [frontier_closedBall _ hr.ne',mem_sphere,dist_eq_norm] at hx
    exact hx
  let g (z : ℂ) := ‖z-c‖^2-r^2
  have hg : AnalyticAt ℝ g x := by
    have hsub : AnalyticAt ℝ (fun z => z-c) x := analyticAt_id.sub analyticAt_const
    have hre : AnalyticAt ℝ (fun z => (z-c).re) x :=
      (Complex.reCLM.analyticAt _).comp hsub
    have him : AnalyticAt ℝ (fun z => (z-c).im) x :=
      (Complex.imCLM.analyticAt _).comp hsub
    simp only [g, Complex.sq_norm, Complex.normSq_apply]
    exact ((hre.mul hre).add (him.mul him)).sub analyticAt_const
  refine ⟨g,hg,by simp [g,he],?_,?_⟩
  · have hh := (((hasFDerivAt_id (𝕜:=ℝ) x).sub_const c).norm_sq).sub_const (r^2)
    intro hzero
    have hder : fderiv ℝ g x = _ := hh.fderiv
    have hval := DFunLike.congr_fun (hder.symm.trans hzero) (x-c)
    simp only [id_eq,ContinuousLinearMap.add_apply,ContinuousLinearMap.comp_apply,
      ContinuousLinearMap.id_apply,innerSL_apply,real_inner_self_eq_norm_sq,he,
      ContinuousLinearMap.zero_apply,two_smul] at hval
    nlinarith
  · apply Eventually.of_forall
    intro y
    rw [mem_closedBall,dist_eq_norm]
    dsimp [g]
    constructor
    · intro hy
      exact sub_nonpos.mpr (pow_le_pow_left₀ (norm_nonneg _) hy 2)
    · intro hy
      nlinarith [norm_nonneg (y-c)]

/-- A finite disjoint union of such pieces again has an analytic wall.
The connected exterior condition is checked for the whole union. -/
theorem pieces_solid {ι : Type*} (s : Finset ι) (f : ι → Set ℂ)
    (hp : ∀ i ∈ s, Piece (f i)) (hd : (s : Set ι).PairwiseDisjoint f) :
    Solid (⋃ i ∈ s, f i) ∧ ∀ x ∈ frontier (⋃ i ∈ s, f i), AnalyticWall (⋃ i ∈ s, f i) x := by
  have hc := s.isCompact_biUnion fun i hi => (hp i hi).compact
  have sub (i : ι) (hi : i ∈ s) : f i ⊆ ⋃ i ∈ s, f i :=
    fun _ h => mem_iUnion₂.mpr ⟨i,hi,h⟩
  have wall (x : ℂ) (hx : x ∈ frontier (⋃ i ∈ s, f i)) : AnalyticWall (⋃ i ∈ s, f i) x := by
    obtain ⟨i,hi,hxi⟩ := mem_iUnion₂.mp (hc.isClosed.frontier_subset hx)
    have hm : x ∈ frontier (f i) := ⟨subset_closure hxi,fun h => hx.2 (interior_mono (sub i hi) h)⟩
    obtain ⟨g,hg,h0,h1,he⟩ := (hp i hi).wall x hm
    let T := ⋃ j ∈ s.erase i, f j
    have ht : IsClosed T := ((s.erase i).isCompact_biUnion fun j hj =>
      (hp j (Finset.mem_erase.mp hj).2).compact).isClosed
    have htx : x ∈ Tᶜ := by
      intro h
      obtain ⟨j,hj,hxj⟩ := mem_iUnion₂.mp h
      exact (Finset.mem_erase.mp hj).1 (pairwiseDisjoint_iff.mp hd
        (Finset.mem_erase.mp hj).2 hi ⟨x,hxj,hxi⟩)
    refine ⟨g,hg,h0,h1,?_⟩
    filter_upwards [ht.isOpen_compl.mem_nhds htx,he] with y hy he'
    rw [← he']
    refine ⟨?_,fun h => sub i hi h⟩
    intro h
    obtain ⟨j,hj,hyj⟩ := mem_iUnion₂.mp h
    by_cases hj' : j = i
    · exact hj' ▸ hyj
    · exact False.elim (hy (mem_iUnion₂.mpr ⟨j,Finset.mem_erase.mpr ⟨hj',hj⟩,hyj⟩))
  refine ⟨⟨hc,?_,?_,fun x hx => (wall x hx).c2At.diniAt⟩,wall⟩
  · intro x hx
    obtain ⟨i,hi,hxi⟩ := mem_iUnion₂.mp hx
    apply closure_mono (interior_mono (sub i hi))
    rwa [(hp i hi).regular]
  · exact (OneWaveExterior.isPathConnected_compl_biUnion s f
      (Module.one_lt_rank_of_one_lt_finrank (by rw [Complex.finrank_real_complex]; decide))
      (fun i hi => (hp i hi).compact) (fun i hi => (hp i hi).convex.convex)
      (fun i hi => (hp i hi).inside) hd).isConnected.isPreconnected

def disksOf (S : Configuration L) : Set ℂ :=
  ⋃ d ∈ S.val, closedBall d.center d.radius

def material (S : Configuration L) (K : Set ℂ) := K ∪ disksOf S

def pieceAt (K : Set ℂ) : Option Disk → Set ℂ
  | none => K
  | some d => closedBall d.center d.radius

theorem disjoint_center (S : Configuration L) : Disjoint (closedBall (0:ℂ) L) (disksOf S) := by
  rw [Set.disjoint_left]
  intro z hz hs
  obtain ⟨d,hd,hz'⟩ := mem_iUnion₂.mp hs
  have h₁ := (S.property.1 d hd).2
  have h₂ := dist_triangle d.center z 0
  rw [dist_comm d.center z,dist_zero_right,dist_zero_right] at h₂
  rw [mem_closedBall,dist_zero_right] at hz
  linarith only [h₁.1,h₁.2,hz,h₂,mem_closedBall.mp hz',norm_nonneg z]

theorem material_solid (S : Configuration L) (hK : Piece K) (hs : K ⊆ closedBall 0 L) :
    Solid (material S K) ∧ ∀ x ∈ frontier (material S K), AnalyticWall (material S K) x := by
  have he : material S K = ⋃ i ∈ Finset.insertNone S.val, pieceAt K i := by
    ext x
    constructor
    · rintro (hx|hx)
      · exact mem_iUnion₂.mpr ⟨none,Finset.none_mem_insertNone,hx⟩
      obtain ⟨d,hd,hxd⟩ := mem_iUnion₂.mp hx
      exact mem_iUnion₂.mpr ⟨some d,Finset.some_mem_insertNone.mpr hd,hxd⟩
    · intro hx
      obtain ⟨_|d,hd,hxd⟩ := mem_iUnion₂.mp hx
      · exact Or.inl hxd
      exact Or.inr (mem_iUnion₂.mpr ⟨d,Finset.some_mem_insertNone.mp hd,hxd⟩)
  rw [he]
  apply pieces_solid
  · rintro (_|d) hi
    · exact hK
    exact Piece.closedDisk _ (S.property.1 d (Finset.some_mem_insertNone.mp hi)).1
  · have dis (d : Disk) (hd : d ∈ S.val) :
        Disjoint K (closedBall d.center d.radius) :=
      (disjoint_center S).mono hs (fun _ h => mem_iUnion₂.mpr ⟨d,hd,h⟩)
    rintro (_|d) hd (_|e) he hne
    · exact (hne rfl).elim
    · exact dis e (Finset.some_mem_insertNone.mp he)
    · exact (dis d (Finset.some_mem_insertNone.mp hd)).symm
    · exact S.property.disjoint (Finset.some_mem_insertNone.mp hd)
        (Finset.some_mem_insertNone.mp he) (fun h => hne (congrArg some h))

theorem material_frontier (S : Configuration L) (K : Set ℂ) {x : ℂ}
    (hx : x ∈ frontier (material S K)) :
    x ∈ frontier K ∨ ∃ d ∈ S.val, dist x d.center = d.radius := by
  rcases frontier_union_subset K (disksOf S) hx with h|h
  · exact Or.inl h.1
  have hc : IsCompact (disksOf S) := S.val.isCompact_biUnion fun _ _ => isCompact_closedBall ..
  obtain ⟨d,hd,hx'⟩ := mem_iUnion₂.mp (hc.isClosed.frontier_subset h.2)
  refine Or.inr ⟨d,hd,le_antisymm (mem_closedBall.mp hx') ?_⟩
  by_contra! hlt
  have sub : closedBall d.center d.radius ⊆ disksOf S := fun _ hh => mem_iUnion₂.mpr ⟨d,hd,hh⟩
  exact h.2.2 (interior_mono sub (ball_subset_interior_closedBall (mem_ball.mpr hlt)))

theorem material_strict (S : Configuration L) (hj : J ⊆ closedBall 0 L) (h : K ⊂ J) :
    material S K ⊂ material S J := by
  refine ⟨union_subset_union h.1 (Subset.refl _),?_⟩
  intro hr
  apply h.2
  intro x hx
  rcases hr (Or.inl hx) with hk|hd
  · exact hk
  exact False.elim (Set.disjoint_left.mp (disjoint_center S) (hj hx) hd)

end OneWave.DiskGeometry
