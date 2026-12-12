import SchifferResults
import WaveNestedPair

/-!
# Problem 1 for bounded open sound-soft obstacles

Every one-wave list is finite. In the plane every prescribed wave admits a
nonzero observation with at least two candidates. The inner field vanishes
on the extra outer wall and has a bounded nonzero chamber between the two
central walls. Both exteriors are connected. The material may be disconnected.
-/

open Set Metric Schiffer
noncomputable section

namespace OneWave.Open
open DiskGeometry

theorem Obstacle.admissible {D : Set ℂ} (h : Obstacle D) : OpenObstacle D := by
  refine ⟨h.isOpen,h.nonempty,h.compactClosure.isBounded.subset subset_closure,h.exterior,?_⟩
  exact fun z hz => h.regular ▸ (h.wall z hz).c2At.interior

theorem AcousticField.classical {p : Wave ℂ} {D : Set ℂ} {u : ℂ → ℂ} (h : AcousticField p D u) :
    p.ClassicalField (closure D) u :=
  ⟨h.continuous.continuousOn, fun z hz => (h.analytic z hz).contDiffAt.contDiffWithinAt,
    fun z hz => h.dirichlet z (frontier_closure_subset hz),h.helmholtz,
    h.radiationAndPattern.outgoing,h.expansion⟩

variable {k : ℝ} {d : ℂ} {S : Finset Disk} {K W : Set ℂ} {p : Wave ℂ}

theorem OpenPairAt.outer_wall (h : OpenPairAt k d S K W p) :
    frontier W ⊆ frontier (disks S ∪ W) \ closure (disks S ∪ K) := by
  let T := ⋃ i ∈ S, closedBall i.center i.radius
  have hc : IsClosed T := isClosed_biUnion_finset fun _ _ => isClosed_closedBall
  have sub : closure (disks S) ⊆ T := by
    apply closure_minimal _ hc
    intro z hz
    obtain ⟨i,hi,hz'⟩ := mem_iUnion₂.mp hz
    exact mem_iUnion₂.mpr ⟨i,hi,ball_subset_closedBall hz'⟩
  have away : Disjoint (closure W) T := disjoint_iUnion₂_right.mpr h.away
  intro z hz
  have hd : z ∉ closure (disks S) := fun hm => disjoint_left.mp away hz.1 (sub hm)
  have hw : z ∉ W := fun hm => hz.2 (h.outerJordan.isOpen.interior_eq.symm ▸ hm)
  rw [h.larger.isOpen.frontier_eq,closure_union,closure_union]
  exact ⟨⟨Or.inr hz.1,fun hm => hm.elim (fun e => hd (subset_closure e)) hw⟩,
    fun hm => hm.elim hd (fun e => hw (h.compactInclusion e))⟩

/-- The zero condition is on the full outer curve in the smaller obstacle's
fluid, and the smaller field is genuinely nonzero somewhere in the gap. -/
theorem extra_wall (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖=1) :
    ∃ (S : Finset Disk) (K W : Set ℂ) (p : Wave ℂ) (u v : ℂ → ℂ),
      OpenPairAt k d S K W p ∧
      p.ClassicalField (closure (disks S ∪ K)) u ∧
      p.ClassicalField (closure (disks S ∪ W)) v ∧
      EqOn u v (closure (disks S ∪ W))ᶜ ∧
      (∀ z ∈ frontier W, z ∉ closure (disks S ∪ K) ∧ u z = 0) ∧
      ∃ B ∈ Wave.boundedChambers (closure (disks S ∪ K)) u, B ⊆ W \ closure K := by
  obtain ⟨S,K,W,p,h⟩ := counterexample k hk d hd
  obtain ⟨u,v,hu,hv,eq⟩ := h.fields
  obtain ⟨_,hz,B,hB,sub⟩ := hu.classical.nested (by rw [Complex.finrank_real_complex])
    h.smaller.admissible h.larger.admissible h.strict hv.classical
  refine ⟨S,K,W,p,u,v,h,hu.classical,hv.classical,eq,fun z hw =>
    ⟨(h.outer_wall hw).2,hz z (h.outer_wall hw).1⟩,B,hB,?_⟩
  intro z hzb
  obtain ⟨hJ,hn⟩ := sub hzb
  rw [closure_union] at hn
  exact ⟨hJ.resolve_left (fun hz => hn (Or.inl (subset_closure hz))),fun hx => hn (Or.inr hx)⟩

end OneWave.Open

namespace Schiffer
open OneWave.Open

/-- A counterexample with the ordinary bounded open C² class and the
classical exterior PDE. The observation is nonzero on the unit circle. -/
theorem problem_one (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖=1) :
    ∃ (F : ℂ → ℂ) (D J : Set ℂ) (u v : ℂ → ℂ),
      let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      D ⊂ J ∧ OpenObstacle D ∧ OpenObstacle J ∧
      p.ClassicalField (closure D) u ∧ p.ClassicalField (closure J) v ∧
      EqOn u v (closure J)ᶜ ∧ (∃ w, ‖w‖=1 ∧ F w ≠ 0) ∧
      D ∈ p.openList ∧ J ∈ p.openList ∧ p.openList.Finite ∧ 2 ≤ p.openList.ncard := by
  obtain ⟨S,K,W,p,h⟩ := counterexample k hk d hd
  obtain ⟨u,v,hu,hv,eq⟩ := h.fields
  let D := disks S ∪ K
  let J := disks S ∪ W
  have hp : (⟨k,hk,d,hd,p.F⟩ : Wave ℂ) = p := by
    obtain ⟨k',hk',d',hd',F⟩ := p
    obtain rfl : k'=k := h.frequency
    obtain rfl : d'=d := h.direction
    rfl
  have hn : 2 ≤ Module.finrank ℝ ℂ := by rw [Complex.finrank_real_complex]
  have a : D ∈ p.openList := ⟨h.smaller.admissible,u,hu.classical⟩
  have b : J ∈ p.openList := ⟨h.larger.admissible,v,hv.classical⟩
  have hf := p.openList_finite hn
  refine ⟨p.F,D,J,u,v,?_⟩
  dsimp only
  rw [hp]
  refine ⟨h.strict,a.1,b.1,hu.classical,hv.classical,eq,?_,a,b,hf,?_⟩
  · by_contra! hz
    have hh := p.measured_subset (Wave.closure_mem_measured hn a)
    exact (show p.candidates.Nonempty from ⟨_,hh⟩).ne_empty (p.candidates_empty_of_zero hn hz)
  · have sub : ({D,J} : Set (Set ℂ)) ⊆ p.openList := insert_subset a (singleton_subset_iff.mpr b)
    have ne : D ≠ J := h.strict.ne
    simpa only [ncard_pair ne] using ncard_le_ncard sub hf

end Schiffer
