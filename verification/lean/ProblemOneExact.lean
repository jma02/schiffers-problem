import OneWaveExactStatement
import OneWaveGlobalAccess
import OneWaveTemplateFit

/-!
# Exact cardinalities of planar single-wave fibers

Fix the wave number and the incident direction first. For each positive
integer q the constructed pattern has exactly as many matches as there
are subsets of q sites. The comparison ranges over all admissible open
obstacles. No outer enclosure or a priori component bound is imposed.
-/

open Set Metric Schiffer MeasureTheory OneWave.DiskGeometry
open scoped Classical
noncomputable section

namespace OneWave.Many

/-- Start with a reference site, open passages on its later zero circles,
and realize it at all sites with a common array and one extra disk. -/
theorem exact_all_scales (q : ℕ) (hq : 0 < q) (θ : ℝ) : AllScales q θ := by
  let ε := ChamberCost.rayleighVolume (volume : Measure ℂ) 1
  have pos : 0 < ε := ChamberCost.rayleighVolume_pos (volume : Measure ℂ) zero_lt_one
  obtain ⟨T⟩ := Observation.radial_template θ
  obtain ⟨b⟩ := branch_from_template q (show 0 < ε / (q+1) by positivity) T
  exact LocalBranch.allScales hq pos le_rfl b

end OneWave.Many

namespace Schiffer

/-- At one prescribed incidence the entire matching list can be a Boolean
lattice of any given positive rank. The same field works for every member.
A selection of j enlarged sites contains exactly 2^j matches and leaves
precisely q-j bounded nonzero chambers in its exterior. -/
theorem problem_one_exact (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1)
    (q : ℕ) (hq : 0 < q) :
    ∃ (F u : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      (∀ t, OpenObstacle (U t) ∧ p.ClassicalField (closure (U t)) u ∧
        ∀ x ∈ frontier (closure (U t)), AnalyticWall (closure (U t)) x) ∧
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧ p.openList.Finite ∧ p.openList = range U ∧
      p.openList.ncard = 2^q ∧ Wave.boundedChambers (closure (U univ)) u = ∅ ∧
      ∀ t, {D ∈ p.openList | D ⊆ U t} = U '' (𝒫 t) ∧
        {D ∈ p.openList | D ⊆ U t}.ncard = 2^t.ncard ∧
        (Wave.boundedChambers (closure (U t)) u).ncard = q - t.ncard := by
  obtain ⟨F,u,U,fields,nz,fin,list,count,empty,_,_,_,intervals⟩ :=
    problem_one_exact_of_angle k hk d hd q (fun θ => OneWave.Many.exact_all_scales q hq θ k hk)
  exact ⟨F,u,U,fields,nz,fin,list,count,empty,intervals⟩

end Schiffer
