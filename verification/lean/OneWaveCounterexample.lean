import OneWaveConstruction
import OneWaveIsolated
import OneWaveAngularEmission
import OneWaveScale

/-!
# Failure of one-plane-wave uniqueness for planar sound-soft obstacles

The two obstacles each consist of a strictly convex central region with
regular analytic boundary and the same finite family of separated disks.
The smaller central region is contained in the interior of the larger.
Both exteriors are connected. Their total fields agree everywhere in the
exterior of the larger obstacle, including the full complex observation at
infinity. The construction is allowed to depend on the given wave.
-/

open Set Schiffer
noncomputable section

namespace OneWave
open DiskGeometry Observation

theorem all_series_radiate : SeriesRadiate :=
  fun _ ht ht' _ hc y => angularField_emitted ht ht' hc y

/-- The complete physical pair for the unit wave number and every angle. -/
theorem unit_pair (θ : ℝ) : ∃ L, Pair L θ := by
  obtain ⟨M,hM⟩ := single_of_series all_series_radiate
  exact pair_of_sources hM all_series_radiate.central θ

/-- Any prescribed wave number and direction, with the detailed geometry. -/
theorem planar_pair (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1) :
    ∃ (L : ℝ) (S : Configuration L) (K W : Set ℂ) (p : Wave ℂ),
      Scale.PairAt k d L S K W p :=
  Scale.exists_pair_at unit_pair k hk d hd

/-- Two different obstacles in one finite list. The pattern and both
solutions are existentially quantified after the incident wave is fixed. -/
theorem counterexample (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1) :
    ∃ (F : ℂ → ℂ) (D J : Set ℂ) (u v : ℂ → ℂ),
      let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      D ⊂ J ∧ D ∈ p.candidates ∧ J ∈ p.candidates ∧
      (∀ x ∈ frontier D, AnalyticWall D x) ∧ (∀ x ∈ frontier J, AnalyticWall J x) ∧
      p.Solves D u ∧ p.Solves J v ∧ EqOn u v Jᶜ ∧
      p.FarExpansion u ∧ p.FarExpansion v ∧
      p.candidates.Finite ∧ 2 ≤ p.candidates.ncard := by
  obtain ⟨L,S,K,W,p,h⟩ := planar_pair k hk d hd
  obtain ⟨u,v,hu,hv,eq,eu,ev⟩ := h.common
  have hp : (⟨k,hk,d,hd,p.F⟩ : Wave ℂ) = p := by
    obtain ⟨k',hk',d',hd',F⟩ := p
    obtain rfl : k' = k := h.frequency
    obtain rfl : d' = d := h.direction
    rfl
  refine ⟨p.F,Scale.pull k (material S K),Scale.pull k (material S W),u,v,?_⟩
  dsimp only
  rw [hp]
  exact ⟨h.strict,h.innerCandidate,h.outerCandidate,h.innerWall,h.outerWall,hu,hv,eq,
    eu,ev,h.finite,h.size⟩

end OneWave
