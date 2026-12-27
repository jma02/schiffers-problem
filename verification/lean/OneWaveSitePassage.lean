import OneWaveInstallData
import OneWaveArrayFit

/-!
# Local data sufficient for global access

The inner and outer radii here bound the *same outer wall*. A connected
part of the fluid reaches the full edge of the reporting disk. The area
estimate charges the whole collar in which the wall can move, as well as
any omitted pieces of the exterior.
-/

open Set Metric Filter Topology MeasureTheory
open scoped Classical
noncomputable section

namespace OneWave.Many
open Derivative Observation

/-- Local control of an outer wall and of access beyond that wall. -/
structure SitePassage (h L r₀ r δ : ℝ) (c : Coefficients) (p : Regular L) where
  walls : SiteWalls h L c p
  inner : closedBall (0:ℂ) r₀ ⊆ walls.W
  outer : walls.W ⊆ closedBall 0 r
  K : Set ℂ
  pre : IsPreconnected K
  shell : K ⊆ closedBall (0:ℂ) L \ closedBall 0 r
  clear : ∀ x ∈ K, total h L (c,p) x ≠ 0
  edge : sphere (0:ℂ) L ⊆ K
  area : volume (closedBall (0:ℂ) L \ (closedBall 0 r₀ ∪ K)) ≤ ENNReal.ofReal δ

/-- All data are fixed before installing any auxiliary disks. -/
structure LocalBranch (q : ℕ) (a δ : ℝ) where
  h : ℝ
  L : ℝ
  r₀ : ℝ
  r : ℝ
  hh : 0 < h
  small : h ≤ 1
  lower : h < r₀
  gap : r₀ < r
  upper : r < L
  r_lt_four : r < 4
  p : Regular L
  replicable : ArraySetup.Replicable q a p
  f : Regular L → Coefficients
  smooth : ContDiffAt ℝ 1 f p
  access : ∀ᶠ v in 𝓝 p, Nonempty (SitePassage h L r₀ r δ (f v) v)

theorem LocalBranch.install {q : ℕ} {a δ : ℝ} (b : LocalBranch q a δ) :
    ∃ (D : ArraySetup q b.h b.L a) (C : D.Data → Inputs q),
      ContDiffAt ℝ 1 C 0 ∧ ∀ᶠ z in 𝓝 0, ∀ i,
        Nonempty (SitePassage b.h b.L b.r₀ b.r δ (C z i) (D.localInput (C z) z i)) :=
  ArraySetup.fitted_setup (P := fun c v => Nonempty (SitePassage b.h b.L b.r₀ b.r δ c v))
    b.hh b.small (b.hh.trans (b.lower.trans (b.gap.trans b.upper)))
    b.replicable b.smooth b.access

end OneWave.Many
