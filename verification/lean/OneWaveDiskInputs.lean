import OneWaveDiskRadial
import Mathlib.Analysis.Calculus.FDeriv.Analytic

/-! # One-variable outgoing radial inputs for the disk construction -/

namespace OneWave.DiskGeometry
open Set Filter Real Metric
open scoped Topology
noncomputable section

/-- The scaled order bounds are uniform on compact subsets of the right
half-plane. Actual disk radii are real and positive. -/
structure HankelAnalytic (H : ℕ → ℂ → ℂ) : Prop where
  analytic : ∀ n, AnalyticOnNhd ℂ (H n) {z | 0 < z.re}
  nonzero : ∀ n (t : ℝ), 0 < t → H n t ≠ 0
  compact_ratio : ∀ S : Set ℂ, IsCompact S → S ⊆ {z | 0 < z.re} →
    ∀ t : ℝ, 0 < t → ∃ C ≥ 0, ∀ n z, z ∈ S → ‖H n z / H n t‖ ≤ C*(t/‖z‖)^n

/-- Real-axis recurrences and the first two outgoing asymptotics. All
higher-order and two-dimensional operations are outside this interface. -/
structure HankelOutgoing (H : ℕ → ℂ → ℂ) (κ : ℂ) : Prop extends HankelAnalytic H where
  recurrence : ∀ n (r : ℝ), 0 < r →
    H (n+2) r = ((2*((n:ℝ)+1)/r:ℝ):ℂ)*H (n+1) r - H n r
  deriv : ∀ n (r : ℝ), 0 < r → HasDerivAt (fun s : ℝ => H n s)
    (((n:ℝ)/r:ℝ)*H n r-H (n+1) r) r
  outgoing_zero : RadialAsymptotic (fun r => H 0 r) κ
  outgoing_one : RadialAsymptotic (fun r => H 1 r) (-Complex.I*κ)

end
end OneWave.DiskGeometry
