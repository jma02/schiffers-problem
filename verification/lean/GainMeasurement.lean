import GainCalibration
import WaveMeasurement

/-!
# Receiver ratios for a prescribed plane wave

The calibrated theorem is applied separately at each possible gain. This
leaves precisely the finiteness of the set of gains as a proof obligation.
-/

open Metric Schiffer.Gain

namespace Schiffer.Incidence

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

theorem ratios_finite_iff (a : Incidence E) (hn : 2 ≤ Module.finrank ℝ E)
    {F : sphere (0:E) 1 → ℂ} {o : sphere (0:E) 1} (ho : F o ≠ 0) :
    (ratios a.farField F o).Finite ↔ (multipliers a.farField F).Finite :=
  finite_ratios_iff_multipliers (a.finite_to_one hn) ho

end Schiffer.Incidence
