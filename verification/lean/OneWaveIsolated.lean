import OneWaveEmission
import OneWaveDiskReadout
import OneWaveDiskContinuity
import OneWaveRegularEstimates
import OneWaveRegularMean

/-! # Physical response of a single Dirichlet disk on the completed incident space -/

open Set Metric Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave.Observation
open DiskGeometry

open DiskGeometry Hankel Real
local instance : Fact (0 < 2*π) := ⟨by positivity⟩

def trace (t : ℝ) (f : Input) : C(Angle,ℂ) :=
  if ht : |t| ≤ 1 then Regular.trace f t ht else 0

private theorem trace_eq {t : ℝ} (ht : 0 < t) (h : t < 1) (f : Input) :
    trace t f = Regular.trace f t ((abs_of_pos ht).trans_le h.le) := by
  rw [trace,dif_pos ((abs_of_pos ht).trans_le h.le)]

private theorem trace_sum {t : ℝ} (ht : 0 < t) (h : t < 1) (f : Input) :
    Summable (fourierCoeff (trace t f)) := by
  obtain ⟨v,w,hv,hw⟩ := Regular.trace_derivatives f ((abs_of_pos ht).trans_lt h)
  rw [trace_eq ht h]
  exact circularCoeff_summable _ v w hv hw

private theorem trace_at {t : ℝ} (ht : 0 < t) (h : t < 1) (f : Input) {z : ℂ} (hz : ‖z‖ = t) :
    trace t f (z.arg:Angle) = Regular.value f z := by
  have hn : z ≠ 0 := norm_pos_iff.mp (ht.trans_eq hz.symm)
  rw [trace_eq ht h]
  change Regular.value f (t • Regular.unitRay (z.arg:Regular.Angular)) = _
  rw [Regular.unitRay_arg _ hn,Complex.real_smul,←hz,mul_div_cancel₀ _ (by exact_mod_cast (norm_pos_iff.mpr hn).ne')]

theorem single_of_series (s : SeriesRadiate) : ∃ M : Single, Isolated M := by
  obtain ⟨A,hA,osc⟩ := Regular.oscillation (L:=1) zero_lt_one
  obtain ⟨F,hF,base⟩ := common_decay
  obtain ⟨c,hc,τ,hτ,hseed⟩ := seed
  let t₀ := min τ (1/2)
  have h₀ : 0 < t₀ := lt_min hτ (by norm_num)
  have small {t : ℝ} (ht : t < t₀) : t < 1 := (ht.trans_le (min_le_right ..)).trans (by norm_num)
  let M : Single := fourierMonopole (fun t => RegularBessel.Jc 0 t) realH trace
    (fun f => Regular.value f 0) (fun f => Regular.norm_value_le f _) hA hF hc h₀
    (fun t ht ht' f => by
      rw [trace_eq ht (small ht')]
      exact Regular.read_zero f ⟨ht,small ht'⟩)
    (fun t ht ht' f θ => by
      rw [trace_eq ht (small ht')]
      exact osc t ⟨ht.le,(ht'.trans_le (min_le_right ..)).le⟩ f θ)
    base (fun t ht ht' => hseed t ht (ht'.trans_le (min_le_left ..))) (fun n r _ => by
      change H _ r = _ * H _ r - H _ r
      rw [real_recurrence]
      push_cast
      rfl)
  refine ⟨M,fun _ => rfl,?_,?_,?_⟩
  · exact fun d ht ht' f => s.disk d ht ht'.le _ (trace_sum ht ht' f)
  · intro d ht ht' f x hx
    change diskScatter realH (trace d.radius f) d x = _
    rw [diskScatter_wall _ _ (trace_sum ht ht' f) (fun n => nonzero n ht) hx,
      trace_at ht ht' f (by rwa [←dist_eq_norm])]
  · intro d ht ht' x hx
    obtain ⟨L,hL⟩ := outgoing.diskScatter_clm d ht ((abs_of_pos ht).trans_le ht'.le)
      x (ht'.trans_le (one_le_two.trans hx))
    refine ⟨L.restrictScalars ℝ,fun f => ?_⟩
    change L f = diskScatter realH (trace d.radius f) d x
    rw [trace_eq ht ht',hL]
    rfl

end OneWave.Observation
