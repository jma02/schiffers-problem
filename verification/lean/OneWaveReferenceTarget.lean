import OneWaveReferenceFourier
import OneWaveReferenceZeros
import OneWaveHankelRegular
import OneWaveReferenceRadii
import OneWaveFluxReference

/-! # The regular reference wave as a Herglotz average -/

noncomputable section
open Set Filter Metric Topology MeasureTheory Real AddCircle
open scoped ComplexConjugate
namespace OneWave.Reference
open Wiener Angular DiskGeometry Derivative RegularBessel
local instance : Fact (0<2*π) := ⟨by positivity⟩

def target {L : ℝ} (plane : ℝ → Regular L) (β a : ℝ) : Regular L :=
  ⨍ t in Icc a (a+2*π), Density.modeOne β t • plane t

theorem mode_continuous (β : ℝ) : Continuous (Density.modeOne β) := by unfold Density.modeOne; fun_prop

theorem target_value {L : ℝ} {plane : ℝ → Regular L} (hc : Continuous plane)
    (hp : ∀ t z, z ∈ closedBall (0:ℂ) L → Regular.value (plane t) z = incidentPhase t z)
    (β a : ℝ) {z : ℂ} (hz : z ∈ closedBall (0:ℂ) L) :
    Regular.value (target plane β a) z =
      (1+Complex.I*(β:ℂ))*(z/2)*RegularBessel.profile 1 ((‖z‖:ℂ)^2) := by
  rw [← first_herglotz β a z]
  change Regular.eval L z (⨍ t in Icc a (a+2*π), Density.modeOne β t • plane t) = _
  rw [setAverage_eq,setAverage_eq]
  have hm := ((mode_continuous β).smul hc).integrableOn_Icc (a:=a) (b:=a+2*π) (μ:=volume)
  change (Regular.eval L z).restrictScalars ℝ _ = _
  rw [map_smul,← ((Regular.eval L z).restrictScalars ℝ).integral_comp_comm hm]
  apply congrArg
  apply integral_congr_ae
  exact Eventually.of_forall fun t => by
    change Regular.eval L z (Density.modeOne β t • plane t) = _
    rw [map_smul,smul_eq_mul]
    exact congrArg _ (hp t z hz)

theorem target_value_radial {L : ℝ} {plane : ℝ → Regular L} (hc : Continuous plane)
    (hp : ∀ t z, z ∈ closedBall (0:ℂ) L → Regular.value (plane t) z = incidentPhase t z)
    (β a : ℝ) {z : ℂ} (hz : z ∈ closedBall (0:ℂ) L) :
    Regular.value (target plane β a) z = (1+Complex.I*(β:ℂ))*Jc 1 ‖z‖*(z/(‖z‖:ℂ)) := by
  rw [target_value hc hp β a hz]
  by_cases hn : z = 0
  · simp [hn]
  have hr : (‖z‖:ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (norm_ne_zero_iff.mpr hn)
  simp only [Jc,pow_one,Nat.factorial_one,Nat.cast_one,div_one]
  field_simp

theorem target_read {L : ℝ} {plane : ℝ → Regular L} (hc : Continuous plane)
    (hp : ∀ t z, z ∈ closedBall (0:ℂ) L → Regular.value (plane t) z = incidentPhase t z)
    (β a : ℝ) {r : ℝ} (hr : 0<r) (hL : |r|≤L) (m : ℤ) :
    Regular.read L r hL m (target plane β a) = if m=1 then (1+Complex.I*(β:ℂ))*Jc 1 r else 0 := by
  rw [Regular.read_apply]
  have h (θ : AddCircle (2*π)) : Regular.trace (target plane β a) r hL θ =
      ((1+Complex.I*(β:ℂ))*Jc 1 r)*fourier 1 θ := by
    change Regular.value _ _ = _
    have hn := Regular.norm_polar r θ
    rw [abs_of_pos hr] at hn
    rw [target_value_radial hc hp β a (mem_closedBall_zero_iff.mpr
      ((Regular.norm_polar ..).le.trans hL)),hn]
    change _ * (((r:ℂ)*fourier 1 θ)/(r:ℂ)) = _
    field_simp [Complex.ofReal_ne_zero.mpr hr.ne']
  exact (congrArg (fun f : AddCircle (2*π) → ℂ => fourierCoeff f m) (funext h)).trans
    (first_ray_coefficient _ m)

def firstOutgoing (H : ℕ → ℂ → ℂ) (h β : ℝ) : Coefficients :=
  lp.single 1 1 (-Complex.I*(β:ℂ)*H 1 h)

theorem firstOutgoing_apply (H : ℕ → ℂ → ℂ) (h β : ℝ) (m : ℤ) :
    firstOutgoing H h β m = if m=1 then -Complex.I*(β:ℂ)*H 1 h else 0 := by
  rw [firstOutgoing,lp.single_apply,Pi.single_apply]

theorem firstOutgoing_value {H : ℕ → ℂ → ℂ} {h : ℝ} (hn : H 1 h ≠ 0) (β : ℝ) (z : ℂ) :
    outgoingValue H h (firstOutgoing H h β) z = -Complex.I*(β:ℂ)*H 1 ‖z‖*(z/(‖z‖:ℂ)) := by
  rw [outgoingValue,tsum_eq_single (1:ℤ) (fun m hm => by simp [firstOutgoing_apply,hm])]
  simp only [firstOutgoing_apply,ite_true,Int.natAbs_one,zpow_one]
  field_simp [hn]

theorem reference_total {H : ℕ → ℂ → ℂ} {h L : ℝ} (hn : H 1 h ≠ 0)
    (hreal : ∀ t > 0, (H 1 (t:ℝ)).re = J 1 t)
    {plane : ℝ → Regular L} (hc : Continuous plane)
    (hp : ∀ t z, z ∈ closedBall (0:ℂ) L → Regular.value (plane t) z = incidentPhase t z)
    (β a : ℝ) {z : ℂ} (hz : z ∈ closedBall (0:ℂ) L) (h0 : 0 < ‖z‖) :
    outgoingValue H h (firstOutgoing H h β) z + Regular.value (target plane β a) z =
      Flux.radialMode (Flux.firstMode (profile (fun t : ℝ => H 1 t) β)) z := by
  rw [firstOutgoing_value hn,target_value_radial hc hp β a hz,← Jc_ofReal,← hreal _ h0,← add_mul]
  have hid (x : ℂ) : -Complex.I*(β:ℂ)*x+(1+Complex.I*(β:ℂ))*(x.re:ℂ) =
      ((x.re+β*x.im:ℝ):ℂ) := by
    apply Complex.ext <;> simp [Complex.mul_re,Complex.mul_im]
    ring
  rw [hid]
  change _ = ((_:ℝ):ℂ)*z
  unfold profile
  push_cast
  ring

end OneWave.Reference
