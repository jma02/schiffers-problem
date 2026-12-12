import OneWaveLaunch
import OneWavePhysical

/-!
# The same field supplies the physical traces and both probe estimates

We now specialize to the actual sup-norm spaces on the central disk
and each translated unit disk. The only inputs at this point concern
one isolated disk and the central outgoing series.
-/

open Set Metric Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave.Observation
open DiskGeometry

open Angular Derivative Hankel Real
variable {M : Single} {L h : ℝ} (a : Isolated M)
    (hL : 0 ≤ L) (hh : 0 < h) (hh' : h ≤ 1) (E : Emitter h) (θ : ℝ)

include a hL hh hh' E θ in
def charts : Charts Coefficients (Regular L) Input where
  central := probe a L 0
  centralWindow := window L 0 L hL (by simp)
  localAt y := probe a 1 y
  localWindow y := window 1 y (‖y‖+1) (by positivity) le_rfl
  local_points _ := Subset.rfl
  incident y := plane 1 y θ
  incident_norm y := plane_norm 1 y θ
  launch := launch hh hh' E
  launch_decay := launch_decay hh hh' E

theorem central_reads :
    Reads (charts a hL hh hh' E θ).central (charts a hL hh hh' E θ).centralWindow M :=
  reads a (y:=0) L hL (by simp)

theorem local_reads (y : ℂ) :
    Reads ((charts a hL hh hh' E θ).localAt y) ((charts a hL hh hh' E θ).localWindow y) M :=
  reads a (R:=1) (y:=y) (‖y‖+1) (by positivity) le_rfl

theorem center_value (y : ℂ) :
    M.zeroValue ((charts a hL hh hh' E θ).incident y) = incidentPhase θ y := by
  rw [a.center]
  change Regular.value (plane 1 y θ) 0 = _
  rw [plane_value θ (mem_closedBall_self zero_le_one),add_zero]

theorem continuous_H : ContinuousOn (realH 0) (Ici 2) :=
  (outgoing.real_continuous 0).mono (fun _ hr => (show (0:ℝ)<2 by norm_num).trans_le hr)

include a hL hh hh' E θ in
def system : DiskSystem Coefficients (Regular L) Input :=
  (charts a hL hh hh' E θ).system M (central_reads a hL hh hh' E θ)
    (local_reads a hL hh hh' E θ) amplitude_expansion zero_outgoing continuous_H

theorem central_plane {z : ℂ} (hz : z ∈ closedBall (0:ℂ) L) :
    Regular.value (plane L 0 θ) z = incidentPhase θ z := by rw [plane_value _ hz,zero_add]

def fields : DiskFields (system a hL hh hh' E θ) θ where
  localValue := values 1
  centralValue := values L
  central_ext _ _ := ext
  outgoingInput := control h
  plane_local y q hq := plane_value θ (by rwa [mem_closedBall,dist_zero_right])
  launch_local v y hy q hq := launch_value hh hh' E
    (show 3 ≤ ‖y‖ by change 2*L+3 ≤ ‖y‖ at hy; linarith only [hL,hy]) v hq
  scatter := M.scatter
  own_wall := a.wall
  transfer d ht ht' y hy v q hq := by
    have hf : Far 1 y d.center := by
      intro x hx
      rw [mem_closedBall] at hx
      rw [dist_comm]
      linarith only [hy,hx,dist_triangle d.center x y]
    exact emit_value a (d:=d) ⟨ht,ht',hf⟩ v (by rwa [mem_closedBall,dist_zero_right])
  central d ht ht' hy v x hx := by
    change 2*L+3 ≤ ‖d.center‖ at hy
    have hf : Far L 0 d.center := by
      intro z hz
      rw [mem_closedBall,dist_zero_right] at hz
      rw [dist_eq_norm_sub,norm_sub_rev]
      linarith only [hy,hz,norm_sub_norm_le d.center z,hL]
    simpa only [zero_add] using emit_value a (d:=d) ⟨ht,ht',hf⟩ v hx

theorem sources : Sources (fields a hL hh hh' E θ) h :=
  ⟨E,a.source⟩

def total (h L : ℝ) (v : Coefficients × Regular L) (z : ℂ) :=
  Regular.value v.2 z + control h v.1 z

theorem total_eq (v : Coefficients × Regular L) (z : ℂ) :
    total h L v z = outgoingValue H h v.1 z + Regular.value v.2 z := add_comm ..

theorem total_linear (hh : 0 < h) (L : ℝ) :
    LinearAt {z | h ≤ ‖z‖} (total h L) := by
  intro z hz
  obtain ⟨B,hB⟩ := control_linear hh z hz
  let A := (Regular.eval L z).restrictScalars ℝ
  refine ⟨A.comp (ContinuousLinearMap.snd ℝ Coefficients (Regular L)) +
    B.comp (ContinuousLinearMap.fst ℝ Coefficients (Regular L)),fun v => ?_⟩
  change A v.2 + B v.1 = _
  rw [hB]
  rfl

end OneWave.Observation
