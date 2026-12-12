import OneWaveObservation
import OneWaveDiskMode
import OneWaveHankelSeed

/-!
# A physical probe on a translated disk

The two singular readouts are required only when the source is separated
from the whole closed disk. Their values on overlapping windows play no
role in the equations.
-/

open Set Metric Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave.Observation
open DiskGeometry

abbrev Input := Regular 1
abbrev Single := Monopole Input Hankel.amplitude (Hankel.realH 0)

structure Isolated (M : Single) : Prop where
  center : ∀ v, M.zeroValue v = Regular.value v 0
  source : ∀ d : Disk, 0 < d.radius → d.radius < 1 →
    ∀ v, Emitted (closedBall d.center d.radius) (M.scatter d v)
  wall : ∀ d : Disk, 0 < d.radius → d.radius < 1 → ∀ v x, dist x d.center = d.radius →
    M.scatter d v x = -Regular.value v (x-d.center)
  linear : ∀ d : Disk, 0 < d.radius → d.radius < 1 →
    LinearAt {x | 2 ≤ dist x d.center} (M.scatter d)

variable {M : Single} {R : ℝ} {y : ℂ}

theorem near_of_emitted {S T : Set ℂ} {u : ℂ → ℂ} (hc : IsClosed T)
    (hs : S ⊆ Tᶜ) (hu : Emitted T u) : HelmholtzNear S u :=
  ⟨Tᶜ,hc.isOpen_compl,hs,hu.analytic,hu.pde⟩

def Far (R : ℝ) (y p : ℂ) := ∀ x ∈ closedBall y R, 2 ≤ dist x p

theorem hankel_near {p : ℂ} (h : Far R y p) :
    HelmholtzNear (closedBall y R) (fun x => Hankel.realH 0 (dist x p)) := by
  have hi : HelmholtzNear ({(0:ℂ)}ᶜ) (signedCylindrical Hankel.H 0) :=
    ⟨_,isClosed_singleton.isOpen_compl,Subset.rfl,fun _ hz => Hankel.outgoing.signed_analytic 0 hz,
      fun _ hz => Hankel.outgoing.signed_pde 0 hz⟩
  have he : (fun x => Hankel.realH 0 (dist x p)) =
      (fun x => signedCylindrical Hankel.H 0 (-p+x)) := by
    funext x
    change _ = cylindrical Hankel.H 0 (-p+x)
    simp [Hankel.realH,cylindrical,dist_eq_norm,sub_eq_neg_add]
  rw [he]
  apply (hi.translate (-p)).mono
  intro x hx
  change -p+x ≠ 0
  rw [← sub_eq_neg_add]
  exact sub_ne_zero.mpr (dist_pos.mp (lt_of_lt_of_le (by norm_num) (h x hx)))

def point (R : ℝ) (y p : ℂ) : Regular R :=
  if h : Far R y p then sample _ (hankel_near h) else 0

theorem point_value {p : ℂ} (h : Far R y p) {x : ℂ} (hx : x ∈ closedBall y R) :
    Regular.value (point R y p) (x-y) = Hankel.realH 0 (dist x p) := by
  rw [point,dif_pos h,sample_value _ (relative_mem hx),add_sub_cancel]

def allowed (R : ℝ) (y : ℂ) (d : Disk) :=
  0 < d.radius ∧ d.radius < 1 ∧ Far R y d.center

theorem Isolated.emission (a : Isolated M) {d : Disk} (hd : allowed R y d) :
    ∃ T : Input →L[ℝ] Regular R, ∀ v q, q ∈ closedBall (0:ℂ) R →
      Regular.value (T v) q = M.scatter d v (y+q) := by
  obtain ⟨ht,ht',hf⟩ := hd
  apply operator_exists
  · intro v
    apply near_of_emitted isClosed_closedBall _ (a.source d ht ht' v)
    intro x hx
    exact not_le.mpr (ht'.trans_le (one_le_two.trans (hf x hx)))
  · exact fun z hz => a.linear d ht ht' z (hf z hz)

def emit (a : Isolated M) (R : ℝ) (y : ℂ) (d : Disk) : Input →L[ℝ] Regular R :=
  if hd : allowed R y d then (a.emission hd).choose else 0

theorem emit_value (a : Isolated M) {d : Disk} (hd : allowed R y d) (v : Input)
    {q : ℂ} (hq : q ∈ closedBall (0:ℂ) R) :
    Regular.value (emit a R y d v) q = M.scatter d v (y+q) := by
  rw [emit,dif_pos hd]
  exact (a.emission hd).choose_spec v q hq

def probe (a : Isolated M) (R : ℝ) (y : ℂ) : Probe Input (Regular R) where
  kernel := plane R y
  continuous_kernel := plane_continuous R y
  hankel := point R y
  emit := emit a R y

theorem reads (a : Isolated M) (B : ℝ) (hb : 0 ≤ B) (h : ‖y‖+R ≤ B) :
    Reads (probe a R y) (window R y B hb h) M where
  incident θ x hx := by
    change Regular.value (plane R y θ) (x-y) = _
    rw [plane_value θ (relative_mem (y:=y) (R:=R) hx),add_sub_cancel]
  hankel p hp x hx := point_value (y:=y) (R:=R) hp hx
  scatter d ht ht' hf v x hx := by
    change Regular.value (emit a R y d v) (x-y) = _
    rw [emit_value a (d:=d) ⟨ht,ht',hf⟩ v (relative_mem (y:=y) (R:=R) hx),add_sub_cancel]

end OneWave.Observation
