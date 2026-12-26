import OneWaveCharts

/-!
# A single finite disk array for several separated central sources

The source emitted from site i is evaluated at the actual displacement
from its center. The amplitude sent to a distant disk is the sum over all
sites. The same array must generate the desired background and have
small operator norm on this entire product of incident coefficients.
-/

open Set Metric Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry Observation Derivative

open Angular Hankel Real

abbrev Inputs (q : ℕ) := Fin q → Coefficients

variable {q : ℕ} {h B : ℝ} {M : Single}

/-- Read every translated central source on the same remote unit disk. -/
def sumLaunch (hh : 0 < h) (hh' : h ≤ 1) (E : Emitter h) (s : Fin q → ℂ) (y : ℂ) :
    Inputs q →L[ℝ] Input :=
  ∑ i, (launch hh hh' E (y-s i)).comp (ContinuousLinearMap.proj i)

private theorem row_sum_bound {X Y : Type} [NormedAddCommGroup X] [NormedSpace ℝ X]
    [NormedAddCommGroup Y] [NormedSpace ℝ Y] (A : Fin q → X →L[ℝ] Y) {δ : ℝ}
    (pos : 0 < δ) (small : ∀ i, ‖A i‖ ≤ δ) :
    ‖(∑ i, (A i).comp (ContinuousLinearMap.proj i) : (Fin q → X) →L[ℝ] Y)‖ ≤ (q:ℝ)*δ := by
  apply ContinuousLinearMap.opNorm_le_bound _ (by positivity)
  intro x
  rw [ContinuousLinearMap.sum_apply]
  change ‖∑ i, A i (x i)‖ ≤ _
  calc
    ‖∑ i, A i (x i)‖ ≤ ∑ i, ‖A i (x i)‖ := norm_sum_le _ _
    _ ≤ ∑ _ : Fin q, δ * ‖x‖ := Finset.sum_le_sum fun i _ =>
      ((A i).le_opNorm (x i)).trans
        (mul_le_mul (small i) (norm_le_pi_norm x i) (norm_nonneg _) pos.le)
    _ = _ := by simp [mul_assoc]

theorem sumLaunch_decay (hh : 0 < h) (hh' : h ≤ 1) (E : Emitter h)
    (s : Fin q → ℂ) (inside : ∀ i, ‖s i‖ < B) :
    ∀ ε > 0, ∃ R : ℝ, ∀ y : ℂ, R < ‖y‖ → ‖sumLaunch hh hh' E s y‖ < ε := by
  intro ε hε
  let δ := ε/((q:ℝ)+1)
  have pos : 0 < δ := by dsimp [δ]; positivity
  obtain ⟨R,hR⟩ := launch_decay hh hh' E δ pos
  refine ⟨R+B,fun y hy => ?_⟩
  have small (i : Fin q) : ‖launch hh hh' E (y-s i)‖ ≤ δ := by
    have far : R < ‖y-s i‖ := by linarith only [hy,inside i,norm_sub_norm_le y (s i)]
    exact (hR _ far).le
  rw [sumLaunch]
  apply (row_sum_bound (fun i => launch hh hh' E (y-s i)) pos small).trans_lt
  have eq : ((q:ℝ)+1)*δ = ε := by dsimp [δ]; field_simp
  linarith only [eq,pos]

section
variable (m : Isolated M) (hB : 0 ≤ B) (hh : 0 < h) (hh' : h ≤ 1)
    (E : Emitter h) (θ : ℝ) (s : Fin q → ℂ) (inside : ∀ i, ‖s i‖ < B)

include m hB hh hh' E θ s inside in
def manyCharts : Charts (Inputs q) (Regular B) Input where
  central := probe m B 0
  centralWindow := window B 0 B hB (by simp)
  localAt y := probe m 1 y
  localWindow y := window 1 y (‖y‖+1) (by positivity) le_rfl
  local_points _ := Subset.rfl
  incident y := plane 1 y θ
  incident_norm y := plane_norm 1 y θ
  launch := sumLaunch hh hh' E s
  launch_decay := sumLaunch_decay hh hh' E s inside

include m hB hh hh' E θ s inside in
def manySystem : DiskSystem (Inputs q) (Regular B) Input :=
  (manyCharts m hB hh hh' E θ s inside).system M (central_reads m hB hh hh' E θ)
    (local_reads m hB hh hh' E θ) amplitude_expansion zero_outgoing continuous_H

set_option maxHeartbeats 600000 in
def manyFields : DiskFields (manySystem m hB hh hh' E θ s inside) θ where
  localValue := values 1
  centralValue := values B
  central_ext _ _ := ext
  outgoingInput C := ∑ i, fun x => control h (C i) (x-s i)
  plane_local := (fields m hB hh hh' E θ).plane_local
  launch_local C y hy z hz := by
    change 2*B+3 ≤ ‖y‖ at hy
    change values 1 (sumLaunch hh hh' E s y C) z = _
    rw [sumLaunch,ContinuousLinearMap.sum_apply,map_sum,Finset.sum_apply,Finset.sum_apply]
    apply Finset.sum_congr rfl
    intro i _
    have far : 3 ≤ ‖y-s i‖ := by linarith only [hB,hy,inside i,norm_sub_norm_le y (s i)]
    change Regular.value (launch hh hh' E (y-s i) (C i)) z = control h (C i) (y+z-s i)
    rw [launch_value hh hh' E far _ hz,show y-s i+z = y+z-s i by abel]
  scatter := M.scatter
  own_wall := m.wall
  transfer := (fields m hB hh hh' E θ).transfer
  central := (fields m hB hh hh' E θ).central

end

set_option maxHeartbeats 900000 in
/-- A single physical configuration realizes the prescribed average and
has a small linear return from all sites at once. Its scattered field is
the same one used on the walls of the remote disks. -/
theorem many_array (m : Isolated M) (θ : ℝ) (hB : 0 ≤ B) (hh : 0 < h)
    (hh' : h ≤ 1) (E : Emitter h) (s : Fin q → ℂ) (inside : ∀ i, ‖s i‖ < B)
    (density : ℝ → ℂ) (hc : Continuous density) {ε : ℝ} (pos : 0 < ε) :
    ∃ (S : Configuration B) (b : Regular B) (T : Inputs q →L[ℝ] Regular B)
      (u : Inputs q → ℂ → ℂ),
      ‖b - (⨍ t in Icc θ (θ+2*π), density t • plane B 0 t)‖ < ε ∧ ‖T‖ < ε ∧
      (∀ C, Emitted (disksOf S) (u C)) ∧
      (∀ C z, z ∈ closedBall (0:ℂ) B →
        Regular.value (b+T C) z = incidentPhase θ z + u C z) ∧
      (∀ C d, d ∈ S.val → ∀ z, dist z d.center = d.radius →
        incidentPhase θ z + ((∑ j, fun x => control h (C j) (x-s j)) z + u C z) = 0) := by
  have family := (manyCharts m hB hh hh' E θ s inside).responseFamily M
    (central_reads m hB hh hh' E θ) (local_reads m hB hh hh' E θ) κ_ne
    amplitude_expansion zero_outgoing continuous_H (center_value m hB hh hh' E θ)
    (manyFields m hB hh hh' E θ s inside) (fun _ hz => central_plane θ hz) rfl
    hc (target := ⨍ t in Icc θ (θ+2*π), density t • plane B 0 t) rfl
  obtain ⟨i,T,hT,hb,ht⟩ := Realization.simultaneous_approximation family pos
  refine ⟨i.configuration,i.background,T,i.correction,hb,ht,?_,?_,?_⟩
  · intro C
    have compact : IsCompact (disksOf i.configuration) :=
      i.configuration.val.isCompact_biUnion fun _ _ => isCompact_closedBall ..
    apply emitted_of_span compact _ (i.span C)
    rintro _ ⟨d,hd,v,rfl⟩
    have hd' := i.configuration.property.1 d hd
    exact (m.source d hd'.1 hd'.2.1 v).restrict (fun _ hz => mem_iUnion₂.mpr ⟨d,hd,hz⟩)
  · intro C z hz
    rw [hT]
    exact i.central C z hz
  · intro C d hd z hz
    rw [← add_assoc,i.wall C d hd z hz]
    exact add_neg_cancel _

end OneWave.Many
