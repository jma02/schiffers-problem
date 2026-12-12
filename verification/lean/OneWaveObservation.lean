import OneWaveRegular
import OneWaveEmitted
import OneWaveDiskKernel
import Mathlib.Analysis.Normed.Operator.BanachSteinhaus

/-!
# Concrete observation windows in the regular-wave spaces

A wave on a neighborhood of the disk with center y is read at y+q.
For an input-dependent wave, continuity of each individual readout
suffices to construct the operator into the sup-norm space.
-/

open Set Metric Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave.Observation
open DiskGeometry

variable {R : ℝ} {y : ℂ}

theorem translated_mem {q : ℂ} (hq : q ∈ closedBall (0:ℂ) R) :
    y+q ∈ closedBall y R := by
  rw [mem_closedBall,add_comm,dist_add_self_left]
  simpa only [mem_closedBall,dist_zero_right] using hq

theorem relative_mem {x : ℂ} (hx : x ∈ closedBall y R) : x-y ∈ closedBall (0:ℂ) R := by
  simpa only [mem_closedBall,dist_zero_right,dist_eq_norm_sub,sub_zero] using hx

def sample (f : ℂ → ℂ) (hf : HelmholtzNear (closedBall y R) f) : Regular R :=
  Regular.ofField (fun q => f (y+q)) ((hf.translate y).mono (S:=closedBall 0 R)
    (fun q h => translated_mem (y:=y) (q:=q) h))

theorem sample_value {f : ℂ → ℂ} (hf : HelmholtzNear (closedBall y R) f)
    {q : ℂ} (hq : q ∈ closedBall (0:ℂ) R) :
    Regular.value (sample f hf) q = f (y+q) := Regular.ofField_value _ hq

theorem ext {f g : Regular R} (h : ∀ z ∈ closedBall (0:ℂ) R, Regular.value f z = Regular.value g z) :
    f = g := by
  apply Subtype.ext
  apply ContinuousMap.ext
  intro z
  simpa only [Regular.value_on _ z.property] using h z z.property

def values (R : ℝ) : Regular R →ₗ[ℝ] (ℂ → ℂ) :=
  LinearMap.pi fun z => ((Regular.eval R z).restrictScalars ℝ).toLinearMap

theorem sup_bound {f : Regular R} {C : ℝ} (hc : 0 ≤ C)
    (h : ∀ q ∈ closedBall (0:ℂ) R, ‖Regular.value f q‖ ≤ C) : ‖f‖ ≤ C :=
  (f.val.norm_le hc).mpr (fun q => by simpa only [Regular.value_on _ q.property] using h q q.property)

def window (R : ℝ) (y : ℂ) (B : ℝ) (hb : 0 ≤ B) (h : ‖y‖+R ≤ B) : Window (Regular R) where
  points := closedBall y R
  radius := B
  radius_nonneg := hb
  bounded x hx := by
    have hd := mem_closedBall.mp hx
    rw [dist_eq_norm_sub] at hd
    linarith only [norm_sub_norm_le x y,hd,h]
  eval x := Regular.eval R (x-y)
  sup_norm f C hc he := by
    apply sup_bound hc
    intro q hq
    have hv := he (y+q) (translated_mem hq)
    rw [add_sub_cancel_left] at hv
    exact hv

theorem incident_near (θ : ℝ) (S : Set ℂ) : HelmholtzNear S (incidentPhase θ) := by
  rw [← experiment_plane θ 0]
  exact ⟨univ,isOpen_univ,subset_univ _,fun z _ => (experiment θ 0).plane_analytic z,
    fun z _ => by simpa only [show (experiment θ 0).k = 1 from rfl,one_pow,neg_smul,one_smul] using
      (experiment θ 0).plane_pde z⟩

def plane (R : ℝ) (y : ℂ) (θ : ℝ) : Regular R :=
  sample _ (incident_near θ (closedBall y R))

theorem plane_value (θ : ℝ) {q : ℂ} (hq : q ∈ closedBall (0:ℂ) R) :
    Regular.value (plane R y θ) q = incidentPhase θ (y+q) := sample_value (incident_near θ (closedBall y R)) hq

theorem plane_continuous (R : ℝ) (y : ℂ) : Continuous (plane R y) := by
  let g : C(ℝ × DiskDomain R,ℂ) :=
    ⟨fun p => incidentPhase p.1 (y+p.2),by unfold incidentPhase; fun_prop⟩
  apply IsInducing.subtypeVal.continuous_iff.mpr
  exact g.curry.continuous

theorem plane_norm (R : ℝ) (y : ℂ) (θ : ℝ) : ‖plane R y θ‖ ≤ 1 := by
  apply sup_bound zero_le_one
  intro q hq
  rw [plane_value θ hq,incidentPhase,Complex.norm_exp_ofReal_mul_I]

section Operators
variable {V : Type} [NormedAddCommGroup V] [NormedSpace ℝ V] [CompleteSpace V]

/-- A continuous linear dependence on the input at each point of S. -/
def LinearAt (S : Set ℂ) (u : V → ℂ → ℂ) : Prop :=
  ∀ z ∈ S, ∃ A : V →L[ℝ] ℂ, ∀ v, A v = u v z

theorem operator_exists (u : V → ℂ → ℂ)
    (h : ∀ v, HelmholtzNear (closedBall y R) (u v))
    (he : LinearAt (closedBall y R) u) :
    ∃ T : V →L[ℝ] Regular R, ∀ v q, q ∈ closedBall (0:ℂ) R →
      Regular.value (T v) q = u v (y+q) := by
  choose A hA using fun q : DiskDomain R => he (y+q) (translated_mem q.property)
  let T := fun v => sample (u v) (h v)
  have ha (v : V) (q : DiskDomain R) : (T v).val q = A q v := (hA q v).symm
  let L : V →ₗ[ℝ] Regular R := {
    toFun := T
    map_add' := fun u v => by
      apply Subtype.ext
      apply ContinuousMap.ext
      intro q
      change (T (u+v)).val q = (T u).val q + (T v).val q
      rw [ha,ha,ha,map_add]
    map_smul' := fun a v => by
      apply Subtype.ext
      apply ContinuousMap.ext
      intro q
      change (T (a • v)).val q = a • (T v).val q
      rw [ha,ha,map_smul] }
  have bdd : ∀ v, ∃ C, ∀ q, ‖A q v‖ ≤ C :=
    fun v => ⟨‖T v‖,fun q => by rw [←ha]; exact (T v).val.norm_coe_le_norm q⟩
  obtain ⟨C,hC⟩ := banach_steinhaus bdd
  have hl (v : V) : ‖L v‖ ≤ max 0 C * ‖v‖ := by
    apply ((T v).val.norm_le (by positivity : 0 ≤ max 0 C * ‖v‖)).mpr
    intro q
    rw [ha]
    exact ((A q).le_opNorm v).trans (mul_le_mul_of_nonneg_right
      ((hC q).trans (le_max_right ..)) (norm_nonneg _))
  exact ⟨L.mkContinuous (max 0 C) hl,fun v _ hq => sample_value (h v) hq⟩

end Operators
end OneWave.Observation
