import OneWaveSources
import WaveExteriorRadiation
import WaveTurnGap

/-!
# Angular responses on a shared exposed wall

The tangent incident wave is at fixed frequency and fixed material.
Its far field is described by the same outgoing expansion as a plane.
-/

open Set Metric InnerProductSpace
open scoped RealInnerProductSpace
noncomputable section
namespace Schiffer.Wave

/-- A physical angular response at fixed material. The analytic dependence
of a given family of experiments on the input angle is a separate question. -/
def TurnTrace (p : Wave ℂ) (J : Set ℂ) (A : ℂ → ℂ) : Prop :=
  ∃ f, p.TurnField J f ∧ Radiates p.k J (f - p.turnPlane) A

variable {p r : Wave ℂ} {D J K : Set ℂ} {A B u v w f g : ℂ → ℂ}

theorem turn_hits_wall (p : Wave ℂ) (compact : IsCompact D) (mat : (interior D).Nonempty) :
    ∃ x ∈ frontier D, p.turnPlane x ≠ 0 := by
  by_contra! all
  let z := Complex.I * p.d
  have unit : ‖z‖ = 1 := by simp [z,p.unit]
  have nz : z ≠ 0 := norm_ne_zero_iff.mp (unit ▸ one_ne_zero)
  let r : Wave ℂ := ⟨p.k,p.positive,z,unit,p.F⟩
  let s : Wave ℂ := ⟨p.k,p.positive,-z,by rw [norm_neg,unit],p.F⟩
  have dir : s.d ≠ r.d := by
    change -z ≠ z
    intro eq
    have hit : (2 : ℂ) * z = 0 := by linear_combination -eq
    exact (mul_ne_zero two_ne_zero nz) hit
  apply (one_ne_zero : (1:ℂ) ≠ 0)
  refine (two_planes_wall_zero (p:=r) (r:=s) compact mat rfl dir 1 (-1) ?_).1
  intro x hx
  have plane : p.plane x ≠ 0 := Complex.exp_ne_zero _
  have h : ⟪x,z⟫_ℝ = 0 := by
    have h := all x hx
    simp [turnPlane,plane,p.positive.ne'] at h
    simp [z]
    exact_mod_cast h
  simp [Wave.plane,r,s,inner_neg_right,h]

/-- Equality of weighted angular observations extends to the shared wall. -/
theorem ClassicalField.turn_cross (hu : p.ClassicalField (closure D) u)
    (hd : OpenObstacle D) (empty : boundedChambers (closure D) u = ∅)
    (hj : IsCompact J) (hk : IsCompact K) (hv : p.Solves J v) (hw : p.Solves K w)
    (rf : Radiates r.k J (f - r.turnPlane) A)
    (rg : Radiates r.k K (g - r.turnPlane) B) (a b : ℂ)
    (equal : ∀ x ∈ sphere (0:ℂ) 1, a * A x = b * B x) :
    EqOn (fun x => a * (f x - r.turnPlane x)) (fun x => b * (g x - r.turnPlane x))
      (closure (closure D)ᶜ) := by
  exact hu.common_germ hd empty hj hk hv hw
    (continuous_const.mul rf.continuous) (continuous_const.mul rg.continuous)
    (fun x hx => analyticAt_const.mul (rf.analytic x hx))
    (fun x hx => analyticAt_const.mul (rg.analytic x hx))
    (rf.compare rg r.positive hj hk a b equal)

variable {q : ℕ} {U : Set (Fin q) ↪o Set ℂ}

theorem ClassifiesCompact.turn_scale (classify : p.ClassifiesCompact U u)
    (obs : OpenObstacle (U univ)) (top : p.ClassicalField (closure (U univ)) u)
    (empty : boundedChambers (closure (U univ)) u = ∅) (wall : OneWave.Many.SharedWall U)
    (j : J ∈ p.compactList) (k : K ∈ p.compactList)
    (tJ : r.TurnTrace J A) (tK : r.TurnTrace K B)
    (a b : ℂ) (equal : ∀ x ∈ sphere (0:ℂ) 1, a * A x = b * B x) : a = b := by
  obtain ⟨M,hM,mat,fixed,exposed⟩ := wall
  obtain ⟨x,hx,nz⟩ := r.turn_hits_wall hM mat
  obtain ⟨hj,cj,v,hv⟩ := j
  obtain ⟨hk,ck,w,hw⟩ := k
  obtain ⟨f,hf,radf⟩ := tJ
  obtain ⟨g,hg,radg⟩ := tK
  have base {S : Set ℂ} {z : ℂ → ℂ} (hS : IsCompact S) (c : IsPreconnected Sᶜ)
      (sol : p.Solves S z) : x ∈ S := by
    obtain ⟨t,eq,_⟩ := classify S z hS c sol
    exact closure_minimal ((U.monotone (empty_subset t)).trans
      (eq ▸ interior_subset)) hS.isClosed (fixed hx)
  have sv := (hv.extend (by simp) hj).1
  have sw := (hw.extend (by simp) hk).1
  have ext := top.turn_cross obs empty hj hk sv sw radf radg a b equal
  apply mul_right_cancel₀ (neg_ne_zero.mpr nz)
  simpa only [hf.zero x (base hj cj sv),hg.zero x (base hk ck sw),zero_sub] using ext (exposed hx)

end Schiffer.Wave
