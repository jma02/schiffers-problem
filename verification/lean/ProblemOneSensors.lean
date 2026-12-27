import OneWaveSensorData
import ReceiverTorus

/-! # Three fixed real readings with unknown second incidence

Only the first measurement is a full pattern. For the second experiment
the incident wave has known unit amplitude and the original frequency.
The theorem assumes forward angular data on the individual solids. It
proves the uniform lower bound without assuming any inverse estimates.
-/

open Set MeasureTheory Schiffer.Receiver
open scoped Classical
noncomputable section
namespace Schiffer

/-- Each list is chosen before the second angle or the allowed receiver
arcs are specified. The same triple of real, phase-sensitive readings
distinguishes all labels and angles except for the unavoidable common
value at the original incidence. -/
theorem problem_one_sensors (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1)
    (q : ℕ) (hq : 0 < q) :
    ∃ (F : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧ p.openList = range U ∧ p.openList.ncard = 2^q ∧
      p.regularCompactList = closure '' range U ∧ p.IdentifiesSecond ∧
      ∀ P Q : Set (Fin q) → ℝ → ℝ → ℂ,
        (∀ i, p.AngularData (closure (U i)) (P i) (Q i)) →
        Circles P Q ∧ ∀ φ : ℝ,
          (∀ᵐ y : Triple, Stable (fun i t => read φ y (P i t))) ∧
          ∀ A : Set Triple, IsOpen A → A.Nonempty →
            ∃ y ∈ A, Stable (fun i t => read φ y (P i t)) := by
  obtain ⟨F,u,U,fields,nz,_,list,count,empty,gaps,wall,compact,_⟩ :=
    problem_one_exact_of_angle k hk d hd q (fun θ => OneWave.Many.exact_all_scales q hq θ k hk)
  let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
  have h : p.ClassifiesCompact U u := compact
  have obs (t) := (fields t).1
  have sol (t) := (fields t).2.1
  have id := (h.source (obs univ) (sol univ) empty wall).identifies
    (fun _ fr dir => h.joint obs (sol univ) empty gaps fr dir)
  refine ⟨F,U,nz,list,count,(h.lists obs sol).1,id,?_⟩
  intro P Q data
  have cs := h.circles obs sol empty gaps wall data
  exact ⟨cs,fun φ => ⟨cs.stable φ,fun _ op ne => cs.stable_in_open φ op ne⟩⟩

/-- Two smooth real readings fail even the part of the same stability
estimate that compares distinct obstacles. This applies to any smooth
closed response curves that agree at the original direction. -/
theorem two_readings_insufficient {ι : Type*} [Nontrivial ι] (Y : ι → ℝ → ℝ × ℝ)
    (smooth : ∀ i, ContDiff ℝ 1 (Y i))
    (closed : ∀ i, Y i Real.pi = Y i (-Real.pi)) (base : ∀ i j, Y i 0 = Y j 0) :
    ¬ ∃ c : ℝ, 0 < c ∧ ∀ i j, i ≠ j →
      ∀ t ∈ Icc (-Real.pi) Real.pi, ∀ s ∈ Icc (-Real.pi) Real.pi,
        c * (|t| + |s|) ≤ ‖Y i t - Y j s‖ := by
  obtain ⟨i,j,ne⟩ := exists_pair_ne ι
  rintro ⟨c,hc,bound⟩
  exact closed_curves_no_cross_bound (smooth i) (smooth j) (closed i) (closed j)
    (base i j) ⟨c,hc,bound i j ne⟩

end Schiffer
