import ReceiverCharts
import ReceiverPhase
import ReceiverVertical

/-! # Three real point readings for an arbitrary two-parameter family

A receiver setting s specifies an observation angle s and a phase
φ + s/4. The change in phase after one turn ensures that a nonzero
complex periodic trace cannot give identically zero real readings.
-/

open Set MeasureTheory Filter
open scoped ContDiff
noncomputable section
namespace Schiffer.Receiver

def read (φ : ℝ) (y : Triple) (h : ℝ → ℂ) : Triple :=
  (sample φ h y.1,sample φ h y.2.1,sample φ h y.2.2)

/-- Joint smoothness and analyticity along a receiver circle. -/
structure Regular (H : State × ℝ → ℂ) : Prop where
  smooth : ContDiff ℝ ∞ H
  analytic : ∀ x, AnalyticOnNhd ℝ (fun s => H (x,s)) univ
  periodic : ∀ x, Function.Periodic (fun s => H (x,s)) (2 * Real.pi)

/-- For any state with a nontrivial analytic trace, each zero of the
phased reading lies on one of a countable collection of regular graphs. -/
theorem Regular.charts {H : State × ℝ → ℂ} (h : Regular H) (φ : ℝ) :
    ∃ C : Set (State → ℝ), C.Countable ∧ ∀ x : State, (∃ t, H (x,t) ≠ 0) →
      ∀ s, sample φ (fun t => H (x,t)) s = 0 →
        ∃ g ∈ C, s = g x ∧ DifferentiableAt ℝ g x := by
  let F (z : State × ℝ) := sample φ (fun t => H (z.1,t)) z.2
  have hs : ContDiff ℝ ∞ F := sample_smooth φ h.smooth
  choose C count good using fun n => regular_charts
    ((vertical_smooth hs n).of_le (by simp : (1 : WithTop ℕ∞) ≤ ∞))
  refine ⟨⋃ n, C n,countable_iUnion count,?_⟩
  intro x nz s zero
  obtain ⟨n,hn,reg⟩ := vertical_regular (H:=F) (x:=x) (t:=s)
    (sample_analytic φ _ (h.analytic x)) (sample_nonzero φ _ (h.periodic x) nz) zero
  obtain ⟨g,hg,eq,diff⟩ := good n x s hn reg
  exact ⟨g,mem_iUnion.mpr ⟨n,hg⟩,eq,diff⟩

/-- A single triple works simultaneously for every state, including
families in which the zero patterns form a complicated subset. -/
theorem Regular.detect {H : State × ℝ → ℂ} (h : Regular H) (φ : ℝ) :
    ∀ᵐ y : Triple, ∀ x : State, read φ y (fun t => H (x,t)) = 0 → ∀ t, H (x,t) = 0 := by
  obtain ⟨C,count,charts⟩ := h.charts φ
  rw [ae_iff]
  apply measure_mono_null _ (triple_null count)
  intro y bad
  change ¬ ∀ x : State, read φ y (fun t => H (x,t)) = 0 → ∀ t, H (x,t) = 0 at bad
  push Not at bad
  obtain ⟨x,zero,nz⟩ := bad
  have eq := charts x nz
  exact ⟨x,eq _ (congrArg Prod.fst zero),eq _ (congrArg (fun a : Triple => a.2.1) zero),
    eq _ (congrArg (fun a : Triple => a.2.2) zero)⟩

end Schiffer.Receiver
