import ReceiverThree

/-! # Universal preservation of coincidences on a countable list of circles

We treat angular response curves as data here. Smoothness in the two
parameters, periodicity and analyticity in the receiver angle are explicit
hypotheses. No assumption on how often two patterns agree is needed.
-/

open Set MeasureTheory
open scoped ContDiff
noncomputable section
namespace Schiffer.Receiver

/-- Incident angle first, receiver angle second. -/
structure Angular (P : ℝ → ℝ → ℂ) : Prop where
  smooth : ContDiff ℝ ∞ (Function.uncurry P)
  analytic : ∀ t, AnalyticOnNhd ℝ (P t) univ
  periodic : ∀ t, Function.Periodic (P t) (2 * Real.pi)

theorem Angular.pair {P Q : ℝ → ℝ → ℂ} (p : Angular P) (q : Angular Q) :
    Regular (fun z : State × ℝ => P z.1.1 z.2 - Q z.1.2 z.2) := by
  refine ⟨?_,fun x => (p.analytic x.1).sub (q.analytic x.2),?_⟩
  · exact (p.smooth.comp ((contDiff_fst.comp contDiff_fst).prodMk contDiff_snd)).sub
      (q.smooth.comp ((contDiff_snd.comp contDiff_fst).prodMk contDiff_snd))
  · exact fun x t => by simp only [p.periodic _ t,q.periodic _ t]

theorem read_sub (φ : ℝ) (y : Triple) (P Q : ℝ → ℂ) :
    read φ y (P - Q) = read φ y P - read φ y Q := by
  simp only [read,sample,Pi.sub_apply,mul_sub,Complex.sub_re]
  rfl

theorem read_smul (φ : ℝ) (y : Triple) (a : ℝ) (P : ℝ → ℂ) :
    read φ y (a • P) = a • read φ y P := by
  simp only [read,sample,Pi.smul_apply,mul_smul_comm,Complex.smul_re]
  rfl

theorem preserves_pair {P Q : ℝ → ℝ → ℂ} (p : Angular P) (q : Angular Q) (φ : ℝ) :
    ∀ᵐ y : Triple, ∀ a b, read φ y (P a) = read φ y (Q b) ↔ P a = Q b := by
  filter_upwards [(p.pair q).detect φ] with y hy
  refine fun a b => ⟨fun eq => ?_,fun h => congrArg _ h⟩
  have sub : read φ y (P a - Q b) = 0 := by rw [read_sub,eq,sub_self]
  exact funext fun t => sub_eq_zero.mp (hy (a,b) sub t)

/-- One triple works for all pairs of members and all pairs of incident
angles at once. The two incident angles need not be known or equal. -/
theorem preserves_all {ι : Type*} [Countable ι] {P : ι → ℝ → ℝ → ℂ}
    (p : ∀ i, Angular (P i)) (φ : ℝ) :
    ∀ᵐ y : Triple, ∀ i j a b, read φ y (P i a) = read φ y (P j b) ↔ P i a = P j b :=
  ae_all_iff.mpr fun i => ae_all_iff.mpr fun j => preserves_pair (p i) (p j) φ

/-- Each of the three receivers may be restricted to a prescribed
nonempty open arc. -/
theorem preserves_in_open {ι : Type*} [Countable ι] {P : ι → ℝ → ℝ → ℂ}
    (p : ∀ i, Angular (P i)) (φ : ℝ) {A : Set Triple} (op : IsOpen A) (ne : A.Nonempty) :
    ∃ y ∈ A, ∀ i j a b, read φ y (P i a) = read φ y (P j b) ↔ P i a = P j b := by
  letI : (volume : Measure (ℝ × ℝ)).IsAddHaarMeasure := Measure.prod.instIsAddHaarMeasure _ _
  letI : (volume : Measure Triple).IsAddHaarMeasure := Measure.prod.instIsAddHaarMeasure _ _
  exact Measure.exists_mem_of_measure_ne_zero_of_ae (op.measure_pos volume ne).ne'
    (ae_restrict_of_ae (preserves_all p φ))

end Schiffer.Receiver
