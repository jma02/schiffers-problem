import WaveMeasurement
import OneWaveOpen

/-!
# How much can one prescribed plane wave determine?

The forward map here is on the solids for which the stated experiment
has a classical solution with the full uniform expansion. It is finite to
one in all dimensions at least two, yet fails to be injective for every
prescribed incidence in the plane. For every first pattern, an arbitrarily
small nonzero turn can distinguish all members of that list that admit a
solution at the second incidence. The second incidence can depend on the
first pattern, and is chosen before observing the second pattern.
-/

open Set Metric OneWave.DiskGeometry
noncomputable section

namespace Schiffer.Incidence

/-- The ambiguity is genuine even for nested solids with analytic walls
and a nonzero observation. The output function is defined on the circle. -/
theorem nested_pair (a : Incidence ℂ) :
    ∃ D J : a.domain, D.val ⊂ J.val ∧
      (∀ x ∈ frontier D.val, AnalyticWall D.val x) ∧
      (∀ x ∈ frontier J.val, AnalyticWall J.val x) ∧
      a.farField D = a.farField J ∧ a.farField D ≠ 0 := by
  obtain ⟨F,D,J,u,v,hsub,hD,hJ,wd,wj,hu,hv,_,eu,ev,_⟩ :=
    OneWave.counterexample a.k a.positive a.d a.unit
  let p := a.record F
  have hd : D ∈ p.measured := ⟨hD.1,hD.2.1,u,hu,eu⟩
  have hj : J ∈ p.measured := ⟨hJ.1,hJ.2.1,v,hv,ev⟩
  let X : a.domain := ⟨D,F,hd⟩
  let Y : a.domain := ⟨J,F,hj⟩
  have he := a.farField_eq X hd
  refine ⟨X,Y,hsub,wd,wj,he.trans (a.farField_eq Y hj).symm,?_⟩
  intro hz
  have hzero : ∀ z, ‖z‖=1 → p.F z=0 := fun z h =>
    congrFun (he.symm.trans hz) ⟨z,mem_sphere_zero_iff_norm.mpr h⟩
  have empty := p.candidates_empty_of_zero (by rw [Complex.finrank_real_complex]) hzero
  exact (show p.candidates.Nonempty from ⟨D,hD⟩).ne_empty empty

/-- One fixed plane wave cannot identify all planar sound-soft obstacles. -/
theorem not_injective (a : Incidence ℂ) : ¬ Function.Injective a.farField := by
  obtain ⟨D,J,hs,_,_,he,_⟩ := a.nested_pair
  exact fun hinj => hs.ne (congrArg Subtype.val (hinj he))

/-- The quantifier order for the two experiments. There is no assertion
that two directions fixed in advance work for all obstacles. -/
theorem planar (a : Incidence ℂ) :
    ¬ Function.Injective a.farField ∧
    (∀ f : sphere (0:ℂ) 1 → ℂ, {D : a.domain | a.farField D = f}.Finite) ∧
    (∀ F : ℂ → ℂ, ∃ S ⊆ sphere (0:ℂ) 1, S.Finite ∧
      ∀ b : Incidence ℂ, b.k = a.k → b.d ∉ S →
        InjOn b.farField (survivors (a.record F) b)) ∧
    (∀ F : ℂ → ℂ, ∀ δ > 0, ∃ b : Incidence ℂ,
      b.k = a.k ∧ 0 < dist b.d a.d ∧ dist b.d a.d < δ ∧
      InjOn b.farField (survivors (a.record F) b)) := by
  have hn : 2 ≤ Module.finrank ℝ ℂ := by rw [Complex.finrank_real_complex]
  exact ⟨a.not_injective,a.finite_to_one hn,fun F => all_but_finitely_many (a.record F) hn,
    fun F _ hδ => adaptive (a.record F) hn hδ⟩

end Schiffer.Incidence
