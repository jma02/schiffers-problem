import OneWaveCompactExterior
import Mathlib.LinearAlgebra.Complex.FiniteDimensional

/-! # Agreement of a second measurement on the reference exterior -/

open Set Filter Topology

namespace Schiffer.Wave

/-- A first measurement with no bounded nonzero chamber supplies a dense region on
which any two analytic exterior germs can be compared from infinity. -/
theorem ClassicalField.common_germ {p : Wave ℂ} {D J K : Set ℂ}
    {u v w f g : ℂ → ℂ} (hu : p.ClassicalField (closure D) u) (hd : OpenObstacle D)
    (empty : boundedChambers (closure D) u = ∅) (hj : IsCompact J) (hk : IsCompact K)
    (hv : p.Solves J v) (hw : p.Solves K w)
    (cf : Continuous f) (cg : Continuous g) (af : AnalyticOnNhd ℝ f Jᶜ)
    (ag : AnalyticOnNhd ℝ g Kᶜ) (near : f =ᶠ[cocompact ℂ] g) :
    EqOn f g (closure (closure D)ᶜ) := by
  have hn : 2 ≤ Module.finrank ℝ ℂ := by simp
  have ev := hu.exterior_agreement_compact hn hd empty hj hv
  have ew := hu.exterior_agreement_compact hn hd empty hk hw
  have clearJ : exteriorNonzero D u ⊆ Jᶜ := fun x hx hJ =>
    hx.2 ((ev hx.1).symm.trans (hv.zero x hJ))
  have clearK : exteriorNonzero D u ⊆ Kᶜ := fun x hx hK =>
    hx.2 ((ew hx.1).symm.trans (hw.zero x hK))
  obtain ⟨L,hL,hfg⟩ := mem_cocompact.mp near
  obtain ⟨a,ha,haD,haL⟩ := (hv.far.nonzero.and
    (Eventually.and hd.solid.compact.compl_mem_cocompact hL.compl_mem_cocompact)).exists
  have haN : a ∈ exteriorNonzero D u := ⟨haD,fun h => ha ((ev haD).trans h)⟩
  have germ : f =ᶠ[𝓝 a] g :=
    mem_of_superset (hL.isClosed.isOpen_compl.mem_nhds haL) (fun _ hx => hfg hx)
  have pre := (hu.exterior_preconnected_iff_no_boundedChambers hn hd).mpr empty
  have eq := (af.mono clearJ).eqOn_of_preconnected_of_eventuallyEq
    (ag.mono clearK) pre haN germ
  exact (eq.closure cf cg).mono
    (closure_minimal (hu.exteriorNonzero_dense hn hd) isClosed_closure)

/-- A first measurement with no bounded nonzero chamber supplies a common
continuation region for two compact rivals sharing a second measurement. -/
theorem ClassicalField.cross_exterior {p r : Wave ℂ} {D J K : Set ℂ}
    {u v w f g : ℂ → ℂ} (hu : p.ClassicalField (closure D) u) (hd : OpenObstacle D)
    (empty : boundedChambers (closure D) u = ∅) (hj : IsCompact J) (hk : IsCompact K)
    (hv : p.Solves J v) (hw : p.Solves K w) (hf : r.Solves J f) (hg : r.Solves K g) :
    EqOn f g (closure (closure D)ᶜ) :=
  hu.common_germ hd empty hj hk hv hw hf.continuous hg.continuous hf.analytic hg.analytic
    (r.rellich_compact (by simp) hj hk hf hg)

end Schiffer.Wave
