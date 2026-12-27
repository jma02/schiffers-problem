import WaveRellichConclusion
import Mathlib.LinearAlgebra.Complex.FiniteDimensional

/-! # A common zero boundary in a region of field disagreement -/

open Set Filter Topology Metric
noncomputable section

namespace Schiffer.Wave

/-- If two pairs of solutions agree outside a closed set but differ at a
fluid point of the first obstacle, that fluid contains a nonempty open
region inside the prescribed set with zero boundary traces for both waves.
The two experiments may have arbitrary frequencies and directions. -/
theorem analytic_disagreement {p : Wave ℂ} {J K T : Set ℂ} {v w f g : ℂ → ℂ}
    (hJ : IsCompact J) (hK : IsCompact K) (hv : p.Solves J v) (hw : p.Solves K w)
    (cf : Continuous f) (cg : Continuous g)
    (af : AnalyticOnNhd ℝ f Jᶜ) (ag : AnalyticOnNhd ℝ g Kᶜ)
    (zf : ∀ x ∈ J, f x = 0) (zg : ∀ x ∈ K, g x = 0) (closed : IsClosed T)
    (eq₁ : EqOn v w Tᶜ) (eq₂ : EqOn f g Tᶜ)
    (diff : ∃ x ∈ Jᶜ, v x ≠ w x ∨ f x ≠ g x) :
    ∃ O : Set ℂ, IsOpen O ∧ O.Nonempty ∧ O ⊆ interior T \ J ∧
      ∀ x ∈ frontier O, v x = 0 ∧ f x = 0 := by
  let H := {x | v x = w x} ∩ {x | f x = g x}
  let G := interior H
  let O := Jᶜ \ closure G
  have closedH : IsClosed H := (isClosed_eq hv.continuous hw.continuous).inter
    (isClosed_eq cf cg)
  have clH : closure G ⊆ H := closure_minimal interior_subset closedH
  have ext : Tᶜ ⊆ G := interior_maximal (fun _ hx => ⟨eq₁ hx,eq₂ hx⟩) closed.isOpen_compl
  have openO : IsOpen O := hJ.isClosed.isOpen_compl.sdiff isClosed_closure
  have inT : O ⊆ T := fun _ hx => by_contra fun out => hx.2 (subset_closure (ext out))
  obtain ⟨x,hx,unequal⟩ := diff
  have xO : x ∈ O := ⟨hx,fun h => unequal.elim (fun ne => ne (clH h).1) (fun ne => ne (clH h).2)⟩
  refine ⟨O,openO,⟨x,xO⟩,fun _ hz => ⟨interior_maximal inT openO hz,hz.1⟩,?_⟩
  intro z hz
  by_cases j : z ∈ J
  · exact ⟨hv.zero z j,zf z j⟩
  have cl : z ∈ closure G := by
    by_contra out
    exact hz.2 (openO.interior_eq.symm ▸ (show z ∈ O from ⟨j,out⟩))
  by_cases k : z ∈ K
  · exact ⟨(clH cl).1.trans (hw.zero z k),(clH cl).2.trans (zg z k)⟩
  have fluid := hJ.isClosed.isOpen_compl.inter hK.isClosed.isOpen_compl
  obtain ⟨δ,hδ,ballFluid⟩ := Metric.mem_nhds_iff.mp (fluid.mem_nhds (show z ∈ Jᶜ ∩ Kᶜ from ⟨j,k⟩))
  obtain ⟨y,hy,yG⟩ := mem_closure_iff.mp cl (ball z δ) isOpen_ball (mem_ball_self hδ)
  have germ₁ : v =ᶠ[𝓝 y] w := mem_of_superset (isOpen_interior.mem_nhds yG)
    (fun x hx => (show x ∈ H from interior_subset hx).1)
  have germ₂ : f =ᶠ[𝓝 y] g := mem_of_superset (isOpen_interior.mem_nhds yG)
    (fun x hx => (show x ∈ H from interior_subset hx).2)
  have conn := (convex_ball z δ).isPreconnected
  have bJ := ballFluid.trans inter_subset_left
  have bK := ballFluid.trans inter_subset_right
  have on₁ := (hv.analytic.mono bJ).eqOn_of_preconnected_of_eventuallyEq (hw.analytic.mono bK) conn hy germ₁
  have on₂ := (af.mono bJ).eqOn_of_preconnected_of_eventuallyEq (ag.mono bK) conn hy germ₂
  have inG : ball z δ ⊆ G := interior_maximal (fun _ hx => ⟨on₁ hx,on₂ hx⟩) isOpen_ball
  obtain ⟨t,ht,tO⟩ := mem_closure_iff.mp hz.1 (ball z δ) isOpen_ball (mem_ball_self hδ)
  exact (tO.2 (subset_closure (inG ht))).elim

theorem two_disagreement {p r : Wave ℂ} {J K T : Set ℂ} {v w f g : ℂ → ℂ}
    (hJ : IsCompact J) (hK : IsCompact K) (hv : p.Solves J v) (hw : p.Solves K w)
    (hf : r.Solves J f) (hg : r.Solves K g) (closed : IsClosed T)
    (eq₁ : EqOn v w Tᶜ) (eq₂ : EqOn f g Tᶜ)
    (diff : ∃ x ∈ Jᶜ, v x ≠ w x ∨ f x ≠ g x) :
    ∃ O : Set ℂ, IsOpen O ∧ O.Nonempty ∧ O ⊆ interior T \ J ∧
      ∀ x ∈ frontier O, v x = 0 ∧ f x = 0 :=
  analytic_disagreement hJ hK hv hw hf.continuous hg.continuous hf.analytic hg.analytic
    hf.zero hg.zero closed eq₁ eq₂ diff

end Schiffer.Wave
