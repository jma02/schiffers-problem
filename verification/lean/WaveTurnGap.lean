import WaveTurnIndependence
import WaveTwoGap

/-! # Dirichlet fields of a total wave and its angular response -/

open Set Filter Topology InnerProductSpace
noncomputable section

namespace Schiffer.Wave

/-- A zero-extended Helmholtz field for the angular derivative of a plane
incidence, with a remainder that decays at infinity. -/
structure TurnField (p : Wave ℂ) (J : Set ℂ) (f : ℂ → ℂ) : Prop where
  continuous : Continuous f
  zero : ∀ x ∈ J, f x = 0
  analytic : AnalyticOnNhd ℝ f Jᶜ
  pde : ∀ x ∉ J, laplacian f x = -(p.k^2) • f x
  decay : Tendsto (fun x => f x - p.turnPlane x) (cocompact ℂ) (𝓝 0)

private theorem projected_field {k : ℝ} {O : Set ℂ} {w : ℂ → ℂ}
    (op : IsOpen O) (cont : Continuous w) (an : AnalyticOnNhd ℝ w O)
    (eqn : ∀ x ∈ O, laplacian w x = -(k^2) • w x)
    (zero : ∀ x ∈ frontier O, w x = 0) (l : ℂ →L[ℝ] ℝ) :
    WeakEnergy.Field k O (O.indicator (l ∘ w)) := by
  have localEq {x} (hx : x ∈ O) : O.indicator (l ∘ w) =ᶠ[𝓝 x] l ∘ w :=
    mem_of_superset (op.mem_nhds hx) fun y hy => indicator_of_mem hy _
  have regular {x} (hx : x ∈ O) : ContDiffAt ℝ 2 w x := (an x hx).contDiffAt
  refine ⟨op,Continuous.indicator (fun x hx => by simp [zero x hx]) (l.continuous.comp cont),
    fun x hx => ((l.contDiff.contDiffAt.comp x (regular hx)).congr_of_eventuallyEq
      (localEq hx)).contDiffWithinAt,?_,fun _ hx => indicator_of_notMem hx _⟩
  intro x hx
  rw [(laplacian_congr_nhds (localEq hx)).self_of_nhds,(regular hx).laplacian_CLM_comp_left,
    Function.comp_apply,eqn x hx,indicator_of_mem hx,map_smul,smul_eq_mul]
  rfl

/-- If the two fields vanish on the frontier of a nonempty open gap, their
four real quadratures provide an injective space of real Dirichlet fields. -/
theorem Solves.turn_gap {p : Wave ℂ} {J O : Set ℂ} {v f : ℂ → ℂ}
    (hv : p.Solves J v) (hf : p.TurnField J f) (compact : IsCompact J)
    (conn : IsPreconnected Jᶜ) (sub : O ⊆ Jᶜ) (op : IsOpen O) (ne : O.Nonempty)
    (zero : ∀ x ∈ frontier O, v x = 0 ∧ f x = 0) :
    ∃ F : (Fin 4 → ℝ) →ₗ[ℝ] (ℂ → ℝ), Function.Injective F ∧
      ∀ a, WeakEnergy.Field p.k O (F a) := by
  let g (w : ℂ → ℂ) (l : ℂ →L[ℝ] ℝ) := O.indicator (l ∘ w)
  let S := Rank.fieldSpace p.k op
  have hV (l : ℂ →L[ℝ] ℝ) : g v l ∈ S :=
    projected_field op hv.continuous (hv.analytic.mono sub) (fun x hx => hv.pde x (sub hx))
      (fun x hx => (zero x hx).1) l
  have hF (l : ℂ →L[ℝ] ℝ) : g f l ∈ S :=
    projected_field op hf.continuous (hf.analytic.mono sub) (fun x hx => hf.pde x (sub hx))
      (fun x hx => (zero x hx).2) l
  let F : (Fin 4 → ℝ) →ₗ[ℝ] (ℂ → ℝ) :=
    (LinearMap.proj 0).smulRight (g v Complex.reCLM) + (LinearMap.proj 1).smulRight (g v Complex.imCLM) +
    (LinearMap.proj 2).smulRight (g f Complex.reCLM) + (LinearMap.proj 3).smulRight (g f Complex.imCLM)
  refine ⟨F,LinearMap.ker_eq_bot.mp (LinearMap.ker_eq_bot'.mpr ?_),fun a =>
    S.add_mem (S.add_mem (S.add_mem (S.smul_mem (a 0) (hV _)) (S.smul_mem (a 1) (hV _)))
      (S.smul_mem (a 2) (hF _))) (S.smul_mem (a 3) (hF _))⟩
  intro a ha
  let A : ℂ := ⟨a 0,-a 1⟩
  let B : ℂ := ⟨a 2,-a 3⟩
  let H (x : ℂ) := (A * v x + B * f x).re
  have an : AnalyticOnNhd ℝ H Jᶜ := fun x hx =>
    (Complex.reCLM.analyticAt _).comp ((analyticAt_const.mul (hv.analytic x hx)).add
      (analyticAt_const.mul (hf.analytic x hx)))
  obtain ⟨x,hx⟩ := ne
  have germ : H =ᶠ[𝓝 x] 0 := by
    filter_upwards [op.mem_nhds hx] with y hy
    have vanish : a 0*(v y).re + a 1*(v y).im + a 2*(f y).re + a 3*(f y).im = 0 := by
      simpa [F,g,indicator_of_mem hy] using congrFun ha y
    simp only [H,A,B,Complex.add_re,Complex.mul_re,neg_mul,sub_neg_eq_add,Pi.zero_apply]
    linarith only [vanish]
  have all := an.eqOn_zero_of_preconnected_of_eventuallyEq_zero conn (sub hx) germ
  obtain ⟨hA,hB⟩ := turn_independence hv.far.decay hf.decay A B (mem_of_superset compact.compl_mem_cocompact (fun _ hy => all hy))
  funext i
  fin_cases i
  · exact congrArg Complex.re hA
  · simpa [A] using congrArg Complex.im hA
  · exact congrArg Complex.re hB
  · simpa [B] using congrArg Complex.im hB

end Schiffer.Wave
