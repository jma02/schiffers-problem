import WaveTwoQuadratures
import FiniteWeakEnergy
import FiniteRankDirections

/-! # Four independent real Dirichlet fields on a common gap -/

open Set Filter Topology InnerProductSpace
noncomputable section

namespace Schiffer.Wave

private theorem projected_gap_field {p : Wave ℂ} {J O : Set ℂ} {u : ℂ → ℂ}
    (field : p.Solves J u) (sub : O ⊆ Jᶜ) (op : IsOpen O)
    (zero : ∀ x ∈ frontier O, u x = 0) (l : ℂ →L[ℝ] ℝ) :
    WeakEnergy.Field p.k O (O.indicator (l ∘ u)) := by
  have localEq {x} (hx : x ∈ O) : O.indicator (l ∘ u) =ᶠ[𝓝 x] l ∘ u := by
    filter_upwards [op.mem_nhds hx] with y hy using indicator_of_mem hy _
  have regular {x} (hx : x ∈ O) : ContDiffAt ℝ 2 u x := (field.analytic x (sub hx)).contDiffAt
  refine ⟨op,Continuous.indicator (fun x hx => by simp [zero x hx]) (l.continuous.comp field.continuous),
    fun x hx => ((l.contDiff.contDiffAt.comp x (regular hx)).congr_of_eventuallyEq
      (localEq hx)).contDiffWithinAt,?_,fun _ hx => indicator_of_notMem hx _⟩
  intro x hx
  rw [(laplacian_congr_nhds (localEq hx)).self_of_nhds,(regular hx).laplacian_CLM_comp_left,
    Function.comp_apply,field.pde x (sub hx),indicator_of_mem hx,map_smul,smul_eq_mul]
  rfl

/-- A common region whose boundary is nodal for both incidences carries an
injective four-dimensional space of real Dirichlet fields at that frequency. -/
theorem Solves.two_gap {p r : Wave ℂ} {D O : Set ℂ} {u v : ℂ → ℂ}
    (hu : p.Solves D u) (hv : r.Solves D v)
    (compact : IsCompact D) (conn : IsPreconnected Dᶜ) (material : (interior D).Nonempty)
    (hk : r.k = p.k) (hd : r.d ≠ p.d)
    (sub : O ⊆ Dᶜ) (op : IsOpen O) (ne : O.Nonempty)
    (zero : ∀ x ∈ frontier O, u x = 0 ∧ v x = 0) :
    ∃ f : (Fin 4 → ℝ) →ₗ[ℝ] (ℂ → ℝ), Function.Injective f ∧
      ∀ a, WeakEnergy.Field p.k O (f a) := by
  let g (w : ℂ → ℂ) (l : ℂ →L[ℝ] ℝ) := O.indicator (l ∘ w)
  let S := Rank.fieldSpace p.k op
  have hU (l : ℂ →L[ℝ] ℝ) : g u l ∈ S :=
    projected_gap_field hu sub op (fun x hx => (zero x hx).1) l
  have hV (l : ℂ →L[ℝ] ℝ) : g v l ∈ S := by
    change WeakEnergy.Field p.k O _
    rw [← hk]
    exact projected_gap_field hv sub op (fun x hx => (zero x hx).2) l
  let f : (Fin 4 → ℝ) →ₗ[ℝ] (ℂ → ℝ) :=
    (LinearMap.proj 0).smulRight (g u Complex.reCLM) + (LinearMap.proj 1).smulRight (g u Complex.imCLM) +
    (LinearMap.proj 2).smulRight (g v Complex.reCLM) + (LinearMap.proj 3).smulRight (g v Complex.imCLM)
  refine ⟨f,LinearMap.ker_eq_bot.mp (LinearMap.ker_eq_bot'.mpr ?_),fun a =>
    S.add_mem (S.add_mem (S.add_mem (S.smul_mem (a 0) (hU _)) (S.smul_mem (a 1) (hU _)))
      (S.smul_mem (a 2) (hV _))) (S.smul_mem (a 3) (hV _))⟩
  intro a ha
  have eq := hu.two_quadratures hv compact conn material hk hd sub op ne (a := a 0) (b := a 1) (c := a 2) (e := a 3) (by
    intro x hx
    simpa [f,g,indicator_of_mem hx] using congrFun ha x)
  funext i
  fin_cases i
  exacts [eq.1,eq.2.1,eq.2.2.1,eq.2.2.2]

theorem ClassicalField.two_gap {p r : Wave ℂ} {D O : Set ℂ} {u v : ℂ → ℂ}
    (hu : p.ClassicalField (closure D) u) (hv : r.ClassicalField (closure D) v)
    (obs : OpenObstacle D) (hk : r.k = p.k) (hd : r.d ≠ p.d)
    (sub : O ⊆ (closure D)ᶜ) (op : IsOpen O) (ne : O.Nonempty)
    (zero : ∀ x ∈ frontier O, (closure D)ᶜ.indicator u x = 0 ∧ (closure D)ᶜ.indicator v x = 0) :
    ∃ f : (Fin 4 → ℝ) →ₗ[ℝ] (ℂ → ℝ), Function.Injective f ∧
      ∀ a, WeakEnergy.Field p.k O (f a) :=
  (hu.extend (by simp) obs.solid.compact).1.two_gap
    (hv.extend (by simp) obs.solid.compact).1 obs.solid.compact obs.exterior.2
    (by rw [obs.regular]; exact obs.nonempty) hk hd sub op ne zero

end Schiffer.Wave
