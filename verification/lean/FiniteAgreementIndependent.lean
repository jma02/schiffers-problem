import WavePlane
import Mathlib.LinearAlgebra.LinearIndependent.Lemmas

/-! # Independent incident directions on an open part of the exterior -/

open Set Filter Topology Metric InnerProductSpace
open scoped Classical RealInnerProductSpace
open private Schiffer.Wave.phase Schiffer.Wave.plane_deriv from WavePlane
noncomputable section

namespace Schiffer.Wave

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

omit [FiniteDimensional ℝ E] in
private theorem plane_add (p : Wave E) (x y : E) : p.plane (x+y) = p.plane x*p.plane y := by
  simp [plane,inner_add_left,mul_add,add_mul,Complex.exp_add]

omit [FiniteDimensional ℝ E] in
private theorem plane_separates {p q : Wave E} (hk : p.k = q.k) (hh : p.d ≠ q.d) :
    ∃ y, p.plane y ≠ q.plane y := by
  by_contra! he
  have heq : p.plane = q.plane := funext he
  have deq : fderiv ℝ p.plane (0:E) = fderiv ℝ q.plane (0:E) := congrArg (fun f ↦ fderiv ℝ f 0) heq
  rw [p.plane_deriv,q.plane_deriv] at deq
  have hv (v : E) : ⟪p.d,v⟫_ℝ = ⟪q.d,v⟫_ℝ := by
    have h := congrArg (fun F : E →L[ℝ] ℂ ↦ (F v).im) deq
    simpa [plane,Schiffer.Wave.phase,hk,q.positive.ne'] using h
  apply hh
  apply sub_eq_zero.mp
  apply (inner_self_eq_zero (𝕜 := ℝ)).mp
  rw [inner_sub_left, hv,sub_self]

omit [FiniteDimensional ℝ E] in
private theorem coeff_zero_of_plane_decay {ι : Type*} [NoncompactSpace E]
    (p : ι → Wave E) (k : ℝ) (hk : ∀ i, (p i).k = k) (hinj : Function.Injective (fun i ↦ (p i).d))
    (s : Finset ι) (c : ι → ℂ)
    (h : Tendsto (fun x ↦ ∑ i ∈ s, c i*(p i).plane x) (cocompact E) (𝓝 0)) :
    ∀ i ∈ s, c i = 0 := by
  classical
  induction s using Finset.induction_on generalizing c with
  | empty => simp
  | @insert j s hjs ih =>
    let f := fun x ↦ ∑ i ∈ insert j s, c i*(p i).plane x
    have hzero (y : E) : Tendsto (fun x ↦ f (x+y) - (p j).plane y*f x) (cocompact E) (𝓝 0) := by
      have ht : Tendsto (fun x : E ↦ x+y) (cocompact E) (cocompact E) :=
        (Homeomorph.addRight y).isClosedEmbedding.tendsto_cocompact
      simpa only [mul_zero,sub_zero] using (h.comp ht).sub (h.const_mul ((p j).plane y))
    have ht (y : E) : Tendsto (fun x ↦ ∑ i ∈ s, (c i*((p i).plane y-(p j).plane y))*(p i).plane x)
        (cocompact E) (𝓝 0) := by
      apply (hzero y).congr'
      filter_upwards with x
      classical
      dsimp [f]
      simp_rw [plane_add,Finset.mul_sum,← Finset.sum_sub_distrib]
      rw [Finset.sum_insert hjs]
      simp only [show c j*((p j).plane x*(p j).plane y)-(p j).plane y*(c j*(p j).plane x) = 0 by ring,zero_add]
      apply Finset.sum_congr rfl
      intro i _
      ring
    have hs (i : ι) (hi : i ∈ s) : c i = 0 := by
      obtain ⟨y,hy⟩ := plane_separates ((hk i).trans (hk j).symm)
        (fun h ↦ hjs (hinj h ▸ hi))
      exact (mul_eq_zero.mp (ih _ (ht y) i hi)).resolve_right (sub_ne_zero.mpr hy)
    have hj : Tendsto (fun x ↦ c j*(p j).plane x) (cocompact E) (𝓝 0) := by
      apply h.congr'
      filter_upwards with x
      rw [Finset.sum_insert hjs,Finset.sum_eq_zero (fun i hi ↦ by rw [hs i hi,zero_mul]),add_zero]
    have hn : Tendsto (fun _ : E ↦ ‖c j‖) (cocompact E) (𝓝 0) := by
      simpa [(p j).norm_plane] using hj.norm
    have hcj := norm_eq_zero.mp (tendsto_nhds_unique tendsto_const_nhds hn)
    intro i hi
    exact (Finset.mem_insert.mp hi).elim (fun he ↦ he ▸ hcj) (hs i)

/-- A finite family of total fields at the same positive frequency and
distinct incident directions is independent on every nonempty open part
of the connected exterior. -/
theorem linearIndependent_on_exterior_open {D Ω : Set E} (hD : Solid D)
    (hΩ : IsOpen Ω) (hne : Ω.Nonempty) (hsub : Ω ⊆ Dᶜ) {ι : Type*} [Fintype ι]
    (p : ι → Wave E) (u : ι → E → ℂ) (k : ℝ) (hk : ∀ i, (p i).k = k)
    (hinj : Function.Injective (fun i ↦ (p i).d)) (hsol : ∀ i, (p i).Solves D (u i)) :
    LinearIndependent ℂ (fun i ↦ fun x : Ω ↦ u i x) := by
  classical
  apply Fintype.linearIndependent_iff.mpr
  intro c hc i
  haveI : Nontrivial E := ⟨(p i).d,0,fun he ↦ by simpa [he] using (p i).unit⟩
  let f := fun x ↦ ∑ j, c j * u j x
  have hA : AnalyticOnNhd ℝ f Dᶜ := Finset.univ.analyticOnNhd_fun_sum
    (fun j _ ↦ analyticOnNhd_const.mul (hsol j).analytic)
  have hzero (x : E) (hx : x ∈ Ω) : f x = 0 := by
    simpa [f,Finset.sum_apply,smul_eq_mul] using congrFun hc (⟨x,hx⟩ : Ω)
  obtain ⟨x,hx⟩ := hne
  have loc : f =ᶠ[𝓝 x] (fun _ ↦ 0) := by filter_upwards [hΩ.mem_nhds hx] with y hy using hzero y hy
  have hall := hA.eqOn_of_preconnected_of_eventuallyEq analyticOnNhd_const hD.exterior (hsub hx) loc
  have hsc : ∀ j, Tendsto (fun y ↦ c j*((p j).scattered (u j) y)) (cocompact E) (𝓝 0) :=
    fun j ↦ by simpa only [mul_zero] using ((hsol j).far.decay.const_mul (c j))
  have ht : Tendsto (fun y ↦ ∑ j, c j*((p j).scattered (u j) y)) (cocompact E) (𝓝 0) := by
    simpa using tendsto_finset_sum Finset.univ (fun j _ ↦ hsc j)
  apply coeff_zero_of_plane_decay p k hk hinj Finset.univ c _ i (Finset.mem_univ i)
  apply (show Tendsto (fun y ↦ -(∑ j, c j*((p j).scattered (u j) y))) (cocompact E) (𝓝 0) from
    by simpa using ht.neg).congr'
  filter_upwards [hD.compact.compl_mem_cocompact] with y hy
  have hfy : ∑ j, c j * u j y = 0 := hall hy
  simp [scattered,mul_sub,Finset.sum_sub_distrib,hfy]

end Schiffer.Wave
