import FiniteRank
import FiniteAgreementDomain
import FiniteAgreementIndependent

/-! # Two fixed solids agree at only finitely many incident directions -/

noncomputable section
open Set Metric Filter MeasureTheory InnerProductSpace
open scoped Topology
namespace Schiffer.Rank
open WeakEnergy
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- The real Dirichlet eigenspace of continuous zero-extended solutions. -/
def fieldSpace (k : ℝ) {U : Set E} (hU : IsOpen U) : Submodule ℝ (E → ℝ) where
  carrier := {u | Field k U u}
  zero_mem' := ⟨hU,continuous_zero,contDiffOn_const,fun _ _ => by
    simp [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis, iteratedFDeriv_two_apply],fun _ _ => rfl⟩
  add_mem' {f g} hf hg := by
    have hf : Field k U f := hf
    have hg : Field k U g := hg
    refine ⟨hU,hf.continuous.add hg.continuous,hf.regular.add hg.regular,?_,fun x hx => by simp [hf.exterior _ hx,hg.exterior _ hx]⟩
    intro x hx
    rw [((hf.regular x hx).contDiffAt (hU.mem_nhds hx)).laplacian_add
      ((hg.regular x hx).contDiffAt (hU.mem_nhds hx)),hf.equation _ hx,hg.equation _ hx]
    simp [mul_add]
  smul_mem' c f hf := by
    have hf : Field k U f := hf
    refine ⟨hU,hf.continuous.const_smul c,contDiffOn_const.smul hf.regular,?_,fun x hx => by simp [hf.exterior _ hx]⟩
    intro x hx
    rw [laplacian_smul c ((hf.regular x hx).contDiffAt (hU.mem_nhds hx)),hf.equation _ hx]
    simp [mul_left_comm]

theorem finiteDimensional_fieldSpace (k : ℝ) {U : Set E} (ho : IsOpen U) (hb : Bornology.IsBounded U) :
    FiniteDimensional ℝ (fieldSpace k ho) := by
  letI : MeasurableSpace E := borel E
  letI : BorelSpace E := ⟨rfl⟩
  let μ : Measure E := Measure.addHaar
  obtain ⟨r,_,Z,ht⟩ := finite_tests μ U hb k
  let S := fieldSpace k ho
  have hi (f : S) (z : E) : IntegrableOn (f : E → ℝ) (ball z r) μ :=
    ((show Field k U f from f.property).continuous.continuousOn.integrableOn_compact
      (isCompact_closedBall _ _)).mono_set ball_subset_closedBall
  let L : S →ₗ[ℝ] (Z → ℝ) := {
    toFun := fun f z => ∫ x in ball (z:E) r, f.val x ∂μ
    map_add' := fun f g => funext fun z => integral_add (hi f z) (hi g z)
    map_smul' := fun c f => funext fun z => integral_smul c f.val }
  exact FiniteDimensional.of_injective L (LinearMap.ker_eq_bot.mp (LinearMap.ker_eq_bot'.mpr
    (fun f h => Subtype.ext (ht f f.property (fun z hz => congrFun h (⟨z,hz⟩ : Z))))))

private theorem AgreementDomain_project {D J U : Set E} (a : AgreementDomain D J U)
    {p : Wave E} {u v : E → ℂ} (hu : p.Solves D u) (hv : p.Solves J v) (l : ℂ →L[ℝ] ℝ) :
    Field p.k U (U.indicator (l ∘ u)) := by
  have he {x : E} (hx : x ∈ U) : U.indicator (l ∘ u) =ᶠ[𝓝 x] l ∘ u := by
    filter_upwards [a.isOpen.mem_nhds hx] with y hy using indicator_of_mem hy _
  have hA {x : E} (hx : x ∈ U) : ContDiffAt ℝ 2 u x := (hu.analytic x (a.subset hx)).contDiffAt
  refine ⟨a.isOpen,Continuous.indicator (fun x hx => by simp [a.boundary _ _ _ hu hv x hx]) (l.continuous.comp hu.continuous),
    fun x hx => ((l.contDiff.contDiffAt.comp x (hA hx)).congr_of_eventuallyEq (he hx)).contDiffWithinAt,
    ?_,fun _ hx => indicator_of_notMem hx _⟩
  intro x hx
  rw [(laplacian_congr_nhds (he hx)).self_of_nhds, (hA hx).laplacian_CLM_comp_left,Function.comp_apply,
    hu.pde x (a.subset hx), indicator_of_mem hx, _root_.map_smul, smul_eq_mul]
  rfl

private theorem finite_of_domain {D J U : Set E} (k : ℝ) (hD : Solid D) (a : AgreementDomain D J U) :
    {d : E | ∃ p : Wave E, p.k=k ∧ p.d=d ∧ D ∈ p.candidates ∧ J ∈ p.candidates}.Finite := by
  classical
  let T := {d : E | ∃ p : Wave E, p.k=k ∧ p.d=d ∧ D ∈ p.candidates ∧ J ∈ p.candidates}
  have ht (i : T) : ∃ (p : Wave E) (u v : E → ℂ), p.k=k ∧ p.d=i.val ∧ p.Solves D u ∧ p.Solves J v := by
    obtain ⟨p,hk,hd, hD', hJ'⟩ := i.property
    obtain ⟨_,_,u,hu⟩ := hD'
    obtain ⟨_,_,v,hv⟩ := hJ'
    exact ⟨p,u,v,hk,hd,hu,hv⟩
  choose p u v hk hd hu hv using ht
  let S := fieldSpace k a.isOpen
  letI : FiniteDimensional ℝ S := finiteDimensional_fieldSpace k a.isOpen a.bounded
  let proj (l : ℂ →L[ℝ] ℝ) (i : T) : S :=
    ⟨U.indicator (l ∘ u i),show Field k U _ from by
      rw [← hk i]
      exact AgreementDomain_project a (hu i) (hv i) l⟩
  let pair (i : T) := (proj Complex.reCLM i,proj Complex.imCLM i)
  let L : (S × S) →ₗ[ℝ] (U → ℂ) := {
    toFun := fun z x => Complex.equivRealProdLm.symm (z.1.val x,z.2.val x)
    map_add' := fun z w => funext fun x => Complex.equivRealProdLm.symm.map_add (z.1.val x,z.2.val x) (w.1.val x,w.2.val x)
    map_smul' := fun c z => funext fun x => Complex.equivRealProdLm.symm.map_smul c (z.1.val x,z.2.val x) }
  have he (i : T) : L (pair i) = fun x : U => u i x := by
    ext x
    change Complex.equivRealProdLm.symm (U.indicator (Complex.reCLM ∘ u i) x, U.indicator (Complex.imCLM ∘ u i) x) = _
    rw [indicator_of_mem x.property,indicator_of_mem x.property]
    exact Complex.equivRealProdLm.symm_apply_apply _
  have ind : LinearIndependent ℝ pair := linearIndependent_iff_finset_linearIndependent.mpr (fun s => by
    let h := Wave.linearIndependent_on_exterior_open hD a.isOpen a.nonempty a.subset
      (fun i : s => p i) (fun i : s => u i) k (fun i => hk i)
      (fun i j hij => Subtype.ext (Subtype.ext (by simpa only [hd] using hij))) (fun i => hu i)
    apply LinearIndependent.of_comp L
    convert h.restrict_scalars' ℝ using 1
    ext i x
    exact congrFun (he i) x)
  exact ind.finite

end Schiffer.Rank

namespace Schiffer.Wave
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- At fixed frequency, any two distinct regular solids have matching data
in only finitely many incident directions. -/
theorem finite_agreement_directions (D J : Set E) (k : ℝ) (hD : Solid D) (hJ : Solid J)
    (hneq : D ≠ J) (hn : 2 ≤ Module.finrank ℝ E) :
    {d : E | ∃ p : Wave E, p.k=k ∧ p.d=d ∧ D ∈ p.candidates ∧ J ∈ p.candidates}.Finite := by
  rcases exists_agreementDomain hn hD hJ hneq with ⟨U,a⟩ | ⟨U,a⟩
  · exact Rank.finite_of_domain k hD a
  · simpa only [and_comm (a := D ∈ _) (b := J ∈ _)] using Rank.finite_of_domain k hJ a

end Schiffer.Wave
