import WaveExteriorRadiation
import WaveFreeSpace

/-!
# Disjoint sources with the same outgoing data

Exterior potentials of dual volume functionals can be singular at the wall.
Only their restrictions near infinity need a continuous extension.
-/

open Set Filter Topology Metric InnerProductSpace MeasureTheory
noncomputable section
namespace Schiffer.Projective
open Schiffer.Wave

structure Potential (k : ℝ) (D : Set ℂ) (u A : ℂ → ℂ) : Prop where
  analytic : AnalyticOnNhd ℝ u Dᶜ
  pde : ∀ x ∉ D, laplacian u x = -(k^2) • u x
  near : ∃ (T : Set ℂ) (v : ℂ → ℂ), IsCompact T ∧
    Radiates k T v A ∧ u =ᶠ[cocompact ℂ] v

variable {k : ℝ} {D E : Set ℂ} {u v A : ℂ → ℂ}

private theorem germ_at_infinity (eq : u =ᶠ[cocompact ℂ] v) :
    ∀ᶠ x in cocompact ℂ, u =ᶠ[𝓝 x] v := by
  obtain ⟨K,hK,h⟩ := mem_cocompact.mp eq
  filter_upwards [hK.compl_mem_cocompact] with x hx
  filter_upwards [hK.isClosed.isOpen_compl.mem_nhds hx] with y hy using h hy

private theorem Potential.eq_on (hu : Potential k D u A) (hv : Potential k E v A)
    (pos : 0 < k) (hd : IsCompact D) (he : IsCompact E) (conn : IsPreconnected (Dᶜ ∩ Eᶜ)) :
    EqOn u v (Dᶜ ∩ Eᶜ) := by
  obtain ⟨_,_,ht,rad,eq⟩ := hu.near
  obtain ⟨_,_,hs,rs,fs⟩ := hv.near
  have same := rad.compare rs pos ht hs 1 1 (fun _ _ => rfl)
  simp only [one_mul] at same
  have eventual : ∀ᶠ x in cocompact ℂ, x ∈ Dᶜ ∩ Eᶜ ∧ u =ᶠ[𝓝 x] v := by
    filter_upwards [hd.compl_mem_cocompact,he.compl_mem_cocompact,
      germ_at_infinity (eq.trans (same.trans fs.symm))] with x hx hy h using ⟨⟨hx,hy⟩,h⟩
  obtain ⟨x,hx,localEq⟩ := eventual.exists
  exact (hu.analytic.mono inter_subset_left).eqOn_of_preconnected_of_eventuallyEq
    (hv.analytic.mono inter_subset_right) conn hx localEq

private theorem far_zero {T : Set ℂ} (rad : Radiates k T v A) (zero : v =ᶠ[cocompact ℂ] 0) :
    EqOn A 0 (sphere (0:ℂ) 1) := by
  intro e he
  have unit := mem_sphere_zero_iff_norm.mp he
  have ray : Tendsto (fun t : ℝ => t • e) atTop (cocompact ℂ) := by
    intro S hs
    change ∀ᶠ t : ℝ in atTop, t • e ∈ S
    obtain ⟨K,hK,h⟩ := mem_cocompact.mp hs
    obtain ⟨B,hB⟩ := hK.isBounded.exists_norm_le
    filter_upwards [eventually_gt_atTop B,eventually_gt_atTop (0:ℝ)] with t ht pt
    apply h
    intro bad
    have le := hB _ bad
    simp only [norm_smul,unit,mul_one,Real.norm_eq_abs,abs_of_pos pt] at le
    exact ht.not_ge le
  have h : Tendsto (fun _ : ℝ => -A e) atTop (𝓝 0) := by
    apply (rad.pattern.comp ray).congr'
    filter_upwards [eventually_gt_atTop (0 : ℝ),ray.eventually zero] with t ht hz
    have dir : Wave.direction (t • e) = e := by
      simp [Wave.direction,Real.norm_eq_abs,abs_of_pos ht,unit,ht.ne']
    change v (t • e) = 0 at hz
    simp only [Function.comp_apply,farResidual,dir,hz,mul_zero,smul_zero,zero_sub]
  exact neg_eq_zero.mp (tendsto_nhds_unique tendsto_const_nhds h)

private theorem patch_pde {f : ℂ → ℂ} {x : ℂ} (hu : Potential k D u A)
    (hx : x ∈ Dᶜ) (localEq : f =ᶠ[𝓝 x] u) :
    AnalyticAt ℝ f x ∧ laplacian f x = -(k^2) • f x := by
  refine ⟨(hu.analytic x hx).congr localEq.symm,?_⟩
  have hl : laplacian f x = laplacian u x := by
    simp only [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,
      (localEq.iteratedFDeriv ℝ 2).self_of_nhds]
  rw [hl,hu.pde x hx,localEq.self_of_nhds]

/-- The same far field extending around two disjoint compact sources
extends through both of them. Hence the outgoing field is zero. -/
theorem Potential.disjoint_zero (hu : Potential k D u A) (hv : Potential k E v A)
    (pos : 0 < k) (hd : IsCompact D) (he : IsCompact E) (conn : IsPreconnected (Dᶜ ∩ Eᶜ))
    (apart : E ⊆ Dᶜ) : EqOn A 0 (sphere (0:ℂ) 1) := by
  classical
  have agree := hu.eq_on hv pos hd he conn
  let f := fun x => if x ∈ D then v x else u x
  have patch (x) : AnalyticAt ℝ f x ∧ laplacian f x = -(k^2) • f x := by
    by_cases hx : x ∈ D
    · have out : x ∈ Eᶜ := fun h => apart h hx
      apply patch_pde hv out
      filter_upwards [he.isClosed.isOpen_compl.mem_nhds out] with y hy
      by_cases h : y ∈ D
      · simp [f,h]
      · exact (if_neg h).trans (agree (show y ∈ Dᶜ ∩ Eᶜ from ⟨h,hy⟩))
    · apply patch_pde hu hx
      filter_upwards [hd.isClosed.isOpen_compl.mem_nhds hx] with y hy
      exact if_neg hy
  obtain ⟨T,w,_,rad,eq⟩ := hu.near
  have far : f =ᶠ[cocompact ℂ] w := by
    apply Filter.EventuallyEq.trans _ eq
    filter_upwards [hd.compl_mem_cocompact] with x hx using if_neg hx
  have outgoing : Tendsto (radialResidual k f) (cocompact ℂ) (𝓝 0) := by
    apply rad.outgoing.congr'
    filter_upwards [germ_at_infinity far] with x hx
    rw [radialResidual,radialResidual,hx.fderiv_eq,hx.self_of_nhds]
  have smooth : ContDiff ℝ 3 f := contDiff_iff_contDiffAt.mpr fun x => (patch x).1.contDiffAt
  have zero := Rellich.outgoing_entire_zero volume (by simp) pos smooth
    (fun x => (patch x).2) outgoing
  exact far_zero rad (far.symm.trans (Filter.EventuallyEq.of_eq zero))

end Schiffer.Projective
