import ProjectiveCoincidence
import ProjectiveRay
import ReceiverRotation

/-! # Unlabelled angular curves

The analytic and geometric hypotheses concern individual curves.
The pair hypothesis excludes equality of the two *entire* projective
images. There is no hypothesis on the size of their intersection.
-/

open Set Schiffer.Receiver
noncomputable section
namespace Schiffer.Projective

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
  {F G : ℂ → E}

def lines (F : ℂ → E) : Set (E →L[ℂ] E) := range (rayMap ∘ (F ∘ ray))

structure Columns (F : ℂ → E) : Prop where
  analytic : ∀ t, AnalyticAt ℝ (F ∘ ray) t
  nonzero : ∀ e, ‖e‖ = 1 → F e ≠ 0
  transverse : ∀ t, ¬ ∃ c : ℂ, deriv (F ∘ ray) t = c • F (ray t)
  simple : ∀ e f, ‖e‖ = 1 → ‖f‖ = 1 → ∀ c : ℂ, F e = c • F f → e = f

local notation "I" => Icc (-Real.pi) Real.pi

theorem lines_mem (F : ℂ → E) {e : ℂ} (he : ‖e‖ = 1) : rayMap (F e) ∈ lines F := by
  obtain ⟨t,rfl⟩ := exists_ray e he
  exact mem_range_self t

theorem lines_cover (F : ℂ → E) : lines F ⊆ (rayMap ∘ (F ∘ ray)) '' I := by
  rintro _ ⟨t,rfl⟩
  obtain ⟨s,hs,eq⟩ := exists_ray_Icc _ (norm_ray t)
  exact ⟨s,hs,by simp only [Function.comp_apply,eq]⟩

theorem Columns.line_analytic (h : Columns F) (t : ℝ) :
    AnalyticAt ℝ (rayMap ∘ (F ∘ ray)) t :=
  (analyticAt_rayMap (h.nonzero _ (norm_ray t))).comp (f:=F ∘ ray) (x:=t) (h.analytic t)

theorem Columns.line_regular (h : Columns F) (t : ℝ) :
    deriv (rayMap ∘ (F ∘ ray)) t ≠ 0 :=
  deriv_rayMap_comp_ne_zero (h.analytic t) (h.nonzero _ (norm_ray t)) (h.transverse t)

variable [CompleteSpace E]

private theorem finite_of_not_subset (hf : Columns F) (hg : Columns G)
    (diff : ¬ lines F ⊆ lines G) : (lines F ∩ lines G).Finite := by
  have finite := finite_parameters hf.line_analytic hg.line_analytic hg.line_regular
    isCompact_Icc (lines_cover G) diff (isCompact_Icc (a:=-Real.pi) (b:=Real.pi))
  apply (finite.image (rayMap ∘ (F ∘ ray))).subset
  intro x hx
  obtain ⟨t,ht,eq⟩ := lines_cover F hx.1
  exact ⟨t,⟨ht,eq.symm ▸ hx.2⟩,eq⟩

theorem finite_intersection (hf : Columns F) (hg : Columns G) (diff : lines F ≠ lines G) :
    (lines F ∩ lines G).Finite := by
  by_cases sub : lines F ⊆ lines G
  · rw [inter_comm]
    exact finite_of_not_subset hg hf (fun h => diff (Subset.antisymm sub h))
  exact finite_of_not_subset hf hg sub

/-- Both bearings range independently over the entire circle. -/
def matchingPairs (F G : ℂ → E) : Set (ℂ × ℂ) :=
  {z | ‖z.1‖ = 1 ∧ ‖z.2‖ = 1 ∧ rayMap (F z.1) = rayMap (G z.2)}

omit [CompleteSpace E] in
theorem Columns.simple_line (h : Columns F) {e f : ℂ} (he : ‖e‖ = 1) (hf : ‖f‖ = 1)
    (eq : rayMap (F e) = rayMap (F f)) : e = f := by
  obtain ⟨a,_,ha⟩ := (rayMap_eq_iff (h.nonzero e he) (h.nonzero f hf)).mp eq
  exact h.simple e f he hf a ha

theorem finite_pairs (hf : Columns F) (hg : Columns G) (diff : lines F ≠ lines G) :
    (matchingPairs F G).Finite := by
  let p : ℂ × ℂ → E →L[ℂ] E := fun z => rayMap (F z.1)
  have sub : p '' matchingPairs F G ⊆ lines F ∩ lines G := by
    rintro _ ⟨z,⟨he,hf,eq⟩,rfl⟩
    exact ⟨lines_mem F he,by simpa only [p,eq] using lines_mem G hf⟩
  apply ((finite_intersection hf hg diff).subset sub).of_finite_image
  rintro x ⟨ex,fx,hx⟩ y ⟨ey,fy,hy⟩ eq
  exact Prod.ext (hf.simple_line ex ey eq) (hg.simple_line fx fy (hx.symm.trans (eq.trans hy)))

omit [CompleteSpace E] in
theorem scaled_match (hf : Columns F) (hg : Columns G) {e f a b : ℂ}
    (he : ‖e‖ = 1) (hh : ‖f‖ = 1) (ha : a ≠ 0)
    (eq : a • F e = b • G f) : (e,f) ∈ matchingPairs F G := by
  have hb : b ≠ 0 := fun h => smul_ne_zero ha (hf.nonzero e he)
    (by simpa only [h,zero_smul] using eq)
  refine ⟨he,hh,(rayMap_eq_iff (hf.nonzero e he) (hg.nonzero f hh)).mpr
    ⟨a⁻¹ * b,mul_ne_zero (inv_ne_zero ha) hb,?_⟩⟩
  rw [mul_smul,← eq,inv_smul_smul₀ ha]

/-- A single finite exceptional set suffices. Only the true direction
is required to be outside it. Both complex factors can be unknown. -/
theorem finite_exceptions {ι : Type*} [Finite ι] {P : ι → ℂ → E}
    (hf : ∀ i, Columns (P i)) (sep : Function.Injective fun i => lines (P i)) :
    ∃ S : Set ℂ, S.Finite ∧ S ⊆ {e | ‖e‖ = 1} ∧
      ∀ i j, ∀ e f a b : ℂ, ‖e‖ = 1 → ‖f‖ = 1 → e ∉ S → a ≠ 0 →
        a • P i e = b • P j f → i = j ∧ e = f ∧ a = b := by
  let Off := {z : ι × ι // z.1 ≠ z.2}
  let S : Off → Set ℂ := fun z => Prod.fst '' matchingPairs (P z.val.1) (P z.val.2)
  refine ⟨⋃ z, S z,finite_iUnion fun z =>
    (finite_pairs (hf z.val.1) (hf z.val.2) (sep.ne z.property)).image Prod.fst,?_,?_⟩
  · intro e h
    obtain ⟨z,_,w,rfl⟩ := mem_iUnion.mp h
    exact w.1
  · intro i j e f a b he hh good ha eq
    have hit := scaled_match (hf i) (hf j) he hh ha eq
    have ij : i = j := by
      by_contra bad
      exact good (mem_iUnion.mpr ⟨⟨(i,j),bad⟩,(e,f),hit,rfl⟩)
    subst j
    have ef := (hf i).simple_line he hh hit.2.2
    subst f
    exact ⟨rfl,rfl,smul_left_injective ℂ ((hf i).nonzero e he) eq⟩

end Schiffer.Projective
