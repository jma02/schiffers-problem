import ProjectiveCharts
import ProjectiveMeasure
import Mathlib.MeasureTheory.Integral.Bochner.Set

/-! # Comparing angular averages without choosing a global reparametrization

The two curves of lines carry comparable parameter measures whenever
their images coincide. This works even for curves with self-intersections.
-/

open Set MeasureTheory
open scoped NNReal ENNReal InnerProductSpace
noncomputable section

namespace Schiffer.Projective
open Schiffer.Receiver
local notation "I" => Icc (-Real.pi) Real.pi

theorem compare_averages {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
    [CompleteSpace X] {f g : ℝ → X}
    (af : ∀ t, AnalyticAt ℝ f t) (ag : ∀ t, AnalyticAt ℝ g t) (reg : ∀ t, deriv f t ≠ 0)
    (cover : f '' I ⊆ g '' I) :
    ∃ c : ℝ, 0 < c ∧ ∀ ψ : X → ℝ, Continuous ψ → (∀ z, 0 ≤ ψ z) →
      (∫ t in I, ψ (f t)) ≤ c * ∫ t in I, ψ (g t) := by
  letI : MeasurableSpace X := borel X
  letI : BorelSpace X := ⟨rfl⟩
  have cf := continuous_iff_continuousAt.mpr fun t => (af t).continuousAt
  have cg := continuous_iff_continuousAt.mpr fun t => (ag t).continuousAt
  obtain ⟨C,lip⟩ := curve_lipschitz ag (neg_le_self Real.pi_pos.le)
  obtain ⟨c,dom⟩ := parameter_measure_domination isCompact_Icc cf cg lip cover
    (fun t _ => curve_inverse af reg t)
  refine ⟨(c:ℝ)+1,by positivity,?_⟩
  intro ψ cont nonneg
  have int : Integrable ψ (Measure.map g (volume.restrict I)) :=
    (integrable_map_measure cont.aestronglyMeasurable cg.aemeasurable).mpr
      ((cont.comp cg).continuousOn.integrableOn_compact isCompact_Icc)
  have cmp := integral_mono_measure dom
    (f:=ψ) (Filter.Eventually.of_forall nonneg)
    (int.smul_measure (ENNReal.coe_ne_top (r:=c)))
  rw [integral_smul_measure,integral_map cf.aemeasurable cont.aestronglyMeasurable,
    integral_map cg.aemeasurable cont.aestronglyMeasurable,ENNReal.coe_toReal,smul_eq_mul] at cmp
  exact cmp.trans (mul_le_mul_of_nonneg_right (le_add_of_nonneg_right zero_le_one)
    (integral_nonneg fun t => nonneg (g t)))

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] {F G : ℂ → E}

/-- The quadratic form of the column integral times its adjoint. -/
def columnEnergy (F : ℂ → E) (v : E) : ℝ :=
  ∫ t in I, ‖⟪F (ray t),v⟫_ℂ‖^2

def lineEnergy (F : ℂ → E) (v : E) : ℝ :=
  ∫ t in I, ‖rayMap (F (ray t)) v‖^2

theorem weighted_projection {u : E} (hu : u ≠ 0) (v : E) :
    ‖⟪u,v⟫_ℂ‖^2 = ‖u‖^2 * ‖rayMap u v‖^2 := by
  have nu : ‖u‖ ≠ 0 := norm_ne_zero_iff.mpr hu
  rw [rayMap_apply,norm_smul,norm_mul,norm_inv,inner_self_eq_norm_sq_to_K,norm_pow,
    RCLike.norm_ofReal,abs_of_nonneg (norm_nonneg _)]
  field_simp

/-- Normalizing the columns is harmless because their norms have a
positive minimum and a finite maximum over the entire compact circle. -/
theorem Columns.energy_bounds (hf : Columns F) :
    ∃ a b : ℝ, 0 < a ∧ 0 < b ∧ ∀ v,
      a * lineEnergy F v ≤ columnEnergy F v ∧ columnEnergy F v ≤ b * lineEnergy F v := by
  have cf : Continuous (fun t => F (ray t)) :=
    continuous_iff_continuousAt.mpr fun t => (hf.analytic t).continuousAt
  have cr : Continuous (fun t => rayMap (F (ray t))) :=
    continuous_iff_continuousAt.mpr fun t => (hf.line_analytic t).continuousAt
  have ne : (I).Nonempty := nonempty_Icc.mpr (neg_le_self Real.pi_pos.le)
  have pos (t) := pow_pos (norm_pos_iff.mpr (hf.nonzero _ (norm_ray t))) 2
  obtain ⟨x,_,lo⟩ := isCompact_Icc.exists_isMinOn ne (cf.norm.pow 2).continuousOn
  obtain ⟨y,_,hi⟩ := isCompact_Icc.exists_isMaxOn ne (cf.norm.pow 2).continuousOn
  refine ⟨_,_,pos x,pos y,?_⟩
  intro v
  have lin (a : ℝ) : IntegrableOn (fun t => a * ‖rayMap (F (ray t)) v‖^2) I volume :=
    (continuous_const.mul ((cr.clm_apply continuous_const).norm.pow 2)).continuousOn.integrableOn_compact
      isCompact_Icc
  have col : IntegrableOn (fun t => ‖⟪F (ray t),v⟫_ℂ‖^2) I volume :=
    ((cf.inner continuous_const).norm.pow 2).continuousOn.integrableOn_compact isCompact_Icc
  unfold lineEnergy columnEnergy
  rw [← integral_const_mul,← integral_const_mul]
  constructor
  · refine setIntegral_mono_on (lin _) col measurableSet_Icc fun t ht => ?_
    rw [weighted_projection (hf.nonzero _ (norm_ray t)) v]
    exact mul_le_mul_of_nonneg_right (lo ht) (sq_nonneg _)
  · refine setIntegral_mono_on col (lin _) measurableSet_Icc fun t ht => ?_
    rw [weighted_projection (hf.nonzero _ (norm_ray t)) v]
    exact mul_le_mul_of_nonneg_right (hi ht) (sq_nonneg _)

/-- Even inclusion of projective images gives an order between the
quadratic forms on all observation vectors. -/
theorem column_comparison [CompleteSpace E] (hf : Columns F) (hg : Columns G)
    (sub : lines F ⊆ lines G) :
    ∃ C : ℝ, 0 < C ∧ ∀ x, columnEnergy F x ≤ C * columnEnergy G x := by
  have cover : (rayMap ∘ (F ∘ ray)) '' I ⊆ (rayMap ∘ (G ∘ ray)) '' I :=
    (image_subset_range _ _).trans (sub.trans (lines_cover G))
  obtain ⟨c,hc,test⟩ := compare_averages hf.line_analytic hg.line_analytic hf.line_regular cover
  obtain ⟨_,b,_,pb,up⟩ := hf.energy_bounds
  obtain ⟨a,_,pa,_,lo⟩ := hg.energy_bounds
  refine ⟨b * c / a,by positivity,?_⟩
  intro x
  have bound : lineEnergy F x ≤ c * lineEnergy G x :=
    test (fun L => ‖L x‖^2) ((continuous_id.clm_apply continuous_const).norm.pow 2)
      (fun _ => sq_nonneg _)
  calc
    _ ≤ b * lineEnergy F x := (up x).2
    _ ≤ b * (c * lineEnergy G x) := mul_le_mul_of_nonneg_left bound pb.le
    _ = b * c / a * (a * lineEnergy G x) := by field_simp
    _ ≤ b * c / a * columnEnergy G x :=
      mul_le_mul_of_nonneg_left (lo x).1 (by positivity)

end Schiffer.Projective
