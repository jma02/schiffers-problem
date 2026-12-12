import FiniteWeakEnergy

/-! # A localized Caccioppoli estimate in a thin layer with two zero traces -/

noncomputable section
namespace Schiffer.WeakEnergy
open Set MeasureTheory Filter InnerProductSpace
open scoped Topology RealInnerProductSpace
open private Schiffer.ChamberCost.integral_fderiv_compact from FiniteChamberCost

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

private theorem weak_poincare {v h : E → ℝ} {e : E} {W : ℝ}
    (hv : Continuous v) (hr : ContDiffOn ℝ 1 v {x | v x ≠ 0}) (hc : HasCompactSupport v)
    (hI : Integrable (fun x => ‖grad v x‖^2) μ)
    (hh : ∀ x ∈ tsupport v, ContDiffAt ℝ 1 h x)
    (hd : ∀ x ∈ tsupport v, fderiv ℝ h x e = 1) (hW : ∀ x, v x ≠ 0 → |h x| ≤ W) :
    (∫ x, (v x)^2 ∂μ) ≤ 4*W^2*‖e‖^2 * ∫ x, ‖grad v x‖^2 ∂μ := by
  have hi₂ : Integrable (fun x => v x^2) μ := by
    simpa only [sq] using (hv.mul hv).integrable_of_hasCompactSupport (hc.mul_right (f' := v))
  let C := 4*W^2*‖e‖^2
  have bounded (n : ℕ) : (∫ x, cut (level n) (v x)^2 ∂μ) ≤ C * ∫ x, ‖grad v x‖^2 ∂μ := by
    let f := cut (level n) ∘ v
    obtain ⟨hf,hfd⟩ := cut_comp hv hr (level_pos n)
    have fs : tsupport f ⊆ tsupport v := closure_mono (fun x hx hz => hx (by
      dsimp [f,Function.comp_def]; rw [hz]; exact (cut_off (level_pos n) (by simpa using level_pos n)).1))
    have hcf : HasCompactSupport f := hc.of_isClosed_subset (isClosed_tsupport _) fs
    let j := fun x => h x * (f x * f x)
    have hj : ContDiff ℝ 1 j := by
      apply contDiff_iff_contDiffAt.mpr
      intro x
      by_cases hx : x ∈ tsupport v
      · exact (hh x hx).mul (hf.contDiffAt.mul hf.contDiffAt)
      · apply (contDiffAt_const (c := (0:ℝ))).congr_of_eventuallyEq
        filter_upwards [notMem_tsupport_iff_eventuallyEq.mp (fun h => hx (fs h))] with y hy
        simp [j, hy]
    have hcj : HasCompactSupport j := hcf.mul_right.mul_left
    let D := fun x => fderiv ℝ j x e
    have hiD : Integrable D μ := ((hj.continuous_fderiv le_rfl).clm_apply continuous_const).integrable_of_hasCompactSupport
      (hcj.fderiv_apply ℝ _)
    have hI₂ : Integrable (fun x => f x^2) μ := by
      simpa only [sq] using (hf.continuous.mul hf.continuous).integrable_of_hasCompactSupport (hcf.mul_right (f' := f))
    have est (x : E) : f x^2 ≤ 2*D x + C*‖grad v x‖^2 := by
      by_cases hx : x ∈ tsupport v
      · have hxj : D x = f x^2 + 2*h x*f x*(fderiv ℝ f x e) := by
          dsimp only [D,j]
          rw [fderiv_fun_mul ((hh x hx).differentiableAt le_rfl) ((hf.mul hf).differentiable le_rfl x),
            fderiv_fun_mul (hf.differentiable le_rfl x) (hf.differentiable le_rfl x)]
          simp [hd x hx,f]
          ring
        rw [hxj]
        by_cases hxv : v x = 0
        · have hfx : f x = 0 := by simp only [f,Function.comp_apply,hxv]; exact (cut_off (level_pos n) (by simpa using level_pos n)).1
          simp [grad,hxv,hfx]
        have habs : |fderiv ℝ f x e| ≤ ‖grad v x‖*‖e‖ := by
          rw [hfd x]
          change |slope (level n) (v x) * ⟪grad v x,e⟫_ℝ| ≤ _
          rw [abs_mul, abs_of_nonneg (cut_bounds (level_pos n) _).1]
          exact (mul_le_of_le_one_left (abs_nonneg _) (cut_bounds (level_pos n) _).2.1).trans (abs_real_inner_le_norm _ _)
        have hp : |h x * fderiv ℝ f x e| ≤ W*(‖grad v x‖*‖e‖) := by rw [abs_mul]; exact mul_le_mul (hW x hxv) habs (abs_nonneg _) ((abs_nonneg _).trans (hW x hxv))
        have hs := sq_le_sq₀ (abs_nonneg _) ((abs_nonneg _).trans hp) |>.mpr hp
        rw [sq_abs] at hs
        dsimp [C]
        nlinarith only [hs, sq_nonneg (f x + 2*(h x*fderiv ℝ f x e))]
      · have hxf : x ∉ tsupport f := fun h => hx (fs h)
        have hxj : x ∉ tsupport j := fun h => hxf (tsupport_mul_subset_left (tsupport_mul_subset_right h))
        simp [D, fderiv_of_notMem_tsupport ℝ hxj, notMem_tsupport_iff_eventuallyEq.mp hxf |>.self_of_nhds,C]
        positivity
    have H := integral_mono hI₂ ((hiD.const_mul 2).add (hI.const_mul C)) est
    simp only [Pi.add_apply, integral_add (hiD.const_mul 2) (hI.const_mul C), integral_const_mul, D,
      Schiffer.ChamberCost.integral_fderiv_compact μ hj hcj e, mul_zero, zero_add] at H
    exact H
  have L : Tendsto (fun n => ∫ x, cut (level n) (v x)^2 ∂μ) atTop (𝓝 (∫ x, (v x)^2 ∂μ)) := by
    apply tendsto_integral_of_dominated_convergence (fun x => v x^2)
    · exact fun n => ((((cut_smooth (level_pos n)).continuous.comp hv).pow 2).aestronglyMeasurable)
    · exact hi₂
    · intro n
      apply ae_of_all
      intro x
      rw [Real.norm_of_nonneg (sq_nonneg _), ← sq_abs (v x), ← sq_abs (cut _ _)]
      apply pow_le_pow_left₀ (abs_nonneg _)
      exact (cut_bounds (level_pos n) _).2.2.1.trans (mul_le_of_le_one_left (abs_nonneg _) (cut_bounds (level_pos n) _).2.1)
    · exact ae_of_all _ fun x => (tendsto_cut _).pow 2
  exact le_of_tendsto L (Eventually.of_forall bounded)

/-- In a region cut out by a second closed wall, compact localization only
uses its zero trace and a height with unit directional derivative. -/
theorem layer_estimate {k : ℝ} {U J : Set E} {u η h : E → ℝ} {e : E} {W : ℝ}
    (hu : Field k U u) (hJ : IsClosed J) (hη : ContDiff ℝ 1 η) (hc : HasCompactSupport η)
    (hz : ∀ x ∈ frontier J, x ∈ tsupport η → u x = 0)
    (hh : ∀ x ∈ tsupport η, ContDiffAt ℝ 1 h x)
    (hd : ∀ x ∈ tsupport η, fderiv ℝ h x e = 1)
    (hW : ∀ x ∈ J, η x * u x ≠ 0 → |h x| ≤ W) :
    let v := J.indicator (fun x => η x*u x)
    (∫ x, v x^2 ∂μ) ≤ 4*W^2*‖e‖^2 * (k^2*(∫ x, v x^2 ∂μ) + ∫ x in J, (u x)^2*‖fderiv ℝ η x‖^2 ∂μ) := by
  classical
  let v := J.indicator (fun x => η x*u x)
  have hv : Continuous v := Continuous.indicator (fun x hx => by
    by_cases hxη : x ∈ tsupport η
    · simp [hz x hx hxη]
    · simp [(notMem_tsupport_iff_eventuallyEq.mp hxη).self_of_nhds]) (hη.continuous.mul hu.continuous)
  have hs : tsupport v ⊆ tsupport η := closure_mono (fun x hx hz => hx
    (indicator_apply_eq_zero.mpr (fun _ => by simp [hz])))
  have hcV : HasCompactSupport v := hc.of_isClosed_subset (isClosed_tsupport _) hs
  have info {x : E} (hx : v x ≠ 0) :
      x ∈ interior J ∧ x ∈ U ∧ u x ≠ 0 ∧ v x = η x*u x := by
    have hxJ : x ∈ J := by by_contra h; exact hx (indicator_of_notMem h _)
    have hvx : v x = η x*u x := indicator_of_mem hxJ _
    have hn : η x*u x ≠ 0 := hvx ▸ hx
    have hu' : u x ≠ 0 := right_ne_zero_of_mul hn
    have hi : x ∈ interior J := by
      by_contra h
      exact hu' (hz x ⟨subset_closure hxJ,h⟩ (subset_closure (left_ne_zero_of_mul hn)))
    exact ⟨hi, by by_contra he; exact hu' (hu.exterior x he),hu',hvx⟩
  have heq {x : E} (hx : v x ≠ 0) : v =ᶠ[𝓝 x] (fun y => η y*u y) := by
    filter_upwards [mem_interior_iff_mem_nhds.mp (info hx).1] with y hy
    exact indicator_of_mem hy _
  have hr : ContDiffOn ℝ 1 v {x | v x ≠ 0} := fun x hx =>
    ((hη.contDiffAt.mul (((hu.regular x (info hx).2.1).contDiffAt (hu.isOpen.mem_nhds (info hx).2.1)).of_le (by decide))).congr_of_eventuallyEq (heq hx)).contDiffWithinAt
  let Z := fun x => (toDual ℝ E).symm (fderiv ℝ η x)
  have gV {x : E} (hx : v x ≠ 0) : grad v x = η x • grad u x + u x • Z x := by
    have hxU := (info hx).2.1
    have hdif := ((hu.regular x hxU).contDiffAt (hu.isOpen.mem_nhds hxU)).differentiableAt (by decide : (1:WithTop ℕ∞) ≤ 2)
    simp only [grad, if_neg hx, if_neg (info hx).2.2.1, (heq hx).fderiv_eq,
      fderiv_fun_mul (hη.differentiable le_rfl x) hdif, _root_.map_add]
    exact congrArg₂ (· + ·) ((toDual ℝ E).symm.map_smul _ _) ((toDual ℝ E).symm.map_smul _ _)
  let A := fun x => η x^2*‖grad u x‖^2
  let B := J.indicator (fun x => u x^2*‖fderiv ℝ η x‖^2)
  let G := fun x => ‖grad v x‖^2
  have hA : Integrable A μ := (caccioppoli μ hu hη hc).1
  have hB : Integrable B μ := by
    apply Integrable.indicator _ hJ.measurableSet
    apply ((hu.continuous.pow 2).mul ((hη.continuous_fderiv le_rfl).norm.pow 2)).integrable_of_hasCompactSupport
    apply HasCompactSupport.mul_left
    simpa only [sq] using (hc.fderiv ℝ).norm.mul_right (f' := fun x => ‖fderiv ℝ η x‖)
  have hBpos x : 0 ≤ B x := indicator_nonneg (fun _ _ => mul_nonneg (sq_nonneg _) (sq_nonneg _)) _
  have hApos x : 0 ≤ A x := mul_nonneg (sq_nonneg _) (sq_nonneg _)
  have hG : Integrable G μ := by
    apply ((hA.add hB).const_mul 2).mono' ((measurable_grad hv).norm.pow_const 2).aestronglyMeasurable
    apply ae_of_all
    intro x
    change ‖‖grad v x‖^2‖ ≤ 2*(A x+B x)
    rw [Real.norm_of_nonneg (sq_nonneg _)]
    by_cases hx : v x = 0
    · simp [grad,hx]
      linarith [hBpos x,hApos x]
    rw [gV hx]
    have hxJ := interior_subset (info hx).1
    change _ ≤ 2*(η x^2*‖grad u x‖^2 + (J.indicator _ x))
    rw [indicator_of_mem hxJ]
    apply (pow_le_pow_left₀ (norm_nonneg _) (norm_add_le _ _) 2).trans
    simp only [norm_smul, Real.norm_eq_abs, Z, LinearIsometryEquiv.norm_map]
    nlinarith only [sq_nonneg (|η x| * ‖grad u x‖ - |u x| * ‖fderiv ℝ η x‖),
      congrArg (fun a : ℝ => a*‖grad u x‖^2) (sq_abs (η x)),
      congrArg (fun a : ℝ => a*‖fderiv ℝ η x‖^2) (sq_abs (u x))]
  have poinc := weak_poincare μ hv hr hcV hG (fun x hx => hh x (hs hx)) (fun x hx => hd x (hs hx))
    (fun x hx => hW x (interior_subset (info hx).1) (by rwa [← (info hx).2.2.2]))
  let T := fun x => η x*⟪grad u x,grad v x⟫_ℝ
  let L := fun x => v x*fderiv ℝ η x (grad u x)
  have hT : Integrable T μ := by
    apply (hA.add hG).mono' ((hη.continuous.measurable.mul (continuous_inner.measurable.comp
      ((measurable_grad hu.continuous).prodMk (measurable_grad hv)))).aestronglyMeasurable)
    apply ae_of_all
    intro x
    change ‖η x*⟪grad u x,grad v x⟫_ℝ‖ ≤ η x^2*‖grad u x‖^2+‖grad v x‖^2
    rw [Real.norm_eq_abs,abs_mul]
    apply (mul_le_mul_of_nonneg_left (abs_real_inner_le_norm _ _) (abs_nonneg _)).trans
    nlinarith only [sq_nonneg (|η x| * ‖grad u x‖ - ‖grad v x‖), sq_nonneg (|η x| * ‖grad u x‖),
      sq_nonneg ‖grad v x‖, congrArg (fun a : ℝ => a*‖grad u x‖^2) (sq_abs (η x))]
  have hL : Integrable L μ := by
    apply (hA.add hB).mono' ((hv.measurable.mul ((continuous_fst.clm_apply continuous_snd).measurable.comp
      ((hη.continuous_fderiv le_rfl).measurable.prodMk (measurable_grad hu.continuous)))).aestronglyMeasurable)
    apply ae_of_all
    intro x
    change ‖v x*fderiv ℝ η x (grad u x)‖ ≤ A x+B x
    by_cases hx : v x = 0
    · simp [hx]; linarith [hApos x,hBpos x]
    dsimp only [A,B]
    rw [indicator_of_mem (interior_subset (info hx).1), (info hx).2.2.2, norm_mul]
    apply (mul_le_mul_of_nonneg_left ((fderiv ℝ η x).le_opNorm _) (norm_nonneg _)).trans
    rw [Real.norm_eq_abs, abs_mul]
    nlinarith only [sq_nonneg (|η x| * ‖grad u x‖ - |u x| * ‖fderiv ℝ η x‖),
      sq_nonneg (|η x| * ‖grad u x‖), sq_nonneg (|u x| * ‖fderiv ℝ η x‖),
      congrArg (fun a : ℝ => a*‖grad u x‖^2) (sq_abs (η x)), congrArg (fun a : ℝ => a*‖fderiv ℝ η x‖^2) (sq_abs (u x))]
  have he (x : E) : G x ≤ T x + L x + B x := by
    by_cases hx : v x = 0
    · simpa [T,L,G,hx,grad] using hBpos x
    dsimp only [G,T,L,B]
    rw [gV hx, norm_add_sq_real, inner_add_right, real_inner_smul_right, real_inner_smul_right,
      real_inner_self_eq_norm_sq, real_inner_smul_left, real_inner_smul_right,
      norm_smul,norm_smul, (info hx).2.2.2, indicator_of_mem (interior_subset (info hx).1)]
    rw [show ⟪grad u x,Z x⟫_ℝ = fderiv ℝ η x (grad u x) by rw [real_inner_comm]; exact toDual_symm_apply]
    simp only [Z,LinearIsometryEquiv.norm_map, Real.norm_eq_abs,mul_pow,sq_abs]
    ring_nf
    exact le_rfl
  have hmass : Integrable (fun x => v x^2) μ := by
    simpa only [sq] using (hv.mul hv).integrable_of_hasCompactSupport (hcV.mul_right (f' := v))
  have hweak := mixed_energy μ hu hv hr hG.locallyIntegrable hη hc (fun _ hx => (info hx.2).2.1)
  have hid (x : E) : k^2 * η x * u x * v x = k^2 * v x^2 := by
    by_cases hx : v x = 0
    · simp [hx]
    rw [(info hx).2.2.2]; ring
  simp_rw [hid] at hweak
  rw [integral_sub (hmass.const_mul _) hL, integral_const_mul] at hweak
  have H := integral_mono hG ((hT.add hL).add hB) he
  change (∫ x, G x ∂μ) ≤ ∫ x, (T x + L x) + B x ∂μ at H
  rw [integral_add (f := fun x => T x+L x) (hT.add hL) hB, integral_add hT hL] at H
  change (∫ x, T x ∂μ) = k^2*(∫ x, v x^2 ∂μ) - ∫ x, L x ∂μ at hweak
  have hBeq : ∫ x, B x ∂μ = ∫ x in J, (u x)^2*‖fderiv ℝ η x‖^2 ∂μ := integral_indicator hJ.measurableSet
  change (∫ x, v x^2 ∂μ) ≤ 4*W^2*‖e‖^2*(k^2*(∫ x, v x^2 ∂μ) + _)
  apply poinc.trans
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  change (∫ x, G x ∂μ) ≤ _
  linarith

end Schiffer.WeakEnergy
