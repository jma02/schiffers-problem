import FiniteDilation
import FiniteWeakEnergy

/-!
# Testing the first dilation derivative of the zero extension

The measure on the wall need not be known. Smooth truncations vanish
near every zero of u. Their radial derivatives converge locally in L² and
the dilation change of variables makes the resulting scalar convergence
uniform on compact parameter intervals.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

namespace Dilation
open WeakEnergy
variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

/-- Euler derivative on the nonzero set, assigned zero on its complement. -/
def radial (u : E → ℝ) (x : E) := ⟪grad u x,x⟫_ℝ

theorem measurable_radial {u : E → ℝ} (h : Continuous u) : Measurable (radial u) := by
  have c : Continuous (fun p : E × E => ⟪p.1,p.2⟫_ℝ) := continuous_fst.inner continuous_snd
  exact c.measurable.comp ((measurable_grad h).prodMk measurable_id)

omit [μ.IsAddHaarMeasure] in
theorem radial_loc {u : E → ℝ} (h : Continuous u)
    (hi : LocallyIntegrable (fun x => ‖grad u x‖^2) μ) :
    LocallyIntegrable (fun x => radial u x ^ 2) μ := by
  apply locallyIntegrable_iff.mpr
  intro K hK
  have g := (hi.integrableOn_isCompact hK).mul_continuousOn
    (continuous_norm.pow 2).continuousOn hK
  apply Integrable.mono' g (((measurable_radial h).pow_const 2).aestronglyMeasurable)
  filter_upwards with x
  rw [Real.norm_of_nonneg (sq_nonneg _),← mul_pow]
  exact sq_le_sq.mpr ((abs_real_inner_le_norm _ _).trans (le_abs_self _))

omit [FiniteDimensional ℝ E] [BorelSpace E] [μ.IsAddHaarMeasure] [InnerProductSpace ℝ E] [NormedAddCommGroup E] in
theorem mul_sq_integrable {g f : E → ℝ} (hg : AEStronglyMeasurable g μ)
    (hf : AEStronglyMeasurable f μ) (ig : Integrable (fun x => g x^2) μ)
    (if' : Integrable (fun x => f x^2) μ) : Integrable (fun x => g x * f x) μ := by
  apply (ig.add if').mono' (hg.mul hf)
  filter_upwards with x
  simp only [Real.norm_eq_abs,Pi.mul_apply,Pi.add_apply,abs_mul]
  nlinarith [sq_nonneg (|g x|-|f x|),sq_abs (g x),sq_abs (f x),
    mul_nonneg (abs_nonneg (g x)) (abs_nonneg (f x))]

private def diff (u : E → ℝ) (a : ℝ) (y : E) :=
  radial u y - fderiv ℝ (cut a ∘ u) y y

omit [MeasurableSpace E] [BorelSpace E] in
private theorem diff_sq {u : E → ℝ} (h : Continuous u)
    (hr : ContDiffOn ℝ 1 u {x | u x ≠ 0}) {a : ℝ} (ha : 0 < a) (y : E) :
    diff u a y ^ 2 ≤ radial u y ^ 2 ∧ (2*a ≤ |u y| → diff u a y = 0) := by
  have he := (cut_comp h hr ha).2 y
  have eq : diff u a y = (1 - slope a (u y)) * radial u y := by
    rw [diff,he]
    change radial u y - slope a (u y) * radial u y = _
    ring
  obtain ⟨h₀,h₁,_,hc⟩ := cut_bounds ha (u y)
  rw [eq,mul_pow]
  exact ⟨mul_le_of_le_one_left (sq_nonneg _) (by nlinarith),
    fun hy => by rw [hc hy,sub_self,zero_mul]⟩

private theorem diff_meas {u : E → ℝ} (h : Continuous u)
    (hr : ContDiffOn ℝ 1 u {x | u x ≠ 0}) {a : ℝ} (ha : 0 < a) :
    Measurable (diff u a) :=
  (measurable_radial h).sub (((cut_comp h hr ha).1.continuous_fderiv le_rfl).clm_apply
    continuous_id).measurable

omit [μ.IsAddHaarMeasure] in
private theorem diff_local_limit {u : E → ℝ} (h : Continuous u)
    (hr : ContDiffOn ℝ 1 u {x | u x ≠ 0})
    (hi : LocallyIntegrable (fun x => radial u x ^ 2) μ) {K : Set E} (hK : IsCompact K) :
    Tendsto (fun a : ℝ => ∫ y in K, diff u a y ^ 2 ∂μ) (𝓝[>] 0) (𝓝 0) := by
  conv_rhs => rw [← integral_zero E ℝ (μ := μ.restrict K)]
  refine tendsto_integral_filter_of_dominated_convergence (fun y => radial u y ^ 2)
    ?_ ?_ (hi.integrableOn_isCompact hK) ?_
  · filter_upwards [self_mem_nhdsWithin] with a ha
    exact ((diff_meas h hr ha).pow_const 2).aestronglyMeasurable
  · filter_upwards [self_mem_nhdsWithin] with a ha
    exact Eventually.of_forall fun y => by
      rw [Real.norm_of_nonneg (sq_nonneg _)]
      exact (diff_sq h hr ha y).1
  · filter_upwards with y
    apply tendsto_const_nhds.congr'
    by_cases hy : u y = 0
    · filter_upwards [self_mem_nhdsWithin] with a ha
      have hh := (diff_sq h hr ha y).1
      have hz : radial u y = 0 := by simp [radial,grad,hy]
      rw [hz] at hh
      exact le_antisymm (sq_nonneg _) (by simpa using hh)
    · filter_upwards [self_mem_nhdsWithin, (gt_mem_nhds
        (half_pos (abs_pos.mpr hy))).filter_mono (nhdsWithin_le_nhds (s := Ioi (0:ℝ)))] with a ha hsmall
      rw [(diff_sq h hr ha y).2 (by linarith),sq,zero_mul]

/-- The Euler derivative evaluated along the dilation. -/
def rate (u : E → ℝ) (t : ℝ) (x : E) := radial u (Real.exp t • x)

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
private theorem scaled_mem {t T : ℝ} (ht : t ≤ T) (x : E) (hx : x ∈ closedBall (0:E) 1) :
    Real.exp t • x ∈ closedBall (0:E) (Real.exp T) := by
  rw [mem_closedBall_zero_iff, norm_smul, Real.norm_of_nonneg (Real.exp_pos _).le]
  exact (mul_le_of_le_one_right (Real.exp_pos _).le
    (mem_closedBall_zero_iff.mp hx)).trans (Real.exp_le_exp.mpr ht)

theorem scale_unit {f : E → ℝ} (hi : LocallyIntegrable f μ) (t : ℝ) :
    IntegrableOn (fun x => f (Real.exp t • x)) (closedBall 0 1) μ :=
  scale_integrableOn μ (isCompact_closedBall _ _) _ (Real.exp_pos t).ne'
    (isCompact_closedBall _ _) (scaled_mem (le_refl t))
    (hi.integrableOn_isCompact (isCompact_closedBall _ _))

theorem rate_sq {u : E → ℝ} (hi : LocallyIntegrable (fun x => radial u x ^ 2) μ) (t : ℝ) :
    IntegrableOn (fun x => rate u t x ^ 2) (closedBall 0 1) μ := scale_unit μ hi t

theorem rate_meas {u : E → ℝ} (h : Continuous u) (t : ℝ) : Measurable (rate u t) :=
  (measurable_radial h).comp ((continuous_const (y := Real.exp t)).smul continuous_id).measurable

open scoped Pointwise in
private theorem scale_bound {f : E → ℝ} {t T : ℝ} (ht : t ∈ Ioo (T-1) (T+1))
    (hp : ∀ x, 0 ≤ f x) (hi : IntegrableOn f (closedBall 0 (Real.exp (T+1))) μ) :
    (∫ x in closedBall (0:E) 1, f (Real.exp t • x) ∂μ) ≤
      (Real.exp (T-1)^Module.finrank ℝ E)⁻¹ *
      ∫ y in closedBall 0 (Real.exp (T+1)), f y ∂μ := by
  rw [μ.setIntegral_comp_smul f _ (Real.exp_pos t).ne',smul_eq_mul,
    abs_of_pos (by positivity)]
  apply mul_le_mul _ _ (integral_nonneg hp) (by positivity)
  · rw [← one_div,← one_div]
    exact one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀
      (Real.exp_pos _).le (Real.exp_le_exp.mpr ht.1.le) _)
  · apply setIntegral_mono_set hi (Eventually.of_forall hp)
    apply Eventually.of_forall
    rintro _ ⟨x,hx,rfl⟩
    exact scaled_mem ht.2.le x hx

omit [FiniteDimensional ℝ E] [BorelSpace E] [μ.IsAddHaarMeasure] [InnerProductSpace ℝ E]
    [NormedAddCommGroup E] in
private theorem young_integral {g d : E → ℝ} (ig : Integrable (fun x => g x ^ 2) μ)
    (id : Integrable (fun x => d x ^ 2) μ) {δ : ℝ} (hδ : 0 < δ) :
    ‖∫ x, g x * d x ∂μ‖ ≤ δ * (∫ x, g x^2 ∂μ) + δ⁻¹ * (∫ x, d x^2 ∂μ) := by
  rw [← integral_const_mul,← integral_const_mul,← integral_add (ig.const_mul _) (id.const_mul _)]
  apply norm_integral_le_of_norm_le ((ig.const_mul _).add (id.const_mul _))
  filter_upwards with x
  rw [Real.norm_eq_abs,abs_mul]
  simp only [Pi.add_apply]
  apply (mul_le_mul_iff_right₀ hδ).mp
  rw [mul_add,← mul_assoc δ δ⁻¹, mul_inv_cancel₀ hδ.ne']
  nlinarith [sq_nonneg (δ * |g x| - |d x|), sq_nonneg (δ * |g x| + |d x|),
    congrArg (fun t => δ^2 * t) (sq_abs (g x)),sq_abs (d x)]

/-- Tests on the unit ball. The factor g may be a radial derivative
at a fixed scale, so we ask for its L² bound instead of continuity. -/
structure Test (g : E → ℝ) : Prop where
  meas : Measurable g
  sq : IntegrableOn (fun x => g x^2) (closedBall 0 1) μ
  supp : ∀ x, 1 < ‖x‖ → g x = 0

theorem Test.int {g : E → ℝ} (h : Test μ g) : IntegrableOn g (closedBall 0 1) μ := by
  have hc : IntegrableOn (fun _ : E => (1:ℝ)) (closedBall 0 1) μ :=
    continuous_const.continuousOn.integrableOn_compact (isCompact_closedBall _ _)
  apply (h.sq.add hc).mono' h.meas.aestronglyMeasurable
  filter_upwards with x
  simp only [Pi.add_apply,Real.norm_eq_abs]
  nlinarith [sq_nonneg (|g x|-1), sq_abs (g x)]

private theorem small_delta (J : ℝ) {ε : ℝ} (he : 0 < ε) :
    ∃ δ > 0, δ * J < ε / 2 := by
  have h : Tendsto (fun d : ℝ => d * J) (𝓝[>] 0) (𝓝 0) := by
    simpa using ((continuousAt_id (x := (0:ℝ))).mul
      (continuousAt_const (y := J))).continuousWithinAt (s := Ioi (0:ℝ)) |>.tendsto
  exact (eventually_mem_nhdsWithin.and (h.eventually (gt_mem_nhds (half_pos he)))).exists

set_option maxHeartbeats 325000 in
private theorem derivative_uniform {u g : E → ℝ} (h : Continuous u)
    (hr : ContDiffOn ℝ 1 u {x | u x ≠ 0})
    (hi : LocallyIntegrable (fun x => radial u x ^ 2) μ) (hg : Test μ g) (T : ℝ) :
    TendstoUniformlyOn
      (fun a s : ℝ => ∫ x in closedBall (0:E) 1, g x *
        fderiv ℝ (cut a ∘ u) (Real.exp s • x) (Real.exp s • x) ∂μ)
      (fun s => ∫ x in closedBall (0:E) 1, g x * rate u s x ∂μ)
      (𝓝[>] 0) (Ioo (T-1) (T+1)) := by
  let K := closedBall (0:E) 1
  let L := closedBall (0:E) (Real.exp (T+1))
  have hK : IsCompact K := isCompact_closedBall _ _
  have hL : IsCompact L := isCompact_closedBall _ _
  let C := (Real.exp (T-1) ^ Module.finrank ℝ E)⁻¹
  rw [Metric.tendstoUniformlyOn_iff]
  intro ε hε
  obtain ⟨δ,hδ,he⟩ := small_delta (∫ x in K, g x^2 ∂μ) hε
  have hlim : Tendsto (fun a => δ⁻¹ * (C * ∫ y in L, diff u a y ^ 2 ∂μ))
      (𝓝[>] 0) (𝓝 0) := by
    simpa only [mul_zero] using (((diff_local_limit μ h hr hi hL).const_mul C).const_mul δ⁻¹)
  filter_upwards [self_mem_nhdsWithin, hlim.eventually (gt_mem_nhds (half_pos hε))] with a ha ha'
  intro t ht
  let d (x : E) := diff u a (Real.exp t • x)
  have hdi : IntegrableOn (fun y => diff u a y ^ 2) L μ := by
    apply Integrable.mono' (hi.integrableOn_isCompact hL)
      (((diff_meas h hr ha).pow_const 2).aestronglyMeasurable)
    filter_upwards with y
    rw [Real.norm_of_nonneg (sq_nonneg _)]
    exact (diff_sq h hr ha y).1
  have hdi' : IntegrableOn (fun x => d x ^ 2) K μ :=
    scale_integrableOn μ (g := fun y => diff u a y ^ 2) hK (Real.exp t) (Real.exp_pos _).ne' hL (scaled_mem ht.2.le) hdi
  have hdu := (cut_comp h hr ha).1.continuous_fderiv le_rfl
  have heval : Continuous (fun x : E => Real.exp t • x) := continuous_const.smul continuous_id
  have hg1 := mul_sq_integrable (μ.restrict K) (g := g) (f := rate u t) hg.meas.aestronglyMeasurable
    (rate_meas h t).aestronglyMeasurable hg.sq (rate_sq μ hi t)
  have hg2 : IntegrableOn (fun x => g x * fderiv ℝ (cut a ∘ u)
      (Real.exp t • x) (Real.exp t • x)) K μ :=
    (hg.int μ).mul_continuousOn ((hdu.comp heval).clm_apply heval).continuousOn hK
  rw [dist_eq_norm, ← integral_sub hg1 hg2]
  simp only [← mul_sub]
  apply lt_of_le_of_lt (young_integral (μ.restrict K) (g := g) (d := d) hg.sq hdi' hδ)
  have hb : (∫ x in K, d x ^ 2 ∂μ) ≤ C * ∫ y in L, diff u a y ^ 2 ∂μ :=
    scale_bound μ (f := fun y => diff u a y ^ 2) ht (fun _ => sq_nonneg _) hdi
  exact lt_of_lt_of_eq (add_lt_add he
    ((mul_le_mul_of_nonneg_left hb (inv_nonneg.mpr hδ.le)).trans_lt ha')) (add_halves _)

private theorem value_limit {u g : E → ℝ} (h : Continuous u) (hg : Test μ g) (t : ℝ) :
    Tendsto (fun a : ℝ => ∫ x in closedBall (0:E) 1, g x * cut a (u (Real.exp t • x)) ∂μ)
      (𝓝[>] 0) (𝓝 (∫ x in closedBall (0:E) 1, g x * u (Real.exp t • x) ∂μ)) := by
  have heval : Continuous (fun x : E => Real.exp t • x) := continuous_const.smul continuous_id
  have hK : IsCompact (closedBall (0:E) 1) := isCompact_closedBall _ _
  have ig := hg.int μ
  refine tendsto_integral_filter_of_dominated_convergence
    (fun x => ‖g x‖ * |u (Real.exp t • x)|) ?_ ?_
    ((show IntegrableOn (fun x => ‖g x‖) (closedBall 0 1) μ from ig.norm).mul_continuousOn (h.comp heval).abs.continuousOn hK) ?_
  · filter_upwards [self_mem_nhdsWithin] with a ha
    exact (ig.mul_continuousOn
      ((cut_smooth ha).continuous.comp (h.comp heval)).continuousOn hK).aestronglyMeasurable
  · filter_upwards [self_mem_nhdsWithin] with a ha
    filter_upwards with x
    rw [norm_mul,Real.norm_eq_abs (cut _ _)]
    have hb := cut_bounds ha (u (Real.exp t • x))
    exact mul_le_mul_of_nonneg_left
      (hb.2.2.1.trans (mul_le_of_le_one_left (abs_nonneg _) hb.2.1)) (norm_nonneg _)
  · filter_upwards with x
    apply Tendsto.const_mul
    rw [Metric.tendsto_nhds]
    intro ε he
    filter_upwards [self_mem_nhdsWithin,
      (gt_mem_nhds (half_pos he)).filter_mono (nhdsWithin_le_nhds (s := Ioi (0:ℝ)))] with a ha ha'
    rw [Real.dist_eq]
    exact (cut_error ha _).trans_lt (by linarith)

/-- The weak Euler derivative can be paired with every L² test of compact
support in the unit ball. No exchange of limits at a moving wall is assumed. -/
theorem pair_derivative {u g : E → ℝ} (h : Continuous u)
    (hr : ContDiffOn ℝ 1 u {x | u x ≠ 0})
    (hi : LocallyIntegrable (fun x => radial u x ^ 2) μ) (hg : Test μ g) (t : ℝ) :
    HasDerivAt (fun s : ℝ => ∫ x, g x * u (Real.exp s • x) ∂μ)
      (∫ x, g x * rate u t x ∂μ) t := by
  have he (f : E → ℝ) : (∫ x, g x * f x ∂μ) =
      ∫ x in closedBall (0:E) 1, g x * f x ∂μ := by
    symm
    apply setIntegral_eq_integral_of_forall_compl_eq_zero
    intro x hx
    rw [hg.supp x (not_le.mp (mt mem_closedBall_zero_iff.mpr hx)),zero_mul]
  have hq (s : ℝ) := he (fun x => u (Real.exp s • x))
  simp_rw [hq,he (rate u t)]
  refine hasDerivAt_of_tendstoUniformlyOn
    (f := fun a s => ∫ x in closedBall (0:E) 1, g x * cut a (u (Real.exp s • x)) ∂μ)
    isOpen_Ioo (derivative_uniform μ h hr hi hg t) ?_ (fun s _ => value_limit μ h hg s)
    ⟨by linarith,by linarith⟩
  filter_upwards [self_mem_nhdsWithin] with a ha
  exact fun s _ => smooth_pair μ (isCompact_closedBall _ _) (hg.int μ) (cut_comp h hr ha).1 s

end Dilation
end Schiffer
