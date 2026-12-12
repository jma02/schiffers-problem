import Mathlib.Analysis.InnerProductSpace.Laplacian
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.Calculus.LineDeriv.IntegrationByParts
import Mathlib.MeasureTheory.Constructions.HaarToSphere
import Mathlib.Analysis.Complex.Basic

/-! # Testing the exterior Helmholtz equation against radial and angular functions -/

namespace Schiffer.Rellich
open MeasureTheory MeasureTheory.Measure Set Filter InnerProductSpace Metric
open scoped Topology RealInnerProductSpace
noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

def moment {l : ℕ} (a : Fin l → E) (u : E → ℂ) (r : ℝ) : ℂ :=
  ∫ ω : sphere (0:E) 1, (∏ j, ⟪a j, (ω:E)⟫_ℝ) • u (r • (ω:E)) ∂μ.toSphere

private theorem integral_dir_zero {w : E → ℂ} (hw : ContDiff ℝ 1 w)
    (hc : HasCompactSupport w) (v : E) : (∫ x, fderiv ℝ w x v ∂μ) = 0 := by
  have hi : Integrable (fun x => fderiv ℝ w x v) μ :=
    ((hw.continuous_fderiv le_rfl).clm_apply continuous_const).integrable_of_hasCompactSupport
      (hc.fderiv_apply ℝ v)
  have h := integral_smul_fderiv_eq_neg_fderiv_smul_of_integrable (μ := μ)
    (f := fun _ : E => (1:ℝ)) (g := w) (v := v)
    (by simp) (by simpa using hi) (by simpa using hw.continuous.integrable_of_hasCompactSupport hc)
    (differentiable_const _) (hw.differentiable le_rfl)
  simpa using h

private def dir {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (f : E → F) (v : E) (x : E) : F :=
  fderiv ℝ f x v

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
private theorem dir_smooth {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    {f : E → F} {x : E} (hf : ContDiffAt ℝ 2 f x) (v : E) : ContDiffAt ℝ 1 (dir f v) x :=
  (hf.fderiv_right (by decide)).clm_apply contDiffAt_const

omit [MeasurableSpace E] [BorelSpace E] in
private theorem sum_dir_dir {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    {f : E → F} {x : E} (hf : ContDiffAt ℝ 2 f x) :
    ∑ i, dir (dir f (stdOrthonormalBasis ℝ E i)) (stdOrthonormalBasis ℝ E i) x = laplacian f x := by
  rw [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis]
  apply Finset.sum_congr rfl
  intro i _
  change (fderiv ℝ (fun y => fderiv ℝ f y _) x) _ = _
  rw [fderiv_clm_apply ((hf.fderiv_right (by decide : (1 : WithTop ℕ∞)+1 ≤ 2)).differentiableAt le_rfl)
    (differentiableAt_const _), iteratedFDeriv_two_apply]
  simp

/-- Green's second identity applied to a test compactly supported in the fluid.
No boundary term from the obstacle occurs. -/
theorem helmholtz_test {U : Set E} (hU : IsOpen U) {u : E → ℂ}
    (hu : ContDiffOn ℝ 2 u U) {k : ℝ} (he : ∀ x ∈ U, laplacian u x = -(k^2) • u x)
    {φ : E → ℝ} (hf : ContDiff ℝ 2 φ) (hc : HasCompactSupport φ) (hs : tsupport φ ⊆ U) :
    Integrable (fun x => (laplacian φ x + k^2 * φ x) • u x) μ ∧
    (∫ x, (laplacian φ x + k^2 * φ x) • u x ∂μ) = 0 := by
  let b := stdOrthonormalBasis ℝ E
  let J (i : Fin (Module.finrank ℝ E)) (x : E) := dir φ (b i) x • u x - φ x • dir u (b i) x
  have hJzero (i) {x : E} (hx : x ∉ tsupport φ) : J i =ᶠ[𝓝 x] 0 := by
    have hz := notMem_tsupport_iff_eventuallyEq.mp hx
    filter_upwards [hz, hz.fderiv (𝕜 := ℝ)] with y hy hyd
    simp [J, dir, hy, hyd]
  have hJ (i) : ContDiff ℝ 1 (J i) := by
    apply contDiff_iff_contDiffAt.mpr
    intro x
    by_cases hx : x ∈ U
    · have hux := (hu x hx).contDiffAt (hU.mem_nhds hx)
      exact ((dir_smooth hf.contDiffAt _).smul (hux.of_le (by decide))).sub
        ((hf.contDiffAt.of_le (by decide)).smul (dir_smooth hux _))
    · exact (contDiffAt_const (c := (0:ℂ))).congr_of_eventuallyEq (hJzero i (fun h => hx (hs h)))
  have hcJ (i) : HasCompactSupport (J i) := hc.mono' fun x hx => by
    by_contra h
    exact hx ((hJzero i h).self_of_nhds)
  have hiJ (i) : Integrable (dir (J i) (b i)) μ :=
    (((hJ i).continuous_fderiv le_rfl).clm_apply continuous_const).integrable_of_hasCompactSupport
      ((hcJ i).fderiv_apply ℝ _)
  have hid (x : E) : (laplacian φ x + k^2 * φ x) • u x = ∑ i, dir (J i) (b i) x := by
    by_cases hx : x ∈ U
    · have hux := (hu x hx).contDiffAt (hU.mem_nhds hx)
      have hstep (i) : dir (J i) (b i) x =
          dir (dir φ (b i)) (b i) x • u x - φ x • dir (dir u (b i)) (b i) x := by
        have h₁ := ((dir_smooth hf.contDiffAt (b i)).differentiableAt le_rfl).hasFDerivAt.smul
          (hux.differentiableAt (by decide)).hasFDerivAt
        have h₂ := (hf.differentiable (by decide) x).hasFDerivAt.smul
          ((dir_smooth hux (b i)).differentiableAt le_rfl).hasFDerivAt
        change (fderiv ℝ (dir φ (b i) • u - φ • dir u (b i)) x) (b i) = _
        rw [(h₁.sub h₂).fderiv]
        simp [dir, add_comm]
      simp_rw [hstep]
      rw [Finset.sum_sub_distrib, ← Finset.sum_smul, ← Finset.smul_sum,
        sum_dir_dir hf.contDiffAt, sum_dir_dir hux, he x hx]
      simp [add_smul, mul_comm, mul_left_comm]
    · have hxφ : x ∉ tsupport φ := fun h => hx (hs h)
      have hz := notMem_tsupport_iff_eventuallyEq.mp hxφ
      have hz2 := hz.iteratedFDeriv ℝ 2
      have hd (i) : dir (J i) (b i) x = 0 := by simp [dir, (hJzero i hxφ).fderiv_eq]
      have hl : laplacian φ x = 0 := by
        rw [(laplacian_congr_nhds hz).self_of_nhds]
        simp [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis, iteratedFDeriv_two_apply]
      simp [hl, hz.self_of_nhds, hd]
  simp_rw [hid]
  refine ⟨integrable_finset_sum _ (fun i _ => hiJ i), ?_⟩
  rw [integral_finset_sum _ (fun i _ => hiJ i)]
  exact Finset.sum_eq_zero fun i _ => integral_dir_zero μ (hJ i) (hcJ i) _

section Radial
omit [MeasurableSpace E] [BorelSpace E]

omit [FiniteDimensional ℝ E] in
private theorem dir_norm {x : E} (hx : x ≠ 0) (v : E) :
    dir norm v x = ⟪v,x⟫_ℝ / ‖x‖ := by
  have hn := (contDiffAt_norm (n := 1) ℝ hx).differentiableAt le_rfl
  have he : (fun y : E => ‖y‖ * ‖y‖) = (fun y => ⟪y,y⟫_ℝ) := by
    ext y
    rw [real_inner_self_eq_norm_sq, sq]
  have H := congrArg (fun f : E → ℝ => fderiv ℝ f x v) he
  dsimp only at H
  have Hinner := fderiv_inner_apply ℝ (x := x) (f := id) (g := id)
    differentiableAt_id differentiableAt_id v
  simp only [id_eq, fderiv_id, ContinuousLinearMap.id_apply] at Hinner
  rw [fderiv_fun_mul hn hn, Hinner] at H
  simp [← real_inner_comm v x] at H
  apply (eq_div_iff (norm_ne_zero_iff.mpr hx)).mpr
  dsimp [dir]
  rw [← real_inner_comm v x]
  linarith

omit [FiniteDimensional ℝ E] in
private theorem dir_radial {h : ℝ → ℝ} {x : E} (hx : x ≠ 0) (v : E)
    (dh : DifferentiableAt ℝ h ‖x‖) :
    dir (h ∘ norm) v x = deriv h ‖x‖ / ‖x‖ * ⟪v,x⟫_ℝ := by
  have hn := (contDiffAt_norm (n := 1) ℝ hx).differentiableAt le_rfl
  change fderiv ℝ (h ∘ norm) x v = _
  rw [(dh.hasDerivAt.comp_hasFDerivAt x hn.hasFDerivAt).fderiv]
  simp only [ContinuousLinearMap.smul_apply, smul_eq_mul]
  change deriv h ‖x‖ * dir norm v x = _
  rw [dir_norm hx]
  ring

omit [FiniteDimensional ℝ E] in
private theorem dir_mul {f g : E → ℝ} {x : E} (hf : DifferentiableAt ℝ f x)
    (hg : DifferentiableAt ℝ g x) (v : E) :
    dir (fun y => f y * g y) v x = dir f v x * g x + f x * dir g v x := by
  simp only [dir, fderiv_fun_mul hf hg, ContinuousLinearMap.add_apply,
    ContinuousLinearMap.smul_apply, smul_eq_mul]
  ring

private theorem radial_test_laplacian (p : E → ℝ) (hp : ContDiff ℝ 2 p) {l : ℕ}
    (heuler : ∀ x, fderiv ℝ p x x = l*p x)
    {h : ℝ → ℝ} (hh : ContDiff ℝ 2 h) {x : E} (hx : x ≠ 0) :
    laplacian (fun y => h ‖y‖ * p y) x =
      (deriv (deriv h) ‖x‖ +
        (2*(l:ℝ) + Module.finrank ℝ E - 1)/‖x‖ * deriv h ‖x‖) * p x +
        h ‖x‖ * laplacian p x := by
  let b := stdOrthonormalBasis ℝ E
  let f : E → ℝ := h ∘ norm
  let A := fun r => deriv h r / r
  have hn := (contDiffAt_norm (n := 2) ℝ hx)
  have hfx {y : E} (hy : y ≠ 0) : ContDiffAt ℝ 2 f y := hh.contDiffAt.comp _ (contDiffAt_norm ℝ hy)
  have hder : ContDiff ℝ 1 (deriv h) := (contDiff_succ_iff_deriv.mp hh).2.2
  have hA : HasDerivAt A ((deriv (deriv h) ‖x‖ * ‖x‖ - deriv h ‖x‖) / ‖x‖^2) ‖x‖ := by
    simpa [A] using ((hder.differentiable le_rfl ‖x‖).hasDerivAt.fun_div
      (hasDerivAt_id ‖x‖) (norm_ne_zero_iff.mpr hx))
  have hB (v : E) : dir (dir f v) v x = deriv A ‖x‖ / ‖x‖ * ⟪v,x⟫_ℝ ^ 2 + A ‖x‖ * ‖v‖^2 := by
    have hloc : dir f v =ᶠ[𝓝 x] fun y => (A ∘ norm) y * (innerSL ℝ v) y := by
      filter_upwards [isOpen_ne.mem_nhds hx] with y hy using dir_radial hy v (hh.differentiable (by decide) _)
    change fderiv ℝ (dir f v) x v = _
    rw [hloc.fderiv_eq]
    change dir (fun y => (A ∘ norm) y * (innerSL ℝ v) y) v x = _
    rw [dir_mul (hA.differentiableAt.comp x (hn.differentiableAt (by decide))) (innerSL ℝ v).differentiableAt,
      dir_radial hx v hA.differentiableAt]
    have hv : dir (innerSL ℝ v) v x = ‖v‖^2 := by
      change fderiv ℝ (innerSL ℝ v) x v = _
      rw [(innerSL ℝ v).fderiv]
      exact real_inner_self_eq_norm_sq v
    rw [hv]
    simp [pow_two, mul_assoc]
  have hstep (i) : dir (dir (fun y => f y*p y) (b i)) (b i) x =
      dir (dir f (b i)) (b i) x * p x + 2*(dir f (b i) x * dir p (b i) x) +
      f x * dir (dir p (b i)) (b i) x := by
    let v := b i
    have hloc : dir (fun y => f y*p y) v =ᶠ[𝓝 x] fun y => dir f v y * p y + f y * dir p v y := by
      filter_upwards [isOpen_ne.mem_nhds hx] with y hy using
        dir_mul ((hfx hy).differentiableAt (by decide)) (hp.differentiable (by decide) y) v
    let f₁ := (dir_smooth (hfx hx) v).differentiableAt le_rfl
    let p₁ := (dir_smooth (hp.contDiffAt (x:=x)) v).differentiableAt le_rfl
    have fx := (hfx hx).differentiableAt (by decide)
    have px := hp.differentiable (by decide) x
    change fderiv ℝ (dir (fun y => f y*p y) v) x v = _
    rw [hloc.fderiv_eq, fderiv_fun_add (f₁.fun_mul px) (fx.fun_mul p₁)]
    simp only [ContinuousLinearMap.add_apply]
    change dir (fun y => dir f v y * p y) v x + dir (fun y => f y * dir p v y) v x = _
    rw [dir_mul f₁ px, dir_mul fx p₁]
    ring
  have hsum : ∑ i, dir (dir f (b i)) (b i) x =
      deriv (deriv h) ‖x‖ + ((Module.finrank ℝ E:ℝ)-1)/‖x‖ * deriv h ‖x‖ := by
    simp_rw [hB, b.norm_eq_one, one_pow, mul_one, Finset.sum_add_distrib, ← Finset.mul_sum]
    have hparse : ∑ i, ⟪b i,x⟫_ℝ^2 = ‖x‖^2 := by
      simpa only [Real.norm_eq_abs, sq_abs] using b.sum_sq_norm_inner_right x
    rw [hparse, hA.deriv]
    simp [A]
    field_simp [norm_ne_zero_iff.mpr hx]
    ring
  have hsum' : ∑ i, dir f (b i) x * dir p (b i) x = deriv h ‖x‖/‖x‖ * (l*p x) := by
    simp_rw [show ∀ i, dir f (b i) x = deriv h ‖x‖ / ‖x‖ * ⟪b i,x⟫_ℝ from
      fun i => dir_radial hx _ (hh.differentiable (by decide) _), mul_assoc, ← Finset.mul_sum]
    congr 1
    rw [← heuler]
    have he := congrArg (fderiv ℝ p x) (b.sum_repr x)
    simpa [dir, OrthonormalBasis.repr_apply_apply] using he
  change laplacian (fun z => f z * p z) x = _
  rw [← sum_dir_dir ((hfx hx).mul hp.contDiffAt)]
  change ∑ i, dir (dir (fun y => f y*p y) (b i)) (b i) x = _
  simp_rw [hstep]
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.mul_sum, ← Finset.mul_sum,
    hsum, hsum', sum_dir_dir hp.contDiffAt]
  dsimp only [f, Function.comp_apply]
  ring

end Radial

/-- Polar Fubini formula for a general integrable scalar or vector field.
The normalization of the angular measure is the one induced by μ. -/
theorem integral_polar [Nontrivial E] {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    {f : E → F} (hf : Integrable f μ) :
    (∫ x, f x ∂μ) = ∫ r in Ioi (0:ℝ), r^(Module.finrank ℝ E - 1) •
        ∫ ω : sphere (0:E) 1, f (r • (ω:E)) ∂μ.toSphere := by
  let e := homeomorphUnitSphereProd E
  let G : sphere (0:E) 1 × Ioi (0:ℝ) → F := fun z => f (z.2.1 • z.1.1)
  have hcomp : G ∘ e = f ∘ Subtype.val := by
    funext x
    change f ((e.symm (e x) : ({0}ᶜ : Set E)) : E) = _
    rw [e.symm_apply_apply]
    rfl
  have he := μ.measurePreserving_homeomorphUnitSphereProd
  have hi := (he.integrable_comp_emb (Homeomorph.measurableEmbedding _) (g := G)).mp
  have hG : Integrable G _ := hi (by
    change Integrable (G ∘ e) _
    rw [hcomp, ← integrableOn_iff_comap_subtypeVal (measurableSet_singleton (0:E)).compl]
    exact hf.integrableOn)
  calc
    (∫ x, f x ∂μ) = ∫ x : ({0}ᶜ : Set E), (G ∘ e) x ∂μ.comap Subtype.val := by
      rw [hcomp]
      simp only [Function.comp_apply]
      rw [integral_subtype_comap (measurableSet_singleton (0:E)).compl f, restrict_compl_singleton]
    _ = ∫ z, G z ∂μ.toSphere.prod (volumeIoiPow (Module.finrank ℝ E-1)) :=
      he.integral_comp (Homeomorph.measurableEmbedding _) G
    _ = ∫ r : Ioi (0:ℝ), (∫ ω, f (r.1 • (ω:E)) ∂μ.toSphere)
          ∂volumeIoiPow (Module.finrank ℝ E-1) := integral_prod_symm G hG
    _ = _ := by
      simp only [volumeIoiPow, ENNReal.ofReal]
      rw [integral_withDensity_eq_integral_smul, integral_subtype_comap measurableSet_Ioi
        (fun r : ℝ => Real.toNNReal (r^(Module.finrank ℝ E-1)) •
          ∫ ω : sphere (0:E) 1, f (r • (ω:E)) ∂μ.toSphere)]
      · apply setIntegral_congr_fun measurableSet_Ioi
        intro r hr
        dsimp only
        rw [NNReal.smul_def, Real.coe_toNNReal _ (pow_nonneg hr.le _)]
      · exact (measurable_subtype_coe.pow_const _).real_toNNReal


omit [MeasurableSpace E] [BorelSpace E] in
private theorem continuous_laplacian {p : E → ℝ} (hp : ContDiff ℝ 2 p) : Continuous (laplacian p) := by
  have hi (v : E) : Continuous (dir (dir p v) v) := by
    have h : ContDiff ℝ 1 (dir p v) := contDiff_iff_contDiffAt.mpr fun _ => dir_smooth hp.contDiffAt _
    exact (h.continuous_fderiv le_rfl).clm_apply continuous_const
  have he : laplacian p = fun x => ∑ i, dir (dir p (stdOrthonormalBasis ℝ E i)) (stdOrthonormalBasis ℝ E i) x :=
    funext fun _ => (sum_dir_dir hp.contDiffAt).symm
  rw [he]
  exact continuous_finset_sum _ fun _ _ => hi _

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
private theorem homogeneous_euler {p : E → ℝ} (hp : ContDiff ℝ 2 p) {l : ℕ}
    (hh : ∀ r : ℝ, ∀ x, p (r • x) = r^l * p x) (x : E) : fderiv ℝ p x x = l*p x := by
  have hleft := (hp.differentiable (by decide) ((1:ℝ) • x)).hasFDerivAt.comp_hasDerivAt 1
    ((hasDerivAt_id (1:ℝ)).smul_const x)
  have hright := (hasDerivAt_pow l (1:ℝ)).mul_const (p x)
  have he : (p ∘ (fun r : ℝ => r • x)) = fun r => r^l * p x := funext fun r => hh r x
  change HasDerivAt (p ∘ (fun r : ℝ => r • x)) _ _ at hleft
  rw [he] at hleft
  simpa using hleft.unique hright

/-- The radial weak equation for a degree-l homogeneous angular test.
The lower moments occur through the angular mean of its Euclidean Laplacian. -/
theorem homogeneous_moment_weak [Nontrivial E] {R k : ℝ} (hR : 0 < R)
    {u : E → ℂ} (hu : Continuous u) (hreg : ContDiffOn ℝ 2 u {x | R < ‖x‖})
    (hpde : ∀ x, R < ‖x‖ → laplacian u x = -(k^2) • u x)
    {p : E → ℝ} (hp : ContDiff ℝ 2 p) {l : ℕ}
    (hh : ∀ r : ℝ, ∀ x, p (r • x) = r^l * p x)
    (hlow : ∀ r > R, (∫ ω : sphere (0:E) 1, laplacian p (r • (ω:E)) • u (r • (ω:E)) ∂μ.toSphere) = 0)
    {h : ℝ → ℝ} (hhreg : ContDiff ℝ 2 h) (hhc : HasCompactSupport h) (hs : tsupport h ⊆ Ioi R) :
    (∫ r in Ioi (0:ℝ), r^(Module.finrank ℝ E-1+l) •
      ((deriv (deriv h) r + (2*(l:ℝ)+Module.finrank ℝ E-1)/r*deriv h r + k^2*h r) •
      ∫ ω : sphere (0:E) 1, p (ω:E) • u (r • (ω:E)) ∂μ.toSphere)) = 0 := by
  let φ := fun x : E => h ‖x‖ * p x
  have hpre : tsupport φ ⊆ norm ⁻¹' tsupport h := by
    apply closure_minimal _ (isClosed_closure.preimage continuous_norm)
    intro x hx
    exact subset_closure (fun h0 => hx (by simp [φ, h0]))
  have hU : tsupport φ ⊆ {x | R < ‖x‖} := fun _ hx => hs (hpre hx)
  have hφreg : ContDiff ℝ 2 φ := by
    apply contDiff_iff_contDiffAt.mpr
    intro x
    by_cases hx : x = 0
    · have hxs : x ∉ tsupport φ := fun h => by simpa [hx, hR.not_gt] using hU h
      exact (contDiffAt_const (c := (0:ℝ))).congr_of_eventuallyEq (notMem_tsupport_iff_eventuallyEq.mp hxs)
    · exact (hhreg.contDiffAt.comp x (contDiffAt_norm ℝ hx)).mul hp.contDiffAt
  obtain ⟨c, hc⟩ := hhc.isBounded.subset_closedBall (0:ℝ)
  have hφc : HasCompactSupport φ := by
    apply HasCompactSupport.of_support_subset_isCompact (isCompact_closedBall (0:E) c)
    intro x hx
    have := hc (hpre (subset_closure hx))
    simpa [mem_closedBall, dist_zero_right] using this
  obtain ⟨hfint, heq⟩ := helmholtz_test μ (isOpen_lt continuous_const continuous_norm)
    hreg hpde hφreg hφc hU
  rw [integral_polar μ hfint] at heq
  apply Eq.trans _ heq
  apply setIntegral_congr_fun measurableSet_Ioi
  intro r hr
  have hrp : 0 < r := hr
  let C := deriv (deriv h) r + (2*(l:ℝ)+Module.finrank ℝ E-1)/r*deriv h r + k^2*h r
  let z := fun ω : sphere (0:E) 1 => r • (ω:E)
  have hz : Continuous z := continuous_const.smul continuous_subtype_val
  have hzn (ω) : ‖z ω‖ = r := by
    simp [z, norm_smul, mem_sphere_zero_iff_norm.mp ω.property, abs_of_pos hrp]
  have hex (ω : sphere (0:E) 1) :
      (laplacian φ (z ω) + k^2 * φ (z ω)) • u (z ω) =
      (r^l*C) • (p (ω:E) • u (z ω)) + h r • (laplacian p (z ω) • u (z ω)) := by
    have hx : z ω ≠ 0 := norm_ne_zero_iff.mp ((hzn ω).trans_ne hrp.ne')
    rw [radial_test_laplacian p hp (homogeneous_euler hp hh) hhreg hx]
    dsimp only [φ]
    rw [hzn, hh]
    simp only [smul_smul, ← add_smul]
    congr 1
    dsimp only [C]
    ring
  have hi1 : Integrable (fun ω : sphere (0:E) 1 => p (ω:E) • u (z ω)) μ.toSphere :=
    ((hp.continuous.comp continuous_subtype_val).smul (hu.comp hz)).integrable_of_hasCompactSupport
      (HasCompactSupport.of_compactSpace _)
  have hi2 : Integrable (fun ω : sphere (0:E) 1 => laplacian p (z ω) • u (z ω)) μ.toSphere :=
    (((continuous_laplacian hp).comp hz).smul (hu.comp hz)).integrable_of_hasCompactSupport
      (HasCompactSupport.of_compactSpace _)
  have vanish : h r • (∫ ω, laplacian p (z ω) • u (z ω) ∂μ.toSphere) = 0 := by
    by_cases hrR : R < r
    · rw [hlow r hrR, smul_zero]
    · rw [show h r = 0 from by_contra fun hn => hrR (hs (subset_closure (show r ∈ Function.support h from hn))), zero_smul]
  change _ = r^(Module.finrank ℝ E-1) • ∫ ω, (laplacian φ (z ω) + k^2 * φ (z ω)) • u (z ω) ∂μ.toSphere
  simp_rw [hex]
  rw [integral_add (hi1.fun_smul _) (hi2.fun_smul _), integral_smul, integral_smul,
    vanish, add_zero, pow_add, smul_smul, smul_smul]
  simp [C,z,mul_assoc]

theorem moment_weak [Nontrivial E] {R k : ℝ} (hR : 0 < R)
    {u : E → ℂ} (hu : Continuous u) (hreg : ContDiffOn ℝ 2 u {x | R < ‖x‖})
    (hpde : ∀ x, R < ‖x‖ → laplacian u x = -(k^2) • u x)
    {l : ℕ} (a : Fin l → E)
    (hlow : ∀ r > R, (∫ ω : sphere (0:E) 1, laplacian (fun x => ∏ j, ⟪a j,x⟫_ℝ) (r • (ω:E))
      • u (r • (ω:E)) ∂μ.toSphere) = 0)
    {h : ℝ → ℝ} (hhreg : ContDiff ℝ 2 h) (hhc : HasCompactSupport h) (hs : tsupport h ⊆ Ioi R) :
    (∫ r in Ioi (0:ℝ), r^(Module.finrank ℝ E-1+l) •
      ((deriv (deriv h) r + (2*(l:ℝ)+Module.finrank ℝ E-1)/r*deriv h r + k^2*h r) •
      moment μ a u r)) = 0 := by
  apply homogeneous_moment_weak μ hR hu hreg hpde (p := fun x => ∏ j, ⟪a j,x⟫_ℝ) _ _ hlow hhreg hhc hs
  · exact contDiff_prod fun i _ => (innerSL ℝ (a i)).contDiff
  · intro r x
    simp [real_inner_smul_right, Finset.prod_mul_distrib]

end
end Schiffer.Rellich
