import FiniteWeakEnergy
import FiniteRellichMoments

/-! # A volume formula for the remaining scalar at the outer wall

A C¹ current vanishing on the boundary of a bounded open set has zero
integrated divergence, even for a rough boundary. For the imaginary
Green current this removes the boundary measure from the wall equation. -/

noncomputable section
open Set Filter MeasureTheory InnerProductSpace Complex
open scoped Topology ComplexConjugate
namespace OneWave.Flux
open Schiffer.WeakEnergy
open private Schiffer.ChamberCost.integral_fderiv_compact from FiniteChamberCost
open private Schiffer.Rellich.dir Schiffer.Rellich.dir_smooth Schiffer.Rellich.sum_dir_dir from FiniteRellichMoments

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

/-- Integrating a directional derivative of an interior current requires
only its zero value on the frontier. -/
theorem zero_boundary_derivative {Ω : Set E} (ho : IsOpen Ω) (hb : Bornology.IsBounded Ω)
    {f : E → ℝ} (hf : ∀ x ∈ closure Ω, ContDiffAt ℝ 1 f x)
    (hz : ∀ x ∈ frontier Ω, f x = 0) (e : E) :
    (∫ x in Ω, fderiv ℝ f x e ∂μ) = 0 := by
  let v := Ω.indicator f
  have hv : Continuous v := continuous_indicator hz (fun x hx => (hf x hx).continuousAt.continuousWithinAt)
  have eq {x : E} (hx : x ∈ Ω) : v =ᶠ[𝓝 x] f := by
    filter_upwards [ho.mem_nhds hx] with y hy using indicator_of_mem hy _
  have vr : ContDiffOn ℝ 1 v Ω := fun x hx =>
    ((hf x (subset_closure hx)).congr_of_eventuallyEq (eq hx)).contDiffWithinAt
  have ns : {x | v x ≠ 0} ⊆ Ω := fun x hx => by by_contra h; exact hx (indicator_of_notMem h _)
  have hvC : HasCompactSupport v := HasCompactSupport.of_support_subset_isCompact hb.isCompact_closure
    (ns.trans subset_closure)
  let D := fun x => (toDual ℝ E (grad v x)) e
  have hD : (fun x => fderiv ℝ f x e) =ᵐ[μ.restrict Ω] D := by
    filter_upwards [ae_restrict_of_ae (s := Ω) (ae_grad_eq μ ho hv vr),ae_restrict_mem (μ := μ) ho.measurableSet] with x hx hxΩ
    simp only [D,hx hxΩ,LinearIsometryEquiv.apply_symm_apply,(eq hxΩ).fderiv_eq]
  have hi : IntegrableOn D Ω μ := by
    apply Integrable.congr _ hD
    apply IntegrableOn.mono_set _ subset_closure
    apply ContinuousOn.integrableOn_compact hb.isCompact_closure
    exact fun x hx => ((hf x hx).fderiv_right (by decide : (0:WithTop ℕ∞)+1≤1)).continuousAt.clm_apply
      continuousAt_const |>.continuousWithinAt
  have H (n : ℕ) : ∫ x in Ω, slope (level n) (v x)*D x ∂μ = 0 := by
    obtain ⟨hc,hd⟩ := cut_comp hv (vr.mono ns) (level_pos n)
    have hs : HasCompactSupport (cut (level n) ∘ v) := HasCompactSupport.of_support_subset_isCompact hvC
      ((subset_tsupport _).trans ((cut_tsupport hv (level_pos n)).trans subset_closure))
    have he (x : E) : fderiv ℝ (cut (level n) ∘ v) x e = slope (level n) (v x)*D x := by rw [hd]; rfl
    rw [← integral_indicator ho.measurableSet]
    convert Schiffer.ChamberCost.integral_fderiv_compact μ hc hs e using 1
    apply integral_congr_ae
    filter_upwards with x
    rw [he]
    by_cases hx : x ∈ Ω
    · exact indicator_of_mem hx _
    · simp [indicator_of_notMem hx,D,grad,v]
  have L : Tendsto (fun n => ∫ x in Ω, slope (level n) (v x)*D x ∂μ) atTop (𝓝 (∫ x in Ω, D x ∂μ)) := by
    apply tendsto_integral_of_dominated_convergence (fun x => ‖D x‖)
    · intro n
      have ht : Continuous (slope (level n)) := ((cut_smooth (level_pos n)).continuous_deriv le_rfl).congr
        (fun t => (cut_derivative (level_pos n) t).deriv)
      exact (ht.comp hv).aestronglyMeasurable.mul hi.aestronglyMeasurable
    · exact hi.norm
    · intro n
      filter_upwards with x
      rw [norm_mul,Real.norm_of_nonneg (cut_bounds (level_pos n) _).1]
      exact mul_le_of_le_one_left (norm_nonneg _) (cut_bounds (level_pos n) _).2.1
    · filter_upwards with x
      apply tendsto_const_nhds.congr'
      by_cases hx : v x = 0
      · simp [D,grad,hx]
      · filter_upwards [eventually_slope hx] with n hn
        simp [hn]
  rw [integral_congr_ae hD]
  exact tendsto_nhds_unique L (tendsto_const_nhds.congr (fun n => (H n).symm))

/-- Green's antisymmetric form over a bounded open set, for functions
vanishing on its frontier. Both may have nonzero normal derivatives. -/
theorem dirichlet_green {Ω : Set E} (ho : IsOpen Ω) (hb : Bornology.IsBounded Ω)
    {a b : E → ℝ} (ha : ∀ x ∈ closure Ω, ContDiffAt ℝ 2 a x)
    (hba : ∀ x ∈ closure Ω, ContDiffAt ℝ 2 b x)
    (hz : ∀ x ∈ frontier Ω, a x = 0 ∧ b x = 0) :
    (∫ x in Ω, a x*laplacian b x - b x*laplacian a x ∂μ) = 0 := by
  let B := stdOrthonormalBasis ℝ E
  let D := fun (f : E → ℝ) (i : Fin (Module.finrank ℝ E)) (x : E) => fderiv ℝ f x (B i)
  let J := fun i x => a x*D b i x - b x*D a i x
  have reg {x : E} (hx : x ∈ closure Ω) (i) : ContDiffAt ℝ 1 (J i) x :=
    (((ha x hx).of_le (by decide)).mul (Schiffer.Rellich.dir_smooth (hba x hx) (B i))).sub
      (((hba x hx).of_le (by decide)).mul (Schiffer.Rellich.dir_smooth (ha x hx) (B i)))
  have eq (x : E) (hx : x ∈ Ω) : a x*laplacian b x - b x*laplacian a x = ∑ i, D (J i) i x := by
    have ax := ha x (subset_closure hx)
    have bx := hba x (subset_closure hx)
    have id (i) : D (J i) i x = a x*D (D b i) i x - b x*D (D a i) i x := by
      let da := ax.differentiableAt (by decide : (1:WithTop ℕ∞) ≤ 2)
      let db := bx.differentiableAt (by decide : (1:WithTop ℕ∞) ≤ 2)
      have da' : DifferentiableAt ℝ (D a i) x := (Schiffer.Rellich.dir_smooth ax (B i)).differentiableAt le_rfl
      have db' : DifferentiableAt ℝ (D b i) x := (Schiffer.Rellich.dir_smooth bx (B i)).differentiableAt le_rfl
      change fderiv ℝ (fun y => a y*D b i y - b y*D a i y) x (B i) = _
      rw [fderiv_fun_sub (f := fun y => a y*D b i y) (g := fun y => b y*D a i y) (da.mul db') (db.mul da'),fderiv_fun_mul da db',fderiv_fun_mul db da']
      simp only [ContinuousLinearMap.sub_apply,ContinuousLinearMap.add_apply,ContinuousLinearMap.smul_apply,smul_eq_mul,D]
      ring
    simp_rw [id,Finset.sum_sub_distrib,← Finset.mul_sum]
    rw [← Schiffer.Rellich.sum_dir_dir ax,← Schiffer.Rellich.sum_dir_dir bx]
    rfl
  have hi (i) : IntegrableOn (fun x => D (J i) i x) Ω μ := by
    apply IntegrableOn.mono_set _ subset_closure
    apply ContinuousOn.integrableOn_compact hb.isCompact_closure
    exact fun x hx => ((reg hx i).fderiv_right (by decide : (0:WithTop ℕ∞)+1≤1)).continuousAt.clm_apply
      continuousAt_const |>.continuousWithinAt
  rw [setIntegral_congr_fun ho.measurableSet eq,integral_finset_sum _ (fun i _ => hi i)]
  exact Finset.sum_eq_zero (fun i _ => zero_boundary_derivative μ ho hb (fun _ hx => reg hx i)
    (fun x hx => by simp [J,(hz x hx).1,(hz x hx).2]) (B i))

theorem phase_current {Ω : Set E} (ho : IsOpen Ω) (hb : Bornology.IsBounded Ω)
    {w : E → ℂ} (hw : ∀ x ∈ closure Ω, ContDiffAt ℝ 2 w x)
    (hz : ∀ x ∈ frontier Ω, w x = 0) (k : ℝ) :
    (∫ x in Ω, (conj (w x)*(laplacian w x+k^2 • w x)).im ∂μ) = 0 := by
  let a := Complex.reCLM ∘ w
  let b := Complex.imCLM ∘ w
  have H := dirichlet_green μ ho hb (a := a) (b := b) (fun x hx => Complex.reCLM.contDiff.contDiffAt.comp x (hw x hx))
    (fun x hx => Complex.imCLM.contDiff.contDiffAt.comp x (hw x hx))
    (fun x hx => by simp [a,b,hz x hx])
  rw [← H]
  apply setIntegral_congr_fun ho.measurableSet
  intro x hx
  dsimp only [a,b]
  rw [((hw x (subset_closure hx)).laplacian_CLM_comp_left (l := Complex.imCLM)),
    ((hw x (subset_closure hx)).laplacian_CLM_comp_left (l := Complex.reCLM))]
  simp only [Complex.mul_im, Complex.conj_im, Complex.conj_re, Complex.add_im, Complex.add_re, Complex.smul_im, Complex.smul_re, smul_eq_mul,Function.comp_apply,Complex.reCLM_apply,Complex.imCLM_apply]
  ring

private theorem residual_im (u f g : ℂ) (c : ℝ) (hg : (conj f*g).im = 0) :
    (conj (u + (-I*(c:ℂ))*f) * ((-I*(c:ℂ))*g)).im = -c*(conj u*g).re := by
  simp only [Complex.mul_im,Complex.mul_re,Complex.conj_re,Complex.conj_im,Complex.neg_im,
    Complex.neg_re, Complex.I_re, Complex.I_im,Complex.ofReal_re,Complex.ofReal_im,Complex.add_im,Complex.add_re] at hg ⊢
  linear_combination (c^2)*hg

/-- A Helmholtz solution with trace i c f has the scalar volume constraint
when f has vanishing imaginary Green density. -/
theorem volume_identity {Ω : Set E} (ho : IsOpen Ω) (hb : Bornology.IsBounded Ω)
    {u f : E → ℂ} (hu : ∀ x ∈ closure Ω, ContDiffAt ℝ 2 u x)
    (hf : ∀ x ∈ closure Ω, ContDiffAt ℝ 2 f x) {k c : ℝ}
    (hpde : ∀ x ∈ Ω, laplacian u x = -(k^2) • u x)
    (htrace : ∀ x ∈ frontier Ω, u x = I * (c:ℂ) * f x)
    (hphase : ∀ x ∈ Ω, (conj (f x)*(laplacian f x+k^2 • f x)).im = 0) :
    c*(∫ x in Ω, (conj (u x)*(laplacian f x+k^2 • f x)).re ∂μ) = 0 := by
  let L : ℂ →L[ℝ] ℂ := (-I*(c:ℂ)) • ContinuousLinearMap.id ℝ ℂ
  let w := u + L ∘ f
  have hw (x : E) (hx : x ∈ closure Ω) : ContDiffAt ℝ 2 w x :=
    (hu x hx).add (L.contDiff.contDiffAt.comp x (hf x hx))
  have H := phase_current μ ho hb hw (fun x hx => by
    change u x + (-I*(c:ℂ))*f x = 0
    rw [htrace x hx]; ring) k
  have he (x : E) (hx : x ∈ Ω) :
      (conj (w x)*(laplacian w x+k^2 • w x)).im = -c*(conj (u x)*(laplacian f x+k^2 • f x)).re := by
    have hux := hu x (subset_closure hx)
    have hfx := hf x (subset_closure hx)
    have hl : laplacian w x + k^2 • w x = (-I*(c:ℂ))*(laplacian f x + k^2 • f x) := by
      rw [show laplacian w x = _ from hux.laplacian_add (L.contDiff.contDiffAt.comp x hfx),hfx.laplacian_CLM_comp_left,hpde x hx]
      change -(k^2) • u x + (-I*(c:ℂ))*laplacian f x + k^2 • (u x + (-I*(c:ℂ))*f x) = _
      simp only [Complex.real_smul,Complex.ofReal_neg]
      ring
    rw [hl]
    exact residual_im _ _ _ c (hphase x hx)
  rw [setIntegral_congr_fun ho.measurableSet he,integral_const_mul] at H
  linarith

end OneWave.Flux
