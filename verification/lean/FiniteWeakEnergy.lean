import FiniteChamberCost
import Mathlib.MeasureTheory.Measure.Prod
import Mathlib.Analysis.Calculus.BumpFunction.InnerProduct

/-! # Local energy of continuous Dirichlet zero extensions

The gradient is defined intrinsically on the nonzero set and is set to zero
on the zero set. Interior tests use its almost-everywhere agreement with the
classical gradient. -/

noncomputable section

namespace Schiffer.WeakEnergy

open Set MeasureTheory Filter InnerProductSpace
open scoped Topology ENNReal RealInnerProductSpace
open private Schiffer.ChamberCost.taper Schiffer.ChamberCost.taperSlope
  Schiffer.ChamberCost.taper_derivatives Schiffer.ChamberCost.taper_smooth
  Schiffer.ChamberCost.taper_off Schiffer.ChamberCost.taper_bounds
  Schiffer.ChamberCost.weak_of_classical Schiffer.ChamberCost.gradPair from FiniteChamberCost
open Schiffer.ChamberCost

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

structure Field (k : ℝ) (U : Set E) (u : E → ℝ) : Prop where
  isOpen : IsOpen U
  continuous : Continuous u
  regular : ContDiffOn ℝ 2 u U
  equation : ∀ x ∈ U, laplacian u x = -(k^2) * u x
  exterior : ∀ x ∉ U, u x = 0

/-- The zero extension of the classical gradient from the nonzero set. -/
def grad (u : E → ℝ) (x : E) : E :=
  if u x = 0 then 0 else (toDual ℝ E).symm (fderiv ℝ u x)

variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

private theorem ae_dir_zero {U : Set E} (hU : IsOpen U) {u : E → ℝ} (hu : Continuous u)
    (hr : ContDiffOn ℝ 1 u U) (e : E) :
    ∀ᵐ x ∂μ, x ∈ U → u x = 0 → fderiv ℝ u x e = 0 := by
  let S := (U ∩ (fun x => fderiv ℝ u x e) ⁻¹' {0}ᶜ) ∩ u ⁻¹' {0}
  have hd : ContinuousOn (fun x => fderiv ℝ u x e) U := fun x hx =>
    (((hr x hx).contDiffAt (hU.mem_nhds hx)).fderiv_right (by decide : (0:WithTop ℕ∞)+1 ≤ 1) |>.continuousAt).clm_apply
      continuousAt_const |>.continuousWithinAt
  have hm : MeasurableSet S :=
    ((hd.isOpen_inter_preimage hU isOpen_compl_singleton).measurableSet).inter
      (hu.measurable (measurableSet_singleton _))
  have hc (x : E) : {t : ℝ | x + t • e ∈ S}.Countable := by
    let f := fun t : ℝ => u (x + t • e)
    let s := {t | f t = 0}
    apply (countable_setOf_isolated_right_within (s := s)).mono
    intro t ht
    obtain ⟨⟨htU, htn⟩, htz⟩ := ht
    refine ⟨htz, ?_⟩
    have hpath : HasDerivAt (fun t : ℝ => x + t • e) e t := by
      simpa using ((hasDerivAt_id' t).smul_const e).const_add x
    have hf : HasDerivAt f (fderiv ℝ u (x + t • e) e) t :=
      (((hr _ htU).contDiffAt (hU.mem_nhds htU)).differentiableAt le_rfl).hasFDerivAt.comp_hasDerivAt t hpath
    rw [inter_comm, nhdsWithin_inter', inf_principal_eq_bot]
    exact (hf.eventually_ne (c := 0) htn).filter_mono (nhdsWithin_mono _ (fun y hy => ne_of_gt hy))
  have hm' : MeasurableSet {p : E × ℝ | p.1 + p.2 • e ∉ S} :=
    hm.compl.preimage (continuous_fst.add (continuous_snd.smul continuous_const)).measurable
  have hrev := (Measure.ae_ae_comm (μ := μ) (ν := volume) hm').mp
    (ae_of_all _ fun x => (hc x).ae_notMem volume)
  obtain ⟨t, ht⟩ := hrev.exists
  have hmP := measurePreserving_add_right μ (t • e)
  have hn : ∀ᵐ x ∂μ, x ∉ S := by
    rw [← hmP.map_eq]
    exact (ae_map_iff hmP.measurable.aemeasurable hm.compl).mpr ht
  filter_upwards [hn] with x hx hxU hxz
  by_contra hh
  exact hx ⟨⟨hxU, hh⟩, hxz⟩

/-- Almost everywhere on an open set of classical differentiability, the two
gradient representatives agree, including on interior nodal sets. -/
theorem ae_grad_eq {U : Set E} (hU : IsOpen U) {u : E → ℝ} (hu : Continuous u)
    (hr : ContDiffOn ℝ 1 u U) :
    ∀ᵐ x ∂μ, x ∈ U → grad u x = (toDual ℝ E).symm (fderiv ℝ u x) := by
  let b := stdOrthonormalBasis ℝ E
  filter_upwards [ae_all_iff.mpr (fun i => ae_dir_zero μ hU hu hr (b i))] with x hx hxU
  by_cases hz : u x = 0
  · have hzero : fderiv ℝ u x = 0 := by
      apply ContinuousLinearMap.ext
      intro y
      rw [← b.sum_repr y, _root_.map_sum]
      simp [hx _ hxU hz]
    simp [grad, hz, hzero]
  · simp [grad, hz]

/-- Signed C¹ truncation at distance t from zero. -/
def cut (t r : ℝ) : ℝ := Schiffer.ChamberCost.taper t r - Schiffer.ChamberCost.taper t (-r)

/-- Derivative of the signed C¹ truncation. -/
def slope (t r : ℝ) : ℝ := Schiffer.ChamberCost.taperSlope t r + Schiffer.ChamberCost.taperSlope t (-r)

theorem cut_derivative {t : ℝ} (ht : 0 < t) (r : ℝ) :
    HasDerivAt (cut t) (slope t r) r := by
  simpa [cut, slope] using ((Schiffer.ChamberCost.taper_derivatives ht r).1.sub
    ((Schiffer.ChamberCost.taper_derivatives ht (-r)).1.comp r (hasDerivAt_neg r)))

theorem cut_smooth {t : ℝ} (ht : 0 < t) : ContDiff ℝ 1 (cut t) :=
  (Schiffer.ChamberCost.taper_smooth ht).1.sub ((Schiffer.ChamberCost.taper_smooth ht).1.comp contDiff_neg)

theorem cut_off {t r : ℝ} (ht : 0 < t) (hr : |r| < t) : cut t r = 0 ∧ slope t r = 0 := by
  obtain ⟨h1,h2⟩ := abs_lt.mp hr
  have hn : -r < t := by linarith
  refine ⟨by simp [cut, (Schiffer.ChamberCost.taper_off ht h2).1, (Schiffer.ChamberCost.taper_off ht hn).1], ?_⟩
  simp [slope, Schiffer.ChamberCost.taperSlope, max_eq_right (sub_nonpos.mpr h2.le), max_eq_right (sub_nonpos.mpr hn.le),
    max_eq_right (show r-2*t ≤ 0 by linarith), max_eq_right (show -r-2*t ≤ 0 by linarith)]

private theorem positive_bounds {t r : ℝ} (ht : 0 < t) (hr : 0 ≤ r) :
    0 ≤ slope t r ∧ slope t r ≤ 1 ∧ |cut t r| ≤ slope t r * |r| ∧
    (2*t ≤ r → slope t r = 1) := by
  have negS : Schiffer.ChamberCost.taperSlope t (-r) = 0 := by
    simp [Schiffer.ChamberCost.taperSlope, max_eq_right (show -r-t ≤ 0 by linarith), max_eq_right (show -r-2*t ≤ 0 by linarith)]
  simp only [cut, slope, negS, (Schiffer.ChamberCost.taper_off ht (show -r < t by linarith)).1, sub_zero, add_zero,
    abs_of_nonneg hr, abs_of_nonneg (Schiffer.ChamberCost.taper_bounds ht r).1]
  by_cases h : r ≤ t
  · simp [Schiffer.ChamberCost.taper, Schiffer.ChamberCost.taperSlope, max_eq_right (show r-t ≤ 0 by linarith),
      max_eq_right (show r-2*t ≤ 0 by linarith), show ¬ 2*t ≤ r by linarith]
  by_cases h' : r < 2*t
  · have hh : 0 ≤ r-t := by linarith
    simp only [Schiffer.ChamberCost.taper, Schiffer.ChamberCost.taperSlope, max_eq_left hh, max_eq_right (show r-2*t ≤ 0 by linarith),
      zero_pow (by decide : 2 ≠ 0), sub_zero]
    refine ⟨by positivity, (div_le_one ht).mpr (by linarith), ?_, fun z => (not_le.mpr h' z).elim⟩
    field_simp
    nlinarith [sq_nonneg r, mul_self_le_mul_self (show 0 ≤ t by positivity) (show t ≤ r by linarith)]
  · have he : Schiffer.ChamberCost.taperSlope t r = 1 := by
      simp [Schiffer.ChamberCost.taperSlope, max_eq_left (show 0 ≤ r-t by linarith), max_eq_left (show 0 ≤ r-2*t by linarith)]
      field_simp
      ring
    simpa [he] using (Schiffer.ChamberCost.taper_bounds ht r).2.1.trans_eq (max_eq_left hr)

theorem cut_bounds {t : ℝ} (ht : 0 < t) (r : ℝ) :
    0 ≤ slope t r ∧ slope t r ≤ 1 ∧ |cut t r| ≤ slope t r * |r| ∧
    (2*t ≤ |r| → slope t r = 1) := by
  rcases le_total 0 r with hp | hn
  · simpa [abs_of_nonneg hp] using positive_bounds ht hp
  have h1 : slope t (-r) = slope t r := by simp [slope, add_comm]
  have h2 : cut t (-r) = -cut t r := by simp [cut]
  obtain ⟨a,b,c,d⟩ := positive_bounds ht (neg_nonneg.mpr hn)
  rw [h1] at a b c d
  rw [h2, abs_neg, abs_neg] at c
  exact ⟨a,b,c,fun h => d (by rwa [abs_of_nonpos hn] at h)⟩

theorem cut_error {t : ℝ} (ht : 0 < t) (r : ℝ) : |cut t r - r| ≤ 2*t := by
  obtain ⟨_, h1,h2,_⟩ := Schiffer.ChamberCost.taper_bounds ht r
  obtain ⟨_, h3,h4,_⟩ := Schiffer.ChamberCost.taper_bounds ht (-r)
  rw [cut, abs_le]
  rcases le_total 0 r with hp | hn
  · rw [max_eq_left hp] at h1 h2
    rw [(Schiffer.ChamberCost.taper_off ht (show -r < t by linarith)).1]
    constructor <;> linarith
  · rw [max_eq_left (neg_nonneg.mpr hn)] at h3 h4
    rw [(Schiffer.ChamberCost.taper_off ht (show r < t by linarith)).1]
    constructor <;> linarith

theorem measurable_grad {u : E → ℝ} (hu : Continuous u) : Measurable (grad u) :=
  Measurable.ite (isClosed_eq hu continuous_const).measurableSet measurable_const
    ((toDual ℝ E).symm.continuous.measurable.comp (measurable_fderiv ℝ u))

omit [MeasurableSpace E] [BorelSpace E] in
theorem cut_comp {v : E → ℝ} (hv : Continuous v) (hr : ContDiffOn ℝ 1 v {x | v x ≠ 0})
    {t : ℝ} (ht : 0 < t) :
    ContDiff ℝ 1 (cut t ∘ v) ∧
    ∀ x, fderiv ℝ (cut t ∘ v) x = slope t (v x) • (toDual ℝ E (grad v x) : E →L[ℝ] ℝ) := by
  have local_zero {x : E} (hx : v x = 0) : (cut t ∘ v) =ᶠ[𝓝 x] 0 := by
    filter_upwards [(hv.abs.continuousAt (x := x)).eventually_lt_const (by simpa [hx] using ht)] with y hy
    exact (cut_off ht hy).1
  have local_reg {x : E} (hx : v x ≠ 0) := (hr x hx).contDiffAt ((isOpen_ne_fun hv continuous_const).mem_nhds hx)
  constructor
  · apply contDiff_iff_contDiffAt.mpr
    intro x
    by_cases hx : v x = 0
    · exact contDiffAt_const.congr_of_eventuallyEq (local_zero hx)
    · exact (cut_smooth ht).contDiffAt.comp x (local_reg hx)
  · intro x
    by_cases hx : v x = 0
    · ext y
      rw [(local_zero hx).fderiv_eq]
      change (fderiv ℝ (0 : E → ℝ) x) y = slope t (v x) * ⟪grad v x, y⟫_ℝ
      simp [grad, hx]
    · simpa [grad, hx] using ((cut_derivative ht (v x)).comp_hasFDerivAt x
        ((local_reg hx).differentiableAt le_rfl).hasFDerivAt).fderiv

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
theorem cut_tsupport {v : E → ℝ} (hv : Continuous v) {t : ℝ} (ht : 0 < t) :
    tsupport (cut t ∘ v) ⊆ {x | v x ≠ 0} := by
  intro x hx hz
  apply (notMem_tsupport_iff_eventuallyEq.mpr ?_) hx
  filter_upwards [(hv.abs.continuousAt (x := x)).eventually_lt_const (by simpa [hz] using ht)] with y hy
  exact (cut_off ht hy).1

private theorem integrable_grad_test {k : ℝ} {U : Set E} {u g : E → ℝ} (hu : Field k U u)
    (hg : ContDiff ℝ 1 g) (hc : HasCompactSupport g) (hs : tsupport g ⊆ U) :
    Integrable (fun x => fderiv ℝ g x (grad u x)) μ ∧
    (∫ x, fderiv ℝ g x (grad u x) ∂μ) = k^2 * ∫ x, u x * g x ∂μ := by
  let pair := Schiffer.ChamberCost.gradPair u g
  have heq : (fun x => fderiv ℝ g x (grad u x)) =ᵐ[μ] pair := by
    filter_upwards [ae_grad_eq μ hu.isOpen hu.continuous (hu.regular.of_le (by decide))] with x hx
    by_cases hxU : x ∈ U
    · rw [hx hxU]
      unfold pair Schiffer.ChamberCost.gradPair
      rw [← toDual_symm_apply, real_inner_comm, toDual_symm_apply]
    · simp [pair, Schiffer.ChamberCost.gradPair, fderiv_of_notMem_tsupport ℝ (fun h => hxU (hs h))]
  have hcPair : Continuous pair := by
    apply continuous_iff_continuousAt.mpr
    intro x
    by_cases hx : x ∈ U
    · exact (((hu.regular x hx).contDiffAt (hu.isOpen.mem_nhds hx)).fderiv_right
        (by decide : (1:WithTop ℕ∞)+1 ≤ 2)).continuousAt.clm_apply
        ((toDual ℝ E).symm.continuous.continuousAt.comp ((hg.continuous_fderiv le_rfl).continuousAt))
    · apply (continuousAt_const (y := (0:ℝ))).congr_of_eventuallyEq
      filter_upwards [(isClosed_tsupport g).isOpen_compl.mem_nhds (show x ∉ tsupport g from fun h => hx (hs h))] with y hy
      simp [pair, Schiffer.ChamberCost.gradPair, fderiv_of_notMem_tsupport ℝ hy]
  have hsupport : HasCompactSupport pair := HasCompactSupport.of_support_subset_isCompact hc
    (fun x hx => by
      contrapose! hx
      simp [pair, Schiffer.ChamberCost.gradPair, fderiv_of_notMem_tsupport ℝ hx])
  refine ⟨(hcPair.integrable_of_hasCompactSupport hsupport).congr heq.symm, ?_⟩
  exact (integral_congr_ae heq).trans (Schiffer.ChamberCost.weak_of_classical μ hu.isOpen hu.continuous
    hu.regular hu.equation hg hc hs)

theorem mixed_cut {k : ℝ} {U : Set E} {u v w : E → ℝ} (hu : Field k U u)
    (hv : Continuous v) (hr : ContDiffOn ℝ 1 v {x | v x ≠ 0})
    (hw : ContDiff ℝ 1 w) (hc : HasCompactSupport w)
    (hs : tsupport w ∩ {x | v x ≠ 0} ⊆ U) {t : ℝ} (ht : 0 < t) :
    let I := fun x => cut t (v x) * fderiv ℝ w x (grad u x) +
      w x * slope t (v x) * ⟪grad v x, grad u x⟫_ℝ
    Integrable I μ ∧ (∫ x, I x ∂μ) = k^2 * ∫ x, u x * (w x * cut t (v x)) ∂μ := by
  obtain ⟨hcut, hf⟩ := cut_comp hv hr ht
  let g := fun x => w x * (cut t ∘ v) x
  have hsg : tsupport g ⊆ U := fun _ h => hs ⟨tsupport_mul_subset_left h, cut_tsupport hv ht (tsupport_mul_subset_right h)⟩
  obtain ⟨hi,he⟩ := integrable_grad_test μ hu (hw.mul hcut) hc.mul_right hsg
  have hder (x : E) : fderiv ℝ g x (grad u x) =
      cut t (v x) * fderiv ℝ w x (grad u x) + w x * slope t (v x) * ⟪grad v x, grad u x⟫_ℝ := by
    dsimp only [g]
    rw [fderiv_fun_mul (hw.differentiable le_rfl x) (hcut.differentiable le_rfl x), hf]
    change w x * (slope t (v x) * ⟪grad v x, grad u x⟫_ℝ) + cut t (v x) * (fderiv ℝ w x) (grad u x) = _
    ring
  simpa only [g, hder] using And.intro hi he

private theorem caccioppoli_point (a b z c d s g : ℝ) (hs : 0 ≤ s) (hs' : s ≤ 1)
    (hc : |c| ≤ s * |b|) (hd : |d| ≤ z*g) :
    a^2*s*g^2 ≤ 2*(c*(2*a*d) + a^2*s*g^2) + 4*b^2*z^2 := by
  have hcross : |a*c*d| ≤ s * (|a| *g) * (|b| *z) := by
    rw [abs_mul, abs_mul]
    calc
      _ ≤ (|a| *(s*|b|))*(z*g) := by gcongr
      _ = _ := by ring
  have hsq := mul_nonneg hs (sq_nonneg (|a| *g - 2*|b| *z))
  have hsq' := mul_nonneg (sub_nonneg.mpr hs') (mul_nonneg (sq_nonneg b) (sq_nonneg z))
  have ha := sq_abs a
  have hb := sq_abs b
  have hneg := neg_abs_le (a*c*d)
  nlinarith only [hcross,hsq,hsq',ha,hb,hneg, congrArg (fun x : ℝ => x*s*g^2) ha,
    congrArg (fun x : ℝ => x*s*z^2) hb]

/-- A local Caccioppoli bound uniform in the truncation level. -/
theorem clipped_energy_bound {k : ℝ} {U : Set E} {u η : E → ℝ} (hu : Field k U u)
    (hη : ContDiff ℝ 1 η) (hc : HasCompactSupport η) {t : ℝ} (ht : 0 < t) :
    let A := fun x => η x ^ 2 * slope t (u x) * ‖grad u x‖^2
    Integrable A μ ∧ (∫ x, A x ∂μ) ≤
      2*k^2 * (∫ x, (η x)^2*(u x)^2 ∂μ) + 4 * ∫ x, (u x)^2*‖fderiv ℝ η x‖^2 ∂μ := by
  have compact_sq {f : E → ℝ} (hf : HasCompactSupport f) : HasCompactSupport (fun x => f x^2) := by
    simpa only [sq] using (hf.mul_right (f' := f))
  have huU : {x | u x ≠ 0} ⊆ U := fun x hx => by
    by_contra h
    exact hx (hu.exterior x h)
  let I := fun x => cut t (u x) * (2*η x*fderiv ℝ η x (grad u x)) +
    (η x)^2*slope t (u x)*‖grad u x‖^2
  obtain ⟨hi,he⟩ := mixed_cut μ hu hu.continuous ((hu.regular.of_le (by decide)).mono huU)
    (hη.pow 2) (compact_sq hc) (inter_subset_right.trans huU) ht
  have hd (x : E) : fderiv ℝ (fun y => η y ^ 2) x (grad u x) = 2*η x*fderiv ℝ η x (grad u x) := by
    rw [show (fun y => η y^2) = fun y => η y*η y by ext; simp [sq],
      fderiv_fun_mul (hη.differentiable le_rfl x) (hη.differentiable le_rfl x)]
    simp
    ring
  simp only [hd, real_inner_self_eq_norm_sq] at hi he
  have hi' : Integrable I μ := hi
  have he' : (∫ x, I x ∂μ) = _ := he
  let J := fun x => (u x)^2 * ‖fderiv ℝ η x‖^2
  have hj : Integrable J μ := ((hu.continuous.pow 2).mul ((hη.continuous_fderiv le_rfl).norm.pow 2)).integrable_of_hasCompactSupport
    ((compact_sq (hc.fderiv ℝ).norm).mul_left)
  let A := fun x => (η x)^2 * slope t (u x) * ‖grad u x‖^2
  have ha (x : E) : A x ≤ 2*I x+4*J x :=
    (caccioppoli_point (η x) (u x) _ _ _ _ _ (cut_bounds ht _).1 (cut_bounds ht _).2.1 (cut_bounds ht _).2.2.1
      (by simpa [Real.norm_eq_abs] using (fderiv ℝ η x).le_opNorm (grad u x))).trans_eq (by dsimp [I,J]; ring)
  have hpos (x : E) : 0 ≤ A x := mul_nonneg (mul_nonneg (sq_nonneg _) (cut_bounds ht _).1) (sq_nonneg _)
  have hslope : Continuous (slope t) := by unfold slope Schiffer.ChamberCost.taperSlope; fun_prop
  have haI : Integrable A μ := ((hi'.const_mul 2).add (hj.const_mul 4)).mono'
    ((((hη.continuous.pow 2).measurable.mul (hslope.comp hu.continuous).measurable).mul
      ((measurable_grad hu.continuous).norm.pow_const 2)).aestronglyMeasurable)
    (ae_of_all _ fun x => (Real.norm_of_nonneg (hpos x)).le.trans (ha x))
  refine ⟨haI, ?_⟩
  have hR := integral_mono haI ((hi'.const_mul 2).add (hj.const_mul 4)) ha
  simp only [Pi.add_apply] at hR
  rw [integral_add (hi'.const_mul 2) (hj.const_mul 4), integral_const_mul, integral_const_mul, he'] at hR
  have hmass : (∫ x, u x*(η x^2*cut t (u x)) ∂μ) ≤ ∫ x, η x^2*u x^2 ∂μ := by
    apply integral_mono
    · exact (hu.continuous.mul ((hη.continuous.pow 2).mul ((cut_smooth ht).continuous.comp hu.continuous))).integrable_of_hasCompactSupport
        (((compact_sq hc).mul_right).mul_left)
    · exact ((hη.continuous.pow 2).mul (hu.continuous.pow 2)).integrable_of_hasCompactSupport
        ((compact_sq hc).mul_right)
    · intro x
      have hbound : |cut t (u x)| ≤ |u x| :=
        (cut_bounds ht _).2.2.1.trans (mul_le_of_le_one_left (abs_nonneg _) (cut_bounds ht _).2.1)
      have huc : u x*cut t (u x) ≤ u x^2 := calc
        _ ≤ |u x * cut t (u x)| := le_abs_self _
        _ ≤ |u x|^2 := by rw [abs_mul, sq]; gcongr
        _ = _ := sq_abs _
      simpa only [mul_left_comm] using mul_le_mul_of_nonneg_left huc (sq_nonneg (η x))
  change (∫ x, A x ∂μ) ≤ _
  calc
    _ ≤ 2*(k^2*_) + 4*(∫ x, J x ∂μ) := hR
    _ ≤ _ := by rw [← mul_assoc]; gcongr

def level (n : ℕ) : ℝ := 1/((n:ℝ)+1)

theorem level_pos (n : ℕ) : 0 < level n := by unfold level; positivity

theorem tendsto_cut (r : ℝ) : Tendsto (fun n => cut (level n) r) atTop (𝓝 r) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  filter_upwards [tendsto_one_div_add_atTop_nhds_zero_nat.eventually_lt_const (show 0 < ε/2 by positivity)] with n hn
  rw [Real.dist_eq]
  exact (cut_error (level_pos n) r).trans_lt (by dsimp [level]; linarith)

theorem eventually_slope {r : ℝ} (hr : r ≠ 0) : ∀ᶠ n in atTop, slope (level n) r = 1 := by
  filter_upwards [tendsto_one_div_add_atTop_nhds_zero_nat.eventually_lt_const
    (show 0 < |r|/2 from half_pos (abs_pos.mpr hr))] with n hn
  exact (cut_bounds (level_pos n) r).2.2.2 (by dsimp [level]; linarith)

/-- The zero extension has finite localized energy with a scale-independent
Caccioppoli inequality for every compactly supported C¹ cutoff. -/
theorem caccioppoli {k : ℝ} {U : Set E} {u η : E → ℝ} (hu : Field k U u)
    (hη : ContDiff ℝ 1 η) (hc : HasCompactSupport η) :
    let A := fun x => η x ^ 2 * ‖grad u x‖^2
    Integrable A μ ∧ (∫ x, A x ∂μ) ≤
      2*k^2 * (∫ x, (η x)^2*(u x)^2 ∂μ) + 4 * ∫ x, (u x)^2*‖fderiv ℝ η x‖^2 ∂μ := by
  let A := fun x => η x ^ 2 * ‖grad u x‖^2
  let F := fun n x => η x^2 * slope (level n) (u x) * ‖grad u x‖^2
  let C := 2*k^2 * (∫ x, (η x)^2*(u x)^2 ∂μ) + 4 * ∫ x, (u x)^2*‖fderiv ℝ η x‖^2 ∂μ
  have hi (n : ℕ) : Integrable (F n) μ ∧ (∫ x, F n x ∂μ) ≤ C := clipped_energy_bound μ hu hη hc (level_pos n)
  have hF (n : ℕ) (x : E) : 0 ≤ F n x :=
    mul_nonneg (mul_nonneg (sq_nonneg _) (cut_bounds (level_pos n) _).1) (sq_nonneg _)
  have hA (x : E) : 0 ≤ A x := mul_nonneg (sq_nonneg _) (sq_nonneg _)
  have hm : Measurable A := (hη.continuous.pow 2).measurable.mul ((measurable_grad hu.continuous).norm.pow_const 2)
  have hf (x : E) : liminf (fun n => ENNReal.ofReal (F n x)) atTop = ENNReal.ofReal (A x) := by
    apply Tendsto.liminf_eq
    apply tendsto_const_nhds.congr'
    by_cases hx : u x = 0
    · exact Eventually.of_forall (fun n => by simp [A,F,grad,hx])
    · filter_upwards [eventually_slope hx] with n hn
      simp [A,F,hn]
  have hle : ∫⁻ x, ENNReal.ofReal (A x) ∂μ ≤ ENNReal.ofReal C := calc
    _ = ∫⁻ x, liminf (fun n => ENNReal.ofReal (F n x)) atTop ∂μ := by simp_rw [hf]
    _ ≤ liminf (fun n => ∫⁻ x, ENNReal.ofReal (F n x) ∂μ) atTop :=
      lintegral_liminf_le' (fun n => ENNReal.continuous_ofReal.measurable.comp_aemeasurable (hi n).1.aemeasurable)
    _ ≤ _ := liminf_le_of_frequently_le' (Eventually.frequently (Eventually.of_forall (fun n => by
      rw [← ofReal_integral_eq_lintegral_ofReal (hi n).1 (ae_of_all _ (hF n))]
      exact ENNReal.ofReal_le_ofReal (hi n).2)))
  have hiA : Integrable A μ := ⟨hm.aestronglyMeasurable,
    (hasFiniteIntegral_iff_ofReal (ae_of_all _ hA)).mpr (hle.trans_lt ENNReal.ofReal_lt_top)⟩
  refine ⟨hiA, ?_⟩
  change ∫ x, A x ∂μ ≤ C
  have hC : 0 ≤ C := (integral_nonneg (hF 0)).trans (hi 0).2
  exact (ENNReal.ofReal_le_ofReal_iff hC).mp
    ((ofReal_integral_eq_lintegral_ofReal hiA (ae_of_all _ hA)).le.trans hle)

theorem locallyIntegrable_norm_sq {k : ℝ} {U : Set E} {u : E → ℝ} (hu : Field k U u) :
    LocallyIntegrable (fun x => ‖grad u x‖^2) μ := by
  intro x
  let η : ContDiffBump x := ⟨1,2,by norm_num,by norm_num⟩
  refine ⟨Metric.ball x 1, Metric.ball_mem_nhds x zero_lt_one, ?_⟩
  apply ((caccioppoli μ hu η.contDiff η.hasCompactSupport).1.integrableOn).congr_fun _ Metric.isOpen_ball.measurableSet
  intro y hy
  simp [η.one_of_mem_closedBall (Metric.ball_subset_closedBall hy)]

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [μ.IsAddHaarMeasure] in
private theorem cut_integral {v f : E → ℝ} (hv : Continuous v) (hm : Measurable f)
    (hi : Integrable (fun x => v x * f x) μ) :
    (∀ n, Integrable (fun x => cut (level n) (v x)*f x) μ) ∧
    Tendsto (fun n => ∫ x, cut (level n) (v x)*f x ∂μ) atTop (𝓝 (∫ x, v x*f x ∂μ)) := by
  have hm' n := ((((cut_smooth (level_pos n)).continuous.comp hv).measurable.mul hm).aestronglyMeasurable (μ := μ))
  have hbound n x : ‖cut (level n) (v x)*f x‖ ≤ ‖v x*f x‖ := by
    simp only [Real.norm_eq_abs, abs_mul]
    apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
    exact (cut_bounds (level_pos n) _).2.2.1.trans (mul_le_of_le_one_left (abs_nonneg _) (cut_bounds (level_pos n) _).2.1)
  exact ⟨fun n => hi.norm.mono' (hm' n) (ae_of_all _ (hbound n)),
    tendsto_integral_of_dominated_convergence _ hm' hi.norm (fun n => ae_of_all _ (hbound n))
      (ae_of_all _ fun x => (tendsto_cut _).mul_const _)⟩

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [μ.IsAddHaarMeasure] in
private theorem slope_integral {v f : E → ℝ} (hv : Continuous v)
    (hi : Integrable f μ) (hz : ∀ x, v x = 0 → f x = 0) :
    (∀ n, Integrable (fun x => slope (level n) (v x)*f x) μ) ∧
    Tendsto (fun n => ∫ x, slope (level n) (v x)*f x ∂μ) atTop (𝓝 (∫ x, f x ∂μ)) := by
  have hs (t : ℝ) : Continuous (slope t) := by unfold slope Schiffer.ChamberCost.taperSlope; fun_prop
  have hm' n := (((hs (level n)).comp hv).aestronglyMeasurable (μ := μ)).mul hi.aestronglyMeasurable
  have hbound n x : ‖slope (level n) (v x)*f x‖ ≤ ‖f x‖ := by
    rw [norm_mul, Real.norm_of_nonneg (cut_bounds (level_pos n) _).1]
    exact mul_le_of_le_one_left (norm_nonneg _) (cut_bounds (level_pos n) _).2.1
  refine ⟨fun n => hi.norm.mono' (hm' n) (ae_of_all _ (hbound n)),
    tendsto_integral_of_dominated_convergence _ hm' hi.norm (fun n => ae_of_all _ (hbound n)) (ae_of_all _ fun x => ?_)⟩
  apply tendsto_const_nhds.congr'
  by_cases hx : v x = 0
  · simp [hz x hx]
  · filter_upwards [eventually_slope hx] with n hn
    simp [hn]

/-- Mixed Green formula. Only the part of the nonzero set of the test field
meeting the support of the weight must lie in the equation domain. -/
theorem mixed_energy {k : ℝ} {U : Set E} {u v w : E → ℝ} (hu : Field k U u)
    (hv : Continuous v) (hr : ContDiffOn ℝ 1 v {x | v x ≠ 0})
    (hIv : LocallyIntegrable (fun x => ‖grad v x‖^2) μ)
    (hw : ContDiff ℝ 1 w) (hc : HasCompactSupport w) (hs : tsupport w ∩ {x | v x ≠ 0} ⊆ U) :
    (∫ x, w x * ⟪grad u x, grad v x⟫_ℝ ∂μ) =
      ∫ x, k^2 * w x * u x * v x - v x * fderiv ℝ w x (grad u x) ∂μ := by
  let f := fun x => fderiv ℝ w x (grad u x)
  let g := fun x => w x*⟪grad v x, grad u x⟫_ℝ
  let b := fun x => w x*u x
  have huI := locallyIntegrable_norm_sq μ hu
  have mf : Measurable f := (continuous_fst.clm_apply continuous_snd).measurable.comp ((hw.continuous_fderiv le_rfl).measurable.prodMk (measurable_grad hu.continuous))
  have hiu : LocallyIntegrable (fun x => ‖grad u x‖) μ := by
    apply ((locallyIntegrable_const (μ := μ) (1:ℝ)).add huI).mono (measurable_grad hu.continuous).norm.aestronglyMeasurable
    apply ae_of_all
    intro x
    change ‖‖grad u x‖‖ ≤ ‖1+‖grad u x‖^2‖
    rw [Real.norm_of_nonneg (norm_nonneg _), Real.norm_of_nonneg (by positivity)]
    nlinarith [sq_nonneg (‖grad u x‖-1)]
  have hif : Integrable (fun x => v x*f x) μ := by
    have H := hiu.integrable_smul_left_of_hasCompactSupport
      (hv.abs.mul (hw.continuous_fderiv le_rfl).norm) (hc.fderiv ℝ).norm.mul_left
    refine H.mono' (hv.measurable.mul mf).aestronglyMeasurable (ae_of_all _ fun x => ?_)
    rw [norm_mul, Real.norm_eq_abs]
    change |v x| * ‖fderiv ℝ w x (grad u x)‖ ≤ |v x| *‖fderiv ℝ w x‖*‖grad u x‖
    rw [mul_assoc]
    gcongr
    exact (fderiv ℝ w x).le_opNorm _
  have M : Measurable (fun x => ⟪grad v x, grad u x⟫_ℝ) := continuous_inner.measurable.comp ((measurable_grad hv).prodMk (measurable_grad hu.continuous))
  have hg : Integrable g μ := by
    have H : LocallyIntegrable (fun x => ⟪grad v x, grad u x⟫_ℝ) μ := by
      apply (hIv.add huI).mono M.aestronglyMeasurable (ae_of_all _ fun x => ?_)
      change ‖⟪grad v x, grad u x⟫_ℝ‖ ≤ ‖‖grad v x‖^2+‖grad u x‖^2‖
      rw [Real.norm_eq_abs, Real.norm_of_nonneg (by positivity)]
      exact (abs_real_inner_le_norm _ _).trans (by nlinarith [sq_nonneg (‖grad v x‖-‖grad u x‖), sq_nonneg ‖grad u x‖, sq_nonneg ‖grad v x‖])
    exact H.integrable_smul_left_of_hasCompactSupport hw.continuous hc
  have hbc : Continuous b := hw.continuous.mul hu.continuous
  have hib : Integrable (fun x => v x*b x) μ :=
    (hv.mul hbc).integrable_of_hasCompactSupport hc.mul_right.mul_left
  obtain ⟨i1, l1⟩ := cut_integral μ hv mf hif
  obtain ⟨i2, l2⟩ := slope_integral μ hv hg (fun x hx => by simp [g, grad, hx])
  obtain ⟨_, l3⟩ := cut_integral μ hv hbc.measurable hib
  have he (n : ℕ) : (∫ x, cut (level n) (v x)*f x ∂μ) + (∫ x, slope (level n) (v x)*g x ∂μ) =
      k^2 * (∫ x, cut (level n) (v x)*b x ∂μ) := by
    rw [← integral_add (i1 n) (i2 n)]
    simpa only [g, b, f, mul_assoc, mul_comm, mul_left_comm] using
      (mixed_cut μ hu hv hr hw hc hs (level_pos n)).2
  have heq := tendsto_nhds_unique (l1.add l2) ((l3.const_mul (k^2)).congr' (Eventually.of_forall fun n => (he n).symm))
  have hh : (∫ x, w x*⟪grad u x, grad v x⟫_ℝ ∂μ) = ∫ x, g x ∂μ := by simp only [g, real_inner_comm (grad u _) (grad v _)]
  rw [hh]
  have hb : (fun x => k^2*w x*u x*v x) = fun x => k^2*(v x*b x) := by ext x; dsimp [b]; ring
  simp_rw [fun x => congrFun hb x]
  rw [integral_sub (hib.const_mul _) hif, integral_const_mul]
  linarith

theorem weighted_energy {k : ℝ} {U : Set E} {u w : E → ℝ} (hu : Field k U u)
    (hw : ContDiff ℝ 1 w) (hc : HasCompactSupport w) :
    (∫ x, w x * ‖grad u x‖^2 ∂μ) =
      ∫ x, k^2 * w x * u x^2 - u x * fderiv ℝ w x (grad u x) ∂μ := by
  have hs : {x | u x ≠ 0} ⊆ U := fun x hx => by by_contra h; exact hx (hu.exterior x h)
  simpa only [real_inner_self_eq_norm_sq, sq, mul_assoc] using
    mixed_energy μ hu hu.continuous ((hu.regular.of_le (by decide)).mono hs) (locallyIntegrable_norm_sq μ hu)
      hw hc (inter_subset_right.trans hs)

end Schiffer.WeakEnergy
