import OneWaveFluxStability
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls

/-! # The first angular mode and cutoff used by the two-wall construction -/

noncomputable section
open Set Complex Filter Metric MeasureTheory
open scoped Topology ComplexConjugate
namespace OneWave.Flux

/-- Fixed smooth radial cutoff, constant in neighborhoods of both circles. -/
def wallCut (a b : ℝ) (r : ℝ) : ℝ := Real.smoothTransition ((3*(r-a) - (b-a))/(b-a))

theorem wallCut_smooth (a b : ℝ) : ContDiff ℝ 2 (wallCut a b) := by
  apply Real.smoothTransition.contDiff.comp
  fun_prop

theorem wallCut_zero {a b r : ℝ} (hab : a < b) (hr : r ≤ (2*a+b)/3) : wallCut a b r = 0 := by
  exact Real.smoothTransition.zero_of_nonpos (div_nonpos_of_nonpos_of_nonneg (by linarith) (sub_nonneg.mpr hab.le))

theorem wallCut_one {a b r : ℝ} (hab : a < b) (hr : (a+2*b)/3 ≤ r) : wallCut a b r = 1 := by
  exact Real.smoothTransition.one_of_one_le ((le_div_iff₀ (sub_pos.mpr hab)).mpr (by linarith))

def firstMode (Z : ℝ → ℝ) (r : ℝ) : ℝ := Z r / r

theorem firstMode_regular {Z : ℝ → ℝ} {r : ℝ} (hr : r ≠ 0) (h : ContDiffAt ℝ 2 Z r) :
    ContDiffAt ℝ 2 (firstMode Z) r := h.div contDiffAt_id hr

theorem firstMode_deriv {Z : ℝ → ℝ} {r : ℝ} (hr : r ≠ 0) (h : DifferentiableAt ℝ Z r) :
    deriv (firstMode Z) r = (deriv Z r*r - Z r)/r^2 := by
  simpa only [firstMode,mul_one] using (h.hasDerivAt.fun_div (hasDerivAt_id' r) hr).deriv

/-- Conversion from the order-one Bessel equation to the amplitude equation
for Z(r) exp(iθ) = (Z(r)/r) z. -/
theorem firstMode_ode {Z : ℝ → ℝ} {r k : ℝ} (hr : r ≠ 0) (h : ContDiffAt ℝ 2 Z r)
    (he : r^2*deriv (deriv Z) r + r*deriv Z r + ((k*r)^2-1)*Z r = 0) :
    radialOp k (firstMode Z) r = 0 := by
  have d := (h.differentiableAt (by decide : (1:WithTop ℕ∞) ≤ 2)).hasDerivAt
  have dd : DifferentiableAt ℝ (deriv Z) r :=
    ((h.fderiv_right (by decide : (1:WithTop ℕ∞)+1 ≤ 2)).clm_apply (contDiffAt_const (c := (1:ℝ)))).differentiableAt le_rfl
  have hood : deriv (firstMode Z) =ᶠ[𝓝 r] (fun x => (deriv Z x*x - Z x)/x^2) := by
    filter_upwards [h.eventually (by decide),continuousAt_id.eventually_ne hr] with x hx hxn
    exact firstMode_deriv hxn (hx.differentiableAt (by decide))
  have hdd := (((dd.hasDerivAt.fun_mul (hasDerivAt_id' r)).sub d).fun_div ((hasDerivAt_id' r).pow 2) (pow_ne_zero 2 hr)).deriv
  simp only [Pi.pow_apply, Pi.sub_apply] at hdd
  unfold radialOp
  rw [hood.deriv_eq,hdd,firstMode_deriv hr d.differentiableAt]
  dsimp only [firstMode,Pi.pow_apply,Pi.sub_apply,Pi.mul_apply]
  field_simp [hr] at *
  linear_combination r*he

/-- The reference volume factor for the order-one Bessel profile. -/
theorem firstMode_reference (μ : Measure ℂ) [μ.IsAddHaarMeasure] {Z : ℝ → ℝ} {a b k : ℝ}
    (ha : 0 < a) (hab : a < b) (hZ : ∀ r ∈ Icc a b, ContDiffAt ℝ 2 Z r)
    (hode : ∀ r ∈ Ioo a b, r^2*deriv (deriv Z) r + r*deriv Z r + ((k*r)^2-1)*Z r = 0)
    (hZa : Z a = 0) (hZb : Z b = 0) :
    (∫ z in annulus a b, (conj (radialMode (firstMode Z) z)*
      (InnerProductSpace.laplacian (radialMode (wallCut a b)) z + k^2 • radialMode (wallCut a b) z)).re ∂μ) =
      -(2*μ.real (ball (0:ℂ) 1)*b^2*deriv Z b) := by
  have hbp := ha.trans hab
  rw [reference_value μ ha hab (fun r hr => firstMode_regular (ha.trans_le hr.1).ne' (hZ r hr))
    (wallCut_smooth a b) (fun r hr => firstMode_ode (ha.trans hr.1).ne' (hZ r ⟨hr.1.le,hr.2.le⟩) (hode r hr))
    (by simp [firstMode,hZa]) (by simp [firstMode,hZb]) (wallCut_zero hab (by linarith)) (wallCut_one hab (by linarith))]
  rw [firstMode_deriv hbp.ne' ((hZ _ ⟨hab.le,le_rfl⟩).differentiableAt (by decide)),hZb]
  field_simp
  ring

/-- The planar area normalization gives the reference constant in the
volume formulation with its minus sign. -/
theorem area_firstMode_reference {Z : ℝ → ℝ} {a b k : ℝ}
    (ha : 0 < a) (hab : a < b) (hZ : ∀ r ∈ Icc a b, ContDiffAt ℝ 2 Z r)
    (hode : ∀ r ∈ Ioo a b, r^2*deriv (deriv Z) r + r*deriv Z r + ((k*r)^2-1)*Z r = 0)
    (hZa : Z a = 0) (hZb : Z b = 0) :
    (∫ z in annulus a b, (conj (radialMode (firstMode Z) z)*
      (InnerProductSpace.laplacian (radialMode (wallCut a b)) z + k^2 • radialMode (wallCut a b) z)).re) =
      -(2*Real.pi*b^2*deriv Z b) := by
  rw [firstMode_reference volume ha hab hZ hode hZa hZb]
  simp [Measure.real_def,Complex.volume_ball]

variable {ι : Type*} {L : Filter ι}

/-- The changing regions fill every strictly smaller reference annulus and
eventually fit in every larger one. -/
def AnnulusConvergence (Ω : ι → Set ℂ) (L : Filter ι) (a b : ℝ) : Prop :=
  ∀ ε > 0, ∀ᶠ i in L, annulus (a+ε) (b-ε) ⊆ Ω i ∧ Ω i ⊆ annulus (a-ε) (b+ε)

private theorem AnnulusConvergence.ae_mem {a b : ℝ} {Ω : ι → Set ℂ}
    (μ : Measure ℂ) [μ.IsAddHaarMeasure] (H : AnnulusConvergence Ω L a b) :
    ∀ᵐ z ∂μ, ∀ᶠ i in L, (z ∈ Ω i ↔ z ∈ annulus a b) := by
  have hne (r : ℝ) : ∀ᵐ z ∂μ, ‖z‖ ≠ r := by
    simpa only [ae_iff,not_not, ← mem_sphere_zero_iff_norm] using μ.addHaar_sphere 0 r
  filter_upwards [hne a,hne b] with z hza hzb
  rcases lt_or_gt_of_ne hza with ha | ha
  · filter_upwards [H ((a-‖z‖)/2) (half_pos (sub_pos.mpr ha))] with i hi
    exact ⟨fun h => False.elim (by linarith [(hi.2 h).1]),fun h => False.elim (by linarith [h.1])⟩
  rcases lt_or_gt_of_ne hzb with hb | hb
  · let ε := min (‖z‖-a) (b-‖z‖)/2
    have he : 0 < ε := half_pos (lt_min (sub_pos.mpr ha) (sub_pos.mpr hb))
    filter_upwards [H ε he] with i hi
    exact iff_of_true (hi.1 (show z ∈ annulus (a+ε) (b-ε) from ⟨by dsimp [ε]; linarith [min_le_left (‖z‖-a) (b-‖z‖)],
      by dsimp [ε]; linarith [min_le_right (‖z‖-a) (b-‖z‖)]⟩)) ⟨ha,hb⟩
  · filter_upwards [H ((‖z‖-b)/2) (half_pos (sub_pos.mpr hb))] with i hi
    exact ⟨fun h => False.elim (by linarith [(hi.2 h).2]),fun h => False.elim (by linarith [h.2])⟩

/-- A single smooth cutoff supplies the correct trace on both moving walls
and a nonzero volume factor. No smoothness of the moving walls is needed. -/
theorem exists_cutoff_stable [L.IsCountablyGenerated] (μ : Measure ℂ) [μ.IsAddHaarMeasure]
    {a b k : ℝ} (ha : 0 < a) (hab : a < b) {Z : ℝ → ℝ}
    (hZ : ∀ r > 0, ContDiffAt ℝ 2 Z r)
    (hode : ∀ r ∈ Ioo a b, r^2*deriv (deriv Z) r + r*deriv Z r + ((k*r)^2-1)*Z r = 0)
    (hZa : Z a = 0) (hZb : Z b = 0) (hsimple : deriv Z b ≠ 0)
    {Ω lowerWall upperWall : ι → Set ℂ} (hme : ∀ i, MeasurableSet (Ω i)) (hs : AnnulusConvergence Ω L a b)
    (hlow : ∀ ε > 0, ∀ᶠ i in L, ∀ z ∈ lowerWall i, ‖z‖ ≤ a+ε)
    (hhigh : ∀ ε > 0, ∀ᶠ i in L, ∀ z ∈ upperWall i, b-ε ≤ ‖z‖)
    {u : ι → ℂ → ℂ} (hr : ∀ i, ContinuousOn (u i) (band a b))
    (hu : TendstoUniformlyOn u (radialMode (firstMode Z)) L (band a b)) :
    ∃ χ : ℝ → ℝ, ContDiff ℝ 2 χ ∧ ∀ᶠ i in L, (∀ z ∈ lowerWall i, χ ‖z‖ = 0) ∧
      (∀ z ∈ upperWall i, χ ‖z‖ = 1) ∧
      (∫ z in Ω i, (conj (u i z)*(InnerProductSpace.laplacian (radialMode χ) z + k^2 • radialMode χ z)).re ∂μ) ≠ 0 := by
  let χ := wallCut a b
  have hc := wallCut_smooth a b
  have hpos {z : ℂ} (hz : z ∈ band a b) : 0 < ‖z‖ := (half_pos ha).trans_le hz.2
  have h₀ : ContinuousOn (radialMode (firstMode Z)) (band a b) := by
    intro z hz
    have hf := (firstMode_regular (hpos hz).ne' (hZ ‖z‖ (hpos hz))).continuousAt
    exact ((hf.comp continuous_norm.continuousAt).smul continuousAt_id).continuousWithinAt
  have hg : ContinuousOn (fun z => InnerProductSpace.laplacian (radialMode χ) z + k^2 • radialMode χ z) (band a b) := by
    apply ContinuousOn.congr _ (fun z hz => radialMode_operator hc k (norm_pos_iff.mp (hpos hz)))
    intro z hz
    have dχ : ContDiff ℝ 1 (deriv χ) := (contDiff_succ_iff_deriv.mp hc).2.2
    have hreg : ContinuousAt (radialOp k χ) ‖z‖ :=
      (((dχ.continuous_deriv le_rfl).continuousAt).add ((continuousAt_const.div continuousAt_id (hpos hz).ne').mul
        dχ.continuous.continuousAt)).add (continuousAt_const.mul hc.continuous.continuousAt)
    exact ((hreg.comp continuous_norm.continuousAt).smul continuousAt_id).continuousWithinAt
  have hd : ∀ᶠ i in L, Ω i ⊆ band a b := by
    filter_upwards [hs (min (a/2) 1) (lt_min (half_pos ha) one_pos)] with i hi z hz
    exact ⟨mem_closedBall_zero_iff.mpr (by linarith [(hi.2 hz).2,min_le_right (a/2) 1]),
      by change a/2 ≤ ‖z‖; linarith [(hi.2 hz).1,min_le_left (a/2) 1]⟩
  have H := moving_integral_tendsto μ ha hme hd (hs.ae_mem μ) hu hr h₀ hg
  rw [firstMode_reference μ ha hab (fun r hr => hZ r (ha.trans_le hr.1)) hode hZa hZb] at H
  have hv : 0 < μ.real (ball (0:ℂ) 1) := ENNReal.toReal_pos (measure_ball_pos μ _ one_pos).ne' measure_ball_lt_top.ne
  have hbp := ha.trans hab
  have hn := H.eventually_ne (neg_ne_zero.mpr (mul_ne_zero (by positivity : 2*μ.real (ball (0:ℂ) 1)*b^2 ≠ 0) hsimple))
  refine ⟨χ,hc,?_⟩
  filter_upwards [hlow ((b-a)/3) (by linarith),hhigh ((b-a)/3) (by linarith),hn] with i hL hH hN
  exact ⟨fun z hz => wallCut_zero hab (by linarith [hL z hz]),
    fun z hz => wallCut_one hab (by linarith [hH z hz]),hN⟩

end OneWave.Flux
