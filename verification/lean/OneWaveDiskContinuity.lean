import OneWaveDiskMultipole
import OneWaveNicholson
import Mathlib.Analysis.PSeries

/-! # Fourier wall regularity and continuity of the isolated outgoing disk field -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter MeasureTheory AddCircle
open scoped Topology BigOperators
noncomputable section
local instance : Fact (0 < 2*π) := ⟨by positivity⟩
local instance : CompactSpace Angle := inferInstanceAs (CompactSpace (AddCircle (2*π)))

/-- Integration by parts on the physical circle, with zero endpoint term. -/
theorem circularCoeff_deriv (g v : C(Angle,ℂ))
    (d : ∀ x : ℝ, HasDerivAt (fun s : ℝ => g (s : Angle)) (v (x : Angle)) x)
    {k : ℤ} (hk : k ≠ 0) :
    fourierCoeff g k = (Complex.I*(k:ℂ))⁻¹ * fourierCoeff v k := by
  let T := 2*π
  have hT : 0 < T := two_pi_pos
  have shift (f : C(Angle,ℂ)) : fourierCoeff f k =
      fourierCoeffOn hT (fun s : ℝ => f (s : Angle)) k := by
    rw [fourierCoeff_eq_intervalIntegral _ k 0,fourierCoeffOn_eq_integral]
    simp [T]
    apply intervalIntegral.integral_congr
    intro x _
    congr 1
  have inte := (v.continuous.comp Angle.continuous_coe).intervalIntegrable (μ:=volume) 0 T
  have ibp := fourierCoeffOn_of_hasDerivAt hT hk (fun x _ => d x) inte
  rw [shift,shift]
  rw [ibp]
  have per : ((T:ℝ):Angle) = 0 := AddCircle.coe_period (2*π)
  simp only [per,Angle.coe_zero,sub_self,mul_zero,zero_sub,Complex.ofReal_zero,sub_zero]
  dsimp [T]; push_cast
  have hk' : (k:ℂ) ≠ 0 := by exact_mod_cast hk
  have hp : (π:ℂ) ≠ 0 := by exact_mod_cast pi_pos.ne'
  field_simp [hk',hp]

/-- Two continuous angular derivatives suffice for absolute summability of
the actual Fourier coefficients. -/
theorem circularCoeff_summable (g v w : C(Angle,ℂ))
    (d : ∀ x : ℝ, HasDerivAt (fun s : ℝ => g (s : Angle)) (v (x : Angle)) x)
    (d' : ∀ x : ℝ, HasDerivAt (fun s : ℝ => v (s : Angle)) (w (x : Angle)) x) :
    Summable (fourierCoeff g) := by
  have p := (Real.summable_one_div_int_pow (p:=2)).mpr (by norm_num)
  apply (p.mul_left ‖w‖).of_norm_bounded_eventually
  filter_upwards [Filter.eventually_cofinite_ne (0:ℤ)] with k hk
  rw [circularCoeff_deriv g v d hk,circularCoeff_deriv v w d' hk]
  simp only [norm_mul,norm_inv,Complex.norm_I,one_mul]
  have bound := fourierCoeff_oscillation w hk 0 (ε:=‖w‖) (fun θ => by simpa using w.norm_coe_le_norm θ)
  have ne : (k:ℝ) ≠ 0 := by exact_mod_cast hk
  have m := mul_le_mul_of_nonneg_left bound (sq_nonneg ‖(k:ℂ)‖⁻¹)
  calc
    _ = ‖(k:ℂ)‖⁻¹^2*‖fourierCoeff w k‖ := by ring
    _ ≤ ‖(k:ℂ)‖⁻¹^2*‖w‖ := m
    _ = _ := by rw [show ‖(k:ℂ)‖ = |(k:ℝ)| by norm_cast]; rw [inv_pow, sq_abs]; ring

private theorem laplaceKernel_anti : AntitoneOn Nicholson.laplaceKernel (Ioi 0) := by
  intro a ha b _ hab
  let μ := volume.restrict (Ioi (0:ℝ))
  have hi : Integrable (fun s => exp (-a*cosh s)) μ := by
    apply (exp_neg_integrableOn_Ioi 0 ha).mono'
    · exact (continuous_exp.comp (continuous_const.mul continuous_cosh)).aestronglyMeasurable
    · filter_upwards [ae_restrict_mem (μ:=volume) measurableSet_Ioi] with t ht
      rw [Real.norm_of_nonneg (exp_pos _).le]
      apply exp_le_exp.mpr
      have st := (self_le_sinh_iff.mpr ht.le).trans (sinh_lt_cosh (x:=t)).le
      exact mul_le_mul_of_nonpos_left st (neg_nonpos.mpr ha.le)
  apply integral_mono_of_nonneg (ae_of_all μ (fun _ => (exp_pos _).le)) hi
  exact ae_of_all μ (fun s => exp_le_exp.mpr (mul_le_mul_of_nonneg_right (neg_le_neg hab) (cosh_pos s).le))

/-- Nicholson's formula implies contraction of each radial Hankel
multiplier on every closed exterior annulus, uniformly in angular order. -/
theorem normalized_hankel_contraction {H : ℕ → ℝ → ℂ}
    (nich : ∀ m r, 0 < r → ‖H m r‖^2 = (8/π^2) *
      ∫ t in Ioi (0:ℝ), Nicholson.integrand Nicholson.laplaceKernel m r t)
    (n : ℕ) {t R : ℝ} (ht : 0 < t) (hR : t ≤ R) : ‖H n R/H n t‖ ≤ 1 := by
  have pos := (Nicholson.fourier_mode_inputs nich (a:=t) (b:=t+1) ht (by linarith)).1 n t ht
  rw [norm_div,div_le_one (norm_pos_iff.mpr pos)]
  have integ := integral_mono_ae (Nicholson.nicholson_integrable n (ht.trans_le hR))
    (Nicholson.nicholson_integrable n ht) (by
      filter_upwards [ae_restrict_mem (μ:=volume) measurableSet_Ioi] with s hs
      apply mul_le_mul_of_nonneg_right _ (cosh_pos _).le
      have sh := sinh_pos_iff.mpr hs
      exact laplaceKernel_anti (mul_pos (mul_pos zero_lt_two ht) sh)
        (mul_pos (mul_pos zero_lt_two (ht.trans_le hR)) sh)
        (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hR (by norm_num)) sh.le))
  have h := mul_le_mul_of_nonneg_left integ (show 0 ≤ 8/π^2 by positivity)
  rw [←nich n _ (ht.trans_le hR),←nich n _ ht] at h
  nlinarith only [h,norm_nonneg (H n R),norm_nonneg (H n t)]

/-- An absolutely convergent angular trace gives uniform convergence of
the separated fields on the entire closed exterior and continuity at the wall. -/
private theorem diskScatter_continuous_annulus {H : ℕ → ℝ → ℂ} (g : C(Angle,ℂ)) (d : Disk)
    (ht : 0 < d.radius) (hs : Summable (fourierCoeff g))
    (hc : ∀ n, ContinuousOn (H n) (Ioi 0))
    {T K : ℝ} (contract : ∀ n R, R ∈ Icc d.radius T → ‖H n R/H n d.radius‖ ≤ K) :
    ContinuousOn (diskScatter H g d) {x | dist x d.center ∈ Icc d.radius T} := by
  let S := {x : ℂ | dist x d.center ∈ Icc d.radius T}
  let θ (x : ℂ) : Angle := (x-d.center).arg
  have angle : ContinuousOn θ S := by
    intro x hx
    have hn : x-d.center ≠ 0 := sub_ne_zero.mpr (dist_pos.mp (ht.trans_le hx.1))
    have diff : ContinuousAt (fun z : ℂ => z - d.center) x := continuousAt_id.sub continuousAt_const
    exact ((Complex.continuousAt_arg_coe_angle hn).comp (f:=fun z : ℂ => z - d.center) diff).continuousWithinAt
  have phase (j : ℤ) : ContinuousOn (fun x => fourier j (θ x)) S :=
    (fourier j).continuous.comp_continuousOn angle
  have rad (n : ℕ) : ContinuousOn (fun x => H n (dist x d.center)/H n d.radius) S :=
    ((hc n).comp (continuous_id.dist continuous_const).continuousOn
      (fun _ hx => ht.trans_le hx.1)).div_const _
  have h (j : ℤ) (x : ℂ) : ‖fourierCoeff g j * fourier j (θ x)‖ = ‖fourierCoeff g j‖ := by
    rw [norm_mul,show ‖fourier j (θ x)‖=1 from Circle.norm_coe _,mul_one]
  have hp := hs.norm.comp_injective (show Function.Injective (fun n : ℕ => (n:ℤ)+1) by intro i j h; dsimp at h; omega)
  have hn := hs.norm.comp_injective (show Function.Injective (fun n : ℕ => -((n:ℤ)+1)) by intro i j h; dsimp at h; omega)
  apply ContinuousOn.add (continuousOn_const.mul (rad 0))
  refine continuousOn_tsum ?_ ((hp.add hn).mul_right K) ?_
  · intro n
    exact ((continuousOn_const.mul (phase _)).add (continuousOn_const.mul (phase _))).neg.mul (rad _)
  · intro n x hx
    change ‖-(fourierCoeff g _ * fourier _ (θ x) + fourierCoeff g _ * fourier _ (θ x))*_‖ ≤ _
    rw [norm_mul,norm_neg]
    apply mul_le_mul _ (contract _ _ hx) (norm_nonneg _) (by dsimp; positivity)
    exact (norm_add_le ..).trans (by rw [h,h]; rfl)

/-- Compact-annulus radial bounds suffice for wall continuity. -/
theorem diskScatter_continuous {H : ℕ → ℝ → ℂ} (g : C(Angle,ℂ)) (d : Disk)
    (ht : 0 < d.radius) (hs : Summable (fourierCoeff g))
    (hc : ∀ n, ContinuousOn (H n) (Ioi 0))
    (bounded : ∀ T > d.radius, ∃ K, ∀ n R, R ∈ Icc d.radius T → ‖H n R/H n d.radius‖ ≤ K) :
    ContinuousOn (diskScatter H g d) (closure (closedBall d.center d.radius)ᶜ) := by
  let S := {x : ℂ | d.radius ≤ dist x d.center}
  have hsub : closure (closedBall d.center d.radius)ᶜ ⊆ S := by
    apply closure_minimal _ (isClosed_le continuous_const (continuous_id.dist continuous_const))
    intro x hx
    exact (lt_of_not_ge (show ¬ dist x d.center ≤ d.radius from hx)).le
  apply ContinuousOn.mono _ hsub
  intro x hx
  let T := dist x d.center + 1
  have hT : dist x d.center < T := by dsimp [T]; linarith
  obtain ⟨K,hK⟩ := bounded T (lt_of_le_of_lt hx hT)
  have on := diskScatter_continuous_annulus g d ht hs hc hK
  apply (on (x:=x) ⟨hx,hT.le⟩).mono_of_mem_nhdsWithin
  have near : ∀ᶠ z in 𝓝[S] x, dist z d.center < T :=
    (gt_mem_nhds hT |> (continuous_id.dist continuous_const).continuousAt.tendsto.eventually).filter_mono nhdsWithin_le_nhds
  filter_upwards [self_mem_nhdsWithin,near] with z hz hz'
  exact ⟨hz,hz'.le⟩

end
end OneWave.DiskGeometry
