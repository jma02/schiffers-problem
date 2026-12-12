import OneWaveRegularPolar
import OneWaveRegularProportional
import OneWaveRegularRatio

/-! # Fourier reconstruction of regular waves from one interior circle -/

open Set Filter Metric Topology MeasureTheory Real AddCircle
open scoped Classical
noncomputable section

namespace OneWave.Regular

open RegularBessel
attribute [local instance] period_positive

theorem classical_moment {f : ℂ → ℂ} {c : ℂ} {T r s : ℝ}
    (hu : ContDiffOn ℝ 2 f (ball c T)) (hp : ∀ z ∈ ball c T, InnerProductSpace.laplacian f z = -f z)
    (m : ℤ) (hs : s∈Ioo 0 T) (hr : r∈Ioo 0 T) (hn : Jc m.natAbs s≠0) :
    moment f c m r = moment f c m s * (Jc m.natAbs r/Jc m.natAbs s) := by
  have eqn : (m.natAbs:ℂ)^2=(m:ℂ)^2 := by simpa only [Int.cast_pow,Int.cast_natCast,Nat.cast_pow] using congrArg (fun a : ℤ ↦ (a:ℂ)) (Int.natAbs_sq m)
  have H := proportional m.natAbs (fun t ht ↦ moment_deriv (hu.of_le (by decide)) m ht)
    (fun t ht ↦ firstMoment_deriv hu m ht)
    (fun t ht ↦ by rw [eqn]; exact radial_equation hu hp m ((abs_of_pos ht.1).trans_lt ht.2)) hs hr hn
  apply H.trans
  ring

theorem moment_norm_le {f : ℂ → ℂ} {c : ℂ} {r B : ℝ} (m : ℤ)
    (h : ∀ θ : Angular, ‖f (c+r • unitRay θ)‖≤B) : ‖moment f c m r‖ ≤ B := by
  exact (norm_integral_le_of_norm_le_const (μ:=@haarAddCircle (2*π) period_positive) (C:=B)
    (ae_of_all _ fun θ ↦ by
      change ‖fourier (-m) θ • f (c+r • unitRay θ)‖ ≤ _
      rw [norm_smul,show ‖fourier (-m) θ‖=1 from Circle.norm_coe _,one_mul]
      exact h θ)).trans_eq (by simp)

theorem moment_dist {f g : ℂ → ℂ} {c : ℂ} {r B : ℝ} (m : ℤ)
    (hf : Continuous (fun θ : Angular ↦ f (c+r • unitRay θ)))
    (hg : Continuous (fun θ : Angular ↦ g (c+r • unitRay θ)))
    (h : ∀ θ : Angular, ‖f (c+r • unitRay θ)-g (c+r • unitRay θ)‖≤B) :
    dist (moment f c m r) (moment g c m r) ≤ B := by
  let σ := @haarAddCircle (2*π) period_positive
  have int {q : Angular → ℂ} (hq : Continuous q) : Integrable (fun θ ↦ fourier (-m) θ * q θ) σ :=
    ((fourier _).continuous.mul hq).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  rw [dist_eq_norm]
  have he : moment f c m r-moment g c m r = moment (fun z ↦ f z-g z) c m r := by
    change (∫ θ : Angular, fourier (-m) θ*f (c+r • unitRay θ) ∂σ) -
      (∫ θ : Angular, fourier (-m) θ*g (c+r • unitRay θ) ∂σ) =
      ∫ θ : Angular, fourier (-m) θ*(f (c+r • unitRay θ)-g (c+r • unitRay θ)) ∂σ
    rw [← integral_sub (int hf) (int hg)]
    simp only [mul_sub]
  rw [he]
  exact moment_norm_le m h

/-- Coefficient propagation is preserved by closure in the physical disk
supremum norm, even before differentiability of the limit is known. -/
theorem value_moment {L T s r : ℝ} (F : Regular L) (c : ℂ) (sub : ball c T ⊆ closedBall 0 L)
    (m : ℤ) (hs : s∈Ioo 0 T) (hr : r∈Ioo 0 T) (hn : Jc m.natAbs s≠0) :
    moment (value F) c m r = moment (value F) c m s*(Jc m.natAbs r/Jc m.natAbs s) := by
  let A := Jc m.natAbs r/Jc m.natAbs s
  apply eq_of_forall_dist_le
  intro ε he
  let δ := ε/(1+‖A‖)
  have hδ : 0<δ := div_pos he (by positivity)
  obtain ⟨f,had,hbound⟩ := F.approximable δ hδ
  have ha := had.analytic.mono sub
  have eqn := classical_moment (ha.contDiffOn (n:=2) isOpen_ball.uniqueDiffOn) (fun z hz ↦ had.choose_spec.2.2.2 z (had.choose_spec.2.1 (sub hz)))
    m hs hr hn
  have close (t : ℝ) (ht : t∈Ioo 0 T) : dist (moment f c m t) (moment (value F) c m t)≤δ := by
    let P (θ : Angular) := c+t • unitRay θ
    have cp : Continuous P := continuous_const.add (continuous_const.smul continuous_unitRay)
    have mem (θ : Angular) : P θ ∈ ball c T := by simpa [P,mem_ball,dist_eq_norm,norm_smul,Real.norm_eq_abs,abs_of_pos ht.1] using ht.2
    exact moment_dist m (ha.continuousOn.comp_continuous cp mem) (F.continuousOn_value.comp_continuous cp (fun θ ↦ sub (mem θ)))
      (fun θ ↦ (hbound _ (sub (mem θ))).le)
  change dist _ (_*A) ≤ ε
  calc
    _ ≤ dist (moment (value F) c m r) (moment f c m r) + dist (moment f c m r) (moment (value F) c m s*A) := dist_triangle _ _ _
    _ ≤ δ+δ*‖A‖ := by
      apply add_le_add (by rw [dist_comm]; exact close r hr)
      rw [eqn,dist_eq_norm,← sub_mul,norm_mul]
      exact mul_le_mul_of_nonneg_right (close s hs) (norm_nonneg _)
    _ = _ := by dsimp [δ]; field_simp

private theorem angular_series {L T s r : ℝ} (F : Regular L) (c : ℂ) (sub : ball c T ⊆ closedBall 0 L)
    (hs : s∈Ioo 0 T) (hr : r∈Ioo 0 s) (hj : ∀ n, Jc n s≠0) (θ : Angular) :
    HasSum (fun m : ℤ ↦ moment (value F) c m s*(Jc m.natAbs r/Jc m.natAbs s)*fourier m θ)
      (value F (c+r • unitRay θ)) := by
  let g : C(Angular,ℂ) := ⟨fun θ ↦ value F (c+r • unitRay θ),
    F.continuousOn_value.comp_continuous (continuous_const.add (continuous_const.smul continuous_unitRay))
      (fun θ ↦ sub (by simpa [mem_ball,dist_eq_norm,norm_smul,Real.norm_eq_abs,abs_of_pos hr.1] using hr.2.trans hs.2))⟩
  have hm (m : ℤ) : fourierCoeff g m=moment (value F) c m s*(Jc m.natAbs r/Jc m.natAbs s) :=
    value_moment F c sub m hs ⟨hr.1,hr.2.trans hs.2⟩ (hj _)
  obtain ⟨C,hC,hb⟩ := ratio_bound hs.1 hj r
  have hq0 : 0≤r/s := div_nonneg hr.1.le hs.1.le
  have hq1 : r/s<1 := (div_lt_one hs.1).mpr hr.2
  have hg : Summable (fun m : ℤ ↦ (r/s)^m.natAbs) := by
    apply summable_int_iff_summable_nat_and_neg.mpr
    simpa using And.intro (summable_geometric_of_lt_one hq0 hq1) (summable_geometric_of_lt_one hq0 hq1)
  have h : Summable (fourierCoeff g) := by
    apply Summable.of_norm_bounded (hg.mul_left (‖F‖*C))
    intro m
    rw [hm,norm_mul,mul_assoc]
    apply mul_le_mul (moment_norm_le m (fun θ ↦ norm_value_le F _)) _ (norm_nonneg _) (norm_nonneg _)
    simpa [Complex.norm_real,Real.norm_eq_abs,abs_of_pos hr.1] using
      hb m.natAbs r (by simp [Real.norm_eq_abs,abs_of_pos hr.1])
  exact (has_pointwise_sum_fourier_series_of_summable h θ).congr_fun (fun m ↦ by rw [← hm]; rfl)

theorem unitRay_arg (z : ℂ) (hz : z≠0) : unitRay (z.arg:Angular)=z/(‖z‖:ℂ) := by
  rw [unitRay,character_coe]
  simp only [Int.cast_one,one_mul]
  apply (eq_div_iff (by exact_mod_cast norm_ne_zero_iff.mpr hz)).mpr
  simpa only [mul_comm] using Complex.norm_mul_exp_arg_mul_I z

theorem character_arg (m : ℤ) (z : ℂ) (hz : z≠0) : fourier m (z.arg:Angular)=(z/(‖z‖:ℂ))^m := by
  rw [← unitRay_arg z hz,unitRay,character_coe,character_coe,Int.cast_one,one_mul,← Complex.exp_int_mul]
  congr 1
  ring

theorem hasSum_centered {L T s : ℝ} (F : Regular L) (c : ℂ) (sub : ball c T ⊆ closedBall 0 L)
    (hs : s∈Ioo 0 T) (hj : ∀ n, Jc n s≠0) {z : ℂ} (hz : z≠0) (hr : ‖z‖<s) :
    HasSum (fun m : ℤ ↦ moment (value F) c m s*(Jc m.natAbs ‖z‖/Jc m.natAbs s)*(z/(‖z‖:ℂ))^m)
      (value F (c+z)) := by
  have H := angular_series F c sub hs ⟨norm_pos_iff.mpr hz,hr⟩ hj (z.arg:Angular)
  have h : (‖z‖:ℂ)*(z/(‖z‖:ℂ))=z := by field_simp [show (‖z‖:ℂ)≠0 by exact_mod_cast norm_ne_zero_iff.mpr hz]
  simpa only [character_arg _ z hz,unitRay_arg z hz,Complex.real_smul,h] using H

theorem hasSum_read {L s : ℝ} (F : Regular L) (hs : s∈Ioo 0 L) (hj : ∀ n, Jc n s≠0)
    {z : ℂ} (hz : z≠0) (hr : ‖z‖<s) :
    HasSum (fun m : ℤ ↦ read L s ((abs_of_pos hs.1).trans_le hs.2.le) m F*
      (Jc m.natAbs ‖z‖/Jc m.natAbs s)*(z/(‖z‖:ℂ))^m) (value F z) := by
  have H := hasSum_centered F 0 ball_subset_closedBall hs hj hz hr
  simpa only [moment,zero_add,read_apply,trace,polar,unitRay] using H

end OneWave.Regular
