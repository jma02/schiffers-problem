import OneWaveDiskKernel
import Mathlib.MeasureTheory.Integral.IntervalIntegral.IntegrationByParts

/-! # Uniform spatial decay of smooth angular Herglotz illuminations -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter MeasureTheory
open scoped Topology
noncomputable section

private def cut (δ t : ℝ) := δ/(δ+(sin t)^2)

private theorem cut_cont {δ : ℝ} (h : 0 < δ) : Continuous (cut δ) :=
  continuous_const.div (continuous_const.add (continuous_sin.pow 2)) (fun _ => (add_pos_of_pos_of_nonneg h (sq_nonneg _)).ne')

private theorem cut_nonneg {δ : ℝ} (h : 0 < δ) (t : ℝ) : 0 ≤ cut δ t :=
  div_nonneg h.le (add_nonneg h.le (sq_nonneg _))

private theorem cut_le_one {δ : ℝ} (h : 0 < δ) (t : ℝ) : cut δ t ≤ 1 := by
  apply (div_le_one (add_pos_of_pos_of_nonneg h (sq_nonneg _))).mpr
  linarith only [sq_nonneg (sin t)]

private theorem cut_small (a b : ℝ) {ε : ℝ} (hε : 0 < ε) :
    ∃ δ > 0, (∫ t in a..b, cut δ t) < ε := by
  let δ (n : ℕ) : ℝ := 1/((n:ℝ)+1)
  have pos (n : ℕ) : 0 < δ n := by dsimp [δ]; positivity
  have d : Tendsto δ atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  have zeroes : ∀ᵐ t : ℝ ∂volume, sin t ≠ 0 := by
    filter_upwards [(Set.countable_range (fun n : ℤ => (n:ℝ)*π)).ae_notMem volume] with t ht
    exact fun he => ht (sin_eq_zero_iff.mp he)
  have lim : Tendsto (fun n => ∫ t in a..b, cut (δ n) t) atTop (𝓝 0) := by
    have dom : IntervalIntegrable (fun _ : ℝ => (1:ℝ)) volume a b := intervalIntegrable_const
    have h := intervalIntegral.tendsto_integral_filter_of_dominated_convergence
      (bound := fun _ : ℝ => (1:ℝ)) (F := fun n : ℕ => cut (δ n)) (f := fun _ => (0:ℝ))
      (l := atTop) (Eventually.of_forall fun n => (cut_cont (pos n)).aestronglyMeasurable.restrict)
      (Eventually.of_forall fun n => Eventually.of_forall fun t _ => by
        simpa [Real.norm_of_nonneg (cut_nonneg (pos n) t)] using cut_le_one (pos n) t) dom ?_
    · simpa using h
    · filter_upwards [zeroes] with t ht
      intro _
      simpa only [cut,Pi.div_apply,zero_add,zero_div] using d.div (d.add_const ((sin t)^2)) (by simpa using pow_ne_zero 2 ht)
  obtain ⟨n,hn⟩ := (lim.eventually_lt_const hε).exists
  exact ⟨δ n,pos n,hn⟩

private def phase (r φ t : ℝ) := cis (-r*cos (t-φ))

private theorem phase_deriv (r φ t : ℝ) :
    HasDerivAt (phase r φ) (phase r φ t * (r:ℝ) * sin (t-φ) * Complex.I) t := by
  have h := ((((hasDerivAt_id t).sub_const φ).cos.const_mul (-r)).ofReal_comp.mul_const Complex.I).cexp
  convert h using 1
  simp [phase,cis]
  ring

private def factor (g : ℝ → ℂ) (δ : ℝ) (p : ℝ × ℝ) : ℂ :=
  g p.2 * ((sin (p.2-p.1) / (δ+(sin (p.2-p.1))^2):ℝ):ℂ)

private theorem factor_C1 {g : ℝ → ℂ} (hg : ContDiff ℝ 1 g) {δ : ℝ} (hδ : 0 < δ) :
    ContDiff ℝ 1 (factor g δ) := by
  have arg : ContDiff ℝ 1 (fun p : ℝ × ℝ => sin (p.2-p.1)) := by fun_prop
  exact (hg.comp contDiff_snd).mul (Complex.ofRealCLM.contDiff.comp
    (arg.div (contDiff_const.add (arg.pow 2)) (fun p => (add_pos_of_pos_of_nonneg hδ (sq_nonneg _)).ne')))

private theorem high_small {a b : ℝ} (hab : a ≤ b) {g : ℝ → ℂ} (hg : ContDiff ℝ 1 g)
    (ga : g a = 0) (gb : g b = 0) {δ : ℝ} (hδ : 0 < δ) :
    ∃ M ≥ 0, ∀ φ ∈ Icc (-π) π, ∀ r > 0,
      ‖∫ t in a..b, factor g δ (φ,t) * sin (t-φ) * phase r φ t‖ ≤ M/r := by
  let F := factor g δ
  let G (p : ℝ × ℝ) := fderiv ℝ F p (0,1)
  have smooth := factor_C1 hg hδ
  have cg : Continuous G := (smooth.continuous_fderiv le_rfl).clm_apply continuous_const
  obtain ⟨M,hM⟩ := (isCompact_Icc.prod isCompact_Icc).exists_bound_of_continuousOn
    (s:=Icc (-π) π ×ˢ Icc a b) cg.continuousOn
  refine ⟨max M 0 * (b-a), mul_nonneg (le_max_right ..) (sub_nonneg.mpr hab),?_⟩
  intro φ hφ r hr
  have dF (t : ℝ) : HasDerivAt (fun t => F (φ,t)) (G (φ,t)) t := by
    exact ((smooth.differentiable le_rfl (φ,t)).hasFDerivAt).comp_hasDerivAt t
      ((hasDerivAt_const t φ).prodMk (hasDerivAt_id t))
  have dc : Continuous (fun t => G (φ,t)) := cg.comp (continuous_const.prodMk continuous_id)
  have pc : Continuous (phase r φ) := continuous_iff_continuousAt.mpr fun t => (phase_deriv r φ t).continuousAt
  have vc : Continuous (fun t => phase r φ t * (r:ℝ) * sin (t-φ) * Complex.I) := by fun_prop
  have parts := intervalIntegral.integral_mul_deriv_eq_deriv_mul
    (a:=a) (b:=b) (fun t _ => dF t) (fun t _ => phase_deriv r φ t)
    (dc.intervalIntegrable ..) (vc.intervalIntegrable ..)
  simp only [F,factor,ga,gb,zero_mul,sub_zero,zero_sub] at parts
  let I := ∫ t in a..b, factor g δ (φ,t)*sin (t-φ)*phase r φ t
  have eq : ((r:ℂ)*Complex.I)*I = -(∫ t in a..b, G (φ,t)*phase r φ t) := by
    dsimp [I]; rw [← intervalIntegral.integral_const_mul,← parts]
    apply intervalIntegral.integral_congr
    intro t _
    dsimp [factor]; ring
  have bound := intervalIntegral.norm_integral_le_of_norm_le_const (a:=a) (b:=b) (C:=max M 0)
    (f:=fun t => G (φ,t)*phase r φ t) (fun t ht => by
      rw [norm_mul,show ‖phase r φ t‖=1 from cis_norm _,mul_one]
      exact (hM (φ,t) ⟨hφ,Ioc_subset_Icc_self (by simpa [uIoc_of_le hab] using ht)⟩).trans (le_max_left ..))
  have n := congrArg norm eq
  simp only [norm_mul,Complex.norm_I,mul_one,Complex.norm_real,Real.norm_of_nonneg hr.le,norm_neg] at n
  apply (le_div_iff₀ hr).mpr
  change ‖I‖*r ≤ _
  rw [mul_comm,n]
  simpa [abs_of_nonneg (sub_nonneg.mpr hab)] using bound

private theorem low_small {a b : ℝ} (hab : a ≤ b) {g : ℝ → ℂ} (hg : Continuous g)
    {G : ℝ} (bound : ∀ t ∈ Icc a b, ‖g t‖ ≤ G) (hG : 0 ≤ G) {δ : ℝ} (hδ : 0 < δ)
    {φ : ℝ} (hφ : φ ∈ Icc (-π) π) (r : ℝ) :
    ‖∫ t in a..b, ((cut δ (t-φ):ℝ):ℂ)*g t*phase r φ t‖ ≤
      G * ∫ t in a-π..b+π, cut δ t := by
  have pc : Continuous (phase r φ) := continuous_iff_continuousAt.mpr fun t => (phase_deriv r φ t).continuousAt
  have cc : Continuous (fun t => cut δ (t-φ)) := (cut_cont hδ).comp (continuous_id.sub continuous_const)
  have low : Continuous (fun t => ((cut δ (t-φ):ℝ):ℂ)*g t*phase r φ t) :=
    ((Complex.continuous_ofReal.comp cc).mul hg).mul pc
  have norm (t : ℝ) (ht : t ∈ Icc a b) :
      ‖((cut δ (t-φ):ℝ):ℂ)*g t*phase r φ t‖ ≤ G*cut δ (t-φ) := by
    rw [norm_mul,norm_mul,Complex.norm_real,Real.norm_of_nonneg (cut_nonneg hδ _),
      show ‖phase r φ t‖=1 from cis_norm _,mul_one,mul_comm G]
    exact mul_le_mul_of_nonneg_left (bound t ht) (cut_nonneg hδ _)
  have h := (intervalIntegral.norm_integral_le_integral_norm (μ:=volume) hab).trans
    (intervalIntegral.integral_mono_on hab (low.norm.intervalIntegrable ..)
      ((continuous_const.mul cc).intervalIntegrable ..) norm)
  rw [intervalIntegral.integral_const_mul,intervalIntegral.integral_comp_sub_right] at h
  exact h.trans (mul_le_mul_of_nonneg_left (intervalIntegral.integral_mono_interval
    (by linarith only [hφ.2]) (by linarith only [hab]) (by linarith only [hφ.1])
    (Eventually.of_forall (cut_nonneg hδ)) ((cut_cont hδ).intervalIntegrable ..)) hG)

/-- A smooth compactly supported angular density yields a field uniformly
decaying in every spatial direction. A smooth quotient isolates the two
stationary angles. Its error tends to zero by dominated convergence, while
the complement is bounded by one integration by parts. -/
theorem angular_decay {a b : ℝ} (hab : a < b) {g : ℝ → ℂ} (hg : Density.SupportedInside a b g)
    {ε : ℝ} (hε : 0 < ε) : ∃ R : ℝ, ∀ x : ℂ, R < ‖x‖ →
      ‖⨍ t in Icc a b, g t * incidentPhase t x‖ < ε := by
  let len := b-a
  have hlen : 0 < len := sub_pos.mpr hab
  let η := ε*len
  have hη : 0 < η := mul_pos hε hlen
  obtain ⟨G,hG⟩ := isCompact_Icc.exists_bound_of_continuousOn (s:=Icc a b) hg.1.continuous.continuousOn
  let B := max G 0 + 1
  have hB : 0 < B := by dsimp [B]; linarith [le_max_right G 0]
  obtain ⟨δ,hδ,sm⟩ := cut_small (a-π) (b+π) (div_pos (half_pos hη) hB)
  have ga : g a = 0 := image_eq_zero_of_notMem_tsupport fun h => (lt_irrefl a) (hg.2 h).1
  have gb : g b = 0 := image_eq_zero_of_notMem_tsupport fun h => (lt_irrefl b) (hg.2 h).2
  obtain ⟨M,hM,hi⟩ := high_small hab.le (hg.1.of_le (by decide)) ga gb hδ
  refine ⟨M/(η/2),?_⟩
  intro x hx
  let r := ‖x‖
  let φ := x.arg
  have hφ : φ ∈ Icc (-π) π := ⟨(Complex.neg_pi_lt_arg x).le,Complex.arg_le_pi x⟩
  have hr : 0 < r := (div_nonneg hM (half_pos hη).le).trans_lt hx
  have hext (t : ℝ) : incidentPhase t x = phase r φ t := by
    have he : -(cos t*x.re + sin t*x.im) = -r*cos (t-φ) := by
      rw [cos_sub]; dsimp [φ,r]
      rw [← Complex.norm_mul_cos_arg x,← Complex.norm_mul_sin_arg x]
      ring
    unfold incidentPhase phase cis
    rw [he]
  let low (t : ℝ) := ((cut δ (t-φ):ℝ):ℂ)*g t*phase r φ t
  let high (t : ℝ) := factor g δ (φ,t)*sin (t-φ)*phase r φ t
  have split (t : ℝ) : g t * incidentPhase t x = low t + high t := by
    rw [hext]
    dsimp [low,high,cut,factor]
    have hden : ((δ:ℂ)+(sin (t-φ):ℝ)^2) ≠ 0 := by
      exact_mod_cast (add_pos_of_pos_of_nonneg hδ (sq_nonneg (sin (t-φ)))).ne'
    simp only [Complex.ofReal_div,Complex.ofReal_add,Complex.ofReal_pow]
    field_simp [hden]
  have cc := (cut_cont hδ).comp (continuous_id.sub (continuous_const (y:=φ)))
  have pc : Continuous (phase r φ) := continuous_iff_continuousAt.mpr fun t => (phase_deriv r φ t).continuousAt
  have cl : Continuous low := ((Complex.continuous_ofReal.comp cc).mul hg.1.continuous).mul pc
  have ch : Continuous high := (((factor_C1 (hg.1.of_le (by decide)) hδ).continuous.comp
    (continuous_const.prodMk continuous_id)).mul (Complex.continuous_ofReal.comp
      (continuous_sin.comp (continuous_id.sub continuous_const)))).mul pc
  have highBound : ‖∫ t in a..b, high t‖ < η/2 := (hi φ hφ r hr).trans_lt ((div_lt_iff₀ hr).mpr (by
    change M < η/2 * ‖x‖
    simpa only [mul_comm] using (div_lt_iff₀ (half_pos hη)).mp hx))
  have lowBound : ‖∫ t in a..b, low t‖ < η/2 := (low_small hab.le hg.1.continuous
    (fun t ht => (hG t ht).trans ((le_max_left G 0).trans (by dsimp [B]; linarith))) hB.le hδ hφ r).trans_lt
    (show B*(∫ t in a-π..b+π, cut δ t) < η/2 by
      have h := (lt_div_iff₀ hB).mp sm; linarith only [h])
  have total : ‖∫ t in a..b, g t*incidentPhase t x‖ < η := by
    simp_rw [split,intervalIntegral.integral_add (cl.intervalIntegrable ..) (ch.intervalIntegrable ..)]
    exact (norm_add_le ..).trans_lt (by linarith only [lowBound,highBound])
  rw [setAverage_eq,Real.volume_real_Icc_of_le hab.le,integral_Icc_eq_integral_Ioc,
    ← intervalIntegral.integral_of_le hab.le,norm_smul,Real.norm_of_nonneg (inv_nonneg.mpr hlen.le),
    ← div_eq_inv_mul,div_lt_iff₀ hlen]
  exact total

variable {X P U : Type} [NormedAddCommGroup X] [NormedSpace ℝ X]
  [NormedAddCommGroup P] [NormedSpace ℝ P] [NormedSpace ℂ P]
  [NormedAddCommGroup U] [NormedSpace ℝ U] [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U]

theorem Charts.density_decay (C : Charts X P U) {amp H : ℝ → ℂ} {M : Monopole U amp H}
    (loc : ∀ z, Reads (C.localAt z) (C.localWindow z) M)
    {a : ℝ} (g : ℝ → ℂ) (hg : Density.SupportedInside a (a+2*π) g)
    (ε : ℝ) (hε : 0 < ε) : ∃ R : ℝ, ∀ z : ℂ, R < ‖z‖ →
      ‖⨍ t in Icc a (a+2*π), g t • (C.localAt z).kernel t‖ < ε := by
  obtain ⟨R,hR⟩ := angular_decay (show a<a+2*π by linarith [pi_pos]) hg (half_pos hε)
  refine ⟨R+1,?_⟩
  intro z hz
  apply lt_of_le_of_lt ((C.localWindow z).sup_norm _ _ (half_pos hε).le _) (half_lt_self hε)
  intro x hx
  have hr : R < ‖x‖ := by
    have d := mem_closedBall.mp (C.local_points z hx)
    have q := norm_sub_norm_le z x
    rw [norm_sub_rev,←dist_eq_norm] at q
    linarith only [hz,d,q]
  have eq : (C.localWindow z).eval x (⨍ t in Icc a (a+2*π), g t • (C.localAt z).kernel t) =
      ⨍ t in Icc a (a+2*π), g t * incidentPhase t x := by
    let S := Icc a (a+2*π)
    let T := ((C.localWindow z).eval x).restrictScalars ℝ
    change T (⨍ t in S, g t • (C.localAt z).kernel t) = ⨍ t in S, _
    rw [setAverage_eq,setAverage_eq,map_smul,← T.integral_comp_comm
      ((hg.1.continuous.smul (C.localAt z).continuous_kernel).integrableOn_Icc)]
    apply congrArg
    apply integral_congr_ae
    exact Eventually.of_forall fun t => by simp [T,(loc z).incident t x hx]
  rw [eq]
  exact (hR x hr).le

end
end OneWave.DiskGeometry
