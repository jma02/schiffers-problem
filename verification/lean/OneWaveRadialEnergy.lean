import OneWaveConsecutive

/-! # Energy and slopes of the order-one reference profile

The Bessel equation gives a decreasing energy whose value at a zero is the
squared slope. The conserved Hankel flux relates that slope to the modulus
of the outgoing mode, so distinct positive zeros have distinct weighted moduli.
-/

open Set Filter Topology Real
open scoped ComplexConjugate
noncomputable section

namespace OneWave.Reference
open Hankel

/-- For an order-one solution, the second summand is the square of the
associated order-zero quantity. -/
def radialEnergy (Z : ℝ → ℝ) (r : ℝ) : ℝ :=
  Z r ^ 2 + (deriv Z r + Z r / r)^2

/-- The order-one equation differentiates the energy to a negative multiple
of the squared profile. -/
theorem radialEnergy_hasDerivAt (β : ℝ) {r : ℝ} (hr : 0 < r) :
    let Z := profile (realH 1) β
    HasDerivAt (radialEnergy Z) (-2 * Z r ^ 2 / r) r := by
  let Z := profile (realH 1) β
  have analytic : AnalyticAt ℝ Z r := profile_analytic (real_analytic 1 hr) β
  have ode := profile_equation (H:=realH 1) (fun _ h => real_analytic 1 h) hr
    (order_one_equation r hr) β
  change r^2 * deriv (deriv Z) r + r * deriv Z r + (r^2-1) * Z r = 0 at ode
  have zd := analytic.differentiableAt.hasDerivAt
  have wd : HasDerivAt (fun t => deriv Z t + Z t / t) (-Z r) r := by
    convert analytic.deriv.differentiableAt.hasDerivAt.add
      (zd.div (hasDerivAt_id' r) hr.ne') using 1
    field_simp [hr.ne']
    nlinarith only [ode]
  change HasDerivAt (radialEnergy Z) _ r
  convert (zd.pow 2).add (wd.pow 2) using 1
  dsimp
  field_simp [hr.ne']
  ring

/-- Although the energy derivative vanishes at zeros, the energy decreases
strictly across every positive interval. Constancy would force a double zero. -/
theorem radialEnergy_strictAntiOn (β : ℝ) :
    StrictAntiOn (radialEnergy (profile (realH 1) β)) (Ioi 0) := by
  let Z := profile (realH 1) β
  let E := radialEnergy Z
  have d {r : ℝ} (hr : 0 < r) : HasDerivAt E (-2 * Z r ^ 2 / r) r := radialEnergy_hasDerivAt β hr
  have anti : AntitoneOn E (Ioi 0) := by
    apply antitoneOn_of_deriv_nonpos (convex_Ioi 0)
    · exact fun _ h => (d h).continuousAt.continuousWithinAt
    · exact fun _ h => (d (interior_subset h)).differentiableAt.differentiableWithinAt
    · intro x h
      rw [(d (interior_subset h)).deriv]
      exact div_nonpos_of_nonpos_of_nonneg
        (mul_nonpos_of_nonpos_of_nonneg (by norm_num) (sq_nonneg _)) (le_of_lt (interior_subset h))
  intro b hb c hc hbc
  refine lt_of_le_of_ne (anti hb hc hbc.le) ?_
  intro equal
  change E c = E b at equal
  have flat {r : ℝ} (hr : r ∈ Ioo b c) : E r = E b :=
    (anti hb (lt_trans hb hr.1) hr.1.le).antisymm (equal.ge.trans (anti (lt_trans hb hr.1) hc hr.2.le))
  have zero {r : ℝ} (hr : r ∈ Ioo b c) : Z r = 0 := by
    have near : E =ᶠ[𝓝 r] fun _ => E b := by
      filter_upwards [isOpen_Ioo.mem_nhds hr] with z hz using flat hz
    have dd := near.deriv_eq
    rw [(d (lt_trans hb hr.1)).deriv,deriv_const] at dd
    exact sq_eq_zero_iff.mp ((mul_eq_zero.mp ((div_eq_zero_iff.mp dd).resolve_right
      (lt_trans hb hr.1).ne')).resolve_left (by norm_num))
  obtain ⟨r,hr⟩ := nonempty_Ioo.mpr hbc
  have zeroNear : Z =ᶠ[𝓝 r] fun _ => 0 := by
    filter_upwards [isOpen_Ioo.mem_nhds hr] with z hz using zero hz
  exact simple_of_wronskian (H:=realH 1) (fun _ h => real_analytic 1 h) (lt_trans hb hr.1)
    (order_one_flux r (lt_trans hb hr.1)) (zero hr) (by simpa using zeroNear.deriv_eq)

/-- The squared slope at a later positive zero is strictly smaller,
regardless of how many zeros intervene. -/
theorem profile_zero_slope_strict {β b c : ℝ} (hb : 0 < b) (hbc : b < c)
    (zb : profile (realH 1) β b = 0) (zc : profile (realH 1) β c = 0) :
    deriv (profile (realH 1) β) c ^ 2 < deriv (profile (realH 1) β) b ^ 2 := by
  simpa [radialEnergy,zb,zc] using (radialEnergy_strictAntiOn β hb (hb.trans hbc) hbc)

/-- The exact order-one flux, with the same normalization as the outgoing
Hankel pair used by the disk response. -/
theorem order_one_flux_eq {r : ℝ} (hr : 0 < r) :
    r * (conj (realH 1 r) * deriv (realH 1) r).im = 2/π := by
  have h := consecutive_flux 1 hr
  rw [(real_deriv 1 hr).deriv,realH,mul_sub,mul_left_comm,show conj (H 1 r)*H 1 r =
      (Complex.normSq (H 1 r):ℂ) by rw [mul_comm,Complex.mul_conj],← Complex.ofReal_mul,
      Complex.sub_im,Complex.ofReal_im]
  simp only [Complex.mul_im,Complex.conj_im,Complex.conj_re] at h ⊢
  linear_combination h

/-- At a zero the Wronskian gives an exact product of radius, Hankel
modulus and profile slope. -/
theorem profile_zero_flux_identity {β r : ℝ} (hr : 0 < r) (hz : profile (realH 1) β r = 0) :
    r^2 * ‖realH 1 r‖^2 * deriv (profile (realH 1) β) r ^ 2 = (1+β^2)*(2/π)^2 := by
  have flux := order_one_flux_eq hr
  have re : (realH 1 r).re = -β*(realH 1 r).im := by unfold profile at hz; linarith
  rw [profile_deriv (fun _ h => real_analytic 1 h) hr,profile,Complex.sq_norm,
    Complex.normSq_apply,re]
  rw [← flux,Complex.mul_im,Complex.conj_re,Complex.conj_im,re]
  ring

/-- Consequently the weighted squared Hankel modulus separates all positive
zero circles of the same profile, in their radial order. -/
theorem profile_zero_weight_strict {β b c : ℝ} (hb : 0 < b) (hbc : b < c)
    (zb : profile (realH 1) β b = 0) (zc : profile (realH 1) β c = 0) :
    b^2 * ‖realH 1 b‖^2 < c^2 * ‖realH 1 c‖^2 := by
  have sb := profile_zero_flux_identity hb zb
  have sc := profile_zero_flux_identity (hb.trans hbc) zc
  have drop := profile_zero_slope_strict hb hbc zb zc
  have pos : 0 < b^2 * ‖realH 1 b‖^2 := mul_pos (sq_pos_of_pos hb)
    (sq_pos_of_pos (norm_pos_iff.mpr (nonzero 1 hb)))
  by_contra! h
  have lt := (mul_le_mul_of_nonneg_right h (sq_nonneg (deriv (profile (realH 1) β) c))).trans_lt
    (mul_lt_mul_of_pos_left drop pos)
  exact lt.ne (sc.trans sb.symm)

end OneWave.Reference
