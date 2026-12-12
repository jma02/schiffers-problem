import OneWaveDiskProbe
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Complex.RealDeriv

/-! # Translating a one-dimensional outgoing Hankel asymptotic to a bounded observer -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter
open scoped Topology
noncomputable section

def cis (t : ℝ) := Complex.exp ((t:ℂ)*Complex.I)

theorem cis_norm (t : ℝ) : ‖cis t‖=1 := Complex.norm_exp_ofReal_mul_I _

theorem cis_lipschitz (t s : ℝ) : ‖cis t-cis s‖ ≤ |t-s| := by
  have h (x : ℝ) : HasDerivAt cis (cis x * Complex.I) x := by
    simpa [cis] using (((hasDerivAt_id x).ofReal_comp).mul_const Complex.I).cexp
  have h' := (convex_univ : Convex ℝ (univ : Set ℝ)).norm_image_sub_le_of_norm_deriv_le
    (fun x _ => (h x).differentiableAt) (fun x _ => show ‖deriv cis x‖ ≤ 1 by
      rw [(h x).deriv,norm_mul,cis_norm,Complex.norm_I,one_mul]) (mem_univ s) (mem_univ t)
  simpa using h'

def projection (θ : ℝ) (x : ℂ) := cos θ*x.re + sin θ*x.im

private theorem transverse_sq (θ : ℝ) (x : ℂ) :
    ‖x‖^2 - (projection θ x)^2 = (cos θ*x.im - sin θ*x.re)^2 := by
  rw [Complex.sq_norm,Complex.normSq_apply]
  unfold projection
  nlinarith only [congrArg (x.re^2*·) (sin_sq_add_cos_sq θ),congrArg (x.im^2*·) (sin_sq_add_cos_sq θ)]

theorem abs_projection (θ : ℝ) (x : ℂ) : |projection θ x| ≤ ‖x‖ := by
  have h := transverse_sq θ x
  rw [abs_le]
  constructor <;> nlinarith only [norm_nonneg x,h,sq_nonneg (cos θ*x.im-sin θ*x.re)]

/-- Euclidean distance error for a plane wave observed in a bounded set. -/
theorem translation_distance {n s L : ℝ} (hn : 0 < n) (hs : 0 ≤ s) (hL : L ≤ n/2)
    (θ : ℝ) {x : ℂ} (hx : ‖x‖ ≤ L) :
    let r := dist x (polar (n+s) θ)
    n/2 ≤ r ∧ |r-n| ≤ s+L ∧ |r-((n+s)-projection θ x)| ≤ 2*L^2/n := by
  let r := dist x (polar (n+s) θ)
  let b := (n+s)-projection θ x
  have hp := abs_le.mp (abs_projection θ x)
  have hb : n/2 ≤ b := by dsimp [b]; linarith
  have hnorm := norm_polar (θ:=θ) (add_nonneg hn.le hs)
  have h₁ : r ≤ ‖x‖+(n+s) := by simpa only [r,dist_eq_norm,hnorm] using norm_sub_le x (polar (n+s) θ)
  have h₂ : (n+s)-‖x‖ ≤ r := by
    have h := norm_sub_norm_le (polar (n+s) θ) x
    rwa [hnorm,norm_sub_rev,← dist_eq_norm] at h
  have hr : n/2 ≤ r := by linarith only [h₂,hs,hL,hx]
  have sq : r^2 - b^2 = ‖x‖^2 - (projection θ x)^2 := by
    dsimp [r,b,projection]; rw [dist_eq_norm,Complex.sq_norm,Complex.sq_norm,Complex.normSq_apply,Complex.normSq_apply]
    simp only [Complex.sub_re,Complex.sub_im,polar]
    nlinarith only [congrArg ((n+s)^2*·) (sin_sq_add_cos_sq θ)]
  have left : 0 ≤ r-b := by
    have h := transverse_sq θ x
    nlinarith only [hr,hb,hn,sq,h,sq_nonneg (cos θ*x.im-sin θ*x.re)]
  refine ⟨hr,abs_le.mpr ⟨by linarith only [h₂,hx,hs],by linarith only [h₁,hx]⟩,?_⟩
  change |r-b| ≤ _
  rw [abs_of_nonneg left,le_div_iff₀ hn]
  have h₃ := mul_le_mul_of_nonneg_left (show n ≤ r+b by linarith only [hr,hb]) left
  nlinarith only [h₃,sq, sq_nonneg (projection θ x),pow_le_pow_left₀ (norm_nonneg x) hx 2,sq_nonneg L]

/-- The inverse-square-root amplitude changes by O(n^(-3/2)) for bounded
changes in radius. -/
theorem amplitude_error {n r Q : ℝ} (hn : 0 < n) (hr : n/4 ≤ r) (hb : |r-n| ≤ Q) :
    |(sqrt r)⁻¹-(sqrt n)⁻¹| ≤ (2*Q)/(n*sqrt n) := by
  have hr' : 0 < r := by linarith
  have hsn := sqrt_pos.mpr hn
  have hsr := sqrt_pos.mpr hr'
  have cmp : sqrt n/2 ≤ sqrt r := by
    have h := sqrt_le_sqrt hr
    rw [sqrt_div hn.le,show sqrt (4:ℝ) = 2 by rw [show (4:ℝ)=2^2 by norm_num,sqrt_sq (by norm_num)]] at h
    exact h
  have eq : |r-n| = |sqrt r - sqrt n| * (sqrt r+sqrt n) := by
    rw [←abs_of_pos (add_pos hsr hsn),←abs_mul]
    congr 1
    nlinarith only [sq_sqrt hr'.le,sq_sqrt hn.le]
  have h₁ : |sqrt r - sqrt n| * sqrt n ≤ Q := by
    rw [eq] at hb
    linarith only [hb,mul_nonneg (abs_nonneg (sqrt r-sqrt n)) hsr.le]
  have hQ : 0 ≤ Q := (abs_nonneg _).trans hb
  rw [show (sqrt r)⁻¹ - (sqrt n)⁻¹ = -(sqrt r - sqrt n)/(sqrt r*sqrt n) by field_simp; ring,
    abs_div,abs_neg,abs_of_pos (mul_pos hsr hsn),div_le_div_iff₀ (mul_pos hsr hsn) (mul_pos hn hsn)]
  have h₂ := mul_le_mul_of_nonneg_right cmp (mul_nonneg hQ hsn.le)
  have h₃ := mul_le_mul_of_nonneg_right h₁ hn.le
  have e := sq_sqrt hn.le
  nlinarith only [h₂,h₃,congrArg (fun x => Q*x) e]

/-- One-dimensional large-radius asymptotic of the outgoing radial kernel. -/
def RadialAsymptotic (H : ℝ → ℂ) (κ : ℂ) := ∃ A ≥ 0, ∃ r₀ : ℝ, ∀ r ≥ r₀,
    ‖H r - (κ/(sqrt r:ℝ))*cis r‖ ≤ A/(r*sqrt r)

theorem translated_asymptotic {H : ℝ → ℂ} {κ : ℂ} (asym : RadialAsymptotic H κ)
    {L : ℝ} (hL : 0 ≤ L) (W : ℝ) :
    ∃ C ≥ 1, ∀ᶠ n : ℕ in atTop, ∀ s ∈ Icc (0:ℝ) W, ∀ θ : ℝ, ∀ x : ℂ, ‖x‖ ≤ L →
      let r := dist x (polar ((n:ℝ)+s) θ)
      ‖H r‖ ≤ C/sqrt n ∧
      ‖H r - (κ/(sqrt n:ℝ))*cis (n+s) * incidentPhase θ x‖ ≤ C/((n:ℝ)*sqrt n) := by
  obtain ⟨A,hA,r₀,hH⟩ := asym
  let Q := max W 0 + L
  have hQ : 0 ≤ Q := add_nonneg (le_max_right ..) hL
  let C := 1+4*A+2*‖κ‖*(1+Q+L^2)
  have hK := norm_nonneg κ
  have hKQ := mul_nonneg hK hQ
  have hKL := mul_nonneg hK (sq_nonneg L)
  refine ⟨C,by dsimp [C]; linarith only [hA,hK,hKQ,hKL],?_⟩
  filter_upwards [tendsto_natCast_atTop_atTop.eventually_ge_atTop (max 1 (max (2*L) (2*r₀)))] with n nbd s hs θ x hx
  have hn₁ := (le_max_left ..).trans nbd
  have hn : 0 < (n:ℝ) := zero_lt_one.trans_le hn₁
  have hs₀ := sqrt_pos.mpr hn
  let r := dist x (polar ((n:ℝ)+s) θ)
  let b := (n+s)-projection θ x
  have hL' : 2*L ≤ (n:ℝ) := ((le_max_left ..).trans (le_max_right ..)).trans nbd
  have hR : 2*r₀ ≤ (n:ℝ) := ((le_max_right ..).trans (le_max_right ..)).trans nbd
  obtain ⟨hr,mag,phase⟩ := translation_distance hn hs.1 (by linarith only [hL']) θ hx
  change (n:ℝ)/2 ≤ r at hr
  have hr₀ : 0 < r := by linarith
  have sr : sqrt (n:ℝ)/2 ≤ sqrt r := by
    have h := sqrt_le_sqrt (show (n:ℝ)/4 ≤ r by linarith)
    rwa [sqrt_div hn.le,show sqrt (4:ℝ) = 2 by rw [show (4:ℝ)=2^2 by norm_num,sqrt_sq (by norm_num)]] at h
  have scale : (n:ℝ)*sqrt n ≤ 4*(r*sqrt r) := by
    nlinarith only [mul_le_mul hr sr (by positivity : 0 ≤ sqrt (n:ℝ)/2) hr₀.le]
  have hm : ‖H r-(κ/(sqrt r:ℝ))*cis r‖ ≤ (4*A)/((n:ℝ)*sqrt n) := by
    apply (hH _ (by linarith)).trans
    rw [div_le_div_iff₀ (mul_pos hr₀ (sqrt_pos.mpr hr₀)) (mul_pos hn hs₀)]
    nlinarith only [mul_le_mul_of_nonneg_left scale hA]
  have hc : cis (n+s)*incidentPhase θ x = cis b := by
    dsimp [cis,incidentPhase,b,projection]
    rw [←Complex.exp_add]; congr 1; push_cast; ring
  have ha := amplitude_error hn (show (n:ℝ)/4 ≤ r by linarith)
    (mag.trans (add_le_add_right (hs.2.trans (le_max_left W 0)) L))
  have p := (cis_lipschitz r b).trans phase
  have amp : ‖(κ/(sqrt r:ℝ)) - (κ/(sqrt n:ℝ))‖ ≤ (2*‖κ‖*Q)/((n:ℝ)*sqrt n) := by
    rw [div_eq_mul_inv,div_eq_mul_inv,←mul_sub,norm_mul,← Complex.ofReal_inv,←Complex.ofReal_inv,← Complex.ofReal_sub,Complex.norm_real,Real.norm_eq_abs]
    exact (mul_le_mul_of_nonneg_left ha hK).trans_eq (by dsimp [Q]; ring)
  have lead : ‖κ/(sqrt n:ℝ)‖ = ‖κ‖/sqrt n := by simp [abs_of_nonneg (sqrt_nonneg _)]
  have err : ‖(κ/(sqrt r:ℝ))*cis r-(κ/(sqrt n:ℝ))*cis b‖ ≤
      (2*‖κ‖*Q+2*‖κ‖*L^2)/((n:ℝ)*sqrt n) := by
    rw [show (κ/(sqrt r:ℝ))*cis r-(κ/(sqrt n:ℝ))*cis b =
      (κ/(sqrt r:ℝ)-κ/(sqrt n:ℝ))*cis r+(κ/(sqrt n:ℝ))*(cis r-cis b) by ring]
    refine (norm_add_le ..).trans ?_
    rw [norm_mul,norm_mul,cis_norm,mul_one,lead]
    exact (add_le_add amp (mul_le_mul_of_nonneg_left p (div_nonneg hK hs₀.le))).trans_eq (by ring)
  have final : ‖H r-(κ/(sqrt n:ℝ))*cis b‖ ≤ (4*A+2*‖κ‖*Q+2*‖κ‖*L^2)/((n:ℝ)*sqrt n) := by
    have tri := dist_triangle (H r) ((κ/(sqrt r:ℝ))*cis r) ((κ/(sqrt n:ℝ))*cis b)
    simp only [dist_eq_norm] at tri
    exact tri.trans ((add_le_add hm err).trans_eq (by ring))
  change ‖H r‖ ≤ _ ∧ ‖H r- _‖ ≤ _
  rw [mul_assoc,hc]
  have hle : 4*A+2*‖κ‖*Q+2*‖κ‖*L^2 ≤ C := by dsimp [C]; linarith only [hK]
  refine ⟨?_,final.trans (div_le_div_of_nonneg_right hle (by positivity))⟩
  have htr := norm_le_norm_sub_add (H r) ((κ/(sqrt n:ℝ))*cis b)
  rw [norm_mul,cis_norm,mul_one,lead] at htr
  let M := 4*A+2*‖κ‖*Q+2*‖κ‖*L^2
  have hM : 0 ≤ M := by dsimp [M]; positivity
  have he : M/((n:ℝ)*sqrt n) ≤ M/sqrt n := div_le_div_of_nonneg_left hM hs₀ (le_mul_of_one_le_left hs₀.le hn₁)
  apply (htr.trans (add_le_add_right (final.trans he) _)).trans
  rw [←add_div]
  apply div_le_div_of_nonneg_right _ hs₀.le
  dsimp [M,C]; linarith only [hK]

end
end OneWave.DiskGeometry
