import OneWaveContinuationExpansion
import Mathlib.Analysis.Real.Pi.Bounds

/-! # Two simple zeros of the order-one reference field

On [2,10] the angular variable arctan(Z'/Z) would have to decrease
by at least four if Z never vanished there. Its range has length π.
The argument works uniformly in the real coefficient of the singular solution. -/

noncomputable section
open Real Filter Set Topology
open scoped ComplexConjugate
namespace OneWave.Reference

private theorem angle_slope {t y p d : ℝ} (ht : 2 ≤ t) (hy : y ≠ 0)
    (h : t^2*d + t*p + (t^2-1)*y = 0) :
    1/(1+(p/y)^2) * ((d*y-p*p)/y^2) ≤ -1/2 := by
  have hp : 0 < y^2+p^2 := add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero hy) (sq_nonneg _)
  have hid : 1/(1+(p/y)^2)*((d*y-p*p)/y^2) = (d*y-p^2)/(y^2+p^2) := by
    field_simp [hy,hp.ne']
  rw [hid,div_le_iff₀ hp]
  have ht' : 0 < t^2 := sq_pos_of_pos (by linarith)
  have h₁ : 0 ≤ (t^2-3)*y^2 := mul_nonneg (by nlinarith) (sq_nonneg _)
  have h₂ := congrArg (·*y) h
  dsimp at h₂
  apply (mul_le_mul_iff_right₀ ht').mp
  nlinarith only [h₁,h₂,sq_nonneg (t*p+y)]

/-- Every real order-one Bessel solution has a zero in this fixed interval. -/
theorem exists_zero {Z : ℝ → ℝ} (ha : ∀ t ∈ Icc (2:ℝ) 10, DifferentiableAt ℝ Z t)
    (hb : ∀ t ∈ Icc (2:ℝ) 10, DifferentiableAt ℝ (deriv Z) t)
    (he : ∀ t ∈ Icc (2:ℝ) 10, t^2*deriv (deriv Z) t+t*deriv Z t+(t^2-1)*Z t = 0) :
    ∃ b ∈ Icc (2:ℝ) 10, Z b = 0 := by
  by_contra! hn
  let F := fun t => arctan (deriv Z t/Z t) + t/2
  have hder (t : ℝ) (ht : t ∈ Icc (2:ℝ) 10) : HasDerivAt F
      (1/(1+(deriv Z t/Z t)^2) *
      ((deriv (deriv Z) t*Z t - deriv Z t*deriv Z t)/(Z t)^2) + 1/2) t :=
    (((hb t ht).hasDerivAt.div (ha t ht).hasDerivAt (hn t ht)).arctan).add ((hasDerivAt_id' t).div_const 2)
  have hanti : AntitoneOn F (Icc (2:ℝ) 10) :=
    antitoneOn_of_deriv_nonpos (convex_Icc ..) (fun t ht => (hder t ht).continuousAt.continuousWithinAt)
      (fun t ht => (hder t (interior_subset ht)).differentiableAt.differentiableWithinAt)
      (fun t ht => by
        obtain hx := interior_subset ht
        rw [(hder t hx).deriv]
        linarith only [angle_slope hx.1 (hn t hx) (he t hx)])
  have h := hanti (show (2:ℝ) ∈ Icc 2 10 by norm_num) (show (10:ℝ) ∈ Icc 2 10 by norm_num) (by norm_num)
  dsimp [F] at h
  linarith only [h,arctan_lt_pi_div_two (deriv Z 2/Z 2),neg_pi_div_two_lt_arctan (deriv Z 10/Z 10),pi_lt_four]

/-- Real linear quadrature of a complex order-one radial solution. -/
def profile (H : ℝ → ℂ) (β t : ℝ) : ℝ := (H t).re + β*(H t).im

private def quadrature (β : ℝ) : ℂ →L[ℝ] ℝ := Complex.reCLM + β • Complex.imCLM

private theorem profile_hasDerivAt {H : ℝ → ℂ} {D : ℂ} {t β : ℝ} (h : HasDerivAt H D t) :
    HasDerivAt (profile H β) (D.re + β*D.im) t :=
  (quadrature β).hasFDerivAt.comp_hasDerivAt t h

theorem profile_analytic {H : ℝ → ℂ} {t : ℝ} (h : AnalyticAt ℝ H t) (β : ℝ) :
    AnalyticAt ℝ (profile H β) t := ((quadrature β).analyticAt _).comp h

theorem profile_deriv {H : ℝ → ℂ} (h : ∀ s > 0, AnalyticAt ℝ H s) {t : ℝ} (ht : 0 < t) (β : ℝ) :
    deriv (profile H β) t = profile (deriv H) β t :=
  (profile_hasDerivAt (h t ht).differentiableAt.hasDerivAt).deriv

theorem profile_second {H : ℝ → ℂ} (h : ∀ s > 0, AnalyticAt ℝ H s) {t : ℝ} (ht : 0 < t) (β : ℝ) :
    deriv (deriv (profile H β)) t = profile (deriv (deriv H)) β t := by
  have eq : deriv (profile H β) =ᶠ[𝓝 t] profile (deriv H) β := by
    filter_upwards [Ioi_mem_nhds ht] with s hs using profile_deriv h hs β
  exact eq.deriv_eq.trans (profile_hasDerivAt (h t ht).deriv.differentiableAt.hasDerivAt).deriv

theorem profile_equation {H : ℝ → ℂ} (h : ∀ s > 0, AnalyticAt ℝ H s) {t : ℝ} (ht : 0 < t)
    (he : (t:ℂ)^2*deriv (deriv H) t + t*deriv H t + ((t:ℂ)^2-1)*H t = 0) (β : ℝ) :
    t^2*deriv (deriv (profile H β)) t+t*deriv (profile H β) t+(t^2-1)*profile H β t = 0 := by
  rw [profile_second h ht,profile_deriv h ht]
  have h₁ := congrArg Complex.re he
  have h₂ := congrArg Complex.im he
  simp only [← Complex.ofReal_pow,← Complex.ofReal_one,← Complex.ofReal_sub,
    Complex.add_re,Complex.add_im,Complex.mul_re,Complex.mul_im,Complex.ofReal_re,Complex.ofReal_im,zero_mul,sub_zero,add_zero,Complex.zero_re,Complex.zero_im] at h₁ h₂
  unfold profile
  linear_combination h₁ + β*h₂

theorem simple_of_wronskian {H : ℝ → ℂ} (h : ∀ s > 0, AnalyticAt ℝ H s) {t β : ℝ} (ht : 0 < t)
    (hw : (conj (H t) * deriv H t).im ≠ 0) (hz : profile H β t = 0) :
    deriv (profile H β) t ≠ 0 := by
  rw [profile_deriv h ht]
  intro hd
  apply hw
  simp only [Complex.mul_im,Complex.conj_re,Complex.conj_im]
  unfold profile at hz hd
  linear_combination (deriv H t).im*hz - (H t).im*hd

/-- The first radius may be chosen arbitrarily small. A simple outer zero
always lies in [2,10], independently of the choice of the inner radius. -/
theorem eventually_two_simple {H : ℝ → ℂ} (h : ∀ s > 0, AnalyticAt ℝ H s)
    (he : ∀ (t : ℝ), 0 < t → (t:ℂ)^2 * deriv (deriv H) t+t*deriv H t+((t:ℂ)^2-1)*H t=0)
    (hw : ∀ t > 0, (conj (H t)*deriv H t).im ≠ 0)
    (hs : Tendsto (fun t : ℝ => t*(H t).im) (𝓝[>] (0:ℝ)) (𝓝 (-2/π))) :
    ∀ᶠ a : ℝ in 𝓝[>] 0, 0<a ∧ a<2 ∧ (H a).im ≠ 0 ∧
      let β := -(H a).re/(H a).im
      profile H β a = 0 ∧ deriv (profile H β) a ≠ 0 ∧
      ∃ b ∈ Icc (2:ℝ) 10, a < b ∧ profile H β b = 0 ∧ deriv (profile H β) b ≠ 0 := by
  have hh : ∀ᶠ a : ℝ in 𝓝[>] (0:ℝ), a*(H a).im < 0 :=
    hs.eventually_lt_const (div_neg_of_neg_of_pos (by norm_num) pi_pos)
  filter_upwards [self_mem_nhdsWithin, (eventually_lt_nhds (show (0:ℝ)<2 by norm_num)).filter_mono nhdsWithin_le_nhds,
    hh] with a ha ha₂ hn
  have hay : (H a).im ≠ 0 := fun hz => by rw [hz,mul_zero] at hn; exact lt_irrefl _ hn
  let β := -(H a).re/(H a).im
  have hz : profile H β a = 0 := by unfold profile β; field_simp; ring
  obtain ⟨b,hb,hzb⟩ := exists_zero (Z := profile H β)
    (fun t ht => (profile_analytic (h t (by linarith [ht.1])) β).differentiableAt)
    (fun t ht => (profile_analytic (h t (by linarith [ht.1])) β).deriv.differentiableAt)
    (fun t ht => profile_equation h (by linarith [ht.1]) (he _ (by linarith [ht.1])) β)
  have hbp : 0 < b := by linarith [hb.1]
  exact ⟨ha,ha₂,hay,hz,simple_of_wronskian h ha (hw a ha) hz,b,hb,ha₂.trans_le hb.1,hzb,
    simple_of_wronskian h hbp (hw b hbp) hzb⟩

end OneWave.Reference
