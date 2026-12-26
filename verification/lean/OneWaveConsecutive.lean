import OneWaveHankelSeparation
import OneWaveHankelSeed

/-! # Consecutive simple zero circles of the order-one reference profile

The first three Taylor coefficients give positivity of the regular solution up to radius
two. The conserved positive flux then orders the phases on that interval. Taking the
least zero on the fixed outer interval selects the next zero without losing mode separation. -/

noncomputable section

open Set Filter Real Topology
open scoped ComplexConjugate

namespace OneWave.RegularBessel

/-- The first three terms and an absolute geometric tail suffice on the closed right endpoint. -/
theorem J_one_pos {t : ℝ} (ht : 0 < t) (ht₂ : t ≤ 2) : 0 < J 1 t := by
  let s : ℂ := (t:ℂ)^2
  have hs : ‖s‖ ≤ 4 := by
    rw [show ‖s‖ = t^2 by simp [s, Complex.norm_real, Real.norm_of_nonneg ht.le]]
    nlinarith [sq_nonneg (2-t), mul_nonneg (sub_nonneg.mpr ht₂) (show 0 ≤ 2+t by linarith)]
  have hbound (k : ℕ) : ‖(coeff 1 (k+3) : ℂ)*s^(k+3)‖ ≤ (1/8:ℝ)*(1/2)^k := by
    apply (term_order_bound 1 (k+3) s).trans
    calc
      _ ≤ (1/2:ℝ)^(k+3) := pow_le_pow_left₀ (by positivity) (by norm_num; linarith) _
      _ = _ := by rw [pow_add]; ring
  have htail := (hasSum_nat_add_iff' 3).mpr (hasSum_profile 1 s)
  have hgeom := (hasSum_geometric_of_lt_one (by norm_num : (0:ℝ) ≤ 1/2)
    (by norm_num : (1/2:ℝ) < 1)).mul_left (1/8:ℝ)
  have hnorm := htail.norm_le_of_bounded hgeom hbound
  have hc : (profile 1 s - ∑ i ∈ Finset.range 3, (coeff 1 i : ℂ)*s^i).re ≥ -(1/4:ℝ) := by
    apply le_trans _ (abs_le.mp (Complex.abs_re_le_norm _)).1
    norm_num at hnorm
    linarith only [hnorm]
  have hpoly : (∑ i ∈ Finset.range 3, (coeff 1 i : ℂ)*s^i).re =
      1-t^2/8+t^4/192 := by
    norm_num [Finset.sum_range_succ,coeff,s,← Complex.ofReal_pow,Complex.mul_re,
      Nat.factorial_succ]
    ring
  rw [Complex.sub_re,hpoly] at hc
  have hpos : 0 < (profile 1 s).re := by
    have ht₄ : t^2 ≤ 4 := by nlinarith [mul_nonneg (sub_nonneg.mpr ht₂) (show 0 ≤ 2+t by linarith)]
    nlinarith [sq_nonneg (t^2)]
  simpa [J,Jc,s,← Complex.ofReal_ofNat,← Complex.ofReal_div,Complex.mul_re] using
    mul_pos (half_pos ht) hpos

end OneWave.RegularBessel

namespace OneWave.Hankel

/-- The order-one outgoing Wronskian has positive orientation at every positive radius. -/
theorem order_one_flux_pos {r : ℝ} (hr : 0 < r) :
    0 < (conj (realH 1 r) * deriv (realH 1) r).im := by
  have h := consecutive_flux 1 hr
  rw [(real_deriv 1 hr).deriv,realH,mul_sub,mul_left_comm,show conj (H 1 r)*H 1 r =
      (Complex.normSq (H 1 r):ℂ) by rw [mul_comm,Complex.mul_conj],← Complex.ofReal_mul,
      Complex.sub_im,Complex.ofReal_im]
  simp only [Complex.mul_im,Complex.conj_im,Complex.conj_re] at h ⊢
  have hp : 0 < 2/π := div_pos (by norm_num) pi_pos
  rw [← h] at hp
  have hp' := pos_of_mul_pos_right hp hr.le
  linarith

end OneWave.Hankel

namespace OneWave.Reference

/-- When the real part is positive, the outgoing Wronskian strictly orders the phase ratio. -/
theorem strictMonoOn_phase_ratio {H : ℝ → ℂ} (h : ∀ t > 0, AnalyticAt ℝ H t)
    (hre : ∀ t ∈ Ioc (0:ℝ) 2, 0 < (H t).re)
    (hw : ∀ t > 0, 0 < (conj (H t)*deriv H t).im) :
    StrictMonoOn (fun t => (H t).im / (H t).re) (Ioc (0:ℝ) 2) := by
  have hd (t : ℝ) (ht : t ∈ Ioc (0:ℝ) 2) :
      HasDerivAt (fun s => (H s).im/(H s).re)
        (((deriv H t).im*(H t).re-(H t).im*(deriv H t).re)/(H t).re^2) t := by
    have d := (h t ht.1).differentiableAt.hasDerivAt
    exact (Complex.imCLM.hasFDerivAt.comp_hasDerivAt t d).div
      (Complex.reCLM.hasFDerivAt.comp_hasDerivAt t d) (hre t ht).ne'
  apply strictMonoOn_of_deriv_pos (convex_Ioc ..)
    (fun t ht => (hd t ht).continuousAt.continuousWithinAt)
  intro t ht
  have ht' := interior_subset ht
  rw [(hd t ht').deriv]
  apply div_pos _ (sq_pos_of_pos (hre t ht'))
  have hp := hw t ht'.1
  simp only [Complex.mul_im,Complex.conj_im,Complex.conj_re] at hp
  linarith

private theorem first_zero_of_positive {Z : ℝ → ℝ} (hc : ContinuousOn Z (Icc 2 10))
    (hpos : 0 < Z 2) (hz : ∃ b ∈ Icc 2 10, Z b = 0) :
    ∃ b ∈ Icc (2:ℝ) 10, 2 < b ∧ Z b = 0 ∧ ∀ t ∈ Ico 2 b, 0 < Z t := by
  let S := Icc (2:ℝ) 10 ∩ Z ⁻¹' {0}
  have hs : IsCompact S := isCompact_Icc.of_isClosed_subset
    (hc.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton) inter_subset_left
  obtain ⟨c,hc',hc₀⟩ := hz
  obtain ⟨b,⟨hb,hb₀⟩,hmin⟩ := hs.exists_isLeast ⟨c,hc',hc₀⟩
  change Z b = 0 at hb₀
  have hb₂ : 2 < b := lt_of_le_of_ne hb.1 (fun he => hpos.ne' (he ▸ hb₀))
  refine ⟨b,hb,hb₂,hb₀,?_⟩
  intro t ht
  by_contra! ht₀
  have hct : ContinuousOn Z (Icc 2 t) := hc.mono (Icc_subset_Icc_right (ht.2.le.trans hb.2))
  obtain ⟨x,hx,hx₀⟩ := intermediate_value_Icc' ht.1 hct (show 0 ∈ Icc (Z t) (Z 2) from ⟨ht₀,hpos.le⟩)
  exact (hmin (show x ∈ S from ⟨⟨hx.1,hx.2.trans (ht.2.le.trans hb.2)⟩,hx₀⟩)).not_gt
    (hx.2.trans_lt ht.2)

/-- A positive regular quadrature on the initial interval makes the two simple roots
consecutive. The signs include the entire punctured interval below the inner root. -/
theorem eventually_consecutive_simple {H : ℝ → ℂ} (h : ∀ t > 0, AnalyticAt ℝ H t)
    (he : ∀ (t : ℝ), 0 < t → (t:ℂ)^2 * deriv (deriv H) t+t*deriv H t+((t:ℂ)^2-1)*H t=0)
    (hw : ∀ t > 0, 0 < (conj (H t)*deriv H t).im)
    (hs : Tendsto (fun t : ℝ => t*(H t).im) (𝓝[>] (0:ℝ)) (𝓝 (-2/π)))
    (hre : ∀ t ∈ Ioc (0:ℝ) 2, 0 < (H t).re) :
    ∀ᶠ a : ℝ in 𝓝[>] 0, 0 < a ∧ a < 2 ∧ (H a).im < 0 ∧
      let β := -(H a).re/(H a).im
      let Z := profile H β
      0 < β ∧ Z a = 0 ∧ deriv Z a ≠ 0 ∧ (∀ t ∈ Ioo 0 a, Z t < 0) ∧
      ∃ b ∈ Icc (2:ℝ) 10, 2 < b ∧ a < b ∧ Z b = 0 ∧ deriv Z b ≠ 0 ∧
        ∀ t ∈ Ioo a b, 0 < Z t := by
  have hroots := eventually_two_simple h he (fun t ht => (hw t ht).ne') hs
  have hneg := hs.eventually_lt_const (div_neg_of_neg_of_pos (by norm_num : (-2:ℝ)<0) pi_pos)
  have hmono := strictMonoOn_phase_ratio h hre hw
  filter_upwards [hroots,hneg] with a ha hneg
  obtain ⟨ha₀,ha₂,_,hza,hda,c,hc,_,hzc,_⟩ := ha
  let β := -(H a).re/(H a).im
  let Z := profile H β
  let Q (t : ℝ) := (H t).im/(H t).re
  have hai : a ∈ Ioc (0:ℝ) 2 := ⟨ha₀,ha₂.le⟩
  have hy : (H a).im < 0 := neg_of_mul_neg_right hneg ha₀.le
  have hβ : 0 < β := div_pos_of_neg_of_neg (neg_lt_zero.mpr (hre a hai)) hy
  have hf (t : ℝ) (ht : t ∈ Ioc (0:ℝ) 2) : Z t = (H t).re*(1+β*Q t) := by
    unfold Z profile Q
    field_simp [(hre t ht).ne']
  have haZ : Z a = 0 := hza
  have haQ := (mul_eq_zero.mp ((hf a hai).symm.trans haZ)).resolve_left (hre a hai).ne'
  have hins (t : ℝ) (ht : t ∈ Ioc a 2) : 0 < Z t := by
    have ht' : t ∈ Ioc (0:ℝ) 2 := ⟨ha₀.trans ht.1,ht.2⟩
    have hq : Q a < Q t := hmono hai ht' ht.1
    rw [hf t ht']
    exact mul_pos (hre t ht') (by linarith only [haQ,mul_lt_mul_of_pos_left hq hβ])
  have hbefore (t : ℝ) (ht : t ∈ Ioo 0 a) : Z t < 0 := by
    have ht' : t ∈ Ioc (0:ℝ) 2 := ⟨ht.1,(ht.2.trans ha₂).le⟩
    have hq : Q t < Q a := hmono ht' hai ht.2
    rw [hf t ht']
    exact mul_neg_of_pos_of_neg (hre t ht') (by linarith only [haQ,mul_lt_mul_of_pos_left hq hβ])
  have hcont : ContinuousOn Z (Icc (2:ℝ) 10) := fun t ht =>
    (profile_analytic (h t (by linarith [ht.1])) β).continuousAt.continuousWithinAt
  obtain ⟨b,hb,hb₂,hbz,hpos⟩ := first_zero_of_positive hcont (hins 2 ⟨ha₂,le_rfl⟩) ⟨c,hc,hzc⟩
  have hb₀ : 0 < b := by linarith
  refine ⟨ha₀,ha₂,hy,hβ,haZ,hda,hbefore,b,hb,hb₂,ha₂.trans hb₂,hbz,
    simple_of_wronskian h hb₀ (hw b hb₀).ne' hbz,?_⟩
  intro t ht
  rcases le_or_gt t 2 with ht₂ | ht₂
  · exact hins t ⟨ht.1,ht₂⟩
  · exact hpos t ⟨ht₂.le,ht.2⟩

end OneWave.Reference

namespace OneWave.Hankel

/-- The first two positive zero circles obey separation at all angular orders for the
same outer radius. The reference profile is strictly positive throughout their shell. -/
theorem roots_consecutive_separated :
    ∀ᶠ a : ℝ in 𝓝[>] 0, 0 < a ∧ a < 2 ∧ (realH 1 a).im < 0 ∧
      let β := -(realH 1 a).re/(realH 1 a).im
      let Z := Reference.profile (realH 1) β
      0 < β ∧ Z a = 0 ∧ deriv Z a ≠ 0 ∧ (∀ t ∈ Ioo 0 a, Z t < 0) ∧
      ∃ b ∈ Icc (2:ℝ) 10, 2 < b ∧ a < b ∧ Z b = 0 ∧ deriv Z b ≠ 0 ∧
        (∀ t ∈ Ioo a b, 0 < Z t) ∧ ∀ n : ℕ,
          ‖realH (n+2) a‖/‖realH n a‖ ≠ ‖realH (n+2) b‖/‖realH n b‖ := by
  have hr := Reference.eventually_consecutive_simple (fun _ ht => real_analytic 1 ht)
    order_one_equation (fun _ ht => order_one_flux_pos ht) order_one_limit
    (fun t ht => (regular 1 ht.1).symm ▸ RegularBessel.J_one_pos ht.1 ht.2)
  filter_upwards [hr,separation] with a ha hsep
  obtain ⟨ha₀,ha₂,hy,hβ,hza,hda,hneg,b,hb,hb₂,hab,hzb,hdb,hpos⟩ := ha
  exact ⟨ha₀,ha₂,hy,hβ,hza,hda,hneg,b,hb,hb₂,hab,hzb,hdb,hpos,hsep b hb⟩

end OneWave.Hankel
