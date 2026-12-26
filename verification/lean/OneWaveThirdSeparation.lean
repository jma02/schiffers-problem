import OneWaveThirdBlock
import OneWaveRootPassage
import OneWaveRadialEnergy

/-!
# One fixed order breaks all further radial zero circles

The ratios at the small radius go to infinity in the positive real
direction. The chord from the second root to a later one has a strictly
positive limiting height, even when the index of the later root escapes
to infinity. No choice of reporting radius enters the separation.
-/

open Set Topology Filter
open scoped Classical ComplexConjugate
noncomputable section

namespace OneWave.Hankel
open Reference

theorem thirdRatio_im_neg {b : ℝ} (hb : 0 < b) : (thirdRatio b).im < 0 := by
  have h := norm_pos_iff.mpr (nonzero 1 hb)
  rw [thirdRatio_im hb]
  exact div_neg_of_neg_of_pos (by norm_num) (by positivity)

theorem thirdRatio_im_strict {β b c : ℝ} (hb : 0 < b) (hbc : b < c)
    (zb : profile (realH 1) β b = 0) (zc : profile (realH 1) β c = 0) :
    (thirdRatio b).im < (thirdRatio c).im := by
  have h := norm_pos_iff.mpr (nonzero 1 hb)
  rw [thirdRatio_im hb, thirdRatio_im (hb.trans hbc), neg_div, neg_div, neg_lt_neg_iff]
  exact div_lt_div_of_pos_left (by norm_num) (by positivity)
    (mul_lt_mul_of_pos_left (profile_zero_weight_strict hb hbc zb zc) Real.pi_pos)

/-- Oriented twice-area of the triangle, measured at b. -/
def thirdArea (a b c : ℝ) : ℝ :=
  (conj (thirdRatio a - thirdRatio b) * (thirdRatio c - thirdRatio b)).im

private theorem area_eventually_pos {a b c : ℕ → ℝ} {r : ℝ} {z : ℂ}
    (ha : Tendsto a atTop (𝓝[>] 0)) (hb : Tendsto b atTop (𝓝 r)) (hr : 0 < r)
    (hc : Tendsto (thirdRatio ∘ c) atTop (𝓝 z)) (up : (thirdRatio r).im < z.im) :
    ∀ᶠ n in atTop, 0 < thirdArea (a n) (b n) (c n) := by
  have h₁ : Tendsto (fun n => (a n:ℂ) ^ 2) atTop (𝓝 0) := by
    simpa using ((Complex.continuous_ofReal.tendsto _).comp
      (ha.mono_right nhdsWithin_le_nhds)).pow 2
  have h₂ : Tendsto (thirdRatio ∘ b) atTop (𝓝 (thirdRatio r)) :=
    (thirdRatio_continuous.continuousAt (isOpen_Ioi.mem_nhds hr)).tendsto.comp hb
  have h₃ : Tendsto (fun n => (a n:ℂ)^2 * (thirdRatio (a n) - thirdRatio (b n)))
      atTop (𝓝 8) := by
    simpa only [Function.comp_def, mul_sub, zero_mul, sub_zero] using
      (thirdRatio_origin.comp ha).sub (h₁.mul h₂)
  have limit := (Complex.continuous_im.tendsto _).comp
    (h₃.star.mul (hc.sub h₂))
  have hpos : 0 < (conj (8:ℂ) * (z - thirdRatio r)).im := by
    simp only [map_ofNat,Complex.mul_im,Complex.sub_im,Complex.re_ofNat,Complex.im_ofNat]
    linarith
  filter_upwards [limit.eventually (lt_mem_nhds hpos)] with n hn
  change 0 < (conj ((a n:ℂ)^2 * (thirdRatio (a n) - thirdRatio (b n))) *
    (thirdRatio (c n) - thirdRatio (b n))).im at hn
  rw [map_mul, map_pow, Complex.conj_ofReal, mul_assoc, ← Complex.ofReal_pow,
    Complex.mul_im, Complex.ofReal_im, Complex.ofReal_re, zero_mul, add_zero] at hn
  exact pos_of_mul_pos_right hn (sq_nonneg _)

/-- A bounded sequence of second roots cannot be followed by bad triples.
Use a further subsequence only when the later roots do not diverge. -/
private theorem exclude_bad_sequence {a b c : ℕ → ℝ} {r : ℝ}
    (ha : Tendsto a atTop (𝓝[>] 0)) (hb : Tendsto b atTop (𝓝 r)) (hr : 0 < r)
    (pos : ∀ n, 0 < b n) (ordered : ∀ n, b n < c n)
    (zb : ∀ n, profile (realH 1) (-(realH 1 (a n)).re / (realH 1 (a n)).im) (b n) = 0)
    (zc : ∀ n, profile (realH 1) (-(realH 1 (a n)).re / (realH 1 (a n)).im) (c n) = 0)
    (bad : ∀ n, ¬ 0 < thirdArea (a n) (b n) (c n)) : False := by
  by_cases htop : Tendsto c atTop atTop
  · have up : (thirdRatio r).im < (-1:ℂ).im := by simpa using thirdRatio_im_neg hr
    obtain ⟨n,hn⟩ := (area_eventually_pos ha hb hr (thirdRatio_infty.comp htop) up).exists
    exact bad n hn
  rw [tendsto_atTop] at htop
  obtain ⟨M,hM⟩ := not_forall.mp htop
  have often : ∃ᶠ n in atTop, c n ∈ Icc (0:ℝ) M :=
    (not_eventually.mp hM).mono fun n hn =>
      ⟨((pos n).trans (ordered n)).le, (not_le.mp hn).le⟩
  obtain ⟨d,_,φ,hφ,hd⟩ := isCompact_Icc.tendsto_subseq' often
  have hφ' := hφ.tendsto_atTop
  have β := inner_coefficient_tendsto_zero.comp (ha.comp hφ')
  obtain ⟨zr,zd,lt⟩ := profile_roots_of_tendsto β (hb.comp hφ') hd hr
    (Eventually.of_forall fun n => ordered (φ n)) (Eventually.of_forall fun n => zb (φ n))
    (Eventually.of_forall fun n => zc (φ n))
  have up := thirdRatio_im_strict hr lt zr zd
  have ht := (thirdRatio_continuous.continuousAt (isOpen_Ioi.mem_nhds
    (hr.trans lt))).tendsto.comp hd
  obtain ⟨n,hn⟩ := (area_eventually_pos (ha.comp hφ') (hb.comp hφ') hr ht up).exists
  exact bad (φ n) hn

/-- A single threshold works for the entire later zero set. The second
circle may be any root in a prescribed positive compact interval. -/
theorem eventually_thirdArea_pos {l : ℝ} (hl : 0 < l) (u : ℝ) :
    ∀ᶠ a : ℝ in 𝓝[>] 0,
      let Z := profile (realH 1) (-(realH 1 a).re / (realH 1 a).im)
      ∀ b ∈ Icc l u, Z b = 0 → ∀ c > b, Z c = 0 → 0 < thirdArea a b c := by
  by_contra h
  have bad : ∃ᶠ a : ℝ in 𝓝[>] 0,
      let Z := profile (realH 1) (-(realH 1 a).re / (realH 1 a).im)
      ∃ b c, b ∈ Icc l u ∧ b < c ∧ Z b = 0 ∧ Z c = 0 ∧ ¬ 0 < thirdArea a b c := by
    refine (not_eventually.mp h).mono ?_
    intro a he
    dsimp only at he ⊢
    obtain ⟨b,hb⟩ := not_forall.mp he
    obtain ⟨mem,hb⟩ := not_forall.mp hb
    obtain ⟨zb,hb⟩ := not_forall.mp hb
    obtain ⟨c,hc⟩ := not_forall.mp hb
    obtain ⟨lt,hc⟩ := not_forall.mp hc
    obtain ⟨zc,hc⟩ := not_forall.mp hc
    exact ⟨b,c,mem,lt,zb,zc,hc⟩
  obtain ⟨a,ha,seq⟩ := exists_seq_forall_of_frequently bad
  choose b c hb lt zb zc fail using seq
  obtain ⟨r,hr,φ,hφ,hb'⟩ := isCompact_Icc.tendsto_subseq hb
  exact exclude_bad_sequence (c := c ∘ φ) (ha.comp hφ.tendsto_atTop) hb'
    (hl.trans_le hr.1) (fun n => hl.trans_le (hb (φ n)).1) (fun n => lt (φ n))
    (fun n => zb (φ n)) (fun n => zc (φ n)) (fun n => fail (φ n))

/-- In the two-wall regime the third-order perturbation cannot satisfy
the projected equations on any of the later reference circles. -/
theorem eventually_all_third_blocks :
    ∀ᶠ a : ℝ in 𝓝[>] 0,
      let Z := profile (realH 1) (-(realH 1 a).re / (realH 1 a).im)
      Z a = 0 ∧ ∃ b ∈ Icc (2:ℝ) 10, a < b ∧ Z b = 0 ∧ (∀ t ∈ Ioo a b, 0 < Z t) ∧
        ∀ A B : ℂ, thirdBlock A B a = 0 → thirdBlock A B b = 0 →
          ∀ c > b, Z c = 0 → thirdBlock A B c ≠ 0 := by
  filter_upwards [roots_consecutive_separated, eventually_thirdArea_pos zero_lt_two 10]
    with a h sep
  obtain ⟨ha,_,_,_,za,_,_,b,hb,hb',ab,zb,_,between,_⟩ := h
  refine ⟨za,b,hb,ab,zb,between,?_⟩
  intro A B wa wb c bc zc
  have pos := ha.trans ab
  exact thirdBlock_ne_of_noncollinear ha pos (pos.trans bc) za zb zc
    (sep b hb zb c bc zc).ne' A B wa wb

end OneWave.Hankel
