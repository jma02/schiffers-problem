import OneWaveDiskResponse

/-! # One-disk Bessel ratio bounds from the elementary order recurrence -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter
open scoped Topology BigOperators
noncomputable section

/-- The small-radius ratio follows from J₀=1+O(t²) and the logarithmic
leading term of H₀; no asymptotic quotient is assumed. -/
theorem scalarExpansion_of_log {J H : ℝ → ℂ} {A B τ : ℝ} (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hτ : 0 < τ) (smallJ : ∀ t > 0, t < τ → ‖J t - 1‖ ≤ A*t^2)
    (smallH : ∀ t > 0, t < τ → ‖H t - (-Complex.I)*((2/π)*log (1/t):ℝ)‖ ≤ B) :
    ScalarExpansion (fun t => -J t / H t) := by
  let K := (A*2/π+B)*π^2
  have hK : 0 ≤ K := by dsimp [K]; positivity
  refine ⟨K,hK,min (min τ 1) (exp (-(π*(B+1)))),lt_min (lt_min hτ zero_lt_one) (exp_pos _),?_⟩
  intro t ht hsmall
  let s := log (1/t)
  let l : ℂ := (-Complex.I)*((2/π)*s:ℝ)
  have h1 := hsmall.trans_le ((min_le_left ..).trans (min_le_right ..))
  have hs : 0 < s := log_pos (by rw [lt_div_iff₀ ht]; simpa using h1)
  have hsb : π*(B+1) ≤ s := by
    have e := log_lt_log ht (hsmall.trans_le (min_le_right ..))
    rw [log_exp] at e
    dsimp [s]; rw [one_div,log_inv]; linarith only [e]
  have hnorm : ‖l‖ = (2/π)*s := by simp [l,abs_of_pos pi_pos,abs_of_pos hs]
  have leadPos := mul_pos (show 0 < 2/π by positivity) hs
  have hl : l ≠ 0 := norm_pos_iff.mp (hnorm ▸ leadPos)
  have near := smallH t ht (hsmall.trans_le ((min_le_left ..).trans (min_le_left ..)))
  change ‖H t - l‖ ≤ B at near
  have hnear := norm_sub_norm_le l (H t)
  rw [norm_sub_rev,hnorm] at hnear
  have lower : s/π ≤ ‖H t‖ := by
    have half := (le_div_iff₀ pi_pos).mpr (show (B+1)*π ≤ s by linarith only [hsb])
    rw [show 2/π*s=2*(s/π) by ring] at hnear
    linarith only [hnear,near,half]
  have hH : H t ≠ 0 := norm_pos_iff.mp ((div_pos hs pi_pos).trans_le lower)
  have E : (-Complex.I)*(π/(2*s):ℝ) = -1/l := by
    dsimp [l]; push_cast
    have sp : (s:ℂ) ≠ 0 := by exact_mod_cast hs.ne'
    have pp : (π:ℂ) ≠ 0 := by exact_mod_cast pi_pos.ne'
    field_simp [sp,pp]; ring_nf; simp [Complex.I_sq]
  have coef := smallJ t ht (hsmall.trans_le ((min_le_left ..).trans (min_le_left ..)))
  have hprod : t^2*s ≤ 1 := by
    have hlog := log_le_sub_one_of_pos (one_div_pos.mpr ht)
    change s ≤ 1/t-1 at hlog
    have h := (le_div_iff₀ ht).mp (show s ≤ 1/t by linarith)
    nlinarith only [h,mul_le_mul_of_nonneg_left h1.le (mul_nonneg ht.le hs.le)]
  have num : ‖(H t-l)-(J t-1)*l‖ ≤ B+A*2/π := by
    apply (norm_sub_le ..).trans
    rw [norm_mul,hnorm]
    have m := mul_le_mul_of_nonneg_right coef leadPos.le
    have n := mul_le_mul_of_nonneg_left hprod (show 0 ≤ A*2/π by positivity)
    rw [show A*t^2*(2/π*s)=(A*2/π)*(t^2*s) by ring] at m
    linarith only [near,m,n]
  have leadLower : s/π ≤ ‖l‖ := by rw [hnorm,show 2/π*s=2*(s/π) by ring]; linarith only [div_pos hs pi_pos]
  change ‖-J t/H t-(-Complex.I)*(π/(2*s):ℝ)‖ ≤ K*s⁻¹^2
  rw [E,show -J t/H t- -1/l = ((H t-l)-(J t-1)*l)/(H t*l) by field_simp; ring,norm_div,norm_mul]
  apply (div_le_iff₀ (mul_pos (norm_pos_iff.mpr hH) (norm_pos_iff.mpr hl))).mpr
  apply num.trans
  have den := mul_le_mul lower leadLower (div_nonneg hs.le pi_pos.le) (norm_nonneg _)
  have scale := mul_le_mul_of_nonneg_left den (mul_nonneg hK (sq_nonneg s⁻¹))
  exact (show B+A*2/π = K*s⁻¹^2*(s/π*(s/π)) by dsimp [K]; field_simp; ring).le.trans scale

/-- At large observation radii each increase in angular order costs at most
a factorial. The constants use only the first two outgoing radial modes. -/
theorem hankel_large_order {H : ℕ → ℝ → ℂ} {F : ℝ} (hF : 0 ≤ F)
    (base : ∀ R ≥ 2, ‖H 0 R‖ ≤ F/sqrt R ∧ ‖H 1 R‖ ≤ F/sqrt R)
    (rec : ∀ n R, 0 < R → H (n+2) R = ((2*(n+1:ℕ):ℝ)/R:ℝ)*H (n+1) R-H n R)
    {R : ℝ} (hR : 2 ≤ R) (n : ℕ) :
    ‖H n R‖ ≤ (F/sqrt R)*2^n*(n.factorial:ℝ) := by
  let B := F/sqrt R
  have hB : 0 ≤ B := by dsimp [B]; positivity
  let major (j : ℕ) := B*2^j*(j.factorial:ℝ)
  have pos (j : ℕ) : 0 ≤ major j := by dsimp [major]; positivity
  have next (j : ℕ) : major (j+1) = 2*((j:ℝ)+1)*major j := by
    dsimp [major]; rw [Nat.factorial_succ,pow_succ]; push_cast; ring
  have mono (j : ℕ) : major j ≤ major (j+1) := by
    rw [next]; nlinarith only [pos j,mul_nonneg (Nat.cast_nonneg (α:=ℝ) j) (pos j)]
  have h₀ := base R hR
  change ‖H n R‖ ≤ major n
  induction n using Nat.twoStepInduction with
  | zero => simpa [major,B] using h₀.1
  | one => exact h₀.2.trans (by dsimp [major]; simp; linarith only [hB])
  | more j h0 h1 =>
    rw [rec _ _ (by linarith only [hR])]
    apply (norm_sub_le ..).trans
    rw [norm_mul,Complex.norm_real,Real.norm_of_nonneg (by positivity : 0 ≤ ((2*(j+1:ℕ):ℝ)/R))]
    have ratio : ((2*(j+1:ℕ):ℝ)/R) ≤ (j:ℝ)+1 := by
      apply (div_le_iff₀ (by linarith)).mpr
      push_cast
      nlinarith only [mul_le_mul_of_nonneg_left hR (show 0 ≤ (j:ℝ)+1 by positivity)]
    have e := mul_le_mul ratio h1 (norm_nonneg _) (by positivity)
    have up := h0.trans (mono j)
    rw [show j+2=(j+1)+1 by omega,next (j+1)]
    push_cast at e ⊢
    nlinarith only [e,up,pos (j+1),mul_nonneg (Nat.cast_nonneg (α:=ℝ) j) (pos (j+1))]

/-- The small-radius imaginary parts give a lower factorial bound on each
nonconstant outgoing mode. The proof uses only the recurrence and orders
zero and one. -/
theorem hankel_small_order {H : ℕ → ℝ → ℂ} {t c : ℝ} (ht : 0 < t) (ht' : t ≤ 1)
    (hc : 0 < c) (seed : 0 ≤ -(H 0 t).im ∧ -(H 0 t).im ≤ -(H 1 t).im ∧ c/t ≤ -(H 1 t).im)
    (rec : ∀ n, H (n+2) t = ((2*(n+1:ℕ):ℝ)/t:ℝ)*H (n+1) t - H n t) (n : ℕ) :
    c*(n.factorial:ℝ)/t^(n+1) ≤ ‖H (n+1) t‖ := by
  let f (j : ℕ) := -(H j t).im
  have recurrence (j : ℕ) : f (j+2) = (2*((j:ℝ)+1)/t)*f (j+1)-f j := by
    dsimp [f]; rw [rec]; simp [Complex.mul_im]; ring
  have step (j : ℕ) (pos : 0 ≤ f (j+1)) (inc : f j ≤ f (j+1)) :
      ((j:ℝ)+1)/t * f (j+1) ≤ f (j+2) := by
    rw [recurrence]
    have fac : 1 ≤ ((j:ℝ)+1)/t := (le_div_iff₀ ht).mpr (by linarith [Nat.cast_nonneg (α:=ℝ) j])
    have hi := mul_le_mul_of_nonneg_right fac pos
    rw [show 2*((j:ℝ)+1)/t=2*(((j:ℝ)+1)/t) by ring]
    nlinarith only [hi,inc]
  have IH (j : ℕ) : f j ≤ f (j+1) ∧ c*(j.factorial:ℝ)/t^(j+1) ≤ f (j+1) := by
    induction j with
    | zero => exact ⟨seed.2.1,by simpa [f] using seed.2.2⟩
    | succ j ih =>
      have pos := le_trans (by positivity : 0 ≤ c*(j.factorial:ℝ)/t^(j+1)) ih.2
      have up := step j pos ih.1
      have fac : 1 ≤ ((j:ℝ)+1)/t := (le_div_iff₀ ht).mpr (by linarith [Nat.cast_nonneg (α:=ℝ) j])
      refine ⟨(le_mul_of_one_le_left pos fac).trans up,?_⟩
      apply le_trans _ ((mul_le_mul_of_nonneg_left ih.2 (by positivity : 0 ≤ ((j:ℝ)+1)/t)).trans up)
      rw [Nat.factorial_succ,pow_succ _ (j+1)]
      push_cast; exact (by ring_nf : _ = _).le
  exact (IH n).2.trans (by dsimp [f]; exact (neg_le_abs _).trans (Complex.abs_im_le_norm _))

/-- Divide the large-radius factorial majorant by the small-radius lower
bound. The factorials cancel at consecutive orders. -/
theorem hankel_normalized_order {H : ℕ → ℝ → ℂ} {t R F c : ℝ}
    (ht : 0 < t) (hc : 0 < c) (hR : 0 < R) (hF : 0 ≤ F)
    (large : ∀ j : ℕ, ‖H j R‖ ≤ (F/sqrt R)*2^j*(j.factorial:ℝ))
    (small : ∀ j : ℕ, c*(j.factorial:ℝ)/t^(j+1) ≤ ‖H (j+1) t‖) (j : ℕ) :
    ‖H (j+1) R / H (j+1) t‖ ≤ F/c/sqrt R*((j:ℝ)+1)*(2*t)^(j+1) := by
  have hD : 0 < c*(j.factorial:ℝ)/t^(j+1) := by positivity
  rw [norm_div,div_le_iff₀ (hD.trans_le (small j))]
  apply (large _).trans
  calc
    _ = (F/c/sqrt R*((j:ℝ)+1)*(2*t)^(j+1))*(c*(j.factorial:ℝ)/t^(j+1)) := by
      rw [Nat.factorial_succ,mul_pow]; push_cast; field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left (small j) (by positivity)


end
end OneWave.DiskGeometry
