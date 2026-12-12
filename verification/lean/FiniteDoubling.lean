import Mathlib.Analysis.Convex.Slope
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.Archimedean.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

/-!
# Doubling estimates from nearby centers of convexity

Shifting a center by a fraction a of the radius perturbs a dyadic logarithmic
ratio by a factor 1+O(a). Summable fractions give a bounded product.
-/

namespace Schiffer.Doubling

open Set Metric Real

noncomputable section

variable {X : Type*} [PseudoMetricSpace X]

/-- Monotonicity under inclusion of balls, permitting a change of center. -/
def BallComparison (H : X → ℝ → ℝ) : Prop :=
  ∀ p z : X, ∀ s t : ℝ, 0 < s → s + dist p z ≤ t → H p s ≤ H z t

/-- Consecutive dyadic growth in logarithmic units. -/
def gain (H : X → ℝ → ℝ) (p : X) (r : ℝ) := log (H p (2*r)) - log (H p r)

private theorem log_loss {x : ℝ} (hx : 0 ≤ x) (hx' : x ≤ 1/2) :
    -(2*x) ≤ log (1-x) := by
  have hp : 0 < 1-x := by linarith
  apply le_trans _ (one_sub_inv_le_log_of_pos hp)
  have inv : (1-x)⁻¹ ≤ 1+2*x := by
    rw [inv_le_iff_one_le_mul₀ hp]
    nlinarith [mul_nonneg hx (show 0 ≤ 1-2*x by linarith)]
  linarith only [inv]

/-- The log-spacing ratio for the three perturbed radii has linear error in
the relative center shift x. -/
theorem spacing_ratio {r x : ℝ} (hr : 0 < r) (hx : 0 ≤ x) (hs : x ≤ 1/16) :
    let A := (r/2)*(1-2*x)
    let B := r*(1+x)
    let D := (2*r)*(1-x/2)
    (log B - log A)/(log D - log B) ≤ 1 + 28*x := by
  have two : (0:ℝ) < 2 := by norm_num
  have hp : 0 < 1+x := by linarith
  have hq : 0 < 1-2*x := by linarith
  have ht : 0 < 1-x/2 := by linarith
  have h₂ : (1/2:ℝ) ≤ log 2 := by
    have h := one_sub_inv_le_log_of_pos two
    norm_num at h ⊢
    exact h
  have plus : log (1+x) ≤ x := by simpa using log_le_sub_one_of_pos hp
  have minus := log_loss (x := 2*x) (by positivity) (by linarith)
  have half := log_loss (x := x/2) (by positivity) (by linarith)
  dsimp only
  rw [log_mul hr.ne' hp.ne', log_mul (half_pos hr).ne' hq.ne', log_div hr.ne' two.ne',
    log_mul (mul_pos two hr).ne' ht.ne', log_mul two.ne' hr.ne']
  have lower : (1/4:ℝ) ≤ (log 2 + log r + log (1-x/2)) - (log r + log (1+x)) := by
    linarith only [plus, half, hs, h₂]
  have mul := mul_le_mul_of_nonneg_left lower (show 0 ≤ 28*x by positivity)
  apply (div_le_iff₀ (by linarith only [lower])).2
  linarith only [mul, minus, half, plus]

/-- Shift once to a center where the corrected logarithmic mass is convex. -/
theorem half_step {H : X → ℝ → ℝ} (comp : BallComparison H) {p z : X} {C K r : ℝ}
    (hC : 0 ≤ C) (hK : 0 ≤ K) (hr : 0 < r) (small : C*r ≤ 1/16)
    (shift : dist p z ≤ C*r^2)
    (pp : ∀ t > 0, 0 < H p t) (pz : ∀ t > 0, 0 < H z t)
    (conv : ConvexOn ℝ (Iio (log (4*r))) (fun s => log (H z (exp s)) + K*(exp s)^2)) :
    gain H p (r/2) ≤ (1+28*C*r) * gain H p r + 12*K*r^2 := by
  let x := C*r
  let A := (r/2)*(1-2*x)
  let B := r*(1+x)
  let D := (2*r)*(1-x/2)
  have hx : 0 ≤ x := mul_nonneg hC hr.le
  have hA : 0 < A := mul_pos (half_pos hr) (by change 0 < 1-2*(C*r); linarith only [small])
  have hB : 0 < B := mul_pos hr (by linarith only [hx])
  have hD : 0 < D := mul_pos (by positivity) (by change 0 < 1-(C*r)/2; linarith only [small])
  have hAB : A < B := by dsimp [A,B]; nlinarith only [hr, mul_nonneg hr.le hx]
  have hBD : B < D := by
    dsimp [B,D]
    have : r*x ≤ r*(1/16) := mul_le_mul_of_nonneg_left small hr.le
    linarith only [this, hr]
  have hD4 : D < 4*r := by dsimp [D]; nlinarith only [hr, mul_nonneg hr.le hx]
  have hD2 : D ≤ 2*r := by dsimp [D]; nlinarith only [mul_nonneg hr.le hx]
  have fab := log_lt_log hA hAB
  have fbd := log_lt_log hB hBD
  let θ := (log B - log A) / (log D - log B)
  have hθ : 0 < θ := div_pos (sub_pos.mpr fab) (sub_pos.mpr fbd)
  have smallθ : θ ≤ 1+28*x := spacing_ratio hr hx small
  have upperθ : θ ≤ 3 := by change C*r ≤ 1/16 at small; dsimp [x] at smallθ; linarith
  have hsl := conv.slope_mono_adjacent
    (show log A ∈ Iio (log (4*r)) from log_lt_log hA (hAB.trans (hBD.trans hD4)))
    (show log D ∈ Iio (log (4*r)) from log_lt_log hD hD4) fab fbd
  simp only [exp_log hA,exp_log hB,exp_log hD] at hsl
  have sec : log (H z B) + K*B^2 - (log (H z A)+K*A^2) ≤
      θ * (log (H z D) + K*D^2 - (log (H z B)+K*B^2)) := by
    have eq : θ * (log (H z D) + K*D^2 - (log (H z B)+K*B^2)) =
        (log (H z D) + K*D^2 - (log (H z B)+K*B^2)) / (log D-log B) * (log B-log A) := by
      dsimp [θ]; ring
    rw [eq]
    exact (div_le_iff₀ (sub_pos.mpr fab)).mp hsl
  have s₁ : log (H z A) ≤ log (H p (r/2)) := by
    apply log_le_log (pz _ hA) (comp _ _ _ _ hA ?_)
    rw [dist_comm]
    dsimp [A,x]
    linarith only [shift]
  have s₂ : log (H p r) ≤ log (H z B) := by
    apply log_le_log (pp _ hr) (comp _ _ _ _ hr ?_)
    dsimp [B,x]
    linarith only [shift]
  have s₃ : log (H z D) ≤ log (H p (2*r)) := by
    apply log_le_log (pz _ hD) (comp _ _ _ _ hD ?_)
    rw [dist_comm]
    dsimp [D,x]
    linarith only [shift]
  have s₀ : 0 ≤ gain H p r := sub_nonneg.mpr (log_le_log (pp _ hr)
    (comp _ _ _ _ hr (by simp; linarith)))
  have ordered := mul_le_mul_of_nonneg_left (sub_le_sub s₃ s₂) hθ.le
  have pert := mul_le_mul_of_nonneg_right smallθ s₀
  have area := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hA.le hAB.le 2) hK
  have corr := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ hD.le hD2 2) hK) hθ.le
  have scale := mul_le_mul_of_nonneg_right upperθ (mul_nonneg hK (sq_nonneg (2*r)))
  have err := mul_nonneg hθ.le (mul_nonneg hK (sq_nonneg B))
  dsimp [gain,x] at s₀ pert ⊢
  rw [show 2*(r/2)=r by ring]
  linarith only [s₁, s₂, ordered, pert, area, corr, scale, err, sec]

/-- At the nth halving, the multiplicative loss may be as large as
1 + L n. Summability gives one bound independent of the stopping scale. -/
theorem dyadic_iteration (f L : ℕ → ℝ) {B : ℝ} (hL : ∀ n, 0 ≤ L n)
    (hS : Summable L) (hB : 0 ≤ B) (base : f 0 ≤ B)
    (step : ∀ n, f (n+1) ≤ (1+L n)*f n) (n : ℕ) :
    f n ≤ B * exp (∑' j, L j) := by
  have bound (j : ℕ) : f j ≤ B * exp (∑ i ∈ Finset.range j, L i) := by
    induction j with
    | zero => simpa using base
    | succ j ih =>
      rw [Finset.sum_range_succ,add_comm _ (L j),exp_add]
      calc
        _ ≤ (1+L j) * f j := step j
        _ ≤ (1+L j) * (B * exp (∑ i ∈ Finset.range j, L i)) :=
          mul_le_mul_of_nonneg_left ih (add_nonneg zero_le_one (hL j))
        _ ≤ exp (L j) * (B * exp (∑ i ∈ Finset.range j, L i)) :=
          mul_le_mul_of_nonneg_right (by simpa [add_comm] using add_one_le_exp (L j))
            (mul_nonneg hB (exp_pos _).le)
        _ = _ := by ring
  exact (bound n).trans (mul_le_mul_of_nonneg_left
    (exp_le_exp.mpr (hS.sum_le_tsum _ (fun i _ => hL i))) hB)

/-- A uniform ratio at the single starting scale implies uniform doubling at
every smaller radius. Mass positivity is needed at target centers and selected
convexity centers. The ambient mass may vanish elsewhere. -/
theorem uniform_doubling {H : X → ℝ → ℝ} {S : Set X} (comp : BallComparison H)
    {a : ℕ → ℝ} {K r₀ B : ℝ} (ha : ∀ n, 0 ≤ a n ∧ a n ≤ 1/16) (hsum : Summable a)
    (hK : 0 ≤ K) (hr₀ : 0 < r₀)
    (positive : ∀ p ∈ S, ∀ r > 0, 0 < H p r)
    (centers : ∀ p ∈ S, ∀ n : ℕ, let r := r₀*(1/2:ℝ)^n
      ∃ z : X, dist p z ≤ a n*r ∧
      (∀ t > 0, 0 < H z t) ∧
      ConvexOn ℝ (Iio (log (4*r))) (fun s => log (H z (exp s)) + K*(exp s)^2))
    (base : ∀ p ∈ S, H p (2*r₀) ≤ B * H p r₀) :
    ∃ D : ℝ, 1 ≤ D ∧ ∀ p ∈ S, ∀ r > 0, r ≤ r₀ → H p (2*r) ≤ D * H p r := by
  let R (n : ℕ) := r₀*(1/2:ℝ)^n
  let L (n : ℕ) := 28*a n + 12*K*(R n)^2
  let B₀ := log (max 1 B)+1
  let M := B₀ * exp (∑' j, L j)
  have hL (n : ℕ) : 0 ≤ L n := by have := (ha n).1; dsimp [L]; positivity
  have hS : Summable L := by
    have ht := (summable_geometric_of_lt_one (by norm_num : 0 ≤ (1/2:ℝ)^2)
      (by norm_num)).mul_left (12*K*r₀^2)
    apply ((hsum.mul_left 28).add ht).congr
    intro n
    simp only [L,R,mul_pow,← pow_mul, mul_assoc, mul_comm n 2]
  have hB₀ : 0 ≤ B₀ := by have := log_nonneg (le_max_left 1 B); dsimp [B₀]; linarith
  have hM : 0 ≤ M := mul_nonneg hB₀ (exp_pos _).le
  refine ⟨exp (2*M), one_le_exp (by positivity), ?_⟩
  intro p hp
  have mono {s t : ℝ} (hs : 0 < s) (hst : s ≤ t) : log (H p s) ≤ log (H p t) :=
    log_le_log (positive p hp _ hs) (comp p p s t hs (by simpa using hst))
  have nonneg {s : ℝ} (hs : 0 < s) : 0 ≤ gain H p s :=
    sub_nonneg.mpr (mono hs (by linarith))
  have initial : gain H p r₀ + 1 ≤ B₀ := by
    dsimp [gain,B₀]
    rw [← log_div (positive p hp _ (by positivity)).ne' (positive p hp _ hr₀).ne']
    apply add_le_add_right
    apply log_le_log (div_pos (positive p hp _ (by positivity)) (positive p hp _ hr₀))
    apply (div_le_iff₀ (positive p hp _ hr₀)).2
    exact (base p hp).trans (mul_le_mul_of_nonneg_right (le_max_right ..) (positive p hp _ hr₀).le)
  have step (n : ℕ) : gain H p (R (n+1))+1 ≤ (1+L n)*(gain H p (R n)+1) := by
    have hs : 0 < R n := by dsimp [R]; positivity
    have hnext : R (n+1) = R n/2 := by dsimp [R]; rw [pow_succ]; ring
    obtain ⟨z,hz,hpos,hconv⟩ := centers p hp n
    let C := a n / R n
    have hC : 0 ≤ C := div_nonneg (ha n).1 hs.le
    have he : C * R n = a n := div_mul_cancel₀ _ hs.ne'
    have shift : dist p z ≤ C * (R n)^2 := by rwa [sq,← mul_assoc,he]
    have h := half_step comp hC hK hs (he.le.trans (ha n).2) shift (positive p hp) hpos hconv
    rw [mul_assoc 28 C, he] at h
    have h₂ := mul_nonneg (show 0 ≤ 12*K*(R n)^2 by positivity) (nonneg hs)
    rw [hnext]
    dsimp [L]
    linarith only [h,h₂,(ha n).1]
  have dyadic (n : ℕ) : gain H p (r₀*(1/2)^n) ≤ M := by
    have h := dyadic_iteration (fun j => gain H p (R j) + 1) L hL hS hB₀
      (by simpa [R] using initial) step n
    change gain H p (r₀*(1/2)^n)+1 ≤ M at h
    linarith only [h]
  intro r hr hrr
  obtain ⟨n,lo,hi⟩ := exists_nat_pow_near_of_lt_one (div_pos hr hr₀) ((div_le_one hr₀).2 hrr)
    (by norm_num : (0:ℝ) < 1/2) (by norm_num : (1/2:ℝ) < 1)
  let s := r₀*(1/2)^n
  have hs : 0 < s := by dsimp [s]; positivity
  have below : s/2 < r := by
    have h := (lt_div_iff₀ hr₀).1 lo
    rw [pow_succ] at h
    dsimp [s]; linarith only [h]
  have above : r ≤ s := by
    simpa only [s,mul_comm r₀] using (div_le_iff₀ hr₀).1 hi
  have hd : gain H p (s/2) ≤ M := by
    simpa only [s, pow_succ, ← mul_assoc, div_eq_mul_inv, one_mul] using dyadic (n+1)
  have hsD : gain H p s ≤ M := dyadic n
  have h₁ := mono (by positivity : 0 < 2*r) (mul_le_mul_of_nonneg_left above (by norm_num : (0:ℝ) ≤ 2))
  have h₂ := mono (half_pos hs) below.le
  have total : log (H p (2*r)) - log (H p r) ≤ 2*M := by
    dsimp [gain] at hd hsD
    rw [show 2*(s/2)=s by ring] at hd
    linarith only [h₁,h₂,hd,hsD]
  rw [← log_div (positive p hp _ (by positivity)).ne' (positive p hp _ hr).ne'] at total
  have h := exp_le_exp.mpr total
  rw [exp_log (div_pos (positive p hp _ (by positivity)) (positive p hp _ hr))] at h
  exact (div_le_iff₀ (positive p hp _ hr)).1 h

end
end Schiffer.Doubling
