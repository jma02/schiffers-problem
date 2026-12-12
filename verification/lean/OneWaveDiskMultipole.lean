import OneWaveDiskRadial
import Mathlib.Analysis.Fourier.AddCircle

/-! # Explicit Fourier–Hankel scattering by a circular disk -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter MeasureTheory AddCircle
open scoped Topology BigOperators
noncomputable section

local instance anglePeriodPos : Fact (0 < 2*π) := ⟨by positivity⟩

/-- A nonconstant Fourier coefficient is bounded by the oscillation about
any chosen constant. The measure on the angular circle has total mass one. -/
theorem fourierCoeff_oscillation (g : C(Angle,ℂ)) {k : ℤ} (hk : k ≠ 0)
    (v : ℂ) {ε : ℝ} (osc : ∀ θ, ‖g θ - v‖ ≤ ε) : ‖fourierCoeff g k‖ ≤ ε := by
  let σ := @haarAddCircle (2*π) inferInstance
  have hz : ∫ θ : Angle, fourier (-k) θ ∂σ = 0 :=
    integral_eq_zero_of_add_right_eq_neg (μ:=σ) (fourier_add_half_inv_index (neg_ne_zero.mpr hk) (by positivity))
  have p := (fourier (T:=2*π) (-k)).continuous
  have hp : Integrable (fun θ : Angle => fourier (-k) θ * g θ) σ :=
    (p.mul g.continuous).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have hc : Integrable (fun θ : Angle => fourier (-k) θ * v) σ :=
    (p.mul continuous_const).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have e : fourierCoeff g k = ∫ θ : Angle, fourier (-k) θ * (g θ-v) ∂σ := by
    simp_rw [mul_sub]
    rw [integral_sub hp hc,integral_mul_const,hz,zero_mul,sub_zero]
    rfl
  rw [e]
  apply (norm_integral_le_of_norm_le_const (C:=ε) (ae_of_all σ (fun θ => ?_))).trans
  · simp [σ]
  · rw [norm_mul,show ‖fourier (-k) θ‖ = 1 from Circle.norm_coe _,one_mul]
    exact osc θ

/-- Two nonconstant modes of opposite angular orders, evaluated from the
actual Fourier coefficients of the prescribed circular trace. -/
def pairTerm (H : ℕ → ℝ → ℂ) (g : C(Angle,ℂ)) (t R : ℝ) (θ : Angle) (n : ℕ) : ℂ :=
  let k : ℤ := (n:ℤ)+1
  show ℂ from -(fourierCoeff g k * fourier k θ + fourierCoeff g (-k) * fourier (-k) θ) *
    (H (n+1) R / H (n+1) t)

/-- Outgoing separated radial series, using the circular mean in order zero. -/
def diskScatter (H : ℕ → ℝ → ℂ) (g : C(Angle,ℂ)) (d : Disk) (x : ℂ) : ℂ :=
  let R := dist x d.center
  let θ : Angle := (x-d.center).arg
  show ℂ from -fourierCoeff g 0 * (H 0 R / H 0 d.radius) + ∑' n, pairTerm H g d.radius R θ n

theorem geometric_first_moment : HasSum (fun n : ℕ => ((n:ℝ)+1)*(1/2:ℝ)^n) 4 := by
  have h : ‖(1/2:ℝ)‖ < 1 := by norm_num
  have s := (hasSum_coe_mul_geometric_of_norm_lt_one h).add (hasSum_geometric_of_norm_lt_one h)
  convert s using 1
  · ext n; ring
  · norm_num

/-- Explicit bound on the sum of all nonconstant angular modes, with both
signs included. Only the radial quotient and oscillation on the wall enter. -/
theorem diskScatter_tail {H : ℕ → ℝ → ℂ} (g : C(Angle,ℂ)) (v : ℂ)
    {t R B Q : ℝ} (ht : 0 < t) (ht' : t ≤ 1/4) (hB : 0 ≤ B) (hQ : 0 ≤ Q)
    (osc : ∀ θ, ‖g θ - v‖ ≤ B*t)
    (ratio : ∀ n : ℕ, ‖H (n+1) R/H (n+1) t‖ ≤ Q*((n:ℝ)+1)*(2*t)^(n+1))
    (θ : Angle) :
    Summable (pairTerm H g t R θ) ∧ ‖∑' n, pairTerm H g t R θ n‖ ≤ 16*B*Q*t^2 := by
  let C := 4*B*Q*t^2
  have c : 0 ≤ C := by dsimp [C]; positivity
  have geom := geometric_first_moment.mul_left C
  have bound (n : ℕ) : ‖pairTerm H g t R θ n‖ ≤ C*(((n:ℝ)+1)*(1/2:ℝ)^n) := by
    let k : ℤ := (n:ℤ)+1
    have hk : k ≠ 0 := by dsimp [k]; omega
    have coeff (j : ℤ) (hj : j ≠ 0) : ‖fourierCoeff g j * fourier j θ‖ ≤ B*t := by
      rw [norm_mul,show ‖fourier j θ‖ = 1 from Circle.norm_coe _,mul_one]
      exact fourierCoeff_oscillation g hj v osc
    have h := (norm_add_le ..).trans (add_le_add (coeff k hk) (coeff (-k) (neg_ne_zero.mpr hk)))
    have hpow := pow_le_pow_left₀ (by positivity : 0 ≤ 2*t) (show 2*t ≤ 1/2 by linarith) n
    rw [pairTerm,norm_mul,norm_neg]
    apply (mul_le_mul h (ratio n) (norm_nonneg _) (by positivity)).trans
    rw [pow_succ]
    calc
      _ = (4*B*Q*t^2*((n:ℝ)+1))*(2*t)^n := by ring
      _ ≤ (4*B*Q*t^2*((n:ℝ)+1))*(1/2)^n := mul_le_mul_of_nonneg_left hpow (by positivity)
      _ = _ := by dsimp [C]; ring
  have hn := Summable.of_nonneg_of_le (fun n => norm_nonneg _) bound geom.summable
  refine ⟨hn.of_norm,(norm_tsum_le_tsum_norm hn).trans ((hn.tsum_mono geom.summable bound).trans ?_)⟩
  rw [geom.tsum_eq]
  dsimp [C]; linarith

/-- Fourier inversion at the wall for the same separated field used in the
far-disk estimate. Each radial denominator cancels at its own radius. -/
theorem diskScatter_wall {H : ℕ → ℝ → ℂ} (g : C(Angle,ℂ)) (d : Disk)
    (hs : Summable (fourierCoeff g)) (hH : ∀ n, H n d.radius ≠ 0)
    {x : ℂ} (hx : dist x d.center = d.radius) :
    diskScatter H g d x = -g ((x-d.center).arg : Angle) := by
  let θ : Angle := (x-d.center).arg
  let b (j : ℤ) := fourierCoeff g j * fourier j θ
  have h := has_pointwise_sum_fourier_series_of_summable hs θ
  change HasSum b (g θ) at h
  have hpos : Summable (fun n : ℕ => b (n:ℤ)) := h.summable.comp_injective Nat.cast_injective
  have hneg : Summable (fun n : ℕ => b (-((n:ℤ)+1))) :=
    h.summable.comp_injective (fun _ _ hij => by omega)
  have hp := (summable_nat_add_iff 1).mpr hpos
  have summ := h.tsum_eq
  rw [tsum_of_nat_of_neg_add_one hpos hneg,hpos.tsum_eq_zero_add] at summ
  have bz : b 0 = fourierCoeff g 0 := by unfold b; rw [fourier_zero,mul_one]
  have ident (n : ℕ) : pairTerm H g d.radius d.radius θ n =
      -(b ((n:ℤ)+1)+b (-((n:ℤ)+1))) := by
    dsimp [pairTerm,b]
    rw [div_self (hH _),mul_one]
  change -fourierCoeff g 0 * (H 0 (dist x d.center) / H 0 d.radius) +
    (∑' n, pairTerm H g d.radius (dist x d.center) θ n) = -g θ
  rw [hx,div_self (hH _),mul_one]
  simp_rw [ident]
  push_cast at hp summ
  rw [tsum_neg,hp.tsum_add hneg,←bz,←summ]
  abel

/-- Incoming local data need only their circular mean and first spatial
oscillation near the center. The outgoing scatter is defined by the
Fourier–Hankel series, and its higher-order remainder is proved here. -/
def fourierMonopole {U : Type} [NormedAddCommGroup U]
    (J : ℝ → ℂ) (H : ℕ → ℝ → ℂ) (trace : ℝ → U → C(Angle,ℂ)) (value : U → ℂ)
    (hv : ∀ f, ‖value f‖ ≤ ‖f‖) {A F c τ : ℝ} (hA : 0 ≤ A) (hF : 0 ≤ F)
    (hc : 0 < c) (hτ : 0 < τ)
    (mean : ∀ t > 0, t < τ → ∀ f, fourierCoeff (trace t f) 0 = J t * value f)
    (osc : ∀ t > 0, t < τ → ∀ f θ, ‖trace t f θ - value f‖ ≤ (A*‖f‖)*t)
    (base : ∀ R ≥ 2, ‖H 0 R‖ ≤ F/sqrt R ∧ ‖H 1 R‖ ≤ F/sqrt R)
    (seed : ∀ t > 0, t < τ → 0 ≤ -(H 0 t).im ∧ -(H 0 t).im ≤ -(H 1 t).im ∧ c/t ≤ -(H 1 t).im)
    (rec : ∀ n R, 0 < R → H (n+2) R = ((2*(n+1:ℕ):ℝ)/R:ℝ)*H (n+1) R-H n R) :
    Monopole U (fun t => -J t / H 0 t) (H 0) where
  zeroValue := value
  zero_norm := hv
  scatter d f := diskScatter H (trace d.radius f) d
  remainder := by
    refine ⟨16*A*(F/c),by positivity,min τ (1/4),lt_min hτ (by norm_num),?_⟩
    intro d ht hs f x hR
    have hτ' := hs.trans_le (min_le_left ..)
    have hsmall := (hs.trans_le (min_le_right ..)).le
    let R := dist x d.center
    have hr : 0 < R := by dsimp [R]; linarith only [hR]
    have small := hankel_small_order ht (show d.radius ≤ 1 by linarith only [hsmall]) hc
      (seed d.radius ht hτ') (fun n => rec n d.radius ht)
    have large := hankel_large_order hF base rec hR
    have tail := (diskScatter_tail (trace d.radius f) (value f) ht hsmall
      (mul_nonneg hA (norm_nonneg f)) (div_nonneg (div_nonneg hF hc.le) (sqrt_nonneg R))
      (osc d.radius ht hτ' f) (hankel_normalized_order ht hc hr hF large small)
      ((x-d.center).arg:Angle)).2
    unfold diskScatter
    rw [mean d.radius ht hτ' f]
    have e : -(J d.radius*value f)*(H 0 R/H 0 d.radius) =
        (-J d.radius/H 0 d.radius*value f)*H 0 R := by ring
    change ‖-(J d.radius*value f)*(H 0 R/H 0 d.radius)+_ - _‖ ≤ _
    rw [e,add_sub_cancel_left]
    exact tail.trans_eq (by dsimp [R]; ring)

end
end OneWave.DiskGeometry
