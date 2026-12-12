import OneWaveContinuationSeries

/-! # The two continued angular series and their values on physical points -/

noncomputable section
open Set Filter Topology Metric
open scoped BigOperators NNReal ComplexConjugate
namespace OneWave.Angular
open Wiener Derivative

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

def directAmp (R : ℂ → ℂ) (B : ℤ → ℂ → V →L[ℝ] ℂ) (m : ℤ) (s : ℂ) :=
  (R s)^(-m) • B m s

def sharpAmp (R : ℂ → ℂ) (S : ℤ → ℂ → V →L[ℝ] ℂ) (m : ℤ) (s : ℂ) :=
  (R s)^(m-2) • S m s

private theorem direct_term {z : ℂ} (hz : z ≠ 0) (a : ℂ) (m : ℤ) :
    (‖z‖:ℂ)^(-m) * a * z^(m-1) = a * (z/(‖z‖:ℂ))^m / z := by
  rw [zpow_sub₀ hz,zpow_one,zpow_neg,div_zpow]
  ring

private theorem sharp_term {z : ℂ} (hz : z ≠ 0) (a : ℂ) (m : ℤ) :
    (‖z‖:ℂ)^(m-2) * conj a * z^(1-m) = conj (a * (z/(‖z‖:ℂ))^m / z) := by
  have hr : (‖z‖:ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (norm_ne_zero_iff.mpr hz)
  have hc : conj z = (‖z‖:ℂ)^2/z := by
    apply (eq_div_iff hz).mpr
    rw [mul_comm,Complex.mul_conj,← Complex.sq_norm,Complex.ofReal_pow]
  have hj : conj (z/(‖z‖:ℂ)) = (‖z‖:ℂ)/z := by
    rw [map_div₀,Complex.conj_ofReal,hc]
    field_simp
  rw [map_div₀,map_mul,map_zpow₀,hj,div_zpow,hc,zpow_sub₀ hr,zpow_sub₀ hz,zpow_one,zpow_ofNat]
  ring_nf
  rw [inv_inv]
  ring

theorem physical_values {r : Radii} {R : ℂ → ℂ} {B S : ℤ → ℂ → V →L[ℝ] ℂ}
    {F G : ℂ → V →L[ℝ] A r} {s z : ℂ} (hz : r.inner ≤ ‖z‖ ∧ ‖z‖ ≤ r.outer)
    {v : V} {value : ℂ} (hR : R s = (‖z‖ : ℂ)) (hS : ∀ m, S m s v = conj (B m s v))
    (hu : HasSum (fun m => B m s v * (z/(‖z‖:ℂ))^m) value)
    (hf : HasSum (fun m => monomial r (m-1) (directAmp R B m s v)) (F s v))
    (hg : HasSum (fun m => monomial r (1-m) (sharpAmp R S m s v)) (G s v)) :
    eval r z hz (F s v) = value/z ∧ eval r z hz (G s v) = conj (value/z) := by
  have hn := norm_pos_iff.mp (r.positive.trans_le hz.1)
  have hd := hu.div_const z
  constructor
  · exact ((evalL r z hz).hasSum hf).unique (hd.congr_fun fun m => by
      change eval r z hz _ = _
      rw [eval_monomial]
      change (R s)^(-m) * B m s v * z^(m-1) = _
      rw [hR,direct_term hn])
  · exact ((evalL r z hz).hasSum hg).unique ((Complex.conjCLE.toContinuousLinearMap.hasSum hd).congr_fun fun m => by
      change eval r z hz _ = _
      rw [eval_monomial]
      change (R s)^(m-2) * S m s v * z^(1-m) = _
      rw [hR,hS,sharp_term hn]
      rfl)

theorem coeff_of_sum {r : Radii} {e : ℤ → ℤ} (he : Function.Injective e)
    {a : ℤ → ℂ} {f : A r} (hs : HasSum (fun m => monomial r (e m) (a m)) f) (m : ℤ) :
    coeff r f (e m) = a m := by
  have h := (coeffL r (e m)).hasSum hs
  symm
  exact (hasSum_ite_eq m (a m)).unique (h.congr_fun fun n => by
    rw [coeffL_apply,coeff_monomial]
    by_cases hnm : n = m
    · simp [hnm]
    · simp [hnm,he.ne hnm])

theorem single_reference {r : Radii} {e : ℤ → ℤ} (he : e 1 = 0)
    {a : ℤ → ℂ} {f : A r} (hs : HasSum (fun m => monomial r (e m) (a m)) f)
    (h : ∀ m, m ≠ 1 → a m = 0) : f = a 1 • (1:A r) := by
  rw [← monomial_const]
  exact hs.unique ((hasSum_ite_eq (1:ℤ) (monomial r 0 (a 1))).congr_fun fun m => by
    by_cases hm : m = 1
    · simp [hm,he]
    · simp [hm,h m hm])

end OneWave.Angular
