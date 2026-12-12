import Mathlib.Analysis.Complex.Exponential
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Rounding ring occupancies

The two possible occupancy decisions have an exact weighted mean squared
error. Iterating the smaller-error choice gives the finite Hilbert-space
rounding estimate used for the leading fields in the ring construction.
-/

namespace OneWave.Ring

open scoped BigOperators ComplexConjugate

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The weighted mean of the two squared errors at one vertex. -/
theorem rounding_identity (e v : E) (p : ℝ) :
    (1 - p) * ‖e - p • v‖ ^ 2 + p * ‖e + (1 - p) • v‖ ^ 2 =
      ‖e‖ ^ 2 + p * (1 - p) * ‖v‖ ^ 2 := by
  simp only [norm_sub_sq_real, norm_add_sq_real, real_inner_smul_right,
    norm_smul, Real.norm_eq_abs, mul_pow, sq_abs]
  ring

private theorem rounding_step (e v : E) (p : ℝ) (hp₀ : 0 ≤ p) (hp₁ : p ≤ 1) :
    (p ≠ 1 ∧ ‖e - p • v‖ ^ 2 ≤ ‖e‖ ^ 2 + p * (1 - p) * ‖v‖ ^ 2) ∨
    (p ≠ 0 ∧ ‖e + (1 - p) • v‖ ^ 2 ≤ ‖e‖ ^ 2 + p * (1 - p) * ‖v‖ ^ 2) := by
  by_cases h₀ : p = 0
  · subst p
    simp
  by_cases h₁ : p = 1
  · subst p
    simp
  by_cases h : ‖e - p • v‖ ^ 2 ≤ ‖e + (1 - p) • v‖ ^ 2
  · left
    refine ⟨h₁, ?_⟩
    linarith only [rounding_identity e v p, mul_le_mul_of_nonneg_left h hp₀]
  · right
    refine ⟨h₀, ?_⟩
    linarith only [rounding_identity e v p,
      mul_le_mul_of_nonneg_left (le_of_not_ge h) (sub_nonneg.mpr hp₁)]

/-- A subset realizes the variance bound and fixes the choices at weights zero and one. -/
theorem exists_rounded_subset {ι : Type*} (sites : Finset ι) (v : ι → E) (p : ι → ℝ)
    (hp : ∀ i ∈ sites, 0 ≤ p i ∧ p i ≤ 1) :
    ∃ chosen ⊆ sites,
      (∀ i ∈ sites, (p i = 1 → i ∈ chosen) ∧ (p i = 0 → i ∉ chosen)) ∧
      ‖(∑ i ∈ chosen, v i) - ∑ i ∈ sites, p i • v i‖ ^ 2 ≤
        ∑ i ∈ sites, p i * (1 - p i) * ‖v i‖ ^ 2 := by
  classical
  induction sites using Finset.induction_on with
  | empty => exact ⟨∅, by simp, by simp, by simp⟩
  | @insert a sites ha ih =>
    have hsub := Finset.subset_insert a sites
    obtain ⟨chosen, hc, hfixed, hbound⟩ := ih (fun i hi => hp i (hsub hi))
    have hnew : a ∉ chosen := fun h => ha (hc h)
    obtain ⟨h₀, h₁⟩ := hp a (Finset.mem_insert_self a sites)
    let e := (∑ i ∈ chosen, v i) - ∑ i ∈ sites, p i • v i
    rcases rounding_step e (v a) (p a) h₀ h₁ with ⟨hne, h⟩ | ⟨hne, h⟩
    · refine ⟨chosen, hc.trans hsub, ?_, ?_⟩
      · intro i hi
        rcases Finset.mem_insert.mp hi with rfl | hi
        · exact ⟨fun heq => (hne heq).elim, fun _ => hnew⟩
        · exact hfixed i hi
      · rw [Finset.sum_insert ha, Finset.sum_insert ha]
        have he : (∑ i ∈ chosen, v i) - (p a • v a + ∑ i ∈ sites, p i • v i) =
            e - p a • v a := by dsimp [e]; abel
        rw [he, add_comm (p a * _ * _)]
        exact h.trans (add_le_add_right hbound _)
    · refine ⟨insert a chosen, Finset.insert_subset_insert a hc, ?_, ?_⟩
      · intro i hi
        rcases Finset.mem_insert.mp hi with rfl | hi
        · exact ⟨fun _ => Finset.mem_insert_self _ _, fun heq => (hne heq).elim⟩
        · have hia : i ≠ a := fun heq => ha (heq ▸ hi)
          simpa [hia] using hfixed i hi
      · rw [Finset.sum_insert hnew, Finset.sum_insert ha, Finset.sum_insert ha]
        have he : (v a + ∑ i ∈ chosen, v i) - (p a • v a + ∑ i ∈ sites, p i • v i) =
            e + (1 - p a) • v a := by dsimp [e]; rw [sub_smul, one_smul]; abel
        rw [he, add_comm (p a * _ * _)]
        exact h.trans (add_le_add_right hbound _)

/-- With at most `rings * n` vertices of norm at most `C / n`,
the squared error is at most `rings * C² / (4 n)`. -/
theorem ring_rounding_bound {ι : Type*} (sites : Finset ι) (v : ι → E) (p : ι → ℝ)
    (hp : ∀ i ∈ sites, 0 ≤ p i ∧ p i ≤ 1)
    (rings n : ℕ) (hn : 0 < n) (hcard : sites.card ≤ rings * n)
    (C : ℝ) (hv : ∀ i ∈ sites, ‖v i‖ ≤ C / n) :
    ∃ chosen ⊆ sites, ‖(∑ i ∈ chosen, v i) - ∑ i ∈ sites, p i • v i‖ ^ 2 ≤
        (rings : ℝ) * C ^ 2 / (4 * n) := by
  obtain ⟨chosen, hsub, _, h⟩ := exists_rounded_subset sites v p hp
  refine ⟨chosen, hsub, h.trans ?_⟩
  have hterm (i : ι) (hi : i ∈ sites) :
      p i * (1 - p i) * ‖v i‖ ^ 2 ≤ (1 / 4 : ℝ) * (C / n) ^ 2 := by
    have hvar : p i * (1 - p i) ≤ 1 / 4 := by nlinarith [sq_nonneg (p i - 1 / 2)]
    exact mul_le_mul hvar (pow_le_pow_left₀ (norm_nonneg _) (hv i hi) 2)
      (sq_nonneg _) (by norm_num)
  have hcount : (sites.card : ℝ) ≤ (rings : ℝ) * n := by exact_mod_cast hcard
  calc
    _ ≤ ∑ _i ∈ sites, (1 / 4 : ℝ) * (C / n) ^ 2 := Finset.sum_le_sum hterm
    _ = (sites.card : ℝ) * ((1 / 4 : ℝ) * (C / n) ^ 2) := by simp
    _ ≤ (rings : ℝ) * n * ((1 / 4 : ℝ) * (C / n) ^ 2) :=
      mul_le_mul_of_nonneg_right hcount (by positivity)
    _ = _ := by field_simp [Nat.cast_ne_zero.mpr hn.ne']

/-- At a single vertex of weight one half either choice attains the bound. -/
theorem half_singleton_sharp (v : E) (take : Bool) :
    ‖(if take then v else 0) - (1 / 2 : ℝ) • v‖ ^ 2 = (1 / 4 : ℝ) * ‖v‖ ^ 2 := by
  have hv : v - (1 / 2 : ℝ) • v = (1 / 2 : ℝ) • v := by
    calc
      v - (1 / 2 : ℝ) • v = (1 - 1 / 2 : ℝ) • v := by rw [sub_smul, one_smul]
      _ = _ := by norm_num
  have hn : ‖(1 / 2 : ℝ) • v‖ ^ 2 = (1 / 4 : ℝ) * ‖v‖ ^ 2 := by
    rw [norm_smul, Real.norm_eq_abs, mul_pow, sq_abs]
    ring
  cases take with
  | false => simpa only [Bool.false_eq_true, if_false, zero_sub, norm_neg] using hn
  | true => simpa only [if_true, hv] using hn

/-- For phase angle θ = 2 k B, these two ring coefficients reproduce the
desired density and annihilate the conjugate term for an opposite incidence. -/
theorem two_ring_coefficients (g L : ℂ) (θ : ℝ) (hL : L ≠ 0)
    (hz : Complex.exp (-(θ : ℂ) * Complex.I) ≠ 1) :
    let z := Complex.exp (-(θ : ℂ) * Complex.I)
    let GB := g / (L * (1 - z))
    let G0 := -z * GB
    L * (G0 + GB) = g ∧ conj G0 + Complex.exp ((θ : ℂ) * Complex.I) * conj GB = 0 := by
  dsimp only
  constructor
  · let z := Complex.exp (-(θ : ℂ) * Complex.I)
    change L * (-z * (g / (L * (1 - z))) + g / (L * (1 - z))) = g
    calc
      _ = (g / (L * (1 - z))) * (L * (1 - z)) := by ring
      _ = g := div_mul_cancel₀ _ (mul_ne_zero hL (sub_ne_zero.mpr (Ne.symm hz)))
  · have hphase : conj (Complex.exp (-(θ : ℂ) * Complex.I)) =
        Complex.exp ((θ : ℂ) * Complex.I) := by
      rw [← Complex.exp_conj]
      simp
    rw [map_mul, map_neg, hphase]
    ring

end OneWave.Ring
