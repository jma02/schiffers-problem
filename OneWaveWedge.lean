import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.GroupWithZero.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-!
# Finite coefficient separation for the one-wave wedge argument

`reciprocal_prefix_separation` isolates the coefficients at distinct nodes for
one fixed total order. `conjugate_phase_from_pairings` recovers a common real
phase parameter from the resulting real bilinear equations.
-/

namespace OneWave.Wedge

noncomputable section
open scoped BigOperators ComplexConjugate

/-- Denominator in row `k` of the reciprocal-product interpolation system. -/
def prefixDenom (c : ℕ → ℝ) (z : ℝ) (k : ℕ) : ℝ :=
  ∏ j ∈ Finset.range k, (z + c j)

private theorem eliminate_node (c : ℕ → ℝ) (z t a : ℝ) (k : ℕ)
    (h : ∀ j, j ≤ k → z + c j ≠ 0) :
    ((z - t) * a / (z + c 0)) / prefixDenom (fun j => c (j+1)) z k =
      a / prefixDenom c z k - (t + c k) * (a / prefixDenom c z (k+1)) := by
  have hd : prefixDenom c z k ≠ 0 := Finset.prod_ne_zero_iff.mpr fun j hj =>
    h j (Finset.mem_range.mp hj).le
  have hhead : prefixDenom c z (k+1) =
      prefixDenom (fun j => c (j+1)) z k * (z + c 0) :=
    Finset.prod_range_succ' _ _
  have hlast : prefixDenom c z (k+1) = prefixDenom c z k * (z + c k) :=
    Finset.prod_range_succ _ _
  rw [div_div, mul_comm (z + c 0), ← hhead, hlast]
  field_simp [hd, h k le_rfl]
  ring

/-- The first `s.card` homogeneous rows force every weight to vanish. The
shifts are indexed from zero. Only denominators used by those rows must be
nonzero, and the shifts themselves may repeat. -/
theorem reciprocal_prefix_separation {ι : Type*} (s : Finset ι) (z a : ι → ℝ)
    (c : ℕ → ℝ) (hz : Set.InjOn z ↑s)
    (hd : ∀ i ∈ s, ∀ j, j+1 < s.card → z i + c j ≠ 0)
    (hrow : ∀ k, k < s.card → ∑ i ∈ s, a i / prefixDenom c (z i) k = 0) :
    ∀ i ∈ s, a i = 0 := by
  classical
  induction s using Finset.induction_on generalizing a c with
  | empty => simp
  | @insert p s hp ih =>
    rw [Finset.card_insert_of_notMem hp] at hd hrow
    let b : ι → ℝ := fun i => (z i - z p) * a i / (z i + c 0)
    have hb := ih b (fun j => c (j+1)) (hz.mono (by simp))
      (fun i hi j hj => hd i (Finset.mem_insert_of_mem hi) (j+1) (by omega))
    have hrows : ∀ k, k < s.card →
        ∑ i ∈ s, b i / prefixDenom (fun j => c (j+1)) (z i) k = 0 := by
      intro k hk
      calc
        _ = ∑ i ∈ insert p s, b i / prefixDenom (fun j => c (j+1)) (z i) k := by
          rw [Finset.sum_insert hp]
          simp [b]
        _ = ∑ i ∈ insert p s, (a i / prefixDenom c (z i) k -
              (z p + c k) * (a i / prefixDenom c (z i) (k+1))) := by
          apply Finset.sum_congr rfl
          intro i hi
          exact eliminate_node c (z i) (z p) (a i) k
            (fun j hj => hd i hi j (by omega))
        _ = 0 := by
          rw [Finset.sum_sub_distrib, ← Finset.mul_sum,
            hrow k (by omega), hrow (k+1) (by omega)]
          ring
    have hrest (i : ι) (hi : i ∈ s) : a i = 0 := by
      have h0 : z i + c 0 ≠ 0 := hd i (Finset.mem_insert_of_mem hi) 0
        (by have := Finset.card_pos.mpr ⟨i, hi⟩; omega)
      have hne : z i ≠ z p := fun e => hp (hz (Finset.mem_insert_of_mem hi)
        (Finset.mem_insert_self p s) e ▸ hi)
      have heq := hb hrows i hi
      simpa [b, div_eq_zero_iff, h0, mul_eq_zero, sub_ne_zero.mpr hne] using heq
    intro i hi
    rcases Finset.mem_insert.mp hi with rfl | hi
    · have hzero := hrow 0 (by omega)
      simpa [prefixDenom, Finset.sum_insert hp, Finset.sum_eq_zero hrest] using hzero
    · exact hrest i hi

private theorem coordinates_zero {r s t u x y : ℝ}
    (hd : r*u - s*t ≠ 0) (h₁ : r*x - s*y = 0) (h₂ : t*x - u*y = 0) :
    x = 0 ∧ y = 0 := by
  constructor
  · apply (mul_eq_zero.mp (_ : (r*u - s*t)*x = 0)).resolve_left hd
    linear_combination u*h₁ - s*h₂
  · apply (mul_eq_zero.mp (_ : (r*u - s*t)*y = 0)).resolve_left hd
    linear_combination t*h₁ - r*h₂

/-- A real skew pairing on two independent complex amplitudes is a single
imaginary multiple of conjugation on the whole family. Diagonal pairs are
included in `hpair`. -/
theorem conjugate_phase_from_pairings {ι : Type*} (U V : ι → ℂ) (p q : ι)
    (hind : (conj (U p) * U q).im ≠ 0)
    (hpair : ∀ i j, (U i * V j + U j * V i).re = 0) :
    ∃ c : ℝ, ∀ k, V k = Complex.I * (c : ℂ) * conj (U k) := by
  have hpairs (i j : ι) := hpair i j
  simp only [Complex.add_re, Complex.mul_re] at hpairs
  have hd : (U p).re*(U q).im - (U p).im*(U q).re ≠ 0 := by
    simpa [Complex.mul_im, sub_eq_add_neg] using hind
  have hn : (U p).re ^ 2 + (U p).im ^ 2 ≠ 0 := by
    intro h
    have hr : (U p).re = 0 := by nlinarith [sq_nonneg (U p).im, sq_nonneg (U p).re]
    have hs : (U p).im = 0 := by nlinarith [sq_nonneg (U p).re, sq_nonneg (U p).im]
    simp [hr, hs] at hd
  let c := ((U p).im*(V p).re + (U p).re*(V p).im) /
    ((U p).re ^ 2 + (U p).im ^ 2)
  have hpdiag : (U p).re*(V p).re - (U p).im*(V p).im = 0 := by
    linarith [hpairs p p]
  have hpr : (V p).re = c * (U p).im := by
    dsimp [c]
    field_simp [hn]
    linear_combination (U p).re * hpdiag
  have hpi : (V p).im = c * (U p).re := by
    dsimp [c]
    field_simp [hn]
    linear_combination -(U p).im * hpdiag
  have hres (i k : ι) (hr : (V i).re = c*(U i).im) (hi : (V i).im = c*(U i).re) :
      (U i).re*((V k).re - c*(U k).im) - (U i).im*((V k).im - c*(U k).re) = 0 := by
    have h := hpairs i k
    rw [hr, hi] at h
    linear_combination h
  have hdiag : (U q).re*((V q).re - c*(U q).im) -
      (U q).im*((V q).im - c*(U q).re) = 0 := by
    linear_combination (1/2 : ℝ) * hpairs q q
  obtain ⟨hqr, hqi⟩ := coordinates_zero hd (hres p q hpr hpi) hdiag
  refine ⟨c, fun k => ?_⟩
  obtain ⟨hr, hi⟩ := coordinates_zero hd (hres p k hpr hpi)
    (hres q k (sub_eq_zero.mp hqr) (sub_eq_zero.mp hqi))
  apply Complex.ext
  · simpa [Complex.mul_re, Complex.mul_im] using sub_eq_zero.mp hr
  · simpa [Complex.mul_re, Complex.mul_im] using sub_eq_zero.mp hi


end
end OneWave.Wedge
