import Mathlib.Analysis.Normed.Unbundled.RingSeminorm
import Mathlib.Analysis.Normed.Module.Completion
import Mathlib.Algebra.MonoidAlgebra.Basic
import OneWaveDerivative
import OneWaveProjection

/-! # The weighted Wiener algebra on a closed annulus

We complete finite Laurent polynomials in the sum of the absolute values
of their coefficients weighted by the larger of the two boundary radii
to that power. -/

noncomputable section
open Finsupp UniformSpace
open scoped BigOperators Topology

namespace OneWave.Wiener

structure Radii where
  inner : ℝ
  outer : ℝ
  positive : 0 < inner
  lt_outer : inner < outer

variable (r : Radii)

def weight (m : ℤ) := max (r.inner ^ m) (r.outer ^ m)

theorem weight_pos (m : ℤ) : 0 < weight r m := lt_max_of_lt_left (zpow_pos r.positive _)

theorem weight_add_le (m n : ℤ) : weight r (m+n) ≤ weight r m * weight r n := by
  have hp := r.positive.trans r.lt_outer
  unfold weight
  rw [zpow_add₀ r.positive.ne',zpow_add₀ hp.ne']
  apply max_le
  · exact mul_le_mul (le_max_left ..) (le_max_left ..) (zpow_pos r.positive _).le (weight_pos r _).le
  · exact mul_le_mul (le_max_right ..) (le_max_right ..) (zpow_pos hp _).le (weight_pos r _).le

@[simp] theorem weight_zero : weight r 0 = 1 := by simp [weight]

/-- Finite Laurent polynomials, with a norm depending on the annulus. -/
def Poly (_ : Radii) := AddMonoidAlgebra ℂ ℤ

instance : CommRing (Poly r) := inferInstanceAs (CommRing (AddMonoidAlgebra ℂ ℤ))
instance : Algebra ℂ (Poly r) := inferInstanceAs (Algebra ℂ (AddMonoidAlgebra ℂ ℤ))

def terms (p : Poly r) : ℤ →₀ ℂ := p
def mono (m : ℤ) (c : ℂ) : Poly r := AddMonoidAlgebra.single m c

private def size (p : Poly r) := (terms r p).sum (fun i z => ‖z‖ * weight r i)

private theorem size_zero : size r 0 = 0 := Finsupp.sum_zero_index

private theorem size_mono (m : ℤ) (c : ℂ) : size r (mono r m c) = ‖c‖ * weight r m :=
  Finsupp.sum_single_index (by simp)

private theorem size_add (p q : Poly r) : size r (p+q) ≤ size r p + size r q := by
  let f := terms r p
  let g := terms r q
  let w := fun (n : ℤ) (c : ℂ) => ‖c‖ * weight r n
  change (f+g).sum w ≤ f.sum w + g.sum w
  have zero (i : ℤ) (_ : i ∈ f.support ∪ g.support) : w i 0 = 0 := by simp [w]
  rw [Finsupp.sum_of_support_subset _ Finsupp.support_add w zero,
    Finsupp.sum_of_support_subset f Finset.subset_union_left w zero,
    Finsupp.sum_of_support_subset g Finset.subset_union_right w zero,← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro n _
  change ‖f n+g n‖*weight r n ≤ ‖f n‖*weight r n + ‖g n‖*weight r n
  rw [← add_mul]
  exact mul_le_mul_of_nonneg_right (norm_add_le _ _) (weight_pos r _).le

private theorem term_le_size (p : Poly r) (n : ℤ) : ‖terms r p n‖*weight r n ≤ size r p := by
  by_cases h : n ∈ (terms r p).support
  · exact Finset.single_le_sum (f := fun m => ‖terms r p m‖*weight r m) (fun _ _ => mul_nonneg (norm_nonneg _) (weight_pos r _).le) h
  · rw [Finsupp.notMem_support_iff.mp h,norm_zero,zero_mul]
    exact Finset.sum_nonneg (fun _ _ => mul_nonneg (norm_nonneg _) (weight_pos r _).le)

private def groupSize : AddGroupNorm (Poly r) where
  toFun := size r
  map_zero' := size_zero r
  add_le' := size_add r
  neg' p := by
    change (-(terms r p)).sum _ = (terms r p).sum _
    simp [Finsupp.sum]
  eq_zero_of_map_eq_zero' p h := by
    apply Finsupp.ext
    intro n
    change terms r p n = 0
    have hn := term_le_size r p n
    rw [h] at hn
    exact norm_le_zero_iff.mp (nonpos_of_mul_nonpos_left hn (weight_pos r n))

instance : NormedAddCommGroup (Poly r) := (groupSize r).toNormedAddCommGroup

theorem poly_norm (p : Poly r) : ‖p‖ = (terms r p).sum (fun n c => ‖c‖*weight r n) := rfl

@[simp] theorem norm_mono (m : ℤ) (c : ℂ) : ‖mono r m c‖ = ‖c‖ * weight r m := size_mono r m c

@[simp] theorem mono_mul (m n : ℤ) (a b : ℂ) : mono r m a * mono r n b = mono r (m+n) (a*b) :=
  AddMonoidAlgebra.single_mul_single m n a b

theorem expand (p : Poly r) : (∑ m ∈ (terms r p).support, mono r m (terms r p m)) = p :=
  Finsupp.sum_single (terms r p)

private theorem mul_bound (p q : Poly r) : ‖p*q‖ ≤ ‖p‖*‖q‖ := by
  have h (m n : ℤ) (a b : ℂ) : ‖mono r m a * mono r n b‖ ≤ (‖a‖*weight r m)*(‖b‖*weight r n) := by
    rw [mono_mul,norm_mono,norm_mul]
    exact (mul_le_mul_of_nonneg_left (weight_add_le r m n) (mul_nonneg (norm_nonneg _) (norm_nonneg _))).trans_eq (by ring)
  conv_lhs => rw [← expand r p,← expand r q]
  rw [Finset.sum_mul]
  apply (norm_sum_le _ _).trans
  rw [poly_norm,poly_norm,Finsupp.sum,Finsupp.sum,Finset.sum_mul]
  apply Finset.sum_le_sum
  intro m _
  rw [Finset.mul_sum,Finset.mul_sum]
  exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun n _ => h _ _ _ _)

instance : NormedCommRing (Poly r) where
  __ := (inferInstance : CommRing (Poly r))
  __ := (inferInstance : NormedAddCommGroup (Poly r))
  norm_mul_le := mul_bound r

private theorem norm_smul_poly (c : ℂ) (p : Poly r) : ‖c • p‖ ≤ ‖c‖ * ‖p‖ := by
  by_cases h : c = 0
  · simp [h]
  rw [poly_norm,poly_norm]
  have he : terms r (c • p) = c • terms r p := rfl
  rw [he]
  simp only [Finsupp.sum, Finsupp.support_smul_eq h, Finsupp.smul_apply, norm_smul, Finset.mul_sum, mul_assoc]
  exact le_rfl

instance : NormedAlgebra ℂ (Poly r) where
  norm_smul_le := norm_smul_poly r

instance : NormOneClass (Poly r) := ⟨by change ‖mono r 0 1‖ = 1; simp⟩

/-- The Banach algebra of Laurent series on the annulus. -/
abbrev A := Completion (Poly r)

instance : NormedAlgebra ℝ (A r) := NormedAlgebra.restrictScalars ℝ ℂ _

instance : NormOneClass (A r) := ⟨by
  rw [← Completion.coe_one, Completion.norm_coe, norm_one]⟩

def monomial (m : ℤ) (c : ℂ) : A r := (mono r m c : Poly r)

@[simp] theorem norm_monomial (m : ℤ) (c : ℂ) : ‖monomial r m c‖ = ‖c‖*weight r m :=
  (Completion.norm_coe _).trans (norm_mono r _ _)

end OneWave.Wiener
