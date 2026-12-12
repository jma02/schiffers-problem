import Mathlib.Analysis.Analytic.IsolatedZeros
import Mathlib.MeasureTheory.Topology
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Normed.Operator.Banach
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# The nonzero Fourier blocks of the local two-wall system

The pair at `k : ℕ` stands for `(C_{1-n}, conj C_{1+n})` at order `n = k+1`.
`bounded_inverse_l1` proves existence, uniqueness and a uniform absolute-sum
estimate from a strict comparison of the two determinant products in modulus
at each order, entrywise convergence, and a nonsingular limiting block.
`fourier_bounded_inverse_l1` specializes this deduction to the manuscript’s
two-radius entries using Hankel nonvanishing, order-ratio comparison and
large-order asymptotics as inputs. The signed-index decomposition and its
absolute-sum identity are checked in `paired_tsum`.
-/

namespace OneWaveModes

open Filter Topology
open scoped ComplexConjugate

structure Block where
  a : ℂ
  b : ℂ
  c : ℂ
  d : ℂ

noncomputable section

namespace Block

def det (M : Block) : ℂ := M.a * M.d - M.b * M.c

def act (M : Block) (v : ℂ × ℂ) : ℂ × ℂ :=
  (M.a * v.1 + M.b * v.2, M.c * v.1 + M.d * v.2)

def inv (M : Block) : Block :=
  ⟨M.d / M.det, -M.b / M.det, -M.c / M.det, M.a / M.det⟩

theorem det_ne_of_norm_products_ne (M : Block)
    (hne : ‖M.a‖ * ‖M.d‖ ≠ ‖M.b‖ * ‖M.c‖) : M.det ≠ 0 := by
  intro h
  apply hne
  simpa only [norm_mul] using congrArg norm (sub_eq_zero.mp h : M.a * M.d = M.b * M.c)

theorem act_inv (M : Block) (h : M.det ≠ 0) (v : ℂ × ℂ) : M.act (M.inv.act v) = v := by
  apply Prod.ext <;> simp only [act, inv] <;> field_simp [h] <;> unfold det <;> ring

theorem inv_act (M : Block) (h : M.det ≠ 0) (v : ℂ × ℂ) : M.inv.act (M.act v) = v := by
  apply Prod.ext <;> simp only [act, inv] <;> field_simp [h] <;> unfold det <;> ring

/-- Sum of the column norms, an upper bound on the induced ℓ¹ norm. -/
def size (M : Block) : ℝ := (‖M.a‖ + ‖M.c‖) + (‖M.b‖ + ‖M.d‖)

end Block

def pairNorm (v : ℂ × ℂ) : ℝ := ‖v.1‖ + ‖v.2‖

theorem pairNorm_nonneg (v : ℂ × ℂ) : 0 ≤ pairNorm v :=
  add_nonneg (norm_nonneg _) (norm_nonneg _)

theorem pairNorm_act_le (M : Block) (v : ℂ × ℂ) :
    pairNorm (M.act v) ≤ M.size * pairNorm v := by
  have h₁ : ‖M.a‖ + ‖M.c‖ ≤ M.size := le_add_of_nonneg_right (add_nonneg (norm_nonneg _) (norm_nonneg _))
  have h₂ : ‖M.b‖ + ‖M.d‖ ≤ M.size := le_add_of_nonneg_left (add_nonneg (norm_nonneg _) (norm_nonneg _))
  calc
    pairNorm (M.act v) ≤ (‖M.a * v.1‖ + ‖M.b * v.2‖) + (‖M.c * v.1‖ + ‖M.d * v.2‖) :=
      add_le_add (norm_add_le _ _) (norm_add_le _ _)
    _ = (‖M.a‖ + ‖M.c‖) * ‖v.1‖ + (‖M.b‖ + ‖M.d‖) * ‖v.2‖ := by simp only [norm_mul]; ring
    _ ≤ M.size * ‖v.1‖ + M.size * ‖v.2‖ :=
      add_le_add (mul_le_mul_of_nonneg_right h₁ (norm_nonneg _)) (mul_le_mul_of_nonneg_right h₂ (norm_nonneg _))
    _ = M.size * pairNorm v := (mul_add ..).symm

/-- Entrywise convergence at increasing Fourier order. -/
structure Converges (M : ℕ → Block) (L : Block) : Prop where
  a : Tendsto (fun k => (M k).a) atTop (𝓝 L.a)
  b : Tendsto (fun k => (M k).b) atTop (𝓝 L.b)
  c : Tendsto (fun k => (M k).c) atTop (𝓝 L.c)
  d : Tendsto (fun k => (M k).d) atTop (𝓝 L.d)

theorem Converges.inv {M : ℕ → Block} {L : Block} (hc : Converges M L) (hL : L.det ≠ 0) :
    Converges (fun k => (M k).inv) L.inv := by
  have hd : Tendsto (fun k => (M k).det) atTop (𝓝 L.det) :=
    (hc.a.mul hc.d).sub (hc.b.mul hc.c)
  exact ⟨hc.d.div hd hL, hc.b.neg.div hd hL, hc.c.neg.div hd hL, hc.a.div hd hL⟩

theorem Converges.uniform_size_bound {M : ℕ → Block} {L : Block} (hc : Converges M L) :
    ∃ K : ℝ, 0 ≤ K ∧ ∀ k, (M k).size ≤ K := by
  have hs : Tendsto (fun k => (M k).size) atTop (𝓝 L.size) :=
    (hc.a.norm.add hc.c.norm).add (hc.b.norm.add hc.d.norm)
  obtain ⟨K, hK⟩ := hs.bddAbove_range
  refine ⟨max 0 K, le_max_left _ _, fun k => ?_⟩
  exact (hK (Set.mem_range_self k)).trans (le_max_right _ _)

/-- A uniformly bounded sequence of blocks acts boundedly on absolute sums. -/
theorem summable_act {M : ℕ → Block} {K : ℝ} (hK : ∀ k, (M k).size ≤ K)
    (v : ℕ → ℂ × ℂ) (hv : Summable (fun k => pairNorm (v k))) :
    Summable (fun k => pairNorm ((M k).act (v k))) ∧
      (∑' k, pairNorm ((M k).act (v k))) ≤ K * ∑' k, pairNorm (v k) := by
  have hmajor (k : ℕ) : pairNorm ((M k).act (v k)) ≤ K * pairNorm (v k) :=
    (pairNorm_act_le _ _).trans (mul_le_mul_of_nonneg_right (hK k) (pairNorm_nonneg _))
  have hs := Summable.of_nonneg_of_le (fun k => pairNorm_nonneg ((M k).act (v k))) hmajor (hv.mul_left K)
  exact ⟨hs, (hs.tsum_le_tsum hmajor (hv.mul_left K)).trans_eq (hv.tsum_mul_left K)⟩

/-- Every ℓ¹ right-hand side has exactly one ℓ¹ solution, with one bound valid
for all data. `x k` is the pair of Fourier coordinates at order `k + 1`. -/
theorem bounded_inverse_l1 (M : ℕ → Block) (L : Block) (hc : Converges M L)
    (hL : L.det ≠ 0) (hmode : ∀ k, ‖(M k).a‖ * ‖(M k).d‖ ≠ ‖(M k).b‖ * ‖(M k).c‖) :
    ∃ K : ℝ, 0 ≤ K ∧ ∀ y : ℕ → ℂ × ℂ, Summable (fun k => pairNorm (y k)) →
      ∃! x : ℕ → ℂ × ℂ, (∀ k, (M k).act (x k) = y k) ∧
        Summable (fun k => pairNorm (x k)) ∧
        (∑' k, pairNorm (x k)) ≤ K * ∑' k, pairNorm (y k) := by
  obtain ⟨K, hpos, hK⟩ := (hc.inv hL).uniform_size_bound
  have hdet (k : ℕ) := (M k).det_ne_of_norm_products_ne (hmode k)
  refine ⟨K, hpos, fun y hy => ?_⟩
  refine ⟨fun k => (M k).inv.act (y k), ⟨fun k => (M k).act_inv (hdet k) _, summable_act hK y hy⟩, ?_⟩
  intro z hz
  funext k
  rw [← hz.1 k, (M k).inv_act (hdet k)]

/-- The radial factor multiplying one row after removing the common `1/(2i)`. -/
def rowScale (h j : ℝ) (k : ℕ) : ℂ := ((j : ℂ) / h) ^ (k+1) / j

/-- The fixed-radius large-order asymptotic gives `normalizedRatio H h j k → 1`. -/
def normalizedRatio (H : ℕ → ℝ → ℂ) (h j : ℝ) (k : ℕ) : ℂ :=
  ((j : ℂ) / h)^k * (H k j / H k h)

/-- The manuscript's matrix at `n = k+1` after removing its common `1/(2i)`. -/
def fourierBlock (H : ℕ → ℝ → ℂ) (h a b : ℝ) (k : ℕ) : Block :=
  ⟨rowScale h a k * (H k a / H k h), -rowScale h a k * conj (H (k+2) a / H (k+2) h),
   rowScale h b k * (H k b / H k h), -rowScale h b k * conj (H (k+2) b / H (k+2) h)⟩

/-- Coincident radii give two identical equations at every order. -/
theorem fourierBlock_coincident (H : ℕ → ℝ → ℂ) (h j : ℝ) (k : ℕ) :
    (fourierBlock H h j j k).det = 0 := by
  simp only [Block.det, fourierBlock]
  ring

def limitBlock (h a b : ℝ) : Block :=
  ⟨1/(h:ℂ), -(h:ℂ)/(a:ℂ)^2, 1/(h:ℂ), -(h:ℂ)/(b:ℂ)^2⟩

theorem limitBlock_det_ne {h a b : ℝ} (hh : 0 < h) (ha : 0 < a) (hab : a < b) :
    (limitBlock h a b).det ≠ 0 := by
  have hb := lt_trans ha hab
  have hs : (a:ℂ)^2 ≠ (b:ℂ)^2 := by
    exact_mod_cast (ne_of_lt (pow_lt_pow_left₀ hab ha.le (by decide) : a^2 < b^2))
  intro heq
  unfold Block.det limitBlock at heq
  field_simp [Complex.ofReal_ne_zero.mpr hh.ne', Complex.ofReal_ne_zero.mpr ha.ne',
    Complex.ofReal_ne_zero.mpr hb.ne'] at heq
  apply hs
  linear_combination -heq

private theorem row_limits (H : ℕ → ℝ → ℂ) {h j : ℝ} (hh : h ≠ 0) (hj : j ≠ 0)
    (hlim : Tendsto (normalizedRatio H h j) atTop (𝓝 1)) :
    Tendsto (fun k => rowScale h j k * (H k j / H k h)) atTop (𝓝 (1/(h:ℂ))) ∧
    Tendsto (fun k => -rowScale h j k * conj (H (k+2) j / H (k+2) h)) atTop
      (𝓝 (-(h:ℂ)/(j:ℂ)^2)) := by
  have smallOrder (k : ℕ) : rowScale h j k * (H k j / H k h) =
      1/(h:ℂ) * normalizedRatio H h j k := by
    unfold rowScale normalizedRatio
    rw [pow_succ]
    field_simp [Complex.ofReal_ne_zero.mpr hh, Complex.ofReal_ne_zero.mpr hj]
  have largeOrder (k : ℕ) : -rowScale h j k * conj (H (k+2) j / H (k+2) h) =
      -(h:ℂ)/(j:ℂ)^2 * conj (normalizedRatio H h j (k+2)) := by
    unfold rowScale normalizedRatio
    simp only [map_mul, map_pow, map_div₀, Complex.conj_ofReal, pow_succ]
    field_simp [Complex.ofReal_ne_zero.mpr hh, Complex.ofReal_ne_zero.mpr hj]
  have hshift := hlim.comp (tendsto_add_atTop_nat 2)
  have hconj := (Complex.continuous_conj.tendsto 1).comp hshift
  constructor
  · simp_rw [smallOrder]
    simpa only [mul_one] using hlim.const_mul (1/(h:ℂ))
  · simp_rw [largeOrder]
    simpa only [Function.comp_apply, map_one, mul_one] using hconj.const_mul (-(h:ℂ)/(j:ℂ)^2)

private theorem norm_products_ne {r s al au bl bu hl hu : ℂ} (hr : r ≠ 0) (hs : s ≠ 0)
    (ha : al ≠ 0) (hb : bl ≠ 0) (hhl : hl ≠ 0) (hhu : hu ≠ 0)
    (cmp : ‖au‖/‖al‖ ≠ ‖bu‖/‖bl‖) :
    ‖r * (al/hl)‖ * ‖-s * conj (bu/hu)‖ ≠ ‖-r * conj (au/hu)‖ * ‖s * (bl/hl)‖ := by
  intro heq
  simp only [norm_mul, norm_div, norm_neg, Complex.norm_conj] at heq
  apply cmp
  apply (div_eq_div_iff (norm_ne_zero_iff.mpr ha) (norm_ne_zero_iff.mpr hb)).2
  field_simp [norm_ne_zero_iff.mpr hr, norm_ne_zero_iff.mpr hs,
    norm_ne_zero_iff.mpr hhl, norm_ne_zero_iff.mpr hhu] at heq
  linear_combination -heq

/-- Specialization to the two-radius coefficients. The three special-function
inputs are nonvanishing on the positive axis, the order-ratio comparison, and
the normalized large-order asymptotic at `a` and `b`. -/
theorem fourier_bounded_inverse_l1 (H : ℕ → ℝ → ℂ) {h a b : ℝ}
    (hh : 0 < h) (ha : 0 < a) (hab : a < b)
    (hnz : ∀ k j, 0 < j → H k j ≠ 0)
    (cmp : ∀ k, ‖H (k+2) a‖ / ‖H k a‖ ≠ ‖H (k+2) b‖ / ‖H k b‖)
    (la : Tendsto (normalizedRatio H h a) atTop (𝓝 1))
    (lb : Tendsto (normalizedRatio H h b) atTop (𝓝 1)) :
    ∃ K : ℝ, 0 ≤ K ∧ ∀ y : ℕ → ℂ × ℂ, Summable (fun k => pairNorm (y k)) →
      ∃! x : ℕ → ℂ × ℂ, (∀ k, (fourierBlock H h a b k).act (x k) = y k) ∧
        Summable (fun k => pairNorm (x k)) ∧
        (∑' k, pairNorm (x k)) ≤ K * ∑' k, pairNorm (y k) := by
  have hb := lt_trans ha hab
  have rowNonzero (j : ℝ) (hj : 0 < j) (k : ℕ) : rowScale h j k ≠ 0 :=
    div_ne_zero (pow_ne_zero _ (div_ne_zero (Complex.ofReal_ne_zero.mpr hj.ne')
      (Complex.ofReal_ne_zero.mpr hh.ne'))) (Complex.ofReal_ne_zero.mpr hj.ne')
  obtain ⟨a₁, a₂⟩ := row_limits H hh.ne' ha.ne' la
  obtain ⟨b₁, b₂⟩ := row_limits H hh.ne' hb.ne' lb
  apply bounded_inverse_l1 _ (limitBlock h a b) ⟨a₁, a₂, b₁, b₂⟩ (limitBlock_det_ne hh ha hab)
  intro k
  exact norm_products_ne (rowNonzero a ha k) (rowNonzero b hb k) (hnz k a ha) (hnz k b hb)
    (hnz k h hh) (hnz (k+2) h hh) (cmp k)

/-- The two signed orders in each nonzero block, together with the exceptional index. -/
def modeIndex : Unit ⊕ (ℕ ⊕ ℕ) ≃ ℤ where
  toFun
    | .inl () => .ofNat 1
    | .inr (.inl 0) => .ofNat 0
    | .inr (.inl (k+1)) => .negSucc k
    | .inr (.inr k) => .ofNat (k+2)
  invFun
    | .ofNat 0 => .inr (.inl 0)
    | .ofNat 1 => .inl ()
    | .ofNat (k+2) => .inr (.inr k)
    | .negSucc k => .inr (.inl (k+1))
  left_inv := by
    rintro (⟨⟩ | (k | k))
    · rfl
    · cases k <;> rfl
    · rfl
  right_inv := by
    rintro (k | k)
    · rcases k with _ | _ | k <;> rfl
    · rfl

theorem modeIndex_left (k : ℕ) : modeIndex (.inr (Sum.inl k)) = 1 - (↑(k+1):ℤ) := by
  cases k with
  | zero => rfl
  | succ k => change Int.negSucc k = _; omega

theorem modeIndex_right (k : ℕ) : modeIndex (.inr (Sum.inr k)) = 1 + (↑(k+1):ℤ) := by
  change (↑(k+2):ℤ) = _
  omega

theorem modeIndex_exceptional : modeIndex (.inl ()) = 1 := rfl

/-- Pair the signed coefficients at one angular order, conjugating the upper one. -/
def pairedCoefficients (C : ℤ → ℂ) (k : ℕ) : ℂ × ℂ :=
  (C (modeIndex (.inr (.inl k))), conj (C (modeIndex (.inr (.inr k)))))

theorem paired_summable_iff (C : ℤ → ℂ) :
    Summable (fun m => ‖C m‖) ↔ Summable (fun k => pairNorm (pairedCoefficients C k)) := by
  let F := fun i => ‖C (modeIndex i)‖
  let G := F ∘ Sum.inr
  rw [← modeIndex.summable_iff]
  change Summable F ↔ _
  simp only [pairNorm, pairedCoefficients, Complex.norm_conj]
  change Summable F ↔ Summable (fun k => G (.inl k) + G (.inr k))
  constructor
  · intro hF
    have hG : Summable G := hF.comp_injective Sum.inr_injective
    exact (hG.comp_injective Sum.inl_injective).add (hG.comp_injective Sum.inr_injective)
  · intro h
    have hl : Summable (G ∘ Sum.inl) := Summable.of_nonneg_of_le (fun _ => norm_nonneg _)
      (fun _ => le_add_of_nonneg_right (norm_nonneg _)) h
    have hr : Summable (G ∘ Sum.inr) := Summable.of_nonneg_of_le (fun _ => norm_nonneg _)
      (fun _ => le_add_of_nonneg_left (norm_nonneg _)) h
    exact Summable.sum F (summable_of_finite_support (Set.toFinite _)) (Summable.sum G hl hr)

theorem paired_tsum (C : ℤ → ℂ) (h : Summable (fun m => ‖C m‖)) :
    ∑' m, ‖C m‖ = ‖C 1‖ + ∑' k, pairNorm (pairedCoefficients C k) := by
  let F := fun i => ‖C (modeIndex i)‖
  let G := F ∘ Sum.inr
  have hF : Summable F := modeIndex.summable_iff.mpr h
  have hG : Summable G := hF.comp_injective Sum.inr_injective
  have hl : Summable (G ∘ Sum.inl) := hG.comp_injective Sum.inl_injective
  have hr : Summable (G ∘ Sum.inr) := hG.comp_injective Sum.inr_injective
  rw [← modeIndex.tsum_eq (fun m => ‖C m‖)]
  change (∑' i, F i) = _
  rw [Summable.tsum_sum (hF.comp_injective Sum.inl_injective) hG]
  change (∑' i, F (.inl i)) + (∑' i, G i) = _
  rw [hl.tsum_sum hr, tsum_fintype]
  simp only [Finset.univ_unique, Finset.sum_singleton, pairNorm, pairedCoefficients, Complex.norm_conj]
  exact congrArg (‖C 1‖ + ·) (hl.tsum_add hr).symm

/-- Reconstruct the signed sequence from the exceptional coefficient and the pairs. -/
def assembleCoefficients (c₁ : ℂ) (x : ℕ → ℂ × ℂ) (m : ℤ) : ℂ :=
  match modeIndex.symm m with
  | .inl () => c₁
  | .inr (.inl k) => (x k).1
  | .inr (.inr k) => conj (x k).2

theorem paired_assemble (c₁ : ℂ) (x : ℕ → ℂ × ℂ) :
    pairedCoefficients (assembleCoefficients c₁ x) = x := by
  funext k
  simp [pairedCoefficients, assembleCoefficients]

theorem assemble_paired (C : ℤ → ℂ) : assembleCoefficients (C 1) (pairedCoefficients C) = C := by
  funext m
  obtain ⟨i, rfl⟩ := modeIndex.surjective m
  rcases i with u | k | k
  · cases u
    rfl
  · simp [assembleCoefficients, pairedCoefficients]
  · simp [assembleCoefficients, pairedCoefficients]

end


/-! ## A generic choice of the smaller radius

On the open interval of allowed inner radii, real analyticity and different
one-sided limits imply that the bad set for each paired order is discrete.
No analyticity at the endpoint zero and no cutoff uniform in the order are used.
-/

section Generic

open Set MeasureTheory

theorem countable_bad_radii {R : ℝ} (hR : 0 < R)
    (inner outer : ℕ → ℝ → ℝ) (b : ℕ → ℝ)
    (hi : ∀ n, AnalyticOnNhd ℝ (inner n) (Ioo 0 R))
    (ho : ∀ n, AnalyticOnNhd ℝ (outer n) (Ioo 0 R))
    (hu : ∀ n, Tendsto (inner n) (𝓝[>] (0 : ℝ)) atTop)
    (hf : ∀ n, Tendsto (outer n) (𝓝[>] (0 : ℝ)) (𝓝 (b n))) :
    {a ∈ Ioo 0 R | ∃ n, inner n a = outer n a}.Countable := by
  have single (n : ℕ) : {a ∈ Ioo 0 R | inner n a = outer n a}.Countable := by
    have hne : ¬ EqOn (inner n) (outer n) (Ioo 0 R) := by
      intro he
      have hint : ∀ᶠ a in 𝓝[>] (0 : ℝ), a ∈ Ioo 0 R := Ioo_mem_nhdsGT hR
      obtain ⟨a, ha, hia, hoa⟩ := (hint.and (((hu n).eventually (eventually_ge_atTop
        (b n + 1))).and ((hf n).eventually_lt_const (lt_add_one (b n))))).exists
      rw [he ha] at hia
      exact hoa.not_ge hia
    have hgood := ((hi n).eqOn_or_eventually_ne_of_preconnected (ho n)
      isPreconnected_Ioo).resolve_left hne
    haveI : DiscreteTopology (({a | inner n a ≠ outer n a}ᶜ ∩ Ioo 0 R) : Set ℝ) :=
      discreteTopology_of_codiscreteWithin hgood
    have hc : (({a | inner n a ≠ outer n a}ᶜ ∩ Ioo 0 R) : Set ℝ).Countable :=
      TopologicalSpace.separableSpace_iff_countable.mp inferInstance
    apply hc.mono
    intro a ha
    exact ⟨fun hn => hn ha.2, ha.1⟩
  apply (countable_iUnion single).mono
  intro a ha
  obtain ⟨n, hn⟩ := ha.2
  exact mem_iUnion.mpr ⟨n, ha.1, hn⟩

/-- Choose a single radius smaller than any prescribed tolerance. -/
theorem all_orders_separated {R ε : ℝ} (hR : 0 < R) (hε : 0 < ε)
    (inner outer : ℕ → ℝ → ℝ) (b : ℕ → ℝ)
    (hi : ∀ n, AnalyticOnNhd ℝ (inner n) (Ioo 0 R))
    (ho : ∀ n, AnalyticOnNhd ℝ (outer n) (Ioo 0 R))
    (hu : ∀ n, Tendsto (inner n) (𝓝[>] (0 : ℝ)) atTop)
    (hf : ∀ n, Tendsto (outer n) (𝓝[>] (0 : ℝ)) (𝓝 (b n))) :
    ∃ a ∈ Ioo 0 R, a < ε ∧ ∀ n, inner n a ≠ outer n a := by
  have hc := countable_bad_radii hR inner outer b hi ho hu hf
  by_contra! h
  have hsub : Ioo 0 (min R ε) ⊆ {a ∈ Ioo 0 R | ∃ n, inner n a = outer n a} := by
    intro a ha
    obtain ⟨hr, he⟩ := lt_min_iff.mp ha.2
    exact ⟨⟨ha.1, hr⟩, h a ⟨ha.1, hr⟩ he⟩
  have hz := (hc.mono hsub).measure_zero volume
  rw [Real.volume_Ioo, sub_zero, ENNReal.ofReal_eq_zero] at hz
  exact (lt_min hR hε).not_ge hz

/-- The shorter planar proof can choose an arbitrarily small inner radius,
then a uniform inverse for every angular order with that fixed radius.
The nth ratio compares orders n+2 and n. -/
theorem choose_radius_and_inverse {R ε : ℝ} (hR : 0 < R) (hε : 0 < ε)
    (H : ℕ → ℝ → ℂ) (b h : ℝ → ℝ) (limit : ℕ → ℝ)
    (hr : ∀ a ∈ Ioo 0 R, 0 < h a ∧ a < b a)
    (hnz : ∀ k j, 0 < j → H k j ≠ 0)
    (hi : ∀ n, AnalyticOnNhd ℝ (fun a => ‖H (n+2) a‖ / ‖H n a‖) (Ioo 0 R))
    (ho : ∀ n, AnalyticOnNhd ℝ (fun a => ‖H (n+2) (b a)‖ / ‖H n (b a)‖) (Ioo 0 R))
    (hu : ∀ n, Tendsto (fun a => ‖H (n+2) a‖ / ‖H n a‖) (𝓝[>] (0 : ℝ)) atTop)
    (hf : ∀ n, Tendsto (fun a => ‖H (n+2) (b a)‖ / ‖H n (b a)‖)
      (𝓝[>] (0 : ℝ)) (𝓝 (limit n)))
    (hl : ∀ r s, 0 < r → 0 < s → Tendsto (normalizedRatio H r s) atTop (𝓝 1)) :
    ∃ a ∈ Ioo 0 R, a < ε ∧ ∃ K : ℝ, 0 ≤ K ∧
      ∀ y : ℕ → ℂ × ℂ, Summable (fun k => pairNorm (y k)) →
      ∃! x : ℕ → ℂ × ℂ, (∀ k, (fourierBlock H (h a) a (b a) k).act (x k) = y k) ∧
        Summable (fun k => pairNorm (x k)) ∧
        (∑' k, pairNorm (x k)) ≤ K * ∑' k, pairNorm (y k) := by
  obtain ⟨a, ha, hsmall, hcmp⟩ := all_orders_separated hR hε
    (fun n a => ‖H (n+2) a‖ / ‖H n a‖)
    (fun n a => ‖H (n+2) (b a)‖ / ‖H n (b a)‖) limit hi ho hu hf
  obtain ⟨hh, hab⟩ := hr a ha
  exact ⟨a, ha, hsmall, fourier_bounded_inverse_l1 H hh ha.1 hab hnz hcmp
    (hl _ _ hh ha.1) (hl _ _ hh (ha.1.trans hab))⟩

end Generic

end OneWaveModes
