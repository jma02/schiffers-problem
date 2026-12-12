import Mathlib.Analysis.Normed.Operator.Banach
import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.Data.Fintype.Pi
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Finite-ring multiple scattering

The spaces on different rings may differ (in particular the numbers of sites
may differ). Each ring carries its local uniform norm, and the finite product
uses the maximum norm. Real-linear maps suffice also for complex fields.

The geometric/PDE inputs are the block estimates for the isolated disk
responses, the single-scattering approximation, and the identification of
the physical field with the sum of the collected disk responses.
-/

namespace OneWave.Array

open scoped BigOperators NNReal

noncomputable section

variable {ι : Type*} [Fintype ι] {E : ι → Type*}
  [∀ s, NormedAddCommGroup (E s)] [∀ s, NormedSpace ℝ (E s)]

/-- The strictly later rings contribute at most the infinite geometric tail,
uniformly over both the receiving ring and the number of rings. -/
theorem later_weight_sum {m : ℕ} (s : Fin m) {t : ℝ} (ht : 0 ≤ t) (ht1 : t < 1) :
    ∑ r ∈ Finset.univ.filter (s < ·), t ^ (r.val - s.val) ≤ t / (1 - t) := by
  let A := Finset.univ.filter (s < ·)
  let gap (r : Fin m) := r.val - (s.val + 1)
  have inj : Set.InjOn gap A := by
    intro a ha b hb hab
    have h₁ : s.val < a.val := (Finset.mem_filter.mp ha).2
    have h₂ : s.val < b.val := (Finset.mem_filter.mp hb).2
    apply Fin.ext
    dsimp [gap] at hab
    omega
  calc
    _ = ∑ r ∈ A, t ^ (gap r) * t := by
      apply Finset.sum_congr rfl
      intro r hr
      have hsr : s.val < r.val := (Finset.mem_filter.mp hr).2
      rw [← pow_succ, show r.val - s.val = gap r + 1 by dsimp [gap]; omega]
    _ = (∑ j ∈ A.image gap, t ^ j) * t := by rw [Finset.sum_image inj, Finset.sum_mul]
    _ ≤ (∑' j : ℕ, t ^ j) * t :=
      mul_le_mul_of_nonneg_right ((summable_geometric_of_lt_one ht ht1).sum_le_tsum _
        (fun j _ => pow_nonneg ht j)) ht
    _ = t / (1 - t) := by rw [tsum_geometric_of_lt_one ht ht1, div_eq_mul_inv, mul_comm]

/-- Row estimate from the lower-triangular mass bound, the later-ring block
bound and the geometric ratio of the weights. In the manuscript `a = C/m`,
`W = exp λ`, and `t = exp (-λ/m)`. -/
theorem triangular_row_bound {m : ℕ} (b : Fin m → Fin m → ℝ)
    (w : Fin m → ℝ) {a W t : ℝ} (hb : ∀ s r, 0 ≤ b s r)
    (hw : ∀ s, 1 ≤ w s) (hwW : ∀ s, w s ≤ W)
    (ht : 0 ≤ t) (ht1 : t < 1) (ha : 0 ≤ a) (hdiag : a ≤ 1 / 4)
    (hgeom : (t / (1 - t)) * a ≤ 1 / 4)
    (hratio : ∀ s r, s < r → w s / w r ≤ t ^ (r.val - s.val))
    (hlater : ∀ s r, s ≤ r → b s r ≤ a)
    (hearlier : ∀ s, W * (∑ r ∈ Finset.univ.filter (· < s), b s r) ≤ 1 / 4)
    (s : Fin m) : ∑ r, (w s / w r) * b s r ≤ 3 / 4 := by
  have hwpos (r : Fin m) := lt_of_lt_of_le zero_lt_one (hw r)
  have split_bound (r : Fin m) : (w s / w r) * b s r ≤
      (if r < s then W * b s r else 0) + (if r = s then a else 0) +
      (if s < r then t ^ (r.val - s.val) * a else 0) := by
    rcases lt_trichotomy r s with h | h | h
    · simp only [if_pos h, if_neg h.ne, if_neg h.not_gt, add_zero]
      exact mul_le_mul_of_nonneg_right ((div_le_self (hwpos s).le (hw r)).trans (hwW s)) (hb s r)
    · subst r
      simpa [ne_of_gt (hwpos s)] using hlater s s le_rfl
    · simp only [if_neg h.not_gt, if_neg h.ne', if_pos h, zero_add]
      exact mul_le_mul (hratio s r h) (hlater s r h.le) (hb s r) (pow_nonneg ht _)
  have he : (∑ r, if r < s then W * b s r else 0) ≤ 1 / 4 := by
    rw [← Finset.sum_filter, ← Finset.mul_sum]
    exact hearlier s
  have hd : (∑ r : Fin m, if r = s then a else 0) = a := by simp
  have hl : (∑ r, if s < r then t ^ (r.val - s.val) * a else 0) ≤ 1 / 4 := by
    rw [← Finset.sum_filter, ← Finset.sum_mul]
    exact (mul_le_mul_of_nonneg_right (later_weight_sum s ht ht1) ha).trans hgeom
  have h := Finset.sum_le_sum (s := Finset.univ) fun r _ => split_bound r
  simp only [Finset.sum_add_distrib, hd] at h
  linarith only [h, he, hl, hdiag]

/-- The ratio condition follows for weights that grow by a fixed factor on
successive rings. The exponent starts at zero, a common normalization of all
the weights. Taking `ρ = exp (4*C/m)` uses only the scalar inequality
`1 + 4*(C/m) ≤ ρ` from the exponential estimate. -/
theorem geometric_row_bound {m : ℕ} (b : Fin m → Fin m → ℝ) {a ρ : ℝ}
    (hb : ∀ s r, 0 ≤ b s r) (ha : 0 ≤ a) (ha4 : a ≤ 1 / 4) (hρ : 1 < ρ)
    (hrise : 1 + 4 * a ≤ ρ) (hlater : ∀ s r, s ≤ r → b s r ≤ a)
    (hearlier : ∀ s, ρ ^ m * (∑ r ∈ Finset.univ.filter (· < s), b s r) ≤ 1 / 4)
    (s : Fin m) : ∑ r, (ρ ^ s.val / ρ ^ r.val) * b s r ≤ 3 / 4 := by
  have hρpos : 0 < ρ := zero_lt_one.trans hρ
  have hinv := inv_lt_one_of_one_lt₀ hρ
  apply triangular_row_bound b (fun r => ρ ^ r.val) hb (fun _ => one_le_pow₀ hρ.le)
    (fun r => pow_le_pow_right₀ hρ.le r.is_lt.le) (inv_nonneg.mpr hρpos.le) hinv
    ha ha4 _ _ hlater hearlier
  · have heq : ρ⁻¹ / (1 - ρ⁻¹) = 1 / (ρ - 1) := by
      apply (div_eq_div_iff (sub_ne_zero.mpr hinv.ne') (sub_ne_zero.mpr hρ.ne')).2
      rw [mul_sub, inv_mul_cancel₀ hρpos.ne', mul_one, one_mul]
    rw [heq, one_div, ← div_eq_inv_mul]
    apply (div_le_iff₀ (sub_pos.mpr hρ)).2
    linarith only [hrise]
  · intro i j hij
    rw [inv_pow, pow_sub₀ ρ hρpos.ne' (show i.val ≤ j.val from hij.le)]
    simp [div_eq_mul_inv, mul_inv_rev]

/-- The off-site interactions, grouped by source and receiving ring. -/
def interaction (B : ∀ s r, E r →L[ℝ] E s) : (∀ s, E s) →L[ℝ] (∀ s, E s) :=
  .pi fun s => ∑ r, (B s r).comp (.proj r)

@[simp] theorem interaction_apply (B : ∀ s r, E r →L[ℝ] E s) (x : ∀ s, E s) (s : ι) :
    interaction B x s = ∑ r, B s r (x r) := by
  simp [interaction, ContinuousLinearMap.sum_apply]

/-- The block action on a plane wave is small even when its absolute row sum
in the original norm is large. On later rings the isolated response is
within `η²` of `η • h s`, where the target wave at the receiving ring has
norm at most `η`. The manuscript takes `η = 1/m`. -/
theorem plane_interaction_bound {m : ℕ} {V : Fin m → Type*}
    [∀ s, NormedAddCommGroup (V s)] [∀ s, NormedSpace ℝ (V s)]
    (B : ∀ s r, V r →L[ℝ] V s) (P h : ∀ s, V s) {η C : ℝ}
    (hη : 0 ≤ η) (hC : 0 ≤ C) (hmη : (m : ℝ) * η ≤ 1)
    (hp : ∀ r, ‖P r‖ ≤ 1) (hsmall : ∀ s, ‖h s‖ ≤ η)
    (hearlier : ∀ s, ∑ r ∈ Finset.univ.filter (· < s), ‖B s r‖ ≤ η / 4)
    (hdiag : ∀ s, ‖B s s‖ ≤ C * η)
    (hborn : ∀ s r, s < r → ‖B s r (P r) - η • h s‖ ≤ η ^ 2) :
    ‖interaction B P‖ ≤ (C + 3) * η := by
  have hηtwo : 0 ≤ 2 * η ^ 2 := by positivity
  apply (pi_norm_le_iff_of_nonneg (mul_nonneg (by linarith only [hC]) hη)).2
  intro s
  have unit (r : Fin m) : ‖B s r (P r)‖ ≤ ‖B s r‖ := by
    simpa only [mul_one] using ((B s r).le_opNorm (P r)).trans
      (mul_le_mul_of_nonneg_left (hp r) (norm_nonneg _))
  have later (r : Fin m) (hr : s < r) : ‖B s r (P r)‖ ≤ 2 * η ^ 2 := by
    have h := norm_add_le (B s r (P r) - η • h s) (η • h s)
    rw [sub_add_cancel, norm_smul, Real.norm_eq_abs, abs_of_nonneg hη] at h
    linarith only [h, hborn s r hr, mul_le_mul_of_nonneg_left (hsmall s) hη]
  have per (r : Fin m) : ‖B s r (P r)‖ ≤ (if r < s then ‖B s r‖ else 0) +
      (if r = s then C * η else 0) + 2 * η ^ 2 := by
    rcases lt_trichotomy r s with hr | rfl | hr
    · simp only [if_pos hr, if_neg hr.ne, add_zero]
      linarith only [unit r, hηtwo]
    · simp only [lt_irrefl, if_false, if_true, zero_add]
      linarith only [unit r, hdiag r, hηtwo]
    · simpa only [if_neg hr.not_gt, if_neg hr.ne', zero_add] using later r hr
  have hr := Finset.sum_le_sum (s := Finset.univ) fun r _ => per r
  simp only [Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ,
    if_true, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at hr
  have he := hearlier s
  rw [Finset.sum_filter] at he
  have hcount := mul_le_mul_of_nonneg_right hmη hη
  rw [interaction_apply]
  exact (norm_sum_le _ _).trans (by linarith only [hr, he, hcount, hη])

/-- A ringwise Born error at most `η²` gives central error at most `η`
when the `m` equal target contributions have weight `η = 1/m`. -/
theorem central_born_bound {m : ℕ} {Y : Type*} [NormedAddCommGroup Y] [NormedSpace ℝ Y]
    (l : Fin m → Y) (H : Y) {η : ℝ} (hmη : (m : ℝ) * η = 1)
    (he : ∀ r, ‖l r - η • H‖ ≤ η ^ 2) : ‖(∑ r, l r) - H‖ ≤ η := by
  have target : (∑ _ : Fin m, η • H) = H := by
    rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, ← Nat.cast_smul_eq_nsmul ℝ,
      smul_smul, hmη, one_smul]
  calc
    ‖(∑ r, l r) - H‖ = ‖∑ r, (l r - η • H)‖ := by rw [Finset.sum_sub_distrib, target]
    _ ≤ ∑ r, ‖l r - η • H‖ := norm_sum_le _ _
    _ ≤ ∑ _ : Fin m, η ^ 2 := Finset.sum_le_sum fun r _ => he r
    _ = η := by
      rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, pow_two,
        ← mul_assoc, hmη, one_mul]

/-- Multiplication by the positive weights realizes the weighted maximum norm
as an ordinary product norm on the rescaled coordinates. -/
def diagonal (w : ι → ℝ) : (∀ s, E s) →L[ℝ] (∀ s, E s) :=
  .pi fun s => w s • (.proj s)

omit [Fintype ι] in
@[simp] theorem diagonal_apply (w : ι → ℝ) (x : ∀ s, E s) (s : ι) :
    diagonal w x s = w s • x s := rfl

omit [Fintype ι] in
private theorem diagonal_cancel (w : ι → ℝ) (hw : ∀ s, 1 ≤ w s) (x : ∀ s, E s) :
    diagonal (fun s => (w s)⁻¹) (diagonal w x) = x ∧
    diagonal w (diagonal (fun s => (w s)⁻¹) x) = x := by
  constructor <;> funext s <;> simp [smul_smul, ne_of_gt (lt_of_lt_of_le zero_lt_one (hw s))]

private theorem diagonal_norm_le (w : ι → ℝ) {W : ℝ} (hW : 0 ≤ W)
    (hw : ∀ s, 0 ≤ w s) (hwW : ∀ s, w s ≤ W) (x : ∀ s, E s) :
    ‖diagonal w x‖ ≤ W * ‖x‖ := by
  apply (pi_norm_le_iff_of_nonneg (mul_nonneg hW (norm_nonneg _))).2
  intro s
  rw [diagonal_apply, norm_smul, Real.norm_eq_abs, abs_of_nonneg (hw s)]
  exact mul_le_mul (hwW s) (norm_le_pi_norm x s) (norm_nonneg _) hW

/-- A finite weighted row sum bounds the operator norm in the rescaled coordinates. -/
theorem conjugate_norm_le (B : ∀ s r, E r →L[ℝ] E s) (w : ι → ℝ)
    (hw : ∀ s, 0 < w s) {q : ℝ} (hq : 0 ≤ q)
    (hrow : ∀ s, ∑ r, (w s / w r) * ‖B s r‖ ≤ q) :
    ‖(diagonal w).comp ((interaction B).comp (diagonal (fun r => (w r)⁻¹)))‖ ≤ q := by
  apply ContinuousLinearMap.opNorm_le_bound _ hq
  intro x
  apply (pi_norm_le_iff_of_nonneg (mul_nonneg hq (norm_nonneg _))).2
  intro s
  simp only [ContinuousLinearMap.comp_apply, diagonal_apply, interaction_apply,
    Finset.smul_sum, map_smul, smul_smul]
  calc
    _ ≤ ∑ r, ‖(w s * (w r)⁻¹) • B s r (x r)‖ := norm_sum_le _ _
    _ ≤ ∑ r, ((w s / w r) * ‖B s r‖) * ‖x‖ := by
      apply Finset.sum_le_sum
      intro r _
      rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (hw s).le (inv_nonneg.mpr (hw r).le)),
        ← div_eq_mul_inv, mul_assoc]
      exact mul_le_mul_of_nonneg_left
        ((B s r).le_opNorm _ |>.trans (mul_le_mul_of_nonneg_left (norm_le_pi_norm x r) (norm_nonneg _)))
        (div_nonneg (hw s).le (hw r).le)
    _ = (∑ r, (w s / w r) * ‖B s r‖) * ‖x‖ := (Finset.sum_mul ..).symm
    _ ≤ q * ‖x‖ := mul_le_mul_of_nonneg_right (hrow s) (norm_nonneg _)

variable [∀ s, CompleteSpace (E s)]

/-- For every input the ring equation has a unique solution. Any trial field
has unweighted error at most four times the weight spread times its residual. -/
theorem weighted_resolvent (B : ∀ s r, E r →L[ℝ] E s) (w : ι → ℝ)
    {W : ℝ} (hW : 1 ≤ W) (hw : ∀ s, 1 ≤ w s) (hwW : ∀ s, w s ≤ W)
    (hrow : ∀ s, ∑ r, (w s / w r) * ‖B s r‖ ≤ 3 / 4) :
    ∃ R : (∀ s, E s) → (∀ s, E s),
      (∀ f u, f + interaction B u = u ↔ R f = u) ∧
      ∀ f x, ‖R f - x‖ ≤ (4 * W) * ‖f + interaction B x - x‖ := by
  let D : (∀ s, E s) →L[ℝ] (∀ s, E s) := diagonal w
  let J : (∀ s, E s) →L[ℝ] (∀ s, E s) := diagonal (fun r => (w r)⁻¹)
  let S := D.comp ((interaction B).comp J)
  let F (f y : ∀ s, E s) := D f + S y
  have hwpos (s : ι) : 0 < w s := lt_of_lt_of_le zero_lt_one (hw s)
  have hJD (x : ∀ s, E s) : J (D x) = x := (diagonal_cancel w hw x).1
  have hDJ (x : ∀ s, E s) : D (J x) = x := (diagonal_cancel w hw x).2
  have hS : ‖S‖ ≤ (3 / 4 : ℝ) := conjugate_norm_le B w hwpos (by norm_num) hrow
  have hF (f : ∀ s, E s) : ContractingWith (3 / 4 : ℝ≥0) (F f) := by
    refine ⟨by norm_num, LipschitzWith.of_dist_le_mul fun a b => ?_⟩
    simp only [F, dist_eq_norm, add_sub_add_left_eq_sub, ← map_sub]
    change ‖S (a - b)‖ ≤ (3 / 4 : ℝ) * ‖a - b‖
    exact S.le_of_opNorm_le hS _
  let R (f : ∀ s, E s) := J ((hF f).fixedPoint (F f))
  have conjugate (f x : ∀ s, E s) : F f (D x) = D (f + interaction B x) := by
    simp only [F, S, ContinuousLinearMap.comp_apply, hJD, map_add]
  have fixed (f : ∀ s, E s) : f + interaction B (R f) = R f := by
    have e := conjugate f (R f)
    rw [show D (R f) = (hF f).fixedPoint (F f) from hDJ _,
      (hF f).fixedPoint_isFixedPt.eq] at e
    exact (hJD _).symm.trans (congrArg J e.symm)
  refine ⟨R, ?_, ?_⟩
  · intro f u
    constructor
    · intro hu
      have hy : Function.IsFixedPt (F f) (D u) := (conjugate f u).trans (congrArg D hu)
      exact (congrArg J ((hF f).fixedPoint_unique hy).symm).trans (hJD _)
    · rintro rfl
      exact fixed f
  · intro f x
    have h := (hF f).dist_fixedPoint_le (D x)
    rw [dist_comm (D x) ((hF f).fixedPoint (F f)), dist_comm (D x) (F f (D x)),
      conjugate, dist_eq_norm, dist_eq_norm, ← map_sub] at h
    norm_num at h
    have hJ (z : ∀ s, E s) : ‖J z‖ ≤ ‖z‖ := by
      simpa only [one_mul] using diagonal_norm_le (E := E) (fun r => (w r)⁻¹) zero_le_one
        (fun r => inv_nonneg.mpr (hwpos r).le) (fun r => inv_le_one_of_one_le₀ (hw r)) z
    have hD := diagonal_norm_le w (zero_le_one.trans hW) (fun r => (hwpos r).le) hwW
      (f + interaction B x - x)
    change ‖D (f + interaction B x - x)‖ ≤ _ at hD
    rw [map_sub, map_add] at hD
    calc
      ‖R f - x‖ = ‖J ((hF f).fixedPoint (F f) - D x)‖ := by rw [map_sub, hJD]
      _ ≤ _ := hJ _
      _ ≤ (4 * W) * ‖f + interaction B x - x‖ := by linarith only [h, hD]


/-- The same array gives the plane-wave approximation and the bound for an
arbitrary returning input. Here `L` collects the isolated-disk fields on the
central disk, `P` is the local plane-wave input, and `H` the target correction.
The hypotheses on `P` are single-scattering estimates with the manuscript's
constants. The general-input conclusion can be applied to the restrictions
of any outgoing field using their separate spatial decay estimate. -/
theorem collected_field_estimates {Y : Type*} [NormedAddCommGroup Y] [NormedSpace ℝ Y]
    (B : ∀ s r, E r →L[ℝ] E s) (w : ι → ℝ) {W : ℝ}
    (hW : 1 ≤ W) (hw : ∀ s, 1 ≤ w s) (hwW : ∀ s, w s ≤ W)
    (hrow : ∀ s, ∑ r, (w s / w r) * ‖B s r‖ ≤ 3 / 4)
    (L : (∀ s, E s) →L[ℝ] Y) {C : ℝ} (hL : ‖L‖ ≤ C)
    (P : ∀ s, E s) (H : Y) (m : ℕ)
    (hP : ‖interaction B P‖ ≤ (C + 3) / m) (hBorn : ‖L P - H‖ ≤ 1 / m) :
    ∃ R : (∀ s, E s) → (∀ s, E s),
      (∀ f u, f + interaction B u = u ↔ R f = u) ∧
      ‖L (R P) - H‖ ≤ (1 + 4 * C * W * (C + 3)) / m ∧
      ∀ v, ‖L (R v)‖ ≤ (4 * C * W) * ‖v‖ := by
  obtain ⟨R, hsol, herr⟩ := weighted_resolvent B w hW hw hwW hrow
  have hC := (norm_nonneg L).trans hL
  have hfac : 0 ≤ 4 * W := mul_nonneg (by norm_num) (zero_le_one.trans hW)
  refine ⟨R, hsol, ?_, ?_⟩
  · have htrial := herr P P
    rw [add_sub_cancel_left] at htrial
    calc
      ‖L (R P) - H‖ ≤ ‖L (R P) - L P‖ + ‖L P - H‖ := by
        simpa only [dist_eq_norm] using dist_triangle (L (R P)) (L P) H
      _ = ‖L (R P - P)‖ + ‖L P - H‖ := by rw [map_sub]
      _ ≤ C * ((4 * W) * ((C + 3) / m)) + 1 / m := by
        exact add_le_add ((L.le_of_opNorm_le hL _).trans (mul_le_mul_of_nonneg_left
          (htrial.trans (mul_le_mul_of_nonneg_left hP hfac)) hC)) hBorn
      _ = (1 + 4 * C * W * (C + 3)) / m := by ring
  · intro v
    have hv := herr v 0
    simp only [map_zero, add_zero, sub_zero] at hv
    calc
      ‖L (R v)‖ ≤ C * ‖R v‖ := L.le_of_opNorm_le hL _
      _ ≤ C * ((4 * W) * ‖v‖) := mul_le_mul_of_nonneg_left hv hC
      _ = (4 * C * W) * ‖v‖ := by ring

/-- Section 3.3 from the individual ring estimates. For the manuscript's
choice `ρ = exp (4*C/m)`, the factor `ρ^m` is independent of the ring count.
The field-space realization of the blocks and of `L` is supplied by the disk
scattering problem. Both conclusions use the same response operator. -/
theorem finite_ring_estimates {m : ℕ} (hm : 0 < m) {V : Fin m → Type*}
    [∀ s, NormedAddCommGroup (V s)] [∀ s, NormedSpace ℝ (V s)] [∀ s, CompleteSpace (V s)]
    {Y : Type*} [NormedAddCommGroup Y] [NormedSpace ℝ Y]
    (B : ∀ s r, V r →L[ℝ] V s) (L : (∀ s, V s) →L[ℝ] Y)
    (P h : ∀ s, V s) (H : Y) (l : Fin m → Y)
    {C ρ : ℝ} (hC : 0 ≤ C) (hρ : 1 < ρ)
    (hsize : C / m ≤ 1 / 4) (hrise : 1 + 4 * (C / m) ≤ ρ)
    (hlater : ∀ s r, s ≤ r → ‖B s r‖ ≤ C / m)
    (hearlier : ∀ s, (∑ r ∈ Finset.univ.filter (· < s), ‖B s r‖) ≤
      (1 / (m : ℝ)) / (4 * ρ ^ m))
    (hp : ∀ r, ‖P r‖ ≤ 1) (hsmall : ∀ s, ‖h s‖ ≤ 1 / (m : ℝ))
    (hborn : ∀ s r, s < r → ‖B s r (P r) - (1 / (m : ℝ)) • h s‖ ≤ (1 / (m : ℝ)) ^ 2)
    (hL : ‖L‖ ≤ C) (hLP : L P = ∑ r, l r)
    (hcenter : ∀ r, ‖l r - (1 / (m : ℝ)) • H‖ ≤ (1 / (m : ℝ)) ^ 2) :
    ∃ R : (∀ s, V s) → (∀ s, V s),
      (∀ f u, f + interaction B u = u ↔ R f = u) ∧
      ‖L (R P) - H‖ ≤ (1 + 4 * C * ρ ^ m * (C + 3)) / m ∧
      ∀ v, ‖L (R v)‖ ≤ (4 * C * ρ ^ m) * ‖v‖ := by
  let η : ℝ := 1 / (m : ℝ)
  have hm1 : (1 : ℝ) ≤ m := by exact_mod_cast hm
  have hmpos : 0 < (m : ℝ) := zero_lt_one.trans_le hm1
  have hη : 0 ≤ η := div_nonneg zero_le_one hmpos.le
  have hη1 : η ≤ 1 := div_le_self zero_le_one hm1
  have hmη : (m : ℝ) * η = 1 := by simp [η, hmpos.ne']
  have hW : 1 ≤ ρ ^ m := one_le_pow₀ hρ.le
  have hden : 0 < 4 * ρ ^ m := by linarith only [hW]
  have hew (s : Fin m) : ρ ^ m * (∑ r ∈ Finset.univ.filter (· < s), ‖B s r‖) ≤ 1 / 4 := by
    have hs := (le_div_iff₀ hden).mp (hearlier s)
    change _ ≤ η at hs
    linarith only [hs, hη1]
  have heu (s : Fin m) : (∑ r ∈ Finset.univ.filter (· < s), ‖B s r‖) ≤ η / 4 :=
    (hearlier s).trans (div_le_div_of_nonneg_left hη (by norm_num) (by linarith only [hW]))
  have hrow := geometric_row_bound (fun s r => ‖B s r‖) (fun _ _ => norm_nonneg _)
    (div_nonneg hC hmpos.le) hsize hρ hrise hlater hew
  have hplane := plane_interaction_bound B P h hη hC hmη.le hp hsmall heu
    (fun s => by simpa only [η, div_eq_mul_inv, one_mul] using hlater s s le_rfl) hborn
  apply collected_field_estimates B (fun r => ρ ^ r.val) hW (fun _ => one_le_pow₀ hρ.le)
    (fun r => pow_le_pow_right₀ hρ.le r.is_lt.le) hrow L hL P H m
  · simpa only [η, div_eq_mul_inv, one_mul] using hplane
  · rw [hLP]
    exact central_born_bound l H hmη hcenter


end

end OneWave.Array
