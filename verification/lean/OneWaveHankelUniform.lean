import OneWaveHankelScaled

/-! # Uniform order bounds on compact complex sets and on the real axis

Across all orders the error multipliers are bounded by a telescoping
exponential. On the positive real axis the initial orders stay bounded
after normalization even as the radius decreases to zero.
-/

noncomputable section
open Real Set MeasureTheory Filter Metric
open Complex hiding exp log
open scoped Topology

namespace OneWave.Hankel

theorem perturbation_bound (n : ℕ) {z : ℂ} {A : ℝ} (ha : ‖z‖^2/4 ≤ A) :
    ‖z^2/(4*((n:ℂ)+1)*(n+2))‖ ≤ A/(((n:ℝ)+1)*(n+2)) := by
  have hn₁ : ‖(n:ℂ)+1‖ = (n:ℝ)+1 := by
    rw [←ofReal_natCast,←ofReal_one,←ofReal_add,norm_real,Real.norm_of_nonneg (by positivity)]
  have hn₂ : ‖(n:ℂ)+2‖ = (n:ℝ)+2 := by
    rw [←ofReal_natCast,←ofReal_ofNat,←ofReal_add,norm_real,Real.norm_of_nonneg (by positivity)]
  rw [norm_div,norm_pow,norm_mul,norm_mul,Complex.norm_ofNat,hn₁,hn₂,mul_assoc,←div_div]
  gcongr

/-- The estimates for D₁ and D₂ propagate to every positive order. -/
theorem propagate {z : ℂ} {A K : ℝ} (hz : z ≠ 0) (ha : ‖z‖^2/4 ≤ A)
    (h₁ : ‖D 1 z‖ ≤ K) (h₂ : ‖D 2 z‖ ≤ K) (n : ℕ) :
    ‖D (n+1) z‖ ≤ K * exp A := by
  have ha' := le_trans (by positivity : 0 ≤ ‖z‖^2/4) ha
  have hk := (norm_nonneg _).trans h₁
  let b (n : ℕ) := A - A/((n:ℝ)+1)
  suffices ∀ m : ℕ, ‖D (m+1) z‖ ≤ K * exp (b m) ∧ ‖D (m+2) z‖ ≤ K * exp (b m) by
    apply (this n).1.trans
    exact mul_le_mul_of_nonneg_left (exp_le_exp.mpr (sub_le_self _ (by positivity))) hk
  intro m
  induction m with
  | zero => simpa [b] using And.intro h₁ h₂
  | succ m ih =>
    let δ := A/(((m:ℝ)+1)*(m+2))
    have hd : 0 ≤ δ := by unfold δ; positivity
    have h : b (m+1) = b m + δ := by
      simp only [b,δ,Nat.cast_succ,add_assoc,one_add_one_eq_two]
      field_simp
      ring
    rw [h,Real.exp_add,← mul_assoc]
    constructor
    · exact ih.2.trans (le_mul_of_one_le_right (by positivity) (one_le_exp hd))
    · rw [D_recurrence m hz]
      apply (norm_sub_le ..).trans
      rw [norm_mul]
      refine (add_le_add ih.2 (mul_le_mul (perturbation_bound m ha) ih.1
        (norm_nonneg _) hd)).trans ?_
      apply le_trans _ (mul_le_mul_of_nonneg_left (add_one_le_exp δ) (by positivity))
      exact le_of_eq (by dsimp [δ]; ring)

theorem compact_upper {S : Set ℂ} (hs : IsCompact S) (hS : S ⊆ {z | 0 < z.re}) :
    ∃ K ≥ 0, ∀ n z, z ∈ S → ‖D n z‖ ≤ K := by
  obtain ⟨K,hK⟩ := hs.exists_bound_of_continuousOn (continuousOn_id : ContinuousOn id S)
  obtain ⟨B,hB⟩ := hs.exists_bound_of_continuousOn ((D_continuous 0).mono hS)
  obtain ⟨C,hC⟩ := hs.exists_bound_of_continuousOn ((D_continuous 1).mono hS)
  obtain ⟨E,hE⟩ := hs.exists_bound_of_continuousOn ((D_continuous 2).mono hS)
  refine ⟨max 0 (max B (max C E * exp (K^2/4))),le_max_left ..,?_⟩
  intro n z hz
  apply le_trans _ (le_max_right ..)
  cases n with
  | zero => exact (hB z hz).trans (le_max_left ..)
  | succ n =>
    have hp : 0 < z.re := hS hz
    apply le_trans _ (le_max_right ..)
    exact propagate (fun h => by simp [h] at hp)
      (div_le_div_of_nonneg_right (pow_le_pow_left₀ (norm_nonneg z) (hK z hz) 2) (by norm_num))
      ((hC z hz).trans (le_max_left ..)) ((hE z hz).trans (le_max_right ..)) n

theorem bound_from_limit {f : ℝ → ℂ} {c : ℂ} (hc : ContinuousOn f (Ioi 0))
    (h : Tendsto f (𝓝[>] 0) (𝓝 c)) (R : ℝ) :
    ∃ K : ℝ, ∀ t : ℝ, 0 < t → t ≤ R → ‖f t‖ ≤ K := by
  obtain ⟨ε,hε,hf⟩ := Metric.mem_nhdsWithin_iff.mp
    (h.norm.eventually_lt_const (lt_add_one ‖c‖))
  obtain ⟨K,hK⟩ := (isCompact_Icc (a:=ε) (b:=R)).exists_bound_of_continuousOn
    (hc.mono (fun _ h => hε.trans_le h.1))
  refine ⟨max (‖c‖+1) K,fun t ht hR => ?_⟩
  rcases lt_or_ge t ε with h'|h'
  · have hu : ‖f t‖ < ‖c‖+1 := hf ⟨by rwa [mem_ball,dist_zero_right,Real.norm_of_nonneg ht.le],ht⟩
    exact hu.le.trans (le_max_left ..)
  exact (hK t ⟨h',hR⟩).trans (le_max_right ..)

theorem real_upper (R : ℝ) :
    ∃ K ≥ 1, ∀ n (t : ℝ), 0 < t → t ≤ R → ‖D (n+1) t‖ ≤ K := by
  obtain ⟨C,hC⟩ := bound_from_limit (D_real_continuous 1) (D_origin 0) R
  obtain ⟨E,hE⟩ := bound_from_limit (D_real_continuous 2) (D_origin 1) R
  refine ⟨max 1 (max C E * exp (R^2/4)),le_max_left ..,?_⟩
  intro n t ht hR
  apply le_trans _ (le_max_right ..)
  apply propagate (ofReal_ne_zero.mpr ht.ne') _ ((hC _ ht hR).trans (le_max_left ..))
    ((hE _ ht hR).trans (le_max_right ..))
  rw [norm_real,Real.norm_of_nonneg ht.le]
  gcongr

end OneWave.Hankel
