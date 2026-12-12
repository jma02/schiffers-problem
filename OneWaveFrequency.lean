import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
# Separation of a finite family of real frequencies

A translated difference removes one unwanted frequency. Choosing the translation so
that the target and the removed phase differ by π preserves the target coefficient.
Iterating leaves a single complex exponential, which has constant norm.
-/

namespace OneWave.Frequency
noncomputable section
open Filter
open scoped Topology ComplexConjugate

/-- The oscillation of angular frequency `w` at radius `r`. -/
def phase (w r : ℝ) : ℂ := Complex.exp (↑(w * r) * Complex.I)

private theorem phase_add (w r h : ℝ) : phase w (r + h) = phase w r * phase w h := by
  simp [phase, mul_add, add_mul, Complex.exp_add]

private theorem exists_distinct_phase {w v : ℝ} (hn : w ≠ v) :
    ∃ h : ℝ, phase w h ≠ phase v h := by
  let h := Real.pi / (w - v)
  have hh : w * h = v * h + Real.pi := by
    dsimp [h]
    field_simp [sub_ne_zero.mpr hn]
    ring
  refine ⟨h, ?_⟩
  have hphase : phase w h = -phase v h := by
    simp [phase, hh, add_mul, Complex.exp_add, Complex.exp_pi_mul_I]
  intro heq
  have hz : phase v h = 0 := by
    linear_combination (norm := ring_nf) (-1 / 2 : ℂ) * (hphase.symm.trans heq)
  exact Complex.exp_ne_zero _ hz

private theorem sum_difference {ι : Type*} (s : Finset ι) (freq : ι → ℝ) (c : ι → ℂ)
    (r h : ℝ) (a : ℂ) :
    (∑ j ∈ s, c j * phase (freq j) (r + h)) - (∑ j ∈ s, c j * phase (freq j) r) * a =
      ∑ j ∈ s, (c j * (phase (freq j) h - a)) * phase (freq j) r := by
  rw [Finset.sum_mul, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro j _
  rw [phase_add]
  ring

/-- An isolated target coefficient vanishes if the whole oscillatory sum tends to zero.
The remaining frequencies can repeat and any of the coefficients can vanish. -/
theorem isolated_coefficient_eq_zero {ι : Type*} (s : Finset ι) (freq : ι → ℝ)
    (w : ℝ) (c : ι → ℂ) (b : ℂ) (hsep : ∀ j ∈ s, w ≠ freq j)
    (hlim : Tendsto (fun r => b * phase w r + ∑ j ∈ s, c j * phase (freq j) r) atTop (𝓝 0)) :
    b = 0 := by
  classical
  induction s using Finset.induction_on generalizing b c with
  | empty =>
    have hnorm : Tendsto (fun _ : ℝ => ‖b‖) atTop (𝓝 0) := by
      simpa only [Finset.sum_empty, add_zero, norm_mul, phase, Complex.norm_exp_ofReal_mul_I,
        mul_one, norm_zero] using hlim.norm
    exact norm_eq_zero.mp (tendsto_nhds_unique tendsto_const_nhds hnorm)
  | @insert j s hj ih =>
    obtain ⟨h, hne⟩ := exists_distinct_phase (hsep j (Finset.mem_insert_self j s))
    let a := phase (freq j) h
    let f := fun r => b * phase w r + ∑ i ∈ insert j s, c i * phase (freq i) r
    have hshift : Tendsto (fun r => f (r + h)) atTop (𝓝 0) :=
      hlim.comp (tendsto_atTop_add_const_right atTop h tendsto_id)
    have hdiff : Tendsto (fun r => f (r + h) - f r * a) atTop (𝓝 0) := by
      simpa only [zero_mul, sub_zero] using hshift.sub (hlim.mul_const a)
    let d := fun i => c i * (phase (freq i) h - a)
    have hlim' : Tendsto (fun r => (b * (phase w h - a)) * phase w r +
        ∑ i ∈ s, d i * phase (freq i) r) atTop (𝓝 0) := by
      apply hdiff.congr'
      apply Filter.Eventually.of_forall
      intro r
      dsimp only [f, d]
      rw [add_mul, add_sub_add_comm, sum_difference, Finset.sum_insert hj]
      simp only [a, sub_self, mul_zero, zero_mul, zero_add, phase_add]
      ring
    exact (mul_eq_zero.mp (ih _ _ (fun i hi => hsep i (Finset.mem_insert_of_mem hi)) hlim')).resolve_right
      (sub_ne_zero.mpr hne)

/-- The indexed version needs separation only between the chosen index and the others. -/
theorem coefficient_eq_zero_of_isolated {ι : Type*} (s : Finset ι) (freq : ι → ℝ) (c : ι → ℂ)
    {j : ι} (hj : j ∈ s) (hsep : ∀ i ∈ s, i ≠ j → freq j ≠ freq i)
    (hlim : Tendsto (fun r => ∑ i ∈ s, c i * phase (freq i) r) atTop (𝓝 0)) : c j = 0 := by
  classical
  apply isolated_coefficient_eq_zero (s.erase j) freq (freq j) c
  · intro i hi
    exact hsep i (Finset.mem_erase.mp hi).2 (Finset.mem_erase.mp hi).1
  · exact hlim.congr' (Filter.Eventually.of_forall fun r =>
      (Finset.add_sum_erase s (fun i => c i * phase (freq i) r) hj).symm)

/-- In a decaying finite trigonometric sum with distinct frequencies, all coefficients vanish. -/
theorem coefficients_eq_zero {ι : Type*} (s : Finset ι) (freq : ι → ℝ) (c : ι → ℂ)
    (hinj : Set.InjOn freq (↑s : Set ι))
    (hlim : Tendsto (fun r => ∑ j ∈ s, c j * phase (freq j) r) atTop (𝓝 0)) :
    ∀ j ∈ s, c j = 0 := by
  intro j hj
  exact coefficient_eq_zero_of_isolated s freq c hj
    (fun i hi hij heq => hij (hinj hi hj heq.symm)) hlim

private theorem conj_phase (w r : ℝ) : conj (phase w r) = phase (-w) r := by
  simp [phase, ← Complex.exp_conj]

/-- Decay of just the real part still determines a target whose positive and negative
frequency copies are separated. The second separation hypothesis includes `i = j`,
so it also excludes a zero target frequency. -/
theorem coefficient_eq_zero_of_re_tendsto {ι : Type*} (s : Finset ι) (freq : ι → ℝ) (c : ι → ℂ)
    {j : ι} (hj : j ∈ s) (hpos : ∀ i ∈ s, i ≠ j → freq j ≠ freq i)
    (hneg : ∀ i ∈ s, freq j ≠ -freq i)
    (hlim : Tendsto (fun r => (∑ i ∈ s, c i * phase (freq i) r).re) atTop (𝓝 0)) : c j = 0 := by
  classical
  let f (r : ℝ) := ∑ i ∈ s, c i * phase (freq i) r
  have hdouble : Tendsto (fun r => f r + conj (f r)) atTop (𝓝 0) := by
    have hreal : Tendsto (fun r => 2 * (f r).re) atTop (𝓝 0) := by
      simpa only [mul_zero] using hlim.const_mul 2
    simpa only [Complex.add_conj, Complex.ofReal_zero, Function.comp_def] using
      (Complex.continuous_ofReal.tendsto (0 : ℝ)).comp hreal
  let freq' : ι ⊕ ι → ℝ := Sum.elim freq (fun i => -freq i)
  let c' : ι ⊕ ι → ℂ := Sum.elim c (fun i => conj (c i))
  apply coefficient_eq_zero_of_isolated (s.disjSum s) freq' c'
    (j := Sum.inl j) (Finset.inl_mem_disjSum.mpr hj)
  · intro i hi hij
    cases i with
    | inl i => exact hpos i (Finset.inl_mem_disjSum.mp hi) (fun heq => hij (congrArg Sum.inl heq))
    | inr i => exact hneg i (Finset.inr_mem_disjSum.mp hi)
  · simpa only [Finset.sum_disjSum, c', freq', Sum.elim_inl, Sum.elim_inr, f,
      map_sum, map_mul, conj_phase] using hdouble

/-- A zero coefficient gives the same signal at any two frequencies. -/
example (w v r : ℝ) : (0 : ℂ) * phase w r = 0 * phase v r := by simp

/-- With coincident frequencies two nonzero coefficients can cancel identically. -/
example (w : ℝ) : ∃ a b : ℂ, a ≠ 0 ∧ b ≠ 0 ∧ ∀ r, a * phase w r + b * phase w r = 0 := by
  exact ⟨1, -1, one_ne_zero, neg_ne_zero.mpr one_ne_zero, by simp⟩

/-- At zero frequency the real part cannot detect a nonzero imaginary coefficient. -/
example (r : ℝ) : (Complex.I * phase 0 r).re = 0 := by simp [phase]

end
end OneWave.Frequency
