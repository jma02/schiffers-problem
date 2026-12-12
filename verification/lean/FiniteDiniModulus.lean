import FiniteDiniGraph

/-! # A summable dyadic bound gives an integral modulus of continuity -/

open Set Metric Filter MeasureTheory
noncomputable section

namespace Schiffer

private theorem dini_integrable {ω : ℝ → ℝ} (hm : Monotone ω) (hn : ∀ t, 0≤ω t)
    {R : ℝ} (hR : 0<R) {a : ℕ → ℝ} (ha : Summable a)
    (hω : ∀ n : ℕ, ω (R*(1/2:ℝ)^n) ≤ a n) :
    IntegrableOn (fun t ↦ ω t / t) (Ioc 0 1) volume := by
  let f := fun t : ℝ ↦ ω t/t
  let t := fun n : ℕ ↦ R*(1/2:ℝ)^n
  let S := fun n : ℕ ↦ Ioc (t (n+1)) (t n)
  have ht (n : ℕ) : 0<t n := by dsimp [t]; positivity
  have he (n : ℕ) : t (n+1)=t n/2 := by dsimp [t]; ring
  have hab (n : ℕ) : t (n+1) ≤ t n := by rw [he]; linarith [ht n]
  have hf : Measurable f := hm.measurable.div measurable_id
  have norm_le {l r C : ℝ} (hl : 0<l) (h : ω r ≤ C) (x : ℝ) (hx : x ∈ Ioc l r) :
      ‖f x‖ ≤ C/l := by
    rw [Real.norm_of_nonneg (div_nonneg (hn _) (hl.trans hx.1).le)]
    exact (div_le_div_of_nonneg_right ((hm hx.2).trans h) (hl.trans hx.1).le).trans
      (div_le_div_of_nonneg_left ((hn r).trans h) hl hx.1.le)
  have bound {l r C : ℝ} (hl : 0<l) (h : ω r ≤ C) : IntegrableOn f (Ioc l r) volume :=
    (integrableOn_const (C := C/l) (μ := volume) (s := Ioc l r) measure_Ioc_lt_top.ne).mono'
      hf.aestronglyMeasurable ((ae_restrict_iff' measurableSet_Ioc).mpr (ae_of_all _ (norm_le hl h)))
  have hi (n : ℕ) : IntegrableOn f (S n) volume := bound (ht _) (hω n)
  have hint (n : ℕ) : (∫ x in S n, ‖f x‖) ≤ a n := by
    calc
      _ ≤ ∫ _ in S n, a n / t (n+1) := setIntegral_mono_on (hi n).norm
        (integrableOn_const measure_Ioc_lt_top.ne) measurableSet_Ioc (norm_le (ht _) (hω n))
      _ = _ := by
        rw [setIntegral_const]
        simp only [S,Real.volume_real_Ioc_of_le (hab n),smul_eq_mul]
        rw [he]
        field_simp [(ht n).ne']
        ring
  have hS := integrableOn_iUnion_of_summable_integral_norm hi
    (Summable.of_nonneg_of_le (fun n ↦ integral_nonneg (fun x ↦ norm_nonneg _)) hint ha)
  apply (hS.union (bound hR (le_refl (ω 1)))).mono_set
  intro x hx
  by_cases h : x ≤ R
  · left
    obtain ⟨n,hn,hn'⟩ := exists_nat_pow_near_of_lt_one (div_pos hx.1 hR) ((div_le_one hR).mpr h)
      (by norm_num : (0:ℝ)<1/2) (by norm_num : (1/2:ℝ)<1)
    exact mem_iUnion.mpr ⟨n,by
      change R*(1/2:ℝ)^(n+1)<x ∧ x≤R*(1/2:ℝ)^n
      exact ⟨by simpa [mul_comm] using (lt_div_iff₀ hR).mp hn,
        by simpa [mul_comm] using (div_le_iff₀ hR).mp hn'⟩⟩
  · exact Or.inr ⟨lt_of_not_ge h,hx.2⟩

/-- Take the supremum of actual oscillations on pairs at distance at most
`t`. This directly produces a monotone modulus even if the given sequence
of dyadic majorants has occasional increases. -/
theorem exists_diniModulus_of_dyadic {Y F : Type*} [PseudoMetricSpace Y] [NormedAddCommGroup F]
    (f : Y → F) (S : Set Y) {R : ℝ} (hR : 0<R) {a : ℕ → ℝ}
    (ha : ∀ n, 0≤a n) (hasum : Summable a) (diam : ∀ x ∈ S, ∀ y ∈ S, dist x y ≤ R)
    (h : ∀ x ∈ S, ∀ y ∈ S, ∀ n : ℕ, dist x y ≤ R*(1/2:ℝ)^n → ‖f x-f y‖ ≤ a n) :
    ∃ ω : ℝ → ℝ, DiniModulus ω ∧ ∀ x ∈ S, ∀ y ∈ S, ‖f x-f y‖ ≤ ω (dist x y) := by
  let V := fun t : ℝ ↦ insert (0:ℝ) {z | ∃ x ∈ S, ∃ y ∈ S, dist x y ≤ t ∧ z=‖f x-f y‖}
  let ω := fun t ↦ sSup (V t)
  have hne (t : ℝ) : (V t).Nonempty := ⟨0,mem_insert ..⟩
  have hV (t : ℝ) : BddAbove (V t) := by
    refine ⟨a 0,?_⟩
    rintro z (rfl | ⟨x,hx,y,hy,-,rfl⟩)
    · exact ha 0
    · exact h x hx y hy 0 (by simpa using diam x hx y hy)
  have hn (t : ℝ) : 0≤ω t := le_csSup (hV t) (mem_insert ..)
  have hm : Monotone ω := by
    intro t u htu
    apply csSup_le_csSup (hV _) (hne _)
    rintro z (rfl | ⟨x,hx,y,hy,hxy,rfl⟩)
    · exact mem_insert ..
    · exact Or.inr ⟨x,hx,y,hy,hxy.trans htu,rfl⟩
  have hd (n : ℕ) : ω (R*(1/2:ℝ)^n) ≤ a n := by
    apply csSup_le (hne _)
    rintro z (rfl | ⟨x,hx,y,hy,hxy,rfl⟩)
    · exact ha n
    · exact h x hx y hy n hxy
  refine ⟨ω,⟨fun t _ ↦ hn t,hm.monotoneOn _,dini_integrable hm hn hR hasum hd⟩,?_⟩
  intro x hx y hy
  exact le_csSup (hV _) (Or.inr ⟨x,hx,y,hy,le_rfl,rfl⟩)

end Schiffer
