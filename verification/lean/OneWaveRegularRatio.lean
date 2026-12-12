import OneWaveRegularSeries

/-! # Uniform large-order bounds for the regular disk modes -/

open Set Metric Topology Filter
noncomputable section

namespace OneWave.RegularBessel

private theorem factorial_ratio (n k : ℕ) :
    ((n:ℝ)+1)^k * n.factorial ≤ (n+k).factorial := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ,← Nat.add_assoc,Nat.factorial_succ,Nat.cast_mul,Nat.cast_add,Nat.cast_one,Nat.cast_add]
    calc
      _ = ((n:ℝ)+1)*(((n:ℝ)+1)^k*n.factorial) := by ring
      _ ≤ _ := mul_le_mul (by linarith) ih (by positivity) (by positivity)

theorem term_order_bound (n k : ℕ) (z : ℂ) :
    ‖(coeff n k : ℂ)*z^k‖ ≤ (‖z‖/(4*((n:ℝ)+1)))^k := by
  have hn : (0:ℝ)<n+1 := by positivity
  have hr : (n.factorial:ℝ)/(n+k).factorial ≤ 1/((n:ℝ)+1)^k := by
    rw [div_le_div_iff₀ (by positivity) (by positivity),one_mul,mul_comm]
    exact factorial_ratio n k
  rw [norm_mul,Complex.norm_real,Real.norm_eq_abs,norm_pow,coeff,abs_mul,abs_div,abs_pow]
  simp only [abs_div,abs_of_nonneg (by positivity : (0:ℝ)≤n.factorial),abs_of_nonneg (by positivity : (0:ℝ)≤(n+k).factorial),
    abs_of_nonneg (by positivity : (0:ℝ)≤k.factorial)]
  norm_num only [abs_neg,abs_one,abs_div,abs_of_pos (by norm_num : 0<(4:ℝ))]
  have hfac : (1:ℝ) ≤ k.factorial := by exact_mod_cast Nat.factorial_pos k
  calc
    _ ≤ ((1/4:ℝ)^k * (1/((n:ℝ)+1)^k))*‖z‖^k := by
      gcongr
      exact div_le_self (by positivity) hfac
    _ = _ := by simp only [div_pow,mul_pow,one_pow]; ring

theorem profile_deviation (n : ℕ) (s : ℂ) (hq : ‖s‖/(4*((n:ℝ)+1)) < 1) :
    ‖profile n s-1‖ ≤ (‖s‖/(4*((n:ℝ)+1)))/(1-‖s‖/(4*((n:ℝ)+1))) := by
  let q := ‖s‖/(4*((n:ℝ)+1))
  have hq₀ : 0≤q := by dsimp [q]; positivity
  have Ht : HasSum (fun k : ℕ ↦ (coeff n (k+1) : ℂ)*s^(k+1)) (profile n s-1) := by
    simpa using (hasSum_nat_add_iff' 1).mpr (hasSum_profile n s)
  have H := (hasSum_geometric_of_lt_one hq₀ hq).mul_left q
  change ‖profile n s-1‖ ≤ q*(1-q)⁻¹
  exact Ht.norm_le_of_bounded H (fun k ↦ by simpa [pow_succ,mul_comm,q] using term_order_bound n (k+1) s)

theorem profile_uniform_order {B : ℝ} (_hB : 0≤B) :
    ∀ᶠ n : ℕ in atTop, ∀ z : ℂ, ‖z‖≤B → ‖profile n z-1‖ ≤ B/(2*((n:ℝ)+1)) := by
  obtain ⟨N,hN⟩ := exists_nat_ge B
  filter_upwards [eventually_ge_atTop N] with n hn z hz
  have hle : B ≤ n := hN.trans (by exact_mod_cast hn)
  let q := ‖z‖/(4*((n:ℝ)+1))
  have hq0 : 0≤q := by dsimp [q]; positivity
  have hq : q≤1/2 := (div_le_iff₀ (by positivity)).mpr (by linarith)
  apply (profile_deviation n z (show q<1 by linarith)).trans
  change q/(1-q)≤_
  calc
    _ ≤ 2*q := (div_le_iff₀ (by linarith)).mpr (by nlinarith)
    _ ≤ _ := by dsimp [q]; rw [le_div_iff₀ (by positivity)]; field_simp; linarith

/-- On any fixed compact disk the regular radial factors are uniformly
bounded above in order. -/
theorem profile_upper (B : ℝ) : ∃ C ≥ (1:ℝ), ∀ n, ∀ z : ℂ, ‖z‖≤B → ‖profile n z‖≤C := by
  let M := ∑' k : ℕ, (B/4)^k/k.factorial
  exact ⟨max 1 M,le_max_left ..,fun n z hz ↦ ((hasSum_profile n z).norm_le_of_bounded
    (Real.summable_pow_div_factorial (B/4)).hasSum (fun k ↦ term_bound n k z B hz)).trans (le_max_right ..)⟩

/-- A radius avoiding the countable family of Dirichlet roots gives uniform
control of the normalized radial quotients at every angular order. -/
theorem ratio_bound {R : ℝ} (hR : 0<R) (hJ : ∀ n, Jc n R ≠ 0) (B : ℝ) :
    ∃ C ≥ (0:ℝ), ∀ n, ∀ z : ℂ, ‖z‖≤B → ‖Jc n z/Jc n R‖ ≤ C*(‖z‖/R)^n := by
  have hn (n : ℕ) : profile n ((R:ℂ)^2)≠0 := fun h ↦ hJ n (by simp [Jc,h])
  have lim : Tendsto (fun n ↦ profile n ((R:ℂ)^2)) atTop (𝓝 1) := by
    apply tendsto_iff_norm_sub_tendsto_zero.mpr
    have H := profile_uniform_order (B:=‖(R:ℂ)^2‖) (norm_nonneg _)
    refine squeeze_zero' (Eventually.of_forall fun _ ↦ norm_nonneg _)
      (H.mono fun n hn ↦ hn _ le_rfl) ?_
    have h := (tendsto_one_div_add_atTop_nhds_zero_nat.const_mul (‖(R:ℂ)^2‖/2))
    simpa only [mul_zero,zero_mul,div_eq_mul_inv,one_mul,mul_inv_rev,mul_assoc,mul_left_comm,mul_comm] using h
  have L := (lim.inv₀ one_ne_zero).norm.bddAbove_range
  obtain ⟨M,hM⟩ := L
  obtain ⟨A,hA,hup⟩ := profile_upper (B^2)
  refine ⟨A*max 0 M,by positivity,fun n z hz ↦ ?_⟩
  have hfac : (n.factorial:ℂ)≠0 := by exact_mod_cast Nat.factorial_ne_zero n
  have hr' : (R:ℂ)≠0 := by exact_mod_cast hR.ne'
  have eqn : Jc n z/Jc n R = (z/(R:ℂ))^n * (profile n (z^2)*(profile n ((R:ℂ)^2))⁻¹) := by
    simp only [Jc,div_pow]; field_simp
  rw [eqn,norm_mul,norm_pow,norm_div,Complex.norm_real,Real.norm_of_nonneg hR.le,mul_comm _ (_^n)]
  gcongr
  rw [norm_mul]
  exact mul_le_mul (hup n _ (by simpa using pow_le_pow_left₀ (norm_nonneg z) hz 2))
    ((hM (mem_range_self n)).trans (le_max_right ..)) (norm_nonneg _) (by linarith)

end OneWave.RegularBessel
