import Mathlib.Analysis.Analytic.IsolatedZeros
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Analysis.Complex.Basic
import Mathlib.LinearAlgebra.Dual.Lemmas
import Mathlib.LinearAlgebra.Complex.FiniteDimensional
import Mathlib.Analysis.Normed.Module.FiniteDimension

/-! # The logarithmic obstruction to a real annihilator of disk variations -/

open Filter Set Metric Topology

namespace OneWave.Many

/-- A logarithmic term with an analytic coefficient cannot agree with an analytic
remainder on even the positive half of a punctured interval unless the
coefficient vanishes near zero. The coefficient can have a zero of any order. -/
theorem analytic_log_coefficient_zero_right {a b : ℝ → ℝ}
    (ha : AnalyticAt ℝ a 0) (hb : AnalyticAt ℝ b 0)
    (eqn : ∀ᶠ t in 𝓝[>] 0, a t * Real.log t + b t = 0) :
    ∀ᶠ t in 𝓝 0, a t = 0 := by
  by_contra h
  obtain ⟨m, u, hu, hu₀, hfactor⟩ := ha.exists_eventuallyEq_pow_smul_nonzero_iff.mpr h
  have hA : ∀ᶠ t in 𝓝[>] 0, a t = t ^ m * u t := by
    simpa using hfactor.filter_mono (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0)
  obtain ⟨n, v, hv, hB, hv₀⟩ : ∃ (n : ℕ) (v : ℝ → ℝ), AnalyticAt ℝ v 0 ∧
      (∀ᶠ t in 𝓝[>] 0, b t = t ^ n * v t) ∧ (n < m → v 0 ≠ 0) := by
    by_cases hz : ∀ᶠ t in 𝓝 0, b t = 0
    · exact ⟨m, fun _ => 0, analyticAt_const, by simpa using hz.filter_mono nhdsWithin_le_nhds,
        by simp⟩
    obtain ⟨n, v, hv, hv₀, hh⟩ := hb.exists_eventuallyEq_pow_smul_nonzero_iff.mpr hz
    exact ⟨n, v, hv, by simpa using hh.filter_mono nhdsWithin_le_nhds, fun _ => hv₀⟩
  have pos : ∀ᶠ t : ℝ in 𝓝[>] 0, 0 < t := self_mem_nhdsWithin
  have limU := hu.continuousAt.continuousWithinAt (s := Ioi 0) |>.tendsto
  have limV := hv.continuousAt.continuousWithinAt (s := Ioi 0) |>.tendsto
  by_cases hmn : m ≤ n
  · have powlim := (continuousAt_id (x := (0 : ℝ))).pow (n - m)
    have lim := ((powlim.continuousWithinAt (s := Ioi 0) |>.tendsto).mul limV).neg.div limU hu₀
    apply not_tendsto_nhds_of_tendsto_atBot Real.tendsto_log_nhdsGT_zero _ (lim.congr' ?_)
    filter_upwards [eqn, hA, hB, pos, limU.eventually_ne hu₀] with t he heA heB ht hunit
    rw [heA, heB, ← Nat.add_sub_of_le hmn, pow_add] at he
    change -(t ^ (n - m) * v t) / u t = Real.log t
    apply (div_eq_iff hunit).mpr
    apply mul_left_cancel₀ (pow_ne_zero m ht.ne')
    linarith only [he]
  · have hnm : n < m := lt_of_not_ge hmn
    have hr : 0 < ((m - n : ℕ) : ℝ) := by exact_mod_cast Nat.sub_pos_of_lt hnm
    have loglim : Tendsto (fun t : ℝ => Real.log t * t ^ (m - n)) (𝓝[>] 0) (𝓝 0) := by
      simpa only [Real.rpow_natCast] using tendsto_log_mul_rpow_nhdsGT_zero hr
    have lim : Tendsto v (𝓝[>] 0) (𝓝 0) := by
      apply (show Tendsto (fun t => -(Real.log t * t ^ (m - n) * u t)) (𝓝[>] 0) (𝓝 0) by
        simpa only [zero_mul, neg_zero] using (loglim.mul limU).neg).congr'
      filter_upwards [eqn, hA, hB, pos] with t he heA heB ht
      rw [heA, heB, ← Nat.add_sub_of_le hnm.le, pow_add] at he
      apply mul_left_cancel₀ (pow_ne_zero n ht.ne')
      linarith only [he]
    exact hv₀ hnm (tendsto_nhds_unique limV lim)

/-- Restriction to an affine ray adds the constant logarithm of the length of
its direction to the analytic remainder. -/
private theorem log_zero_along_ray {a b : ℂ → ℝ} {z v : ℂ} (hv : v ≠ 0)
    (ha : AnalyticAt ℝ a z) (hb : AnalyticAt ℝ b z)
    (eqn : ∀ᶠ y in 𝓝[≠] z, a y * Real.log ‖y - z‖ + b y = 0) :
    ∀ᶠ t : ℝ in 𝓝 0, a (z + t • v) = 0 := by
  let ray (t : ℝ) := z + t • v
  have hRay (t : ℝ) : AnalyticAt ℝ ray t :=
    analyticAt_const.fun_add (analyticAt_id.fun_smul analyticAt_const)
  have base : ray 0 = z := by simp [ray]
  have hA : AnalyticAt ℝ (a ∘ ray) 0 := (base ▸ ha).comp (hRay 0)
  have hB : AnalyticAt ℝ (b ∘ ray) 0 := (base ▸ hb).comp (hRay 0)
  have pos : ∀ᶠ t : ℝ in 𝓝[>] 0, 0 < t := self_mem_nhdsWithin
  have lim : Tendsto ray (𝓝[>] 0) (𝓝[≠] z) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨?_, ?_⟩
    · simpa only [base] using (hRay 0).continuousAt.continuousWithinAt (s := Ioi 0) |>.tendsto
    filter_upwards [pos] with t ht
    simp [ray, ht.ne', hv]
  apply analytic_log_coefficient_zero_right hA
    ((hA.mul (analyticAt_const (v := Real.log ‖v‖))).add hB)
  filter_upwards [lim.eventually eqn, pos] with t he ht
  have log_ray : Real.log ‖ray t - z‖ = Real.log t + Real.log ‖v‖ := by
    simp [ray, Real.norm_of_nonneg ht.le, Real.log_mul ht.ne' (norm_ne_zero_iff.mpr hv)]
  rw [log_ray] at he
  change a (ray t) * Real.log t + (a (ray t) * Real.log ‖v‖ + b (ray t)) = 0
  linarith only [he]

/-- Both analytic coefficients vanish throughout a neighborhood of the pole.
After restricting to rays, the identity principle continues each zero germ
along a segment inside a common ball of analyticity. -/
theorem analytic_log_coefficients_zero {a b : ℂ → ℝ} {z : ℂ}
    (ha : AnalyticAt ℝ a z) (hb : AnalyticAt ℝ b z)
    (eqn : ∀ᶠ y in 𝓝[≠] z, a y * Real.log ‖y - z‖ + b y = 0) :
    (a =ᶠ[𝓝 z] 0) ∧ (b =ᶠ[𝓝 z] 0) := by
  obtain ⟨r, hr, hball⟩ := ha.exists_ball_analyticOnNhd
  have ha' : a =ᶠ[𝓝 z] 0 := by
    apply (ha.continuousAt.eventuallyEq_nhds_iff_eventuallyEq_nhdsNE continuousAt_const).mp
    filter_upwards [mem_nhdsWithin_of_mem_nhds (ball_mem_nhds z hr), self_mem_nhdsWithin] with y hy hyz
    let v := y - z
    have hv : v ≠ 0 := sub_ne_zero.mpr hyz
    let ray (t : ℝ) := z + t • v
    have inBall {t : ℝ} (ht : t ∈ Icc 0 1) : ray t ∈ ball z r := by
      rw [mem_ball, dist_eq_norm]
      simp only [ray, add_sub_cancel_left, norm_smul, Real.norm_of_nonneg ht.1]
      exact (mul_le_of_le_one_left (norm_nonneg v) ht.2).trans_lt (mem_ball.mp hy)
    have analytic : AnalyticOnNhd ℝ (a ∘ ray) (Icc 0 1) :=
      fun t ht => (hball _ (inBall ht)).comp
        (analyticAt_const.fun_add (analyticAt_id.fun_smul analyticAt_const))
    have seg := analytic.eqOn_zero_of_preconnected_of_eventuallyEq_zero isPreconnected_Icc
      (left_mem_Icc.mpr zero_le_one) (log_zero_along_ray hv ha hb eqn)
    simpa [ray, v] using seg (right_mem_Icc.mpr zero_le_one)
  refine ⟨ha', (hb.continuousAt.eventuallyEq_nhds_iff_eventuallyEq_nhdsNE continuousAt_const).mp ?_⟩
  filter_upwards [eqn, ha'.filter_mono nhdsWithin_le_nhds] with y he hay
  simpa [hay] using he

/-- A nonzero regular factor at the pole can be cancelled locally. The
resulting projected field then vanishes throughout the connected region. -/
theorem projected_field_zero_of_log {O : Set ℂ} {z : ℂ} {f J b : ℂ → ℝ}
    (hO : IsPreconnected O) (hz : z ∈ O) (hf : AnalyticOnNhd ℝ f O)
    (hJ : AnalyticAt ℝ J z) (hJ₀ : J z ≠ 0) (hb : AnalyticAt ℝ b z)
    (eqn : ∀ᶠ y in 𝓝[≠] z, f y * J y * Real.log ‖y - z‖ + b y = 0) :
    EqOn f 0 O := by
  apply hf.eqOn_zero_of_preconnected_of_eventuallyEq_zero hO hz
  have hzprod := (analytic_log_coefficients_zero ((hf z hz).fun_mul hJ) hb eqn).1
  filter_upwards [hzprod, hJ.continuousAt.eventually_ne hJ₀] with y he hne
  exact (mul_eq_zero.mp he).resolve_right hne

/-- Sample the far-field ray once per period. The phases at offsets zero and
π/2 give two linearly independent limits of field values in the exterior. -/
theorem plane_wave_phases_mem_closure {U : ℂ → ℂ} {O : Set ℂ} {d : ℂ}
    (ray : ∀ᶠ t : ℝ in atTop, t • d ∈ O)
    (far : Tendsto (fun t : ℝ => U (t • d) - Complex.exp (t * Complex.I)) atTop (𝓝 0)) :
    (1 : ℂ) ∈ closure (U '' O) ∧ Complex.I ∈ closure (U '' O) := by
  have phase (θ : ℝ) : Complex.exp (θ * Complex.I) ∈ closure (U '' O) := by
    let time (n : ℕ) : ℝ := n * (2 * Real.pi) + θ
    have ht : Tendsto time atTop atTop := by
      exact tendsto_atTop_add_const_right _ _
        (tendsto_natCast_atTop_atTop.atTop_mul_const (by positivity : 0 < 2 * Real.pi))
    have exp_eq (n : ℕ) : Complex.exp (time n * Complex.I) = Complex.exp (θ * Complex.I) := by
      simp only [time, Complex.ofReal_add, Complex.ofReal_mul, Complex.ofReal_natCast,
        Complex.ofReal_ofNat, add_mul, Complex.exp_add]
      rw [mul_assoc (n : ℂ), Complex.exp_nat_mul_two_pi_mul_I, one_mul]
    apply mem_closure_of_tendsto (f := fun n : ℕ => U (time n • d)) (b := atTop)
    · have h := (far.comp ht).add_const (Complex.exp (θ * Complex.I))
      simpa [Function.comp_def, exp_eq] using h
    exact (ht.eventually ray).mono fun n hn => mem_image_of_mem U hn
  constructor
  · simpa using phase 0
  · simpa [Complex.exp_pi_div_two_mul_I] using phase (Real.pi / 2)

/-- Disk-center variations from any nonempty open set of allowed centers span
the complex plane over the reals. The analytic remainder and the coefficient
factor are regular across the pole, even when the physical field vanishes there. -/
theorem disk_variations_span {O Y : Set ℂ} {z d : ℂ} {U V B : ℂ → ℂ} {J : ℂ → ℝ}
    (hO : IsOpen O) (conn : IsPreconnected O) (hz : z ∈ O)
    (punct : IsPreconnected (O \ {z})) (hY : IsOpen Y) (nonempty : Y.Nonempty)
    (centers : Y ⊆ O \ {z}) (hU : AnalyticOnNhd ℝ U O)
    (hV : AnalyticOnNhd ℝ V (O \ {z})) (hB : AnalyticAt ℝ B z)
    (hJ : AnalyticAt ℝ J z) (hJ₀ : J z ≠ 0)
    (expansion : ∀ᶠ y in 𝓝[≠] z, V y = (J y * Real.log ‖y - z‖) • U y + B y)
    (ray : ∀ᶠ t : ℝ in atTop, t • d ∈ O)
    (far : Tendsto (fun t : ℝ => U (t • d) - Complex.exp (t * Complex.I)) atTop (𝓝 0)) :
    Submodule.span ℝ (V '' Y) = ⊤ := by
  apply Submodule.dualAnnihilator_eq_bot_iff.mp
  apply (Submodule.eq_bot_iff _).mpr
  intro φ hφ
  let L : ℂ →L[ℝ] ℝ := LinearMap.toContinuousLinearMap φ
  obtain ⟨c, hc⟩ := nonempty
  have annihilates : (L ∘ V) =ᶠ[𝓝 c] 0 := by
    filter_upwards [hY.mem_nhds hc] with y hy
    exact (Submodule.mem_dualAnnihilator φ).mp hφ _
      (Submodule.subset_span (mem_image_of_mem V hy))
  have onPunct := (L.comp_analyticOnNhd hV).eqOn_zero_of_preconnected_of_eventuallyEq_zero
    punct (centers hc) annihilates
  have near : ∀ᶠ y in 𝓝[≠] z, L (V y) = 0 := by
    filter_upwards [mem_nhdsWithin_of_mem_nhds (hO.mem_nhds hz), self_mem_nhdsWithin] with y hy hyz
    exact onPunct ⟨hy, hyz⟩
  have eqn : ∀ᶠ y in 𝓝[≠] z, L (U y) * J y * Real.log ‖y - z‖ + L (B y) = 0 := by
    filter_upwards [near, expansion] with y he hloc
    rw [hloc, map_add, map_smul, smul_eq_mul] at he
    linarith only [he]
  have kills := projected_field_zero_of_log conn hz (L.comp_analyticOnNhd hU) hJ hJ₀
    ((L.analyticAt (B z)).comp hB) eqn
  have kerClosed : IsClosed {w : ℂ | L w = 0} := isClosed_eq L.continuous continuous_const
  have limitKills : closure (U '' O) ⊆ {w : ℂ | L w = 0} :=
    kerClosed.closure_subset_iff.mpr (by rintro w ⟨y, hy, rfl⟩; exact kills hy)
  obtain ⟨h1, hi⟩ := plane_wave_phases_mem_closure ray far
  have killOne : φ 1 = 0 := limitKills h1
  have killI : φ Complex.I = 0 := limitKills hi
  apply LinearMap.ext
  intro w
  change φ w = 0
  have decomp : w = w.re • (1 : ℂ) + w.im • Complex.I := by
    simp [Complex.real_smul]
  rw [decomp, map_add, map_smul, map_smul, killOne, killI]
  simp

end OneWave.Many
