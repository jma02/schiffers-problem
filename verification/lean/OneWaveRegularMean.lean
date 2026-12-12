import OneWaveRegularExpansion

/-! # The exact circular mean for every regular wave -/

open Set Metric Filter Topology MeasureTheory Real AddCircle
noncomputable section

namespace OneWave.RegularBessel

theorem profile_lower (n : ℕ) {z : ℂ} (h : ‖z‖≤1) : 1/2 ≤ ‖profile n z‖ := by
  have h' := norm_sub_norm_le (1:ℂ) (profile n z)
  rw [norm_one,norm_sub_rev] at h'
  linarith [profile_near_one n h]

theorem Jc_ne_small (n : ℕ) {t : ℝ} (ht : 0<t) (h1 : t≤1) : Jc n t≠0 := by
  have hp := profile_lower n (z:=(t:ℂ)^2) (by simpa [Real.norm_eq_abs,abs_of_pos ht] using (pow_le_one₀ ht.le h1 : t^2≤1))
  exact mul_ne_zero (div_ne_zero (pow_ne_zero _ (div_ne_zero (by exact_mod_cast ht.ne') (by norm_num)))
    (by exact_mod_cast Nat.factorial_ne_zero n)) (norm_pos_iff.mp (lt_of_lt_of_le (by norm_num) hp))

@[simp] theorem Jc_zero_zero : Jc 0 0=1 := by simp [Jc]

end OneWave.RegularBessel

namespace OneWave.Regular

open RegularBessel
attribute [local instance] period_positive

private theorem constant_mean (v : ℂ) (c : ℂ) (t : ℝ) : moment (fun _ ↦ v) c 0 t=v := by
  simp [moment,fourierCoeff]

theorem mean {L T t : ℝ} (F : Regular L) (c : ℂ) (sub : ball c T ⊆ closedBall 0 L) (ht : t ∈ Ioo 0 T) :
    moment (value F) c 0 t=Jc 0 t*value F c := by
  have hT := ht.1.trans ht.2
  let s := min (T/2) (1/2)
  have hspos : 0<s := lt_min (half_pos hT) (by norm_num)
  have hs : s ∈ Ioo 0 T := ⟨hspos,(min_le_left ..).trans_lt (half_lt_self hT)⟩
  have hj : Jc 0 s≠0 := Jc_ne_small 0 hspos ((min_le_right ..).trans (by norm_num))
  have cont : ContinuousAt (value F) c := (F.continuousOn_value c (sub (mem_ball_self hT))).continuousAt
    (mem_of_superset (ball_mem_nhds _ hT) sub)
  have H : Tendsto (moment (value F) c 0) (𝓝[>] 0) (𝓝 (value F c)) := by
    apply Metric.tendsto_nhds.mpr
    intro ε he
    obtain ⟨δ,hδ,hf⟩ := Metric.continuousAt_iff.mp cont (ε/2) (half_pos he)
    filter_upwards [Ioo_mem_nhdsGT (lt_min hδ hT)] with r hr
    have hc : Continuous (fun θ : Angular ↦ value F (c+r • unitRay θ)) :=
      F.continuousOn_value.comp_continuous (continuous_const.add (continuous_const.smul continuous_unitRay))
        (fun θ ↦ sub (by simpa [mem_ball,dist_eq_norm,norm_smul,Real.norm_eq_abs,abs_of_pos hr.1] using (lt_min_iff.mp hr.2).2))
    have hm := moment_dist (f:=value F) (g:=fun _ ↦ value F c) (c:=c) (r:=r) 0 hc continuous_const
      (B:=ε/2) (fun θ ↦ by
        rw [← dist_eq_norm]
        apply (hf _).le
        simpa [dist_eq_norm,norm_smul,Real.norm_eq_abs,abs_of_pos hr.1] using (lt_min_iff.mp hr.2).1)
    rw [constant_mean] at hm
    exact hm.trans_lt (half_lt_self he)
  let A := moment (value F) c 0 s/Jc 0 s
  have e (r : ℝ) (hr : r ∈ Ioo 0 T) : moment (value F) c 0 r=A*Jc 0 r := by
    rw [value_moment F c sub 0 hs hr hj]; dsimp [A]; ring
  have L : Tendsto (fun r : ℝ ↦ A*Jc 0 r) (𝓝[>] 0) (𝓝 A) := by
    have h := (continuousAt_const (y:=A)).mul
      ((Jc_analytic 0 (0:ℂ)).continuousAt.comp (f:=fun r : ℝ ↦ (r:ℂ)) Complex.continuous_ofReal.continuousAt)
    simpa only [Function.comp_apply,Complex.ofReal_zero,Jc_zero_zero,mul_one] using (h.tendsto.mono_left (nhdsWithin_le_nhds (s:=Ioi (0:ℝ))))
  have val : value F c=A := tendsto_nhds_unique H (L.congr'
    (mem_of_superset (Ioo_mem_nhdsGT hT) (fun r hr ↦ (e r hr).symm)))
  rw [e t ht,val,mul_comm]

theorem read_zero {L t : ℝ} (F : Regular L) (ht : t∈Ioo 0 L) :
    read L t ((abs_of_pos ht.1).trans_le ht.2.le) 0 F=Jc 0 t*value F 0 := by
  simpa only [moment,read_apply,trace,unitRay,polar,zero_add] using mean F 0 ball_subset_closedBall ht

end OneWave.Regular
