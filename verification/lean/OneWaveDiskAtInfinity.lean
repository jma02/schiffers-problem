import OneWaveDiskFar
import OneWaveEmitted

/-! # Observation at infinity in a shifted polar coordinate system -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter Schiffer InnerProductSpace
open scoped Topology RealInnerProductSpace ComplexConjugate
noncomputable section

theorem wave_spreading_plane (z : ℂ) : Wave.spreading z = sqrt ‖z‖ := by
  simp only [Wave.spreading,Complex.finrank_real_complex,Nat.cast_ofNat]
  rw [show ((2:ℝ)-1)/2=1/2 by norm_num,Real.sqrt_eq_rpow]

theorem wave_direction_plane (z : ℂ) : Wave.direction z = angularUnit z := by
  simp [Wave.direction,angularUnit,Complex.real_smul,div_eq_mul_inv,mul_comm]

/-- Any divergent sequence admits a subsequence with convergent observation
direction. Thus it suffices to check the radiation conditions on these frames. -/
theorem tendsto_cocompact_of_directions {E : Type*} [TopologicalSpace E] {f : ℂ → E} {l : Filter E}
    (h : ∀ X : ℕ → ℂ, Tendsto (fun n => ‖X n‖) atTop atTop →
      ∀ q : ℂ, ‖q‖ = 1 → Tendsto (fun n => angularUnit (X n)) atTop (𝓝 q) →
      Tendsto (fun n => f (X n)) atTop l) : Tendsto f (cocompact ℂ) l := by
  haveI : (cocompact ℂ).IsCountablyGenerated := by rw [←cobounded_eq_cocompact,←comap_norm_atTop]; infer_instance
  apply tendsto_of_subseq_tendsto
  intro X hX
  have hn := (tendsto_norm_cocompact_atTop (E:=ℂ)).comp hX
  have bounded (n : ℕ) : angularUnit (X n) ∈ closedBall 0 1 := by
    rw [mem_closedBall_zero_iff]
    by_cases e : X n = 0
    · simp [e,angularUnit]
    · exact (angularUnit_norm e).le
  obtain ⟨q,hq,φ,mono,lim⟩ := (isCompact_closedBall (0:ℂ) 1).tendsto_subseq bounded
  have nn := hn.comp mono.tendsto_atTop
  have qn : ‖q‖=1 := tendsto_nhds_unique lim.norm (tendsto_const_nhds.congr' (by
    filter_upwards [nn.eventually_gt_atTop 0] with n hp
    exact (angularUnit_norm (norm_pos_iff.mp hp)).symm))
  exact ⟨φ,h (X ∘ φ) nn q qn lim⟩

theorem shifted_distance_atTop (y : ℂ) {X : ℕ → ℂ}
    (hn : Tendsto (fun n => ‖X n‖) atTop atTop) :
    Tendsto (fun n => ‖X n-y‖) atTop atTop := by
  apply Filter.tendsto_atTop.2
  intro a
  filter_upwards [hn.eventually_ge_atTop (a+‖y‖)] with n h
  linarith only [h,norm_sub_norm_le (X n) y]

/-- Changing the origin by y preserves the limiting angular vector,
rescales the radius by 1+o(1), and shifts its phase by −⟪q,y⟫. -/
theorem shifted_frame {X : ℕ → ℂ} (y q : ℂ) (hn : Tendsto (fun n => ‖X n‖) atTop atTop)
    (hq : ‖q‖ = 1) (hd : Tendsto (fun n => angularUnit (X n)) atTop (𝓝 q)) :
    Tendsto (fun n => ‖X n-y‖/‖X n‖) atTop (𝓝 1) ∧
    Tendsto (fun n => angularUnit (X n-y)) atTop (𝓝 q) ∧
    Tendsto (fun n => ‖X n-y‖ - ‖X n‖) atTop (𝓝 (-⟪q,y⟫_ℝ)) := by
  let a (n : ℕ) := ‖X n‖
  let b (n : ℕ) := ‖X n-y‖
  let d (n : ℕ) := angularUnit (X n)
  have inv : Tendsto (fun n => (a n)⁻¹) atTop (𝓝 0) := tendsto_inv_atTop_zero.comp hn
  have invC : Tendsto (fun n => (((a n)⁻¹:ℝ):ℂ)) atTop (𝓝 0) := by
    simpa only [Function.comp_def,Complex.ofReal_zero] using Complex.continuous_ofReal.continuousAt.tendsto.comp inv
  have yp : Tendsto (fun n => y/(a n:ℂ)) atTop (𝓝 0) := by
    simpa [div_eq_mul_inv] using (tendsto_const_nhds (x:=y)).mul invC
  have vector : Tendsto (fun n => (X n-y)/(a n:ℂ)) atTop (𝓝 q) := by
    have e := hd.sub yp
    simpa only [sub_zero,sub_div,d,a,angularUnit] using e
  have rat : Tendsto (fun n => b n/a n) atTop (𝓝 1) := by
    simpa only [b,a,norm_div,Complex.norm_real,Real.norm_of_nonneg (norm_nonneg _),hq] using vector.norm
  have ratC : Tendsto (fun n => ((b n/a n:ℝ):ℂ)) atTop (𝓝 1) := by
    simpa only [Function.comp_def,Complex.ofReal_one] using Complex.continuous_ofReal.continuousAt.tendsto.comp rat
  have dir : Tendsto (fun n => angularUnit (X n-y)) atTop (𝓝 q) := by
    have e := vector.div ratC one_ne_zero
    rw [div_one] at e
    apply e.congr'
    filter_upwards [hn.eventually_gt_atTop 0] with n h
    have ne : (a n:ℂ) ≠ 0 := by exact_mod_cast h.ne'
    dsimp only [angularUnit,b,Pi.div_apply]
    push_cast
    field_simp
  have dos (n : ℕ) : b n^2-a n^2 = ‖y‖^2-2*⟪X n,y⟫_ℝ := by
    change ‖X n-y‖^2 - ‖X n‖^2 = ‖y‖^2 - 2*⟪X n,y⟫_ℝ
    linarith only [norm_sub_sq_real (X n) y]
  have hp : Tendsto (fun n => ⟪d n,y⟫_ℝ) atTop (𝓝 ⟪q,y⟫_ℝ) := hd.inner tendsto_const_nhds
  have frac := ((inv.const_mul (‖y‖^2)).sub (hp.const_mul 2)).div (rat.add_const 1) (by norm_num)
  have result : Tendsto (fun n => b n-a n) atTop (𝓝 ((‖y‖^2*0 - 2*⟪q,y⟫_ℝ)/(1+1))) := by
    apply frac.congr'
    filter_upwards [hn.eventually_gt_atTop 0] with n h0
    have hA : 0 < a n := h0
    have hB : 0 ≤ b n := norm_nonneg _
    have den : b n/a n + 1 ≠ 0 := by positivity
    have inner' : ⟪d n,y⟫_ℝ = (a n)⁻¹*⟪X n,y⟫_ℝ := by
      change ⟪angularUnit (X n),y⟫_ℝ = _
      rw [←wave_direction_plane,Wave.direction,real_inner_smul_left]
    simp only [Pi.div_apply]
    rw [inner']
    field_simp [hA.ne',den]
    nlinarith only [dos n]
  exact ⟨rat,dir,by convert result using 2; ring⟩

end
end OneWave.DiskGeometry
