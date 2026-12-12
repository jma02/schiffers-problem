import OneWaveDiskBounds

/-! # Isolated-disk monopoles and the circular Born approximation -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter MeasureTheory
open scoped Topology BigOperators
noncomputable section

def incidentPhase (a : ℝ) (y : ℂ) : ℂ :=
  Complex.exp ((-(cos a*y.re + sin a*y.im) : ℝ) * Complex.I)

theorem incidentPhase_polar (a R θ : ℝ) : incidentPhase a (polar R θ) =
    Complex.exp (((R*(-cos (θ-a))) : ℝ)*Complex.I) := by
  unfold incidentPhase
  rw [show -(cos a*(polar R θ).re + sin a*(polar R θ).im) = R*(-cos (θ-a)) by dsimp [polar]; rw [cos_sub]; ring]

/-- Fixed compact observation region, recording the angular illumination,
the translated outgoing Hankel factor, and the restriction of the isolated
disk solution to this region. -/
structure Probe (U Y : Type*) [NormedAddCommGroup U] [NormedSpace ℝ U]
    [NormedAddCommGroup Y] [NormedSpace ℝ Y] where
  kernel : ℝ → Y
  continuous_kernel : Continuous kernel
  hankel : ℂ → Y
  emit : Disk → U →L[ℝ] Y

variable {U Y : Type*} [NormedAddCommGroup U] [NormedSpace ℝ U]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y] [NormedSpace ℂ Y] [IsScalarTower ℝ ℂ Y] [CompleteSpace Y]

/-- The scalar radial disk coefficient. Only its small-radius expansion is
used, independently of the probe, location, density, or number of rings. -/
def ScalarExpansion (amp : ℝ → ℂ) := ∃ M ≥ 0, ∃ τ > 0, ∀ t > 0, t < τ →
  ‖amp t - (-Complex.I)*(π/(2*log (1/t)):ℝ)‖ ≤ M * ((log (1/t))⁻¹)^2

/-- Single-disk input before any angular summation: higher-mode remainder,
Hankel decay, and its translated first-order expansion at a fixed compact
probe. These are estimates for every direction and every bounded radial shift. -/
def Probe.Expansion (P : Probe U Y) (a : ℝ) (κ : ℂ) (inc : ℂ → U) (amp : ℝ → ℂ) :=
  ∀ W : ℝ, ∃ C ≥ 1, ∃ τ > 0, ∀ᶠ n : ℕ in atTop, ∀ s ∈ Icc (0:ℝ) W, ∀ θ : ℝ,
    let y := polar ((n:ℝ)+s) θ
    (∀ t > 0, t < τ → ‖P.emit ⟨y,t⟩ (inc y) - (amp t * incidentPhase a y) • P.hankel y‖
        ≤ C*t^2/sqrt n) ∧
    ‖P.hankel y‖ ≤ C/sqrt n ∧
    ‖P.hankel y - ((κ/(sqrt n : ℝ))*Complex.exp (((n:ℝ)+s : ℝ)*Complex.I)) • P.kernel θ‖
        ≤ C/((n:ℝ)*sqrt n)

theorem Probe.born_limit (P : Probe U Y) {a : ℝ} {κ : ℂ} {g : ℝ → ℂ}
    (hg : Density.SupportedInside a (a+2*π) g) (hκ : κ ≠ 0) (v : Layout a g κ)
    {inc : ℂ → U} {amp : ℝ → ℂ} (scalar : ScalarExpansion amp)
    (probe : P.Expansion a κ inc amp) {m : ℕ} (hm : 0 < m) :
    Tendsto (fun n => ∑ j : Fin n, if g (θ a n j) = 0 then 0 else
      P.emit (v.site m n j) (inc (v.center n j))) atTop
      (𝓝 ((1/(m:ℝ)) • (⨍ t in Icc a (a+2*π), g t • P.kernel t))) := by
  classical
  obtain ⟨M,hM,τ,hτ,ha⟩ := scalar
  obtain ⟨C,hC,τ',hτ',hc⟩ := probe v.bound
  obtain ⟨B,hB,hstrength⟩ := v.strength_bound hg hκ
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hm₀ := zero_lt_one.trans_le hm'
  have hsmall := v.small_radii hm hκ (hstrength _ hm) (lt_min hτ hτ')
  let f (n j : ℕ) := if hj : j < n then
    P.emit (v.site m n ⟨j,hj⟩) (inc (v.center n ⟨j,hj⟩)) else 0
  let Q := π * B
  let E := C*B^2 + (M*B^2)*C + Q*C
  have hB' := zero_le_one.trans hB
  have hC' := zero_le_one.trans hC
  have hQ : 0 ≤ Q := mul_nonneg pi_pos.le hB'
  have hE : 0 ≤ E := by dsimp [E]; positivity
  have lim := SingleRing.herglotz_ring_limit hg.1.continuous P.continuous_kernel
    (show a < a+2*π by linarith [pi_pos]) m f hE ?_
  · apply lim.congr
    intro n
    simp only [Finset.sum_filter]
    rw [← Fin.sum_univ_eq_sum_range (fun j => if g (SingleRing.angle a (a+2*π) n j) ≠ 0 then f n j else 0) n]
    apply Finset.sum_congr rfl
    intro j _
    by_cases h : g (θ a n j) = 0
    · simp [θ] at h; simp [θ,h]
    · simp [θ] at h; simp [θ,h,f,j.isLt]
  filter_upwards [hc,hsmall] with n hn small j hj active
  let i : Fin n := ⟨j,hj⟩
  let φ := θ a n i
  let y := v.center n i
  let t := (v.site m n i).radius
  let R := (n:ℝ)+v.shift n i
  let α := ‖g φ‖/‖κ‖
  have act : g φ ≠ 0 := active
  have hn' : 1 ≤ (n:ℝ) := by exact_mod_cast i.pos
  have hn₀ := zero_lt_one.trans_le hn'
  have hs := one_le_sqrt.mpr hn'
  have hs₀ := zero_lt_one.trans_le hs
  have hstr := hstrength m hm n i act
  have ⟨ht,ht1,logt,_⟩ := v.radii hm i hκ act
  change π/(2*log (1/t)) = α/(m*sqrt n) at logt
  have htlog : 0 < log (1/t) := log_pos (by rw [lt_div_iff₀ ht]; simpa using ht1)
  have hlog : (log (1/t))⁻¹ ≤ B/sqrt n := by
    apply le_trans _ (div_le_div_of_nonneg_left hB' hs₀ (le_mul_of_one_le_left hs₀.le hm'))
    change (log (1/t))⁻¹+t^2 ≤ _ at hstr
    linarith only [hstr,sq_nonneg t]
  have hlog₂ := pow_le_pow_left₀ (inv_nonneg.mpr htlog.le) hlog 2
  have sB : (B/sqrt n)^2 = B^2/n := by rw [div_pow,sq_sqrt hn₀.le]
  rw [sB] at hlog₂
  have tr : t ≤ (log (1/t))⁻¹ := by
    apply (le_inv_comm₀ ht htlog).mpr
    have h := Real.add_one_le_exp (log (1/t))
    rw [exp_log (one_div_pos.mpr ht),one_div] at h
    change log (1/t) ≤ t⁻¹
    rw [one_div]
    linarith only [h]
  have tr₂ := (pow_le_pow_left₀ ht.le tr 2).trans hlog₂
  have hp := hn (v.shift n i) ⟨v.shift_nonneg ..,v.shift_le ..⟩ φ
  have op := hp.1 t ht ((small i act).trans_le (min_le_right ..))
  let phase := incidentPhase a y
  let z₀ := ((-Complex.I)*(π/(2*log (1/t)):ℝ))*phase
  let Z := (κ/(sqrt n : ℝ))*Complex.exp ((R:ℂ)*Complex.I)
  have phase_norm : ‖phase‖ = 1 := Complex.norm_exp_ofReal_mul_I _
  have delta : ‖amp t*phase - z₀‖ ≤ (M*B^2)/(n:ℝ) := by
    dsimp only [z₀]; rw [← sub_mul,norm_mul,phase_norm,mul_one]
    exact (ha t ht ((small i act).trans_le (min_le_left ..))).trans
      ((mul_le_mul_of_nonneg_left hlog₂ hM).trans_eq (by ring))
  have zbound : ‖z₀‖ ≤ Q := by
    simp only [z₀,norm_mul,norm_neg,Complex.norm_I,one_mul,phase_norm,mul_one,Complex.norm_real,
      Real.norm_of_nonneg (div_nonneg pi_pos.le (by positivity : 0 ≤ 2*log (1/t)))]
    have hh := mul_le_mul_of_nonneg_left (hlog.trans (div_le_self hB' hs)) (show 0 ≤ π/2 by positivity)
    dsimp [Q]
    rw [show π/(2*log (1/t)) = (π/2)*(log (1/t))⁻¹ by ring]
    linarith only [hh,mul_nonneg pi_pos.le hB']
  have leading : z₀*Z = (g φ)/((m:ℝ)*(n:ℝ)) := by
    have hpφ : phase = Complex.exp (((R*(-cos (φ-a)) : ℝ):ℂ)*Complex.I) := incidentPhase_polar a R φ
    have coeff : -Complex.I * (π/(2*log (1/t)):ℝ) =
        (-Complex.I*(α:ℂ))/((m:ℝ)*(sqrt n:ℝ)) := by
      rw [logt]; push_cast; ring
    dsimp only [z₀,Z]
    rw [hpφ,coeff]
    apply SingleRing.leading_coefficient hm₀ hn₀ (dω := -cos (φ-a))
    simpa only [sub_eq_add_neg] using v.tuned n i act
  have mode : ‖P.emit (v.site m n i) (inc y) - (amp t*phase) • P.hankel y‖ ≤ (C*B^2)/((n:ℝ)*sqrt n) :=
    op.trans ((div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left tr₂ hC') hs₀.le).trans_eq (by ring))
  have est := SingleRing.disk_product_remainder mode delta hp.2.1 zbound hp.2.2
  rw [← mul_smul, leading] at est
  change ‖f n j - ((1/(m:ℝ))*(1/(n:ℝ))) • (g φ • P.kernel φ)‖ ≤ _
  simp only [f,dif_pos hj]
  rw [← IsScalarTower.algebraMap_smul ℂ ((1/(m:ℝ))*(1/(n:ℝ))),← mul_smul]
  have coeff : (algebraMap ℝ ℂ ((1/(m:ℝ))*(1/(n:ℝ))))*(g φ) = g φ/((m:ℝ)*(n:ℝ)) := by
    push_cast; simp [div_eq_mul_inv]; ring
  rw [coeff]
  exact est

end
end OneWave.DiskGeometry
