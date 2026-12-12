import OneWaveDiskInputs
import OneWaveDiskContinuity
import OneWaveSeparatedAnalytic
import Mathlib.Analysis.InnerProductSpace.Calculus

/-! # Real analyticity outside the isolated disk -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter AddCircle
open scoped Topology BigOperators ContDiff ComplexConjugate
noncomputable section
local instance : Fact (0 < 2*π) := ⟨by positivity⟩

/-- The positive or negative angular series extends jointly holomorphically
near each exterior real radius and each angular phase of norm at most one. -/
theorem HankelAnalytic.analytic_series {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    (c : ℕ → ℂ) (hc : Summable c) {t r : ℝ} {q : ℂ} (ht : 0 < t)
    (hr : t < r) (hq : ‖q‖ ≤ 1) :
    AnalyticAt ℂ (fun p : ℂ × ℂ => ∑' n, (c n*(H (n+1) p.1/H (n+1) t))*p.2^(n+1)) (r,q) := by
  let m := (t+r)/2
  have tm : t < m := by dsimp [m]; linarith
  have mr : m < r := by dsimp [m]; linarith
  let s := (1+m/t)/2
  have s₁ : 1 < s := by
    have : 1 < m/t := (lt_div_iff₀ ht).mpr (by simpa using tm)
    dsimp [s]; linarith only [this]
  have sm : s*t ≤ m := by
    have e : s*t = (t+m)/2 := by dsimp [s]; field_simp
    rw [e]; linarith only [tm]
  let A := (1+s)/2
  have a₁ : 1 < A := by dsimp [A]; linarith only [s₁]
  have as' : A < s := by dsimp [A]; linarith only [s₁]
  let D := closedBall (r:ℂ) (r-m)
  have inD {z : ℂ} (hz : z ∈ D) : m ≤ z.re := by
    have rle : r-z.re ≤ ‖(r:ℂ)-z‖ := (le_abs_self (r-z.re)).trans (by
      rw [←Complex.ofReal_re r,←Complex.sub_re]
      exact Complex.abs_re_le_norm _)
    have E : ‖(r:ℂ)-z‖ ≤ r-m := by
      rw [norm_sub_rev]; exact mem_closedBall.mp hz
    linarith only [rle,E]
  have subsetD : D ⊆ {z : ℂ | 0 < z.re} := fun z hz => (ht.trans tm).trans_le (inD hz)
  obtain ⟨C,hC,bound⟩ := h.compact_ratio D (isCompact_closedBall ..) subsetD t ht
  let f (n : ℕ) (z : ℂ) := c n*(H (n+1) z/H (n+1) t)*(s:ℂ)^(n+1)
  let g (n : ℕ) (z : ℂ) := (z/(s:ℂ))^(n+1)
  have b : 0 < s := zero_lt_one.trans s₁
  have bs : (s:ℂ) ≠ 0 := by exact_mod_cast b.ne'
  have geom : Summable (fun n : ℕ => (A/s)^(n+1)) := (summable_nat_add_iff 1).mpr
    (summable_geometric_of_lt_one (div_nonneg (zero_le_one.trans a₁.le) b.le) ((div_lt_one b).mpr as'))
  have af (n : ℕ) : DifferentiableOn ℂ (f n) (ball (r:ℂ) (r-m)) :=
    ((((h.analytic _).differentiableOn.mono (ball_subset_closedBall.trans subsetD)).div_const _).const_mul _).mul_const _
  have ag (n : ℕ) : DifferentiableOn ℂ (g n) (ball (0:ℂ) A) :=
    (differentiableOn_id.div_const _).pow _
  have bf (n : ℕ) (z : ℂ) (hz : z ∈ ball (r:ℂ) (r-m)) : ‖f n z‖ ≤ ‖c n‖*C := by
    have hzD := ball_subset_closedBall hz
    have mz : m ≤ ‖z‖ := (inD hzD).trans ((le_abs_self _).trans (Complex.abs_re_le_norm _))
    have zn : 0 < ‖z‖ := (ht.trans tm).trans_le mz
    have frac : t/‖z‖*s ≤ 1 := by
      rw [div_mul_eq_mul_div,div_le_one zn,mul_comm]; exact sm.trans mz
    dsimp only [f]
    rw [norm_mul,norm_mul,norm_pow,Complex.norm_real,Real.norm_of_nonneg b.le,mul_assoc]
    apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
    apply (mul_le_mul_of_nonneg_right (bound _ _ hzD) (pow_nonneg b.le _)).trans
    rw [mul_assoc,←mul_pow]
    exact mul_le_of_le_one_right hC (pow_le_one₀ (by positivity) frac)
  have bg (n : ℕ) (z : ℂ) (hz : z ∈ ball (0:ℂ) A) : ‖g n z‖ ≤ (A/s)^(n+1) := by
    dsimp only [g]; rw [norm_pow,norm_div,Complex.norm_real,Real.norm_of_nonneg b.le]
    exact pow_le_pow_left₀ (by positivity) (div_le_div_of_nonneg_right (mem_ball_zero_iff.mp hz).le b.le) _
  have res := analyticAt_separated_tsum f g isOpen_ball isOpen_ball (hc.norm.mul_right C) geom af ag bf bg
    (mem_ball_self (sub_pos.mpr mr)) (mem_ball_zero_iff.mpr (hq.trans_lt a₁))
  apply res.congr
  apply Eventually.of_forall
  intro p
  apply tsum_congr
  intro n
  dsimp only [f,g]
  rw [div_pow]
  field_simp

theorem HankelAnalytic.real_continuous {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H) (n : ℕ) :
    ContinuousOn (fun r : ℝ => H n r) (Ioi 0) := fun r hr =>
  ((h.analytic n (r:ℂ) hr).continuousAt.comp
    (f:=Complex.ofReal) Complex.continuous_ofReal.continuousAt).continuousWithinAt

theorem HankelAnalytic.real_bound {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    {t T : ℝ} (ht : 0 < t) :
    ∃ C ≥ 0, ∀ n : ℕ, ∀ R ∈ Icc t T, ‖H n R/H n t‖ ≤ C := by
  let S := Complex.ofReal '' Icc t T
  have subs : S ⊆ {z : ℂ | 0 < z.re} := by rintro _ ⟨r,hr,rfl⟩; exact ht.trans_le hr.1
  obtain ⟨C,hC,b⟩ := h.compact_ratio S (isCompact_Icc.image Complex.continuous_ofReal) subs t ht
  refine ⟨C,hC,?_⟩
  intro n R hR
  have p := b n _ (mem_image_of_mem Complex.ofReal hR)
  rw [Complex.norm_real,Real.norm_of_nonneg (ht.le.trans hR.1)] at p
  exact p.trans (mul_le_of_le_one_right hC (pow_le_one₀ (div_nonneg ht.le (ht.le.trans hR.1)) ((div_le_one (ht.trans_le hR.1)).mpr hR.1)))

/-- Angular unit vector expressed without a branch of the argument. -/
def angularUnit (z : ℂ) : ℂ := z / (‖z‖:ℝ)

theorem angularUnit_norm {z : ℂ} (h : z ≠ 0) : ‖angularUnit z‖ = 1 := by
  rw [angularUnit,norm_div,Complex.norm_real,Real.norm_of_nonneg (norm_nonneg _),div_self (norm_ne_zero_iff.mpr h)]

theorem angularUnit_fourier {z : ℂ} (h : z ≠ 0) (j : ℕ) :
    fourier (j:ℤ) (z.arg:Angle) = (angularUnit z)^j := by
  induction j with
  | zero => rw [Nat.cast_zero,fourier_zero,pow_zero]
  | succ j ih =>
    rw [Nat.cast_succ,fourier_add,ih,pow_succ]
    congr 1
    refine (@fourier_coe_apply (2*π) 1 z.arg).trans ?_
    have p : (π:ℂ) ≠ 0 := by exact_mod_cast pi_pos.ne'
    rw [show 2*(π:ℂ)*Complex.I*↑(1:ℤ)*(z.arg:ℂ)/((2*π:ℝ):ℂ) = (z.arg:ℂ)*Complex.I by
      push_cast; field_simp]
    apply (eq_div_iff _).mpr
    · rw [mul_comm,Complex.norm_mul_exp_arg_mul_I]
    · exact_mod_cast norm_ne_zero_iff.mpr h

theorem angularUnit_analytic {z : ℂ} (h : z ≠ 0) : AnalyticAt ℝ angularUnit z := by
  have hn : AnalyticAt ℝ (fun w : ℂ => ‖w‖) z := (contDiffAt_norm ℝ h).analyticAt
  exact analyticAt_id.div ((Complex.ofRealCLM.analyticAt _).comp (f:=fun w : ℂ => ‖w‖) hn)
    (by exact_mod_cast norm_ne_zero_iff.mpr h)

private theorem radial_series_summable {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    (c : ℕ → ℂ) (hc : Summable c) {t R : ℝ} (ht : 0 < t) (hr : t ≤ R)
    {q : ℂ} (hq : ‖q‖ ≤ 1) :
    Summable (fun n : ℕ => (c n*(H (n+1) R/H (n+1) t))*q^(n+1)) := by
  obtain ⟨C,_,bound⟩ := h.real_bound (T:=R) ht
  apply (hc.norm.mul_right C).of_norm_bounded
  intro n
  rw [norm_mul,norm_pow,norm_mul]
  exact (mul_le_of_le_one_right (by positivity) (pow_le_one₀ (norm_nonneg q) hq)).trans
    (mul_le_mul_of_nonneg_left (bound _ _ ⟨hr,le_rfl⟩) (norm_nonneg _))

/-- The actual separated disk field is real analytic throughout the open
physical exterior, including angular points on the cut of complex argument. -/
theorem HankelAnalytic.diskScatter_analytic {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    (g : C(Angle,ℂ)) (d : Disk) (ht : 0 < d.radius) (hs : Summable (fourierCoeff g)) :
    AnalyticOnNhd ℝ (diskScatter (fun n (r:ℝ) => H n r) g d) (closedBall d.center d.radius)ᶜ := by
  intro x hx
  let R (z : ℂ) := dist z d.center
  let Q (z : ℂ) := angularUnit (z - d.center)
  let bp (n : ℕ) := fourierCoeff g ((n:ℤ)+1)
  let bm (n : ℕ) := fourierCoeff g (-((n:ℤ)+1))
  have hp : Summable bp := hs.comp_injective (fun i j (eq : (i:ℤ)+1=(j:ℤ)+1) => by omega)
  have hm : Summable bm := hs.comp_injective (fun i j (eq : -((i:ℤ)+1)= -((j:ℤ)+1)) => by omega)
  have hr : d.radius < R x := lt_of_not_ge hx
  have hh : x-d.center ≠ 0 := sub_ne_zero.mpr (dist_pos.mp (ht.trans hr))
  have delta : AnalyticAt ℝ (fun z : ℂ => z-d.center) x := analyticAt_id.sub analyticAt_const
  have ra : AnalyticAt ℝ (fun z : ℂ => (R z:ℂ)) x :=
    (Complex.ofRealCLM.analyticAt _).comp (f:=R)
      (((contDiffAt_norm ℝ hh).analyticAt).comp (f:=fun z : ℂ => z-d.center) delta)
  have qa : AnalyticAt ℝ Q x := (angularUnit_analytic hh).comp (f:=fun z : ℂ => z-d.center) delta
  have qq : ‖Q x‖ = 1 := angularUnit_norm hh
  let S (c : ℕ → ℂ) (p : ℂ × ℂ) := ∑' n, (c n*(H (n+1) p.1/H (n+1) d.radius))*p.2^(n+1)
  have ap : AnalyticAt ℝ (fun z => S bp (R z,Q z)) x :=
    ((h.analytic_series bp hp ht hr qq.le).restrictScalars).comp₂
      (f:=fun z => (R z:ℂ)) (g:=Q) ra qa
  have qcon : ‖conj (Q x)‖ ≤ 1 := by rw [Complex.norm_conj,qq]
  have am : AnalyticAt ℝ (fun z => S bm (R z,conj (Q z))) x :=
    ((h.analytic_series bm hm ht hr qcon).restrictScalars).comp₂
      (f:=fun z => (R z:ℂ)) (g:=fun z => conj (Q z)) ra
      (((Complex.conjCLE : ℂ →L[ℝ] ℂ).analyticAt _).comp (f:=Q) qa)
  have zeroPart : AnalyticAt ℝ (fun z => -fourierCoeff g 0*(H 0 (R z)/H 0 d.radius)) x :=
    analyticAt_const.mul ((((h.analytic _ _ (ht.trans hr)).restrictScalars).comp
      (f:=fun z => (R z:ℂ)) ra).div analyticAt_const (h.nonzero _ _ ht))
  apply (zeroPart.sub (ap.add am)).congr
  filter_upwards [isClosed_closedBall.isOpen_compl.mem_nhds hx] with z hz
  have hr' : d.radius < R z := lt_of_not_ge hz
  have hn : z-d.center ≠ 0 := sub_ne_zero.mpr (dist_pos.mp (ht.trans hr'))
  have qn : ‖Q z‖ ≤ 1 := (angularUnit_norm hn).le
  have qnc : ‖conj (Q z)‖ ≤ 1 := (Complex.norm_conj _).le.trans qn
  have sp := radial_series_summable h bp hp ht hr'.le qn
  have sm := radial_series_summable h bm hm ht hr'.le qnc
  change _ - (S bp _ + S bm _) = _ + ∑' n, pairTerm _ g d.radius (R z) ((z-d.center).arg:Angle) n
  unfold S
  rw [←sp.tsum_add sm,sub_eq_add_neg,←tsum_neg]
  congr 1
  apply tsum_congr
  intro n
  have ph : fourier ((n:ℤ)+1) ((z-d.center).arg:Angle) = Q z ^ (n+1) := by
    simpa only [Nat.cast_add,Nat.cast_one] using angularUnit_fourier hn (n+1)
  dsimp only [bp,bm,pairTerm]
  rw [fourier_neg,ph,map_pow]
  ring

end
end OneWave.DiskGeometry
