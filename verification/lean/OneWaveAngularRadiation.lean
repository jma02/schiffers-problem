import OneWaveAngularField
import Mathlib.Analysis.Normed.Group.Tannery
import Mathlib.Analysis.Calculus.SmoothSeries

/-! # Sommerfeld radiation of the translated full outgoing angular series -/

namespace OneWave.DiskGeometry
open Real Filter Metric Set Schiffer InnerProductSpace
open scoped Topology RealInnerProductSpace ComplexConjugate BigOperators
noncomputable section

private theorem cis_add (a b : ℝ) : cis (a+b) = cis a * cis b := by
  simp [cis,add_mul,Complex.exp_add]

private theorem continuous_cis : Continuous cis :=
  Complex.continuous_exp.comp (Complex.continuous_ofReal.mul continuous_const)

theorem RadialAsymptotic.demodulated {G : ℝ → ℂ} {K : ℂ} (h : RadialAsymptotic G K) :
    Tendsto (fun r : ℝ => (sqrt r:ℂ)*cis (-r)*G r) atTop (𝓝 K) := by
  obtain ⟨A,hA,r₀,err⟩ := h
  apply tendsto_sub_nhds_zero_iff.mp
  apply tendsto_zero_iff_norm_tendsto_zero.mpr
  have decay : Tendsto (fun r : ℝ => A/r) atTop (𝓝 0) := by
    simpa [div_eq_mul_inv] using (tendsto_const_nhds (x:=A)).mul tendsto_inv_atTop_zero
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) _ decay
  filter_upwards [eventually_ge_atTop r₀,eventually_gt_atTop (0:ℝ)] with r hr hr'
  have S := sqrt_pos.mpr hr'
  have sc : (sqrt r:ℂ) ≠ 0 := by exact_mod_cast S.ne'
  have cancel : cis (-r)*cis r = 1 := by rw [←cis_add,neg_add_cancel]; simp [cis]
  have z : (sqrt r:ℂ)*cis (-r)*(K/(sqrt r:ℝ)*cis r) = K := by
    field_simp
    linear_combination K*cancel
  change ‖(sqrt r:ℂ)*cis (-r)*G r-K‖ ≤ _
  rw [←z,←mul_sub,norm_mul,norm_mul,cis_norm,mul_one,Complex.norm_real,Real.norm_of_nonneg S.le]
  exact ((mul_le_mul_of_nonneg_left (err r hr) S.le).trans_eq (by field_simp))

/-- The unit-radius far-field coefficient of the signed kth cylindrical wave. -/
def cylindricalPattern (κ : ℂ) (k : ℤ) (q : ℂ) := κ*((-Complex.I)*q)^k

private theorem norm_pattern {κ q : ℂ} (k : ℤ) (hq : ‖q‖=1) : ‖cylindricalPattern κ k q‖=‖κ‖ := by
  simp [cylindricalPattern,norm_zpow,hq]

private theorem shifted_radial_limit {G : ℝ → ℂ} {K : ℂ} (h : RadialAsymptotic G K)
    (y q : ℂ) {X : ℕ → ℂ} (hn : Tendsto (fun n => ‖X n‖) atTop atTop)
    (hq : ‖q‖=1) (hd : Tendsto (fun n => angularUnit (X n)) atTop (𝓝 q)) :
    Tendsto (fun n => (sqrt ‖X n‖:ℂ)*cis (-‖X n‖)*G ‖X n-y‖) atTop (𝓝 (cis (-⟪q,y⟫_ℝ)*K)) := by
  let a (n : ℕ) := ‖X n‖
  let b (n : ℕ) := ‖X n-y‖
  obtain ⟨rat,_,phase⟩ := shifted_frame y q hn hq hd
  have root : Tendsto (fun n => sqrt (b n)/sqrt (a n)) atTop (𝓝 1) := by
    have h := Real.continuous_sqrt.continuousAt.tendsto.comp rat
    simpa only [Function.comp_def,sqrt_div (norm_nonneg _),sqrt_one,a,b] using h
  have root' : Tendsto (fun n => (sqrt (a n):ℂ)/(sqrt (b n):ℂ)) atTop (𝓝 1) := by
    have rr := root.inv₀ one_ne_zero
    simpa [Function.comp_def] using Complex.continuous_ofReal.continuousAt.tendsto.comp rr
  have wave := h.demodulated.comp (shifted_distance_atTop y hn)
  have combined := (root'.mul (continuous_cis.continuousAt.tendsto.comp phase)).mul wave
  rw [one_mul] at combined
  apply combined.congr'
  filter_upwards [(shifted_distance_atTop y hn).eventually_gt_atTop 0] with n hB
  have B : (sqrt (b n):ℂ) ≠ 0 := by exact_mod_cast (sqrt_pos.mpr hB).ne'
  change (sqrt (a n):ℂ)/(sqrt (b n):ℂ)*cis (b n-a n)*((sqrt (b n):ℂ)*cis (-b n)*G (b n)) =
    (sqrt (a n):ℂ)*cis (-a n)*G (b n)
  have e : cis (b n-a n)*cis (-b n) = cis (-a n) := by rw [←cis_add]; congr 1; ring
  field_simp
  linear_combination ((sqrt (a n):ℂ)*G (b n))*e

/-- On a convergent observation direction, translation changes only the far
phase. The angular order includes both signs. -/
theorem HankelOutgoing.signed_frame {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (k : ℤ) (y q : ℂ) {X : ℕ → ℂ} (hn : Tendsto (fun n => ‖X n‖) atTop atTop)
    (hq : ‖q‖=1) (hd : Tendsto (fun n => angularUnit (X n)) atTop (𝓝 q)) :
    Tendsto (fun n => (sqrt ‖X n‖:ℂ)*cis (-‖X n‖)*signedCylindrical H k (X n-y))
      atTop (𝓝 (cis (-⟪q,y⟫_ℝ)*cylindricalPattern κ k q)) := by
  have du := (shifted_frame y q hn hq hd).2.1
  cases k with
  | ofNat j =>
    have pn : cylindricalPattern κ (Int.ofNat j) q = κ*((-Complex.I)*q)^j := by
      exact congrArg (κ*·) (zpow_natCast _ j)
    rw [pn]
    have E := (shifted_radial_limit (h.asymptotic_order j) y q hn hq hd).mul (du.pow j)
    simpa only [signedCylindrical,cylindrical_eq_phase,mul_pow,
      mul_assoc,mul_left_comm,mul_comm] using E
  | negSucc j =>
    have dc := Complex.continuous_conj.continuousAt.tendsto.comp du
    have E := ((shifted_radial_limit (h.asymptotic_order (j+1)) y q hn hq hd).mul (dc.pow (j+1))).const_mul ((-1:ℂ)^(j+1))
    have conjq (z : ℂ) : angularUnit (conj z) = conj (angularUnit z) := by simp [angularUnit]
    have ph : ((-Complex.I)*q)⁻¹ = (-1:ℂ)*(-Complex.I)*conj q := by
      rw [mul_inv,Complex.inv_eq_conj hq]; simp
    have pat : cylindricalPattern κ (Int.negSucc j) q =
        (-1:ℂ)^(j+1)*(((-Complex.I)^(j+1)*κ)*(conj q)^(j+1)) := by
      change κ*((-Complex.I)*q)^(-((j+1:ℕ):ℤ)) = _
      rw [zpow_neg,zpow_natCast,←inv_pow,ph,mul_pow,mul_pow]; ring
    rw [pat]
    simpa only [signedCylindrical,lowerCylindrical,cylindrical_eq_phase,Complex.norm_conj,conjq,
      Pi.pow_apply,Function.comp_apply,mul_assoc,mul_left_comm,mul_comm] using E

/-- The common demodulating factor in the two-dimensional far field. -/
def farScale (z : ℂ) := (sqrt ‖z‖:ℂ)*cis (-‖z‖)

theorem farScale_norm (z : ℂ) : ‖farScale z‖ = sqrt ‖z‖ := by
  rw [farScale,norm_mul,cis_norm,mul_one,Complex.norm_real,Real.norm_of_nonneg (sqrt_nonneg _)]

private theorem pattern_rec (κ : ℂ) (k : ℤ) {q : ℂ} (hq : ‖q‖=1) :
    (q*cylindricalPattern κ (k-1) q - conj q*cylindricalPattern κ (k+1) q)/2 =
      Complex.I*cylindricalPattern κ k q := by
  let w := (-Complex.I)*q
  have nq : q ≠ 0 := norm_pos_iff.mp (hq.symm ▸ zero_lt_one)
  have nw : w ≠ 0 := mul_ne_zero (neg_ne_zero.mpr Complex.I_ne_zero) nq
  have a : q/w = Complex.I := by dsimp [w]; field_simp; simp [Complex.I_sq]
  have b : conj q*w = -Complex.I := by dsimp [w]; rw [←Complex.inv_eq_conj hq]; field_simp
  change (q*(κ*w^(k-1)) - conj q*(κ*w^(k+1)))/2 = Complex.I*(κ*w^k)
  rw [zpow_sub₀ nw,zpow_add₀ nw,zpow_one]
  calc
    _ = ((q/w)*(κ*w^k) - (conj q*w)*(κ*w^k))/2 := by ring
    _ = _ := by rw [a,b]; ring

theorem HankelOutgoing.angularTerm_derivative {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (t : ℝ) (c : ℤ → ℂ) (y : ℂ) (k : ℤ) {x : ℂ} (hx : x ≠ y) (v : ℂ) :
    fderiv ℝ (angularTerm H t c y k) x v = (c k/signedRadial H k t) *
      ((v*signedCylindrical H (k-1) (x-y)-conj v*signedCylindrical H (k+1) (x-y))/2) := by
  have z := (h.signed_analytic k (sub_ne_zero.mpr hx)).differentiableAt.hasFDerivAt.comp x
    ((hasFDerivAt_id (𝕜:=ℝ) x).sub_const y)
  have d := z.const_mul (c k/signedRadial H k t)
  refine (congrArg (fun L : ℂ →L[ℝ] ℂ => L v) d.fderiv).trans ?_
  simp only [ContinuousLinearMap.smul_apply,ContinuousLinearMap.comp_apply,ContinuousLinearMap.id_apply,smul_eq_mul]
  rw [h.dir_signed _ (sub_ne_zero.mpr hx)]

theorem HankelOutgoing.term_frame {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (t : ℝ) (c : ℤ → ℂ) (k : ℤ) (y q : ℂ) {X : ℕ → ℂ} (hn : Tendsto (fun n => ‖X n‖) atTop atTop)
    (hq : ‖q‖=1) (hd : Tendsto (fun n => angularUnit (X n)) atTop (𝓝 q)) :
    let v := c k/signedRadial H k t * (cis (-⟪q,y⟫_ℝ)*cylindricalPattern κ k q)
    Tendsto (fun n => farScale (X n)*angularTerm H t c y k (X n)) atTop (𝓝 v) ∧
      Tendsto (fun n => farScale (X n)*fderiv ℝ (angularTerm H t c y k) (X n) (angularUnit (X n)))
        atTop (𝓝 (Complex.I*v)) := by
  constructor
  · simpa only [farScale,angularTerm,mul_assoc,mul_comm,mul_left_comm] using
      (h.signed_frame k y q hn hq hd).const_mul (c k/signedRadial H k t)
  · have M := hd.mul (h.signed_frame (k-1) y q hn hq hd)
    have P := (Complex.continuous_conj.continuousAt.tendsto.comp hd).mul (h.signed_frame (k+1) y q hn hq hd)
    have lim := ((M.sub P).div_const 2).const_mul (c k/signedRadial H k t)
    have form := pattern_rec κ k hq
    have result : (c k/signedRadial H k t)*
        ((q*(cis (-⟪q,y⟫_ℝ)*cylindricalPattern κ (k-1) q)-
          conj q*(cis (-⟪q,y⟫_ℝ)*cylindricalPattern κ (k+1) q))/2) =
        Complex.I*(c k/signedRadial H k t*(cis (-⟪q,y⟫_ℝ)*cylindricalPattern κ k q)) := by
      linear_combination (c k/signedRadial H k t*cis (-⟪q,y⟫_ℝ))*form
    rw [result] at lim
    apply lim.congr'
    filter_upwards [(shifted_distance_atTop y hn).eventually_gt_atTop 0] with n hp
    rw [h.angularTerm_derivative _ _ _ _ (sub_ne_zero.mp (norm_pos_iff.mp hp))]
    simp only [Function.comp_apply,farScale]
    ring

theorem HankelOutgoing.far_term_bounds {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    {t : ℝ} (ht : 0 < t) (ht' : t ≤ 1) {δ : ℝ} (hδ : 0 < δ)
    (low : ∀ n : ℕ, δ*(n.factorial:ℝ)/t^(n+1) ≤ ‖H (n+1) t‖) :
    ∃ K ≥ 0, ∀ (c : ℤ → ℂ) (y x : ℂ), 32 ≤ dist x y → ∀ k : ℤ,
      ‖angularTerm H t c y k x‖ ≤ ‖c k‖*(K/sqrt (dist x y)) ∧
        ‖fderiv ℝ (angularTerm H t c y k) x‖ ≤ ‖c k‖*(K/sqrt (dist x y)) := by
  obtain ⟨K,hK,b⟩ := h.far_order_bound ht ht' hδ low
  refine ⟨K,hK,?_⟩
  intro c y x hx k
  let R := dist x y
  let d := ‖H k.natAbs t‖
  have ne : x ≠ y := dist_pos.mp (by linarith only [hx])
  have pos : 0 < d := norm_pos_iff.mpr (h.nonzero _ _ ht)
  have bound (j : ℤ) (hj : j ∈ ({k-1,k,k+1}:Finset ℤ)) :
      ‖signedCylindrical H j (x-y)‖ ≤ (K/sqrt R)*d := by
    rw [norm_signedCylindrical H j (sub_ne_zero.mpr ne)]
    have E := b R hx k j hj
    rw [norm_div] at E
    exact (div_le_iff₀ pos).mp E
  constructor
  · rw [norm_angularTerm _ _ _ _ _ ne]
    exact mul_le_mul_of_nonneg_left (b _ hx k k (by simp)) (norm_nonneg _)
  · apply ContinuousLinearMap.opNorm_le_bound _ (by positivity)
    intro v
    rw [h.angularTerm_derivative _ _ _ _ ne,norm_mul,norm_div,norm_signedRadial,norm_div,show ‖(2:ℂ)‖=2 by norm_num]
    have lower := bound (k-1) (by simp)
    have upper := bound (k+1) (by simp)
    have tri := norm_sub_le (v*signedCylindrical H (k-1) (x-y)) (conj v*signedCylindrical H (k+1) (x-y))
    rw [norm_mul,norm_mul,Complex.norm_conj] at tri
    have mid := tri.trans (add_le_add (mul_le_mul_of_nonneg_left lower (norm_nonneg v))
      (mul_le_mul_of_nonneg_left upper (norm_nonneg v)))
    apply (mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right mid (by norm_num : (0:ℝ) ≤ 2))
      (div_nonneg (norm_nonneg _) pos.le)).trans
    change ‖c k‖/d*((‖v‖*(K/sqrt R*d)+‖v‖*(K/sqrt R*d))/2) ≤ ‖c k‖*(K/sqrt R)*‖v‖
    exact (by field_simp; ring : _ = _).le

theorem HankelAnalytic.term_analytic {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    (t : ℝ) (c : ℤ → ℂ) (y : ℂ) (k : ℤ) {x : ℂ} (hx : x ≠ y) :
    AnalyticAt ℝ (angularTerm H t c y k) x :=
  analyticAt_const.mul ((h.signed_analytic k (sub_ne_zero.mpr hx)).comp
    (f:=fun w : ℂ => w-y) (analyticAt_id.sub analyticAt_const))

private theorem derivative_sum_far {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    {t : ℝ} (ht : 0 < t) (ht' : t ≤ 1) {c : ℤ → ℂ} (hc : Summable c) {y x : ℂ}
    (hx : 33 ≤ dist x y) {K : ℝ} (hK : 0 ≤ K)
    (bound : ∀ z : ℂ, 32 ≤ dist z y → ∀ k, ‖fderiv ℝ (angularTerm H t c y k) z‖ ≤
      ‖c k‖ * (K/sqrt (dist z y))) :
    HasSum (fun k => fderiv ℝ (angularTerm H t c y k) x) (fderiv ℝ (angularField H t c y) x) := by
  let S := ball x 1
  have cent : x ∈ S := mem_ball_self zero_lt_one
  have separated (z : ℂ) (hz : z ∈ S) : 32 ≤ dist z y := by
    have zc := mem_ball.mp hz
    linarith only [hx,zc,dist_triangle_left x y z]
  have major (k : ℤ) (z : ℂ) (hz : z ∈ S) : ‖fderiv ℝ (angularTerm H t c y k) z‖ ≤ ‖c k‖*K := by
    have sep := separated _ hz
    apply (bound z sep k).trans
    apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
    exact div_le_self hK (Real.one_le_sqrt.mpr (by linarith only [sep]))
  have total := (hc.norm.mul_right K).of_norm_bounded (fun k => major k x cent)
  have diff := hasFDerivAt_tsum_of_isPreconnected (hc.norm.mul_right K) isOpen_ball
    (convex_ball x 1).isPreconnected
    (fun k z hz => (h.term_analytic t c y k (dist_pos.mp (by linarith only [separated z hz]))).differentiableAt.hasFDerivAt)
    major cent (h.summable_field ht hc (ht'.trans (by linarith only [hx]))) cent
  exact diff.fderiv.symm ▸ total.hasSum

/-- Absolute summability of the far coefficients for the unit angular
series. This uses a lower bound for positive orders and nonvanishing for zero. -/
private theorem far_coeff_summable {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    {t : ℝ} (ht : 0 < t) (ht' : t ≤ 1) {δ : ℝ} (hδ : 0 < δ)
    (low : ∀ n : ℕ, δ*(n.factorial:ℝ)/t^(n+1) ≤ ‖H (n+1) t‖)
    {c : ℤ → ℂ} (hc : Summable c) : Summable (fun k => ‖c k/signedRadial H k t‖) := by
  let m := min δ ‖H 0 t‖
  have pm : 0 < m := lt_min hδ (norm_pos_iff.mpr (h.nonzero _ _ ht))
  have all (k : ℤ) : m ≤ ‖signedRadial H k t‖ := by
    rw [norm_signedRadial]
    generalize k.natAbs = j
    cases j with
    | zero => exact min_le_right ..
    | succ n =>
      have hp : (1:ℝ) ≤ n.factorial := by exact_mod_cast Nat.factorial_pos n
      have H1 := le_mul_of_one_le_right hδ.le hp
      exact ((min_le_left ..).trans H1).trans (((le_div_iff₀ (pow_pos ht _)).mpr
        (mul_le_of_le_one_right (by positivity) (pow_le_one₀ ht.le ht'))).trans (low n))
  apply Summable.of_nonneg_of_le (fun _ => norm_nonneg _) _ (hc.norm.div_const m)
  intro k
  rw [norm_div]
  exact div_le_div_of_nonneg_left (norm_nonneg _) pm (all k)

private def arrayPattern (H : ℕ → ℂ → ℂ) (κ : ℂ) (t : ℝ) (c : ℤ → ℂ) (y q : ℂ) :=
  ∑' k, c k/signedRadial H k t * (cis (-⟪q,y⟫_ℝ)*cylindricalPattern κ k q)

private theorem arrayPattern_on_direction {H : ℕ → ℂ → ℂ} {κ : ℂ} {t : ℝ} {c : ℤ → ℂ}
    (cs : Summable (fun k => ‖c k/signedRadial H k t‖)) {y q : ℂ} {V : ℕ → ℂ}
    (hq : ‖q‖=1) (hv : Tendsto V atTop (𝓝 q)) (hu : ∀ᶠ n in atTop, ‖V n‖=1) :
    Tendsto (fun n => arrayPattern H κ t c y (V n)) atTop (𝓝 (arrayPattern H κ t c y q)) := by
  apply tendsto_tsum_of_dominated_convergence (cs.mul_right ‖κ‖)
  · intro k
    have nq : q ≠ 0 := norm_pos_iff.mp (hq.symm ▸ zero_lt_one)
    have pow := (hv.const_mul (-Complex.I)).zpow₀ k (Or.inl (mul_ne_zero (neg_ne_zero.mpr Complex.I_ne_zero) nq))
    have phase := continuous_cis.continuousAt.tendsto.comp (hv.inner (tendsto_const_nhds (x:=y))).neg
    exact (phase.mul (pow.const_mul κ)).const_mul _
  · filter_upwards [hu] with n hn k
    rw [norm_mul,norm_mul,cis_norm,one_mul,norm_pattern _ hn]

private theorem angularField_frame {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    {t : ℝ} (ht : 0 < t) (ht' : t ≤ 1) {c : ℤ → ℂ} (hc : Summable c) (y q : ℂ)
    {X : ℕ → ℂ} (hn : Tendsto (fun n => ‖X n‖) atTop atTop) (hq : ‖q‖=1)
    (hdir : Tendsto (fun n => angularUnit (X n)) atTop (𝓝 q)) {K : ℝ} (hK : 0 ≤ K)
    (bound : ∀ x : ℂ, 32 ≤ dist x y → ∀ k : ℤ,
      ‖angularTerm H t c y k x‖ ≤ ‖c k‖*(K/sqrt (dist x y)) ∧
      ‖fderiv ℝ (angularTerm H t c y k) x‖ ≤ ‖c k‖*(K/sqrt (dist x y))) :
    let A := arrayPattern H κ t c y q
    Tendsto (fun n => farScale (X n)*angularField H t c y (X n)) atTop (𝓝 A) ∧
    Tendsto (fun n => farScale (X n)*fderiv ℝ (angularField H t c y) (X n) (angularUnit (X n))) atTop (𝓝 (Complex.I*A)) := by
  let a (n : ℕ) := ‖X n‖
  let b (n : ℕ) := dist (X n) y
  have ratio := (shifted_frame y q hn hq hdir).1
  have roots : Tendsto (fun n => sqrt (b n)/sqrt (a n)) atTop (𝓝 1) := by
    simpa only [Function.comp_def,sqrt_div (norm_nonneg _),sqrt_one,a,b,dist_eq_norm] using
      Real.continuous_sqrt.continuousAt.tendsto.comp ratio
  have near : ∀ᶠ n in atTop, 33 ≤ b n ∧ sqrt (a n) ≤ 2*sqrt (b n) ∧ ‖angularUnit (X n)‖ = 1 := by
    filter_upwards [(shifted_distance_atTop y hn).eventually_ge_atTop 33, hn.eventually_gt_atTop 0,
      roots.eventually (lt_mem_nhds (by norm_num : (1/2:ℝ)<1))] with n sep p hq'
    exact ⟨sep,by linarith only [(lt_div_iff₀ (sqrt_pos.mpr p)).mp hq'],angularUnit_norm (norm_pos_iff.mp p)⟩
  let v (k : ℤ) := c k/signedRadial H k t*(cis (-⟪q,y⟫_ℝ)*cylindricalPattern κ k q)
  let U (n : ℕ) (k : ℤ) := farScale (X n)*angularTerm H t c y k (X n)
  let D (n : ℕ) (k : ℤ) := farScale (X n)*fderiv ℝ (angularTerm H t c y k) (X n) (angularUnit (X n))
  have both : ∀ᶠ n in atTop, ∀ k, ‖U n k‖ ≤ ‖c k‖*(2*K) ∧ ‖D n k‖ ≤ ‖c k‖*(2*K) := by
    filter_upwards [near] with n hn' k
    obtain ⟨sep,root,dir⟩ := hn'
    have raw := bound (X n) (show 32 ≤ b n by linarith) k
    have sn := sqrt_pos.mpr (show 0 < b n by linarith)
    have common : sqrt (a n)*(‖c k‖*(K/sqrt (b n))) ≤ ‖c k‖*(2*K) := by
      apply (mul_le_mul_of_nonneg_right root (by positivity : 0 ≤ ‖c k‖*(K/sqrt (b n)))).trans
      exact (by field_simp : _ = _).le
    have der := (fderiv ℝ (angularTerm H t c y k) (X n)).le_opNorm (angularUnit (X n))
    rw [dir,mul_one] at der
    constructor <;> dsimp only [U,D] <;> rw [norm_mul,farScale_norm]
    · exact (mul_le_mul_of_nonneg_left raw.1 (sqrt_nonneg _)).trans common
    · exact (mul_le_mul_of_nonneg_left (der.trans raw.2) (sqrt_nonneg _)).trans common
  have frames (k : ℤ) := h.term_frame t c k y q hn hq hdir
  have maj := hc.norm.mul_right (2*K)
  have uv := tendsto_tsum_of_dominated_convergence (f:=U) (g:=v) maj (fun k => (frames k).1)
    (both.mono (fun _ e k => (e k).1))
  have dv := tendsto_tsum_of_dominated_convergence (f:=D) (g:=fun k => Complex.I*v k) maj (fun k => (frames k).2)
    (both.mono (fun _ e k => (e k).2))
  constructor
  · apply uv.congr'
    filter_upwards [near] with n qn
    exact ((h.summable_field ht hc (ht'.trans (by linarith only [qn.1] : 1 ≤ b n))).hasSum.mul_left _).tsum_eq
  · change Tendsto _ _ (𝓝 (Complex.I * ∑' k, v k))
    rw [←tsum_mul_left]
    apply dv.congr'
    filter_upwards [near] with n qn
    have ds := derivative_sum_far h.toHankelAnalytic ht ht' hc qn.1 hK (fun w hw k => (bound w hw k).2)
    exact ((((ContinuousLinearMap.apply ℝ ℂ (angularUnit (X n))).hasSum ds).mul_left _)).tsum_eq

/-- The full angular expansion satisfies all three physical radiation
conditions after any translation. The far pattern is the absolutely
convergent sum of the individually translated signed patterns. -/
theorem HankelOutgoing.angularField_radiates {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    {t : ℝ} (ht : 0 < t) (ht' : t ≤ 1) {δ : ℝ} (hδ : 0 < δ)
    (low : ∀ n : ℕ, δ*(n.factorial:ℝ)/t^(n+1) ≤ ‖H (n+1) t‖)
    {c : ℤ → ℂ} (hc : Summable c) (y : ℂ) : Radiates (angularField H t c y) := by
  obtain ⟨K,hK,bnd⟩ := h.far_term_bounds ht ht' hδ low
  have cs := far_coeff_summable h.toHankelAnalytic ht ht' hδ low hc
  let F := arrayPattern H κ t c y
  let w := angularField H t c y
  have frames (X : ℕ → ℂ) (hn : Tendsto (fun n => ‖X n‖) atTop atTop) (q : ℂ)
      (hq : ‖q‖=1) (hd : Tendsto (fun n => angularUnit (X n)) atTop (𝓝 q)) :=
    angularField_frame h ht ht' hc y q hn hq hd hK (bnd c y)
  refine ⟨tendsto_cocompact_of_directions ?_,tendsto_cocompact_of_directions ?_,F,tendsto_cocompact_of_directions ?_⟩
  · intro X hn q hq hd
    have val := (frames X hn q hq hd).1
    have growth : Tendsto (fun n => sqrt ‖X n‖) atTop atTop := by
      apply Filter.tendsto_atTop.2
      intro a
      filter_upwards [hn.eventually_ge_atTop (a^2)] with n he
      exact (le_abs_self a).trans (sqrt_sq_eq_abs a ▸ sqrt_le_sqrt he)
    have scale : Tendsto (fun n => (sqrt ‖X n‖)⁻¹) atTop (𝓝 0) :=
      tendsto_inv_atTop_zero.comp growth
    apply tendsto_zero_iff_norm_tendsto_zero.mpr
    have e := scale.mul val.norm
    rw [zero_mul] at e
    apply e.congr'
    filter_upwards [hn.eventually_gt_atTop 0] with n hn'
    change (sqrt ‖X n‖)⁻¹ * ‖farScale (X n)*w (X n)‖ = ‖w (X n)‖
    rw [norm_mul,farScale_norm,←mul_assoc,inv_mul_cancel₀ (sqrt_pos.mpr hn').ne',one_mul]
  · intro X hn q hq hd
    obtain ⟨val,der⟩ := frames X hn q hq hd
    have E := der.sub (val.const_mul Complex.I)
    rw [sub_self] at E
    apply tendsto_zero_iff_norm_tendsto_zero.mpr
    apply (tendsto_zero_iff_norm_tendsto_zero.mp E).congr'
    apply Eventually.of_forall
    intro n
    change ‖farScale (X n)*fderiv ℝ w (X n) (angularUnit (X n))-Complex.I*(farScale (X n)*w (X n))‖ =
      ‖Wave.spreading (X n) • (fderiv ℝ w (X n) (Wave.direction (X n)) - Complex.I*w (X n))‖
    rw [wave_spreading_plane,wave_direction_plane]
    rw [show farScale (X n)*fderiv ℝ w (X n) (angularUnit (X n))-Complex.I*(farScale (X n)*w (X n)) =
      farScale (X n)*(fderiv ℝ w (X n) (angularUnit (X n))-Complex.I*w (X n)) by ring,norm_mul,farScale_norm,
      norm_smul,Real.norm_of_nonneg (sqrt_nonneg _)]
  · intro X hn q hq hd
    have val := (frames X hn q hq hd).1
    have hu : ∀ᶠ n in atTop, ‖angularUnit (X n)‖=1 :=
      (hn.eventually_gt_atTop 0).mono (fun _ h => angularUnit_norm (norm_pos_iff.mp h))
    have pat := arrayPattern_on_direction (κ:=κ) (y:=y) cs hq hd hu
    have e := val.sub pat
    rw [sub_self] at e
    apply e.congr'
    apply Eventually.of_forall
    intro n
    simp [wave_spreading_plane,wave_direction_plane,farScale,cis,Complex.real_smul,mul_assoc,F]

end
end OneWave.DiskGeometry
