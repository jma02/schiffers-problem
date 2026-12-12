import OneWaveAngularRadiation
import OneWaveHankelOutgoing

/-! # A uniform inverse-radius remainder in the far-field expansion -/

namespace OneWave.DiskGeometry
open Real Filter Metric Set Schiffer InnerProductSpace
open scoped Topology RealInnerProductSpace ComplexConjugate BigOperators
noncomputable section

/-- The leading Hankel remainder, uniformly in order after the factorial normalization. -/
theorem HankelOutgoing.uniform_remainder {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ) :
    ∃ A ≥ 0, ∃ r₀ ≥ (32:ℝ), ∀ r ≥ r₀, ∀ n : ℕ,
      ‖H (n+1) r - ((-Complex.I)^(n+1)*κ)/(sqrt r:ℝ)*cis r‖ ≤
        A*(n.factorial:ℝ)/(r*sqrt r) := by
  obtain ⟨K,hK,far⟩ := h.far_factorial
  obtain ⟨B,hB,s,b⟩ := h.asymptotic_order 1
  obtain ⟨C,hC,t,c⟩ := h.asymptotic_order 2
  let A := K+B+C
  have hA : 0 ≤ A := by dsimp [A]; positivity
  refine ⟨A,hA,max 32 (max s t),le_max_left ..,?_⟩
  intro r hr n
  have hr₀ : 32 ≤ r := (le_max_left ..).trans hr
  have hr' : 0 < r := by linarith
  have sr := sqrt_pos.mpr hr'
  have den := mul_pos hr' sr
  induction n using Nat.twoStepInduction with
  | zero =>
    simpa [A] using (b r ((le_max_left ..).trans ((le_max_right ..).trans hr))).trans
      (div_le_div_of_nonneg_right (show B ≤ K+B+C by linarith) den.le)
  | one =>
    simpa [A] using (c r ((le_max_right ..).trans ((le_max_right ..).trans hr))).trans
      (div_le_div_of_nonneg_right (show C ≤ K+B+C by linarith) den.le)
  | more j e _ =>
    let D := 2*((j:ℝ)+2)
    have pD : 0 ≤ D := by dsimp [D]; positivity
    have recur := h.recurrence (j+1) r hr'
    have phase : (-Complex.I)^(j+1+2)*κ = -((-Complex.I)^(j+1)*κ) := by
      rw [pow_add]; simp [Complex.I_sq]
    change ‖H (j+1+2) r - ((-Complex.I)^(j+1+2)*κ)/(sqrt r:ℝ)*cis r‖ ≤ _
    rw [recur,phase,show 2*(((j+1:ℕ):ℝ)+1)/r = D/r by dsimp [D]; push_cast; ring]
    rw [show (↑(D/r)*H (j+1+1) r-H (j+1) r)- -((-Complex.I)^(j+1)*κ)/(sqrt r:ℝ)*cis r =
      ↑(D/r)*H (j+1+1) r - (H (j+1) r-((-Complex.I)^(j+1)*κ)/(sqrt r:ℝ)*cis r) by ring]
    apply (norm_sub_le ..).trans
    rw [norm_mul,Complex.norm_real,Real.norm_of_nonneg (div_nonneg pD hr'.le)]
    have n2 : (j:ℝ)+2 ≤ 2^(j+1) := by exact_mod_cast (j+1).lt_two_pow_self
    have q : D*(1/4:ℝ)^(j+2) ≤ 1/2 := by
      have jp : (j:ℝ)+2 ≤ 4^(j+1) := n2.trans (pow_le_pow_left₀ (by norm_num) (by norm_num) _)
      have e4 : (4:ℝ)^(j+1)*(1/4:ℝ)^(j+1) = 1 := by rw [←mul_pow]; norm_num
      have le := mul_le_mul_of_nonneg_right jp (show 0 ≤ (1/4:ℝ)^(j+1) by positivity)
      rw [e4] at le
      dsimp [D]; rw [show j+2=(j+1)+1 by omega,pow_succ]; linarith
    have order : 2*(j.factorial:ℝ) ≤ ((j+2).factorial:ℝ) := by
      rw [show j+2=(j+1)+1 by omega,Nat.factorial_succ,Nat.factorial_succ]
      push_cast
      calc
        _ ≤ (((j:ℝ)+1+1)*((j:ℝ)+1))*(j.factorial:ℝ) := by gcongr; nlinarith [sq_nonneg (j:ℝ)]
        _ = _ := by ring
    apply (add_le_add (mul_le_mul_of_nonneg_left (far r hr₀ (j+2)) (div_nonneg pD hr'.le)) e).trans
    apply (le_div_iff₀ den).mpr
    field_simp
    have qq := mul_le_mul_of_nonneg_right q (mul_nonneg hK (Nat.cast_nonneg (j+2).factorial))
    have aq := mul_le_mul_of_nonneg_right (show K ≤ A by dsimp [A]; linarith) (Nat.cast_nonneg (j+2).factorial)
    nlinarith only [qq,aq,mul_le_mul_of_nonneg_left order hA]


private def orderWeight : ℕ → ℝ
  | 0 => 1
  | n+1 => n.factorial

private theorem weight_pos (n : ℕ) : 1 ≤ orderWeight n := by
  cases n with
  | zero => rfl
  | succ j => change 1 ≤ (j.factorial:ℝ); exact_mod_cast Nat.factorial_pos j

private theorem index_le_weight (n : ℕ) : (n:ℝ) ≤ 2*orderWeight n := by
  cases n with
  | zero => norm_num [orderWeight]
  | succ j =>
    have le : (j:ℝ) ≤ j.factorial := by exact_mod_cast Nat.self_le_factorial j
    have one := weight_pos (j+1)
    change 1 ≤ (j.factorial:ℝ) at one
    simp only [Nat.cast_succ,orderWeight]; linarith

private theorem denominator_weight {t : ℝ} (ht : 0<t) (ht' : t ≤ 1) :
    ∃ δ > 0, ∀ n, δ * orderWeight n ≤ ‖OneWave.Hankel.H n t‖ := by
  let H := OneWave.Hankel.H
  obtain ⟨d,hd,bnd⟩ := OneWave.Hankel.lower t ht
  let δ := min d ‖H 0 t‖
  refine ⟨δ,lt_min hd (norm_pos_iff.mpr (OneWave.Hankel.outgoing.nonzero _ _ ht)),?_⟩
  intro n
  cases n with
  | zero => simp only [orderWeight,mul_one]; exact min_le_right ..
  | succ j =>
    apply (mul_le_mul_of_nonneg_right (min_le_left ..) (Nat.cast_nonneg j.factorial)).trans
    apply le_trans _ (bnd j)
    exact (le_div_iff₀ (pow_pos ht _)).mpr
      (mul_le_of_le_one_right (by positivity) (pow_le_one₀ ht.le ht'))

private def phasePower : ℤ → ℂ → ℂ
  | .ofNat n,q => q^n
  | .negSucc n,q => (conj q)^(n+1)

private theorem phase_norm (k : ℤ) {q : ℂ} (hq : ‖q‖ = 1) : ‖phasePower k q‖ = 1 := by
  cases k <;> simp [phasePower,hq]

private theorem unit_pow_lip {q w : ℂ} (hq : ‖q‖=1) (hw : ‖w‖=1) (n : ℕ) :
    ‖q^n-w^n‖ ≤ n*‖q-w‖ := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ,pow_succ,show q^n*q-w^n*w = q^n*(q-w)+(q^n-w^n)*w by ring]
    apply (norm_add_le ..).trans
    simp only [norm_mul,norm_pow,hq,hw,one_pow,one_mul,mul_one,Nat.cast_succ]
    linarith

private theorem phase_lip (k : ℤ) {q w : ℂ} (hq : ‖q‖=1) (hw : ‖w‖=1) :
    ‖phasePower k q-phasePower k w‖ ≤ k.natAbs*‖q-w‖ := by
  cases k with
  | ofNat n => exact unit_pow_lip hq hw _
  | negSucc n =>
    have d : ‖conj q-conj w‖ = ‖q-w‖ := (congrArg norm (map_sub (starRingEnd ℂ) q w).symm).trans (Complex.norm_conj _)
    exact (unit_pow_lip (Complex.norm_conj q ▸ hq) (Complex.norm_conj w ▸ hw) (n+1)).trans_eq (by rw [d]; rfl)

private theorem term_polar (H : ℕ → ℂ → ℂ) (t : ℝ) (c : ℤ→ℂ) (k : ℤ) (x y : ℂ) :
    angularTerm H t c y k x = (c k/H k.natAbs t) *
      phasePower k (angularUnit (x-y)) * H k.natAbs ‖x-y‖ := by
  have cj (z : ℂ) : angularUnit (conj z) = conj (angularUnit z) := by simp [angularUnit]
  cases k with
  | ofNat n => simp [angularTerm,signedRadial,signedCylindrical,cylindrical_eq_phase,phasePower]; ring
  | negSucc n =>
    simp only [angularTerm,signedRadial,signedCylindrical,lowerCylindrical,cylindrical_eq_phase,
      Complex.norm_conj,cj,Int.natAbs_negSucc,phasePower]
    rw [div_mul_eq_div_div_swap]
    field_simp

private def patternTerm (κ : ℂ) (H : ℕ→ℂ→ℂ) (t : ℝ) (c : ℤ→ℂ) (k : ℤ) (q : ℂ) :=
  (c k/H k.natAbs t) * phasePower k q * ((-Complex.I)^k.natAbs*κ)

/-- The explicit far amplitude in observation direction q for a field centered at the origin. -/
def centeredFarAmplitude (H : ℕ → ℂ → ℂ) (κ : ℂ) (t : ℝ) (c : ℤ→ℂ) (q : ℂ) :=
  ∑' k, patternTerm κ H t c k q

private theorem demodulated_uniform {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ) :
    ∃ A ≥ 0, ∃ r₀ ≥ (32:ℝ), ∀ r ≥ r₀, ∀ n,
      ‖(sqrt r:ℂ)*cis (-r)*H n r-((-Complex.I)^n*κ)‖ ≤ A*orderWeight n/r := by
  obtain ⟨U,hU,s,hs32,b⟩ := h.uniform_remainder
  obtain ⟨V,hV,t,c⟩ := h.outgoing_zero
  refine ⟨U+V,add_nonneg hU hV,max s t,?_,?_⟩
  · exact hs32.trans (le_max_left ..)
  intro r hr n
  have hp : 0 < r := lt_of_lt_of_le (by norm_num : (0:ℝ)<32) ((hs32.trans (le_max_left ..)).trans hr)
  have hs := sqrt_pos.mpr hp
  have cs : (sqrt r:ℂ) ≠ 0 := by exact_mod_cast hs.ne'
  let P := (-Complex.I)^n*κ
  have cancel : cis (-r)*cis r = 1 := by simp [cis,← Complex.exp_add]
  have eq : (sqrt r:ℂ)*cis (-r)*(P/(sqrt r:ℝ)*cis r) = P := by
    field_simp
    linear_combination P*cancel
  change ‖(sqrt r:ℂ)*cis (-r)*H n r-P‖ ≤ _
  rw [←eq,←mul_sub,norm_mul,norm_mul,Complex.norm_real,Real.norm_of_nonneg hs.le,cis_norm,mul_one]
  have bd : ‖H n r-P/(sqrt r:ℝ)*cis r‖ ≤ (U+V)*orderWeight n/(r*sqrt r) := by
    cases n with
    | zero =>
      simpa [P,orderWeight] using (c r ((le_max_right ..).trans hr)).trans
        (div_le_div_of_nonneg_right (show V ≤ U+V by linarith) (mul_nonneg hp.le hs.le))
    | succ j =>
      exact (b r ((le_max_left ..).trans hr) j).trans (div_le_div_of_nonneg_right
        (mul_le_mul_of_nonneg_right (show U ≤ U+V by linarith) (Nat.cast_nonneg _)) (mul_nonneg hp.le hs.le))
  exact (mul_le_mul_of_nonneg_left bd hs.le).trans_eq (by field_simp)

private theorem division_weight {H : ℕ→ℂ→ℂ} {t δ : ℝ} (hδ : 0 < δ)
    (b : ∀ n, δ*orderWeight n ≤ ‖H n t‖) (n : ℕ) (c : ℂ) :
    ‖c/H n t‖*orderWeight n ≤ ‖c‖/δ := by
  have w : 0 < orderWeight n := zero_lt_one.trans_le (weight_pos n)
  have hD := (mul_pos hδ w).trans_le (b n)
  rw [norm_div,div_mul_eq_mul_div,div_le_div_iff₀ hD hδ]
  simpa only [mul_assoc,mul_left_comm,mul_comm] using mul_le_mul_of_nonneg_left (b n) (norm_nonneg c)

private theorem centered_amplitude_bounds {t : ℝ} (ht : 0<t) (ht' : t ≤ 1) {c : ℤ→ℂ}
    (hc : Summable c) :
    let F := centeredFarAmplitude OneWave.Hankel.H OneWave.Hankel.κ t c
    ∃ B ≥ 0, ∀ q : ℂ, ‖q‖=1 → ‖F q‖ ≤ B ∧ ∀ w : ℂ, ‖w‖=1 → ‖F q-F w‖ ≤ B*‖q-w‖ := by
  let H := OneWave.Hankel.H
  let κ := OneWave.Hankel.κ
  let P := patternTerm κ H t c
  obtain ⟨δ,hδ,b⟩ := denominator_weight ht ht'
  let C := ‖κ‖/δ
  have hC : 0 ≤ C := div_nonneg (norm_nonneg _) hδ.le
  have coef (k : ℤ) : ‖c k/H k.natAbs t‖ ≤ ‖c k‖/δ :=
    (le_mul_of_one_le_right (norm_nonneg _) (weight_pos _)).trans (division_weight hδ b _ _)
  have ord (k : ℤ) : ‖(-Complex.I)^k.natAbs*κ‖ = ‖κ‖ := by simp
  have val (k : ℤ) {q : ℂ} (hq : ‖q‖=1) : ‖P k q‖ ≤ C*‖c k‖ := by
    dsimp only [P,patternTerm]
    rw [norm_mul,norm_mul,phase_norm _ hq,mul_one,ord]
    exact (mul_le_mul_of_nonneg_right (coef _) (norm_nonneg _)).trans_eq (by dsimp [C]; ring)
  have summ {q : ℂ} (hq : ‖q‖=1) : Summable (fun k => P k q) :=
    (hc.norm.mul_left C).of_norm_bounded (fun k => val k hq)
  let S := ∑' k, ‖c k‖
  have ps : 0 ≤ S := tsum_nonneg (fun _ => norm_nonneg _)
  change ∃ B ≥ 0, ∀ q : ℂ, ‖q‖=1 → _
  refine ⟨2*C*S,by positivity,?_⟩
  intro q hq
  constructor
  · exact (tsum_of_norm_bounded (hc.norm.hasSum.mul_left C) (fun k => val k hq)).trans
      (show C*S ≤ 2*C*S by nlinarith only [mul_nonneg hC ps])
  · intro w hw
    change ‖(∑' k, P k q)-(∑' k, P k w)‖ ≤ _
    rw [←(summ hq).tsum_sub (summ hw)]
    have sum := hc.norm.hasSum.mul_left (2*C*‖q-w‖)
    apply (tsum_of_norm_bounded sum ?_).trans (show 2*C*‖q-w‖*S ≤ 2*C*S*‖q-w‖ by ring_nf; rfl)
    intro k
    dsimp only [P,patternTerm]
    rw [←sub_mul,←mul_sub,norm_mul,norm_mul,ord]
    have dt := mul_le_mul_of_nonneg_left (phase_lip k hq hw) (norm_nonneg (c k/H k.natAbs t))
    have a := mul_le_mul_of_nonneg_left (index_le_weight k.natAbs) (norm_nonneg (c k/H k.natAbs t))
    have di := division_weight hδ b k.natAbs (c k)
    have bd : ‖c k/H k.natAbs t‖*(k.natAbs:ℝ) ≤ 2*(‖c k‖/δ) := by linarith
    rw [←mul_assoc] at dt
    apply (mul_le_mul_of_nonneg_right (dt.trans (mul_le_mul_of_nonneg_right bd (norm_nonneg _))) (norm_nonneg _)).trans_eq
    dsimp [C]; ring

private theorem centered_remainder {t : ℝ} (ht : 0<t) (ht' : t ≤ 1) {c : ℤ→ℂ}
    (hc : Summable c) :
    let H := OneWave.Hankel.H
    let κ := OneWave.Hankel.κ
    ∃ A ≥ 0, ∃ r₀ ≥ (32:ℝ), ∀ z : ℂ, r₀ ≤ ‖z‖ →
      ‖farScale z*angularField H t c 0 z - centeredFarAmplitude H κ t c (angularUnit z)‖ ≤ A/‖z‖ := by
  let H := OneWave.Hankel.H
  let κ := OneWave.Hankel.κ
  obtain ⟨K,hK,r₀,hr₀,bd⟩ := demodulated_uniform OneWave.Hankel.outgoing
  obtain ⟨δ,hδ,b⟩ := denominator_weight ht ht'
  let S := ∑' k, ‖c k‖
  have ps : 0 ≤ S := tsum_nonneg (fun _ => norm_nonneg _)
  refine ⟨(K/δ)*S,by positivity,r₀,hr₀,?_⟩
  intro z hz
  let r := ‖z‖
  let q := angularUnit z
  have pr : 0 < r := (show (0:ℝ)<32 by norm_num).trans_le (hr₀.trans hz)
  have hq : ‖q‖=1 := angularUnit_norm (norm_pos_iff.mp pr)
  let P := patternTerm κ H t c
  let U (k : ℤ) := farScale z*angularTerm H t c 0 k z
  have field := OneWave.Hankel.outgoing.summable_field ht hc (y:=0) (x:=z) (by
    rw [dist_zero_right]; exact ht'.trans ((by norm_num : (1:ℝ)≤32).trans (hr₀.trans hz)))
  have sumU : HasSum U (farScale z*angularField H t c 0 z) := field.hasSum.mul_left _
  have est (k : ℤ) : ‖U k-P k q‖ ≤ (K/δ/r)*‖c k‖ := by
    dsimp only [U,P,patternTerm]
    rw [term_polar,sub_zero,show farScale z*(c k/H k.natAbs t*phasePower k q*H k.natAbs r) -
      c k/H k.natAbs t*phasePower k q*((-Complex.I)^k.natAbs*κ) =
      (c k/H k.natAbs t*phasePower k q)*(farScale z*H k.natAbs r-((-Complex.I)^k.natAbs*κ)) by ring]
    rw [norm_mul,norm_mul,phase_norm _ hq,mul_one]
    apply (mul_le_mul_of_nonneg_left (bd r hz k.natAbs) (norm_nonneg _)).trans
    have bound := mul_le_mul_of_nonneg_right (division_weight hδ b k.natAbs (c k)) (div_nonneg hK pr.le)
    convert bound using 1 <;> ring
  have sig := hc.norm.hasSum.mul_left (K/δ/r)
  have sumE := sig.summable.of_norm_bounded est
  have sumP : Summable (fun k => P k q) := by
    simpa only [sub_sub_cancel] using sumU.summable.sub sumE
  change ‖farScale z*angularField H t c 0 z - ∑' k, P k q‖ ≤ _
  rw [←sumU.tsum_eq,←sumU.summable.tsum_sub sumP]
  exact (tsum_of_norm_bounded sig est).trans_eq (by dsimp [S,r]; ring)


private theorem frame_geometry (x y : ℂ) (hx : 2*‖y‖+1 ≤ ‖x‖) :
    let s := ‖x‖
    let r := ‖x-y‖
    let q := angularUnit x
    let w := angularUnit (x-y)
    s/2 ≤ r ∧ sqrt s/sqrt r ≤ 2 ∧
    ‖w-q‖ ≤ 2*‖y‖/s ∧
    ‖((sqrt s/sqrt r:ℝ):ℂ)*cis (r-s)-cis (-⟪q,y⟫_ℝ)‖ ≤ (2*‖y‖+2*‖y‖^2)/s := by
  let s := ‖x‖
  let r := ‖x-y‖
  let L := ‖y‖
  let q := angularUnit x
  let w := angularUnit (x-y)
  change s/2 ≤ r ∧ sqrt s/sqrt r ≤ 2 ∧ ‖w-q‖ ≤ 2*L/s ∧ _
  change 2*L+1 ≤ s at hx
  have pL : 0 ≤ L := norm_nonneg _
  have ps : 0 < s := by linarith
  have dr : |r-s| ≤ L := by
    simpa only [r,s,L,sub_sub_cancel_left,norm_neg] using abs_norm_sub_norm_le (x-y) x
  have hr : s/2 ≤ r := by linarith only [(abs_le.mp dr).1,hx]
  have pr : 0 < r := by linarith
  have ss := sqrt_pos.mpr ps
  have sr := sqrt_pos.mpr pr
  have ratio : sqrt s/sqrt r ≤ 2 := by
    apply (div_le_iff₀ sr).mpr
    nlinarith only [sq_sqrt ps.le,sq_sqrt pr.le,hr,ss,sr]
  have hq : ‖q‖=1 := angularUnit_norm (norm_pos_iff.mp ps)
  have hw : ‖w‖=1 := angularUnit_norm (norm_pos_iff.mp pr)
  have cx : (s:ℂ) ≠ 0 := by exact_mod_cast ps.ne'
  have cz : (r:ℂ) ≠ 0 := by exact_mod_cast pr.ne'
  have unit_eq : w-q = w*(((s-r)/s:ℝ):ℂ)-y/(s:ℂ) := by
    dsimp only [s,r,q,w,angularUnit] at *
    push_cast
    field_simp
    ring
  have ud : ‖w-q‖ ≤ 2*L/s := by
    rw [unit_eq]
    apply (norm_sub_le ..).trans
    rw [norm_mul,hw,one_mul,Complex.norm_real,Real.norm_eq_abs,abs_div,abs_of_pos ps,
      norm_div,Complex.norm_real,Real.norm_of_nonneg ps.le,abs_sub_comm s r]
    change |r-s|/s + L/s ≤ 2*L/s
    rw [←add_div]
    exact div_le_div_of_nonneg_right (by linarith) ps.le
  refine ⟨hr,ratio,ud,?_⟩
  let a := ⟪q,y⟫_ℝ
  have ha : |a| ≤ L := by simpa only [a,hq,one_mul,L] using abs_real_inner_le_norm q y
  have inner_eq : ⟪x,y⟫_ℝ = s*a := by
    have rel : a = s⁻¹*⟪x,y⟫_ℝ := by
      change ⟪angularUnit x,y⟫_ℝ = ‖x‖⁻¹*⟪x,y⟫_ℝ
      rw [←wave_direction_plane,Wave.direction,real_inner_smul_left]
    rw [rel,←mul_assoc,mul_inv_cancel₀ ps.ne',one_mul]
  have equation : (r-(s-a))*(r+(s-a)) = L^2-a^2 := by
    have d := norm_sub_sq_real x y
    change r^2 = s^2-2*⟪x,y⟫_ℝ+L^2 at d
    rw [inner_eq] at d
    nlinarith only [d]
  have nonneg : 0 ≤ L^2-a^2 := by
    nlinarith only [sq_le_sq.mpr (ha.trans_eq (abs_of_nonneg pL).symm)]
  have large : s ≤ r+(s-a) := by linarith only [hr,hx,(abs_le.mp ha).2]
  have sqa : |r-(s-a)| ≤ 2*L^2/s := by
    have z : 0 ≤ r-(s-a) := nonneg_of_mul_nonneg_left (equation.symm ▸ nonneg) (ps.trans_le large)
    rw [abs_of_nonneg z,le_div_iff₀ ps]
    nlinarith only [mul_le_mul_of_nonneg_left large z,equation,sq_nonneg a,sq_nonneg L]
  have osc : ‖cis (r-s)-cis (-a)‖ ≤ 2*L^2/s := by
    apply (cis_lipschitz ..).trans
    convert sqa using 2; ring
  have A := amplitude_error ps (show s/4 ≤ r by linarith) dr
  have ax : |sqrt s/sqrt r-1| ≤ 2*L/s := by
    have I : sqrt s/sqrt r-1 = sqrt s*((sqrt r)⁻¹-(sqrt s)⁻¹) := by field_simp
    rw [I,abs_mul,abs_of_pos ss]
    exact (mul_le_mul_of_nonneg_left A ss.le).trans_eq (by field_simp)
  change ‖((sqrt s/sqrt r:ℝ):ℂ)*cis (r-s)-cis (-a)‖ ≤ _
  rw [show ((sqrt s/sqrt r:ℝ):ℂ)*cis (r-s)-cis (-a) =
    (((sqrt s/sqrt r-1:ℝ):ℂ)*cis (r-s)) + (cis (r-s)-cis (-a)) by push_cast; ring]
  apply (norm_add_le ..).trans
  rw [norm_mul,cis_norm,mul_one,Complex.norm_real,Real.norm_eq_abs]
  exact (add_le_add ax osc).trans_eq (by ring)


/-- In the scaled far-field bracket the error of every translated outgoing angular
expansion is bounded uniformly in direction by a constant times 1/r. -/
theorem angularField_farExpansion {t : ℝ} (ht : 0<t) (ht' : t ≤ 1) {c : ℤ→ℂ}
    (hc : Summable c) (y : ℂ) :
    ∃ F : ℂ → ℂ, ∃ C : ℝ, ∀ᶠ x in cocompact ℂ,
      ‖Wave.spreading x • (Complex.exp (-((‖x‖:ℝ):ℂ)*Complex.I) *
        angularField OneWave.Hankel.H t c y x) - F (Wave.direction x)‖ ≤ C/‖x‖ := by
  let H := OneWave.Hankel.H
  let κ := OneWave.Hankel.κ
  let F := centeredFarAmplitude H κ t c
  let L := ‖y‖
  have pL : 0 ≤ L := norm_nonneg _
  obtain ⟨A,hA,r₀,hr₀,center⟩ := centered_remainder ht ht' hc
  obtain ⟨B,hB,f⟩ := centered_amplitude_bounds ht ht' hc
  let C := 4*A+(2*L+2*L^2)*B+2*L*B
  refine ⟨fun q => cis (-⟪q,y⟫_ℝ)*F q,C,?_⟩
  filter_upwards [(tendsto_norm_cocompact_atTop (E:=ℂ)).eventually_ge_atTop (max (2*L+1) (2*r₀))] with x hx
  let s := ‖x‖
  let z := x-y
  let r := ‖z‖
  let q := angularUnit x
  let w := angularUnit z
  let m : ℂ := ((sqrt s/sqrt r:ℝ):ℂ)*cis (r-s)
  let e := cis (-⟪q,y⟫_ℝ)
  let V := farScale z*angularField H t c 0 z
  have hx' : 2*L+1 ≤ s := (le_max_left ..).trans hx
  have near : 2*r₀ ≤ s := (le_max_right ..).trans hx
  obtain ⟨rad,ratio,dirs,trans⟩ := frame_geometry x y hx'
  change s/2 ≤ r at rad
  change ‖w-q‖ ≤ 2*L/s at dirs
  change ‖m-e‖ ≤ (2*L+2*L^2)/s at trans
  have ps : 0 < s := by linarith
  have pr : 0 < r := by linarith
  have hq : ‖q‖=1 := angularUnit_norm (norm_pos_iff.mp ps)
  have hw : ‖w‖=1 := angularUnit_norm (norm_pos_iff.mp pr)
  have bm : ‖m‖ ≤ 2 := by
    simpa only [m,norm_mul,cis_norm,mul_one,Complex.norm_real,
      Real.norm_of_nonneg (div_nonneg (sqrt_nonneg s) (sqrt_nonneg r))] using ratio
  have bd : ‖V-F w‖ ≤ A/r := center z (by linarith)
  have fw : ‖F w‖ ≤ B := (f w hw).1
  have fq : ‖F w-F q‖ ≤ B*‖w-q‖ := (f w hw).2 q hq
  have se : ‖e‖=1 := cis_norm _
  have cv : (sqrt r:ℂ) ≠ 0 := by exact_mod_cast (sqrt_pos.mpr pr).ne'
  have scale : m * farScale z = farScale x := by
    have ph : cis (r-s)*cis (-r) = cis (-s) := by
      simp only [cis,←Complex.exp_add,←add_mul,←Complex.ofReal_add]
      congr 3; ring
    change ((sqrt s/sqrt r:ℝ):ℂ)*cis (r-s)*((sqrt r:ℂ)*cis (-r)) = (sqrt s:ℂ)*cis (-s)
    push_cast
    field_simp
    linear_combination (sqrt s:ℂ)*ph
  have shift : angularField H t c 0 z = angularField H t c y x := by
    simp only [angularField,angularTerm,z,sub_zero]
  have calcV : m*V = farScale x*angularField H t c y x := by
    dsimp only [V]; rw [←mul_assoc,scale,shift]
  have raw : ‖m*V-e*F q‖ ≤ C/s := by
    rw [show m*V-e*F q = (m*(V-F w)+(m-e)*F w)+e*(F w-F q) by ring]
    apply (norm_add_le ..).trans
    apply (add_le_add_right (norm_add_le ..) _).trans
    rw [norm_mul m (V-F w),norm_mul (m-e) (F w),norm_mul e (F w-F q),se,one_mul]
    have first : ‖m‖*‖V-F w‖ ≤ 4*A/s := by
      apply (mul_le_mul bm bd (norm_nonneg _) (by norm_num)).trans
      rw [mul_div_assoc',div_le_div_iff₀ pr ps]
      nlinarith only [mul_le_mul_of_nonneg_left rad (show 0 ≤ 4*A by positivity)]
    have next := mul_le_mul trans fw (norm_nonneg _) (div_nonneg (by positivity) ps.le)
    have last := fq.trans (mul_le_mul_of_nonneg_left dirs hB)
    exact (add_le_add (add_le_add first next) last).trans_eq (by dsimp [C]; ring)
  rw [calcV] at raw
  simpa only [wave_spreading_plane,wave_direction_plane,farScale,cis,Complex.real_smul,
    Complex.ofReal_neg,mul_assoc,s,q,H,e] using raw

end
end OneWave.DiskGeometry
