import OneWaveDiskMode

/-! # Uniform far-field estimates for the disk multipoles and their neighbors -/

namespace OneWave.DiskGeometry
open Set Real Filter
open scoped Topology
noncomputable section

/-- An order-zero and order-one small-radius sign estimate at just one
point. The same small-radius estimates used by the Born expansion supply it. -/
def HankelOrderSeed (H : ℕ → ℂ → ℂ) : Prop :=
  ∃ t : ℝ, 0 < t ∧ t ≤ 1 ∧ 0 ≤ -(H 0 t).im ∧ -(H 0 t).im ≤ -(H 1 t).im ∧ 0 < -(H 1 t).im

theorem HankelOutgoing.denominator {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (seed : HankelOrderSeed H) {t : ℝ} (ht : 0 < t) :
    ∃ c > 0, ∀ n : ℕ, c*(n.factorial:ℝ)/t^(n+1) ≤ ‖H (n+1) t‖ := by
  obtain ⟨s,hs,hs',ha,hb,hc⟩ := seed
  let c := s * -(H 1 s).im
  have pc : 0 < c := mul_pos hs hc
  have lo := hankel_small_order (H:=fun j (r:ℝ) => H j r) hs hs' pc
    ⟨ha,hb,by dsimp [c]; field_simp; exact le_rfl⟩ (fun n => by simpa using h.recurrence n s hs)
  have subs : ({(s:ℂ)}:Set ℂ) ⊆ {z | 0 < z.re} := by rintro _ ⟨⟩; exact hs
  obtain ⟨K,hK,b⟩ := h.compact_ratio {(s:ℂ)} (isCompact_singleton) subs t ht
  have Kp : 0 < 1+K := by positivity
  refine ⟨c/(1+K),div_pos pc Kp,?_⟩
  intro n
  have q := b (n+1) _ (mem_singleton _)
  rw [norm_div,Complex.norm_real,Real.norm_of_nonneg hs.le,div_le_iff₀ (norm_pos_iff.mpr (h.nonzero _ _ ht))] at q
  have raw := (lo n).trans q
  have E : ((1+K)*(t/s)^(n+1)) * ‖H (n+1) t‖ ≥ K*(t/s)^(n+1)*‖H (n+1) t‖ := by gcongr; linarith
  let D := (1+K)*(t/s)^(n+1)
  have pd : 0 < D := by dsimp [D]; positivity
  calc
    _ = (c*(n.factorial:ℝ)/s^(n+1))/D := by dsimp [D]; rw [div_pow]; field_simp
    _ ≤ _ := (div_le_iff₀ pd).mpr (by rw [mul_comm _ D]; exact raw.trans E)

/-- On R≥32 the coefficient of the factorial majorant can be 1/4 per
order. The five low modes are absorbed into a single constant. -/
theorem HankelOutgoing.far_factorial {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ) :
    ∃ K ≥ 0, ∀ R ≥ (32:ℝ), ∀ n : ℕ, ‖H n R‖ ≤ K/sqrt R*(1/4:ℝ)^n*(n.factorial:ℝ) := by
  obtain ⟨A,hA,a⟩ := h.outgoing_zero.decay ((h.real_continuous 0).mono (fun _ hx => lt_of_lt_of_le (show (0:ℝ)<2 by norm_num) hx))
  obtain ⟨B,hB,b⟩ := h.outgoing_one.decay ((h.real_continuous 1).mono (fun _ hx => lt_of_lt_of_le (show (0:ℝ)<2 by norm_num) hx))
  let F := max A B
  have hF := hA.trans (le_max_left A B)
  have base (r : ℝ) (hr : 2 ≤ r) : ‖H 0 r‖ ≤ F/sqrt r ∧ ‖H 1 r‖ ≤ F/sqrt r :=
    ⟨(a r hr).trans (div_le_div_of_nonneg_right (le_max_left ..) (sqrt_nonneg _)),
      (b r hr).trans (div_le_div_of_nonneg_right (le_max_right ..) (sqrt_nonneg _))⟩
  let K := F * 8^5
  have pK : 0 ≤ K := by dsimp [K,F]; positivity
  refine ⟨K,pK,?_⟩
  intro R hR
  let M (n : ℕ) := K/sqrt R*(1/4:ℝ)^n*(n.factorial:ℝ)
  have small (n : ℕ) (hn : n ≤ 5) : ‖H n R‖ ≤ M n := by
    have raw := hankel_large_order (H:=fun j (r:ℝ) => H j r) hF base
      (fun n R hr => by simpa using h.recurrence n R hr) (show 2 ≤ R by linarith) n
    apply raw.trans
    have expb : (8:ℝ)^n ≤ 8^5 := pow_le_pow_right₀ (by norm_num) hn
    have e : (2:ℝ)^n = (8:ℝ)^n*(1/4)^n := by rw [←mul_pow]; norm_num
    dsimp only [M,K]
    rw [e]
    calc
      _ = F*8^n/sqrt R*(1/4)^n*(n.factorial:ℝ) := by ring
      _ ≤ _ := by gcongr
  have next (j : ℕ) : M (j+1) = (((j:ℝ)+1)/4)*M j := by
    dsimp [M]; rw [Nat.factorial_succ,pow_succ]; push_cast; ring
  have p (j : ℕ) : 0 ≤ M j := by dsimp [M]; positivity
  intro n
  change ‖H n R‖ ≤ M n
  induction n using Nat.twoStepInduction with
  | zero => exact small 0 (by norm_num)
  | one => exact small 1 (by norm_num)
  | more j l u =>
    by_cases hj : j+2 ≤ 5
    · exact small _ hj
    have j₀ : (3:ℝ) ≤ j := by exact_mod_cast (show 3 ≤ j by omega)
    have inc : M j ≤ M (j+1) := by rw [next]; exact le_mul_of_one_le_left (p _) (by linarith)
    have factor : 2*((j:ℝ)+1)/R ≤ ((j:ℝ)+1)/16 := by
      apply (div_le_iff₀ (by linarith)).mpr
      nlinarith only [mul_le_mul_of_nonneg_left hR (show 0 ≤ ((j:ℝ)+1)/16 by positivity)]
    rw [h.recurrence j R (by linarith)]
    apply (norm_sub_le ..).trans
    rw [norm_mul,Complex.norm_real,Real.norm_of_nonneg (by positivity : 0 ≤ 2*((j:ℝ)+1)/R)]
    have top := add_le_add (mul_le_mul factor u (norm_nonneg _) (by positivity)) (l.trans inc)
    apply top.trans
    rw [show j+2=(j+1)+1 by omega,next (j+1)]; push_cast
    nlinarith only [mul_le_mul_of_nonneg_right j₀ (p (j+1)),p (j+1)]

private theorem factorials_shift (n : ℕ) (j : ℕ) (hj : j ≤ 2) :
    (1/4:ℝ)^(n+j)*((n+j).factorial:ℝ) ≤ (n.factorial:ℝ) := by
  have n1 : (n:ℝ)+1 ≤ 2^n := by exact_mod_cast n.lt_two_pow_self
  have n2 : (n:ℝ)+2 ≤ 2^(n+1) := by exact_mod_cast (n+1).lt_two_pow_self
  have f0 : 0 ≤ (n.factorial:ℝ) := by positivity
  have cancel (i : ℕ) : (1/4:ℝ)^i * ((2:ℝ)^i*(2:ℝ)^i) = 1 := by
    rw [←mul_pow,←mul_pow]; norm_num
  interval_cases j
  · simpa only [Nat.add_zero] using mul_le_of_le_one_left f0 (pow_le_one₀ (by norm_num : (0:ℝ) ≤ 1/4) (by norm_num))
  · rw [Nat.factorial_succ,Nat.cast_mul,Nat.cast_succ,←mul_assoc]
    apply mul_le_of_le_one_left f0
    apply (mul_le_mul_of_nonneg_left n1 (by positivity)).trans
    have up : (2:ℝ)^n ≤ (2:ℝ)^(n+1)*(2:ℝ)^(n+1) := by
      rw [pow_succ]; nlinarith only [one_le_pow₀ (by norm_num : (1:ℝ)≤2) (n:=n),sq_nonneg ((2:ℝ)^n-1)]
    exact (mul_le_mul_of_nonneg_left up (by positivity)).trans_eq (cancel _)
  · rw [show n+2=(n+1)+1 by omega,Nat.factorial_succ,Nat.factorial_succ]
    push_cast
    calc
      _ = ((1/4:ℝ)^((n+1)+1)*(((n:ℝ)+2)*((n:ℝ)+1)))*(n.factorial:ℝ) := by ring
      _ ≤ ((1/4:ℝ)^((n+1)+1)*(2^((n+1)+1)*2^((n+1)+1)))*(n.factorial:ℝ) := by
        gcongr <;> first | exact n1.trans (pow_le_pow_right₀ (by norm_num) (by omega)) | exact n2.trans (pow_le_pow_right₀ (by norm_num) (by omega))
      _ = _ := by rw [cancel,one_mul]

/-- A single summable majorant is enough for the field and each first
Cartesian derivative, since all three neighboring order ratios satisfy
the same weighted large-radius bound. -/
theorem HankelOutgoing.far_neighbors {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    {t : ℝ} (ht : 0 < t) (ht' : t ≤ 1) {c : ℝ} (hc : 0 < c)
    (low : ∀ n : ℕ, c*(n.factorial:ℝ)/t^(n+1) ≤ ‖H (n+1) t‖) :
    ∃ A ≥ 0, ∀ R ≥ (32:ℝ), ∀ n : ℕ, ∀ j ≤ 2, ‖H (n+j) R/H (n+1) t‖ ≤ A/sqrt R := by
  obtain ⟨K,hK,up⟩ := h.far_factorial
  refine ⟨K/c,div_nonneg hK hc.le,?_⟩
  intro R hR n j hj
  have dn : c*(n.factorial:ℝ) ≤ ‖H (n+1) t‖ :=
    (le_div_iff₀ (pow_pos ht _)).mpr (mul_le_of_le_one_right (by positivity) (pow_le_one₀ ht.le ht')) |>.trans (low n)
  rw [norm_div,div_le_iff₀ (norm_pos_iff.mpr (h.nonzero _ _ ht))]
  apply (up R hR _).trans
  rw [mul_assoc]
  have d := mul_le_mul_of_nonneg_left dn (show 0 ≤ K/c/sqrt R by positivity)
  apply (mul_le_mul_of_nonneg_left (factorials_shift n j hj) (div_nonneg hK (sqrt_nonneg _))).trans
  exact (by field_simp : K/sqrt R*(n.factorial:ℝ) = (K/c/sqrt R)*(c*(n.factorial:ℝ))).le.trans d

/-- The far phase at every fixed order is the zero-mode phase times
(−i)ⁿ. The order recurrence produces only a lower-order remainder. -/
theorem HankelOutgoing.asymptotic_order {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (n : ℕ) : RadialAsymptotic (fun r => H n r) ((-Complex.I)^n*κ) := by
  induction n using Nat.twoStepInduction with
  | zero => simpa using h.outgoing_zero
  | one => simpa using h.outgoing_one
  | more j j0 j1 =>
    obtain ⟨A,hA,r₀,lower⟩ := j0
    obtain ⟨B,hB,middle⟩ := j1.decay ((h.real_continuous _).mono (fun _ hx => (show (0:ℝ)<2 by norm_num).trans_le hx))
    let D := 2*((j:ℝ)+1)
    have hD : 0 ≤ D := by dsimp [D]; positivity
    refine ⟨A+D*B,by positivity,max 2 r₀,?_⟩
    intro r hr
    have hr₂ := (le_max_left ..).trans hr
    have hr' : 0 < r := (show (0:ℝ)<2 by norm_num).trans_le hr₂
    have E := lower r ((le_max_right ..).trans hr)
    have M := middle r hr₂
    have pow : (-Complex.I)^(j+2)*κ = -((-Complex.I)^j*κ) := by rw [pow_add]; simp [Complex.I_sq]
    change ‖H (j+2) r - ((-Complex.I)^(j+2)*κ)/(sqrt r:ℝ)*cis r‖ ≤ _
    rw [h.recurrence _ _ hr',pow]
    rw [show (↑(D/r)*H (j+1) r - H j r)- -((-Complex.I)^j*κ)/(sqrt r:ℝ)*cis r =
      ↑(D/r)*H (j+1) r - (H j r-((-Complex.I)^j*κ)/(sqrt r:ℝ)*cis r) by ring]
    apply (norm_sub_le ..).trans
    rw [norm_mul,Complex.norm_real,Real.norm_of_nonneg (div_nonneg hD hr'.le)]
    apply (add_le_add (mul_le_mul_of_nonneg_left M (div_nonneg hD hr'.le)) E).trans
    apply le_of_eq
    ring

end
end OneWave.DiskGeometry
