import OneWaveRegularBessel
import Mathlib.Analysis.ODE.Gronwall

/-! # Uniqueness of the regular branch of the radial equation -/

open Set Filter Metric Topology
noncomputable section

namespace OneWave.RegularBessel

/-- The factor r in the Wronskian forces it to vanish at the regular
origin. Initial-value uniqueness propagates this through all later roots. -/
theorem proportional {M D Q : ℝ → ℂ} {R : ℝ} (n : ℕ)
    (dM : ∀ r, |r|<R → HasDerivAt M (D r) r) (dD : ∀ r, |r|<R → HasDerivAt D (Q r) r)
    (ode : ∀ r ∈ Ioo 0 R, (r:ℂ)^2*Q r+(r:ℂ)*D r+((r:ℂ)^2-(n:ℂ)^2)*M r=0)
    {s r : ℝ} (hs : s ∈ Ioo 0 R) (hr : r ∈ Ioo 0 R) (hn : Jc n s≠0) :
    M r = (M s/Jc n s)*Jc n r := by
  let j (t : ℝ) := Jc n (t:ℂ)
  let jd (t : ℝ) := deriv (Jc n) (t:ℂ)
  let jq (t : ℝ) := deriv (deriv (Jc n)) (t:ℂ)
  have dj (t : ℝ) : HasDerivAt j (jd t) t := (Jc_analytic n (t:ℂ)).differentiableAt.hasDerivAt.comp_ofReal
  have djd (t : ℝ) : HasDerivAt jd (jq t) t := (Jc_analytic n (t:ℂ)).deriv.differentiableAt.hasDerivAt.comp_ofReal
  have hJ (t : ℝ) : (t:ℂ)^2*jq t+(t:ℂ)*jd t+((t:ℂ)^2-(n:ℂ)^2)*j t=0 := Jc_ode n t
  have hl {t : ℝ} (ht : t ∈ Ioo 0 R) : |t|<R := (abs_of_pos ht.1).trans_lt ht.2
  let W (t : ℝ) := (t:ℂ)*(D t*j t-M t*jd t)
  have dW (t : ℝ) (ht : t ∈ Ioo 0 R) : HasDerivAt W 0 t := by
    have h := Complex.ofRealCLM.hasDerivAt (x:=t) |>.fun_mul
      (((dD _ (hl ht)).fun_mul (dj t)).sub ((dM _ (hl ht)).fun_mul (djd t)))
    convert h using 1
    simp only [Complex.ofReal_one,Complex.ofRealCLM_apply,one_mul,Pi.sub_apply]
    apply mul_left_cancel₀ (show (t:ℂ)≠0 by exact_mod_cast ht.1.ne')
    linear_combination M t*hJ t-j t*ode t ht
  have hwconst : ∀ t ∈ Ioo 0 R, W t=W s := fun t ht ↦
    isOpen_Ioo.is_const_of_deriv_eq_zero isPreconnected_Ioo
      (fun y hy ↦ (dW y hy).differentiableAt.differentiableWithinAt) (fun y hy ↦ (dW y hy).deriv) ht hs
  have hz : |(0:ℝ)|<R := by simpa using hs.1.trans hs.2
  have cont : ContinuousAt W 0 := Complex.continuous_ofReal.continuousAt.mul
    (((dD _ hz).continuousAt.mul (dj _).continuousAt).sub ((dM _ hz).continuousAt.mul (djd _).continuousAt))
  have ws : W s=0 := by
    have hlim := tendsto_nhds_unique (cont.continuousWithinAt (s:=Ioi 0)) (tendsto_const_nhds.congr' (by
      filter_upwards [Ioo_mem_nhdsGT (hs.1.trans hs.2)] with t ht
      exact (hwconst t ht).symm) : Tendsto W (𝓝[>] 0) (𝓝 (W s)))
    simpa [W] using hlim.symm
  have he : D s*j s=M s*jd s := sub_eq_zero.mp ((mul_eq_zero.mp ws).resolve_left
    (show (s:ℂ)≠0 by exact_mod_cast hs.1.ne'))
  let B := M s/j s
  have hm0 : M s=B*j s := (div_mul_cancel₀ _ hn).symm
  have hd0 : D s=B*jd s := by dsimp [B]; field_simp [show j s≠0 from hn]; linear_combination he
  let lo := min r s/2
  let hi := (max r s+R)/2
  have lo₀ : 0<lo := half_pos (lt_min hr.1 hs.1)
  have lo₁ : lo<r := by dsimp [lo]; linarith [min_le_left r s,hr.1]
  have lo₂ : lo<s := by dsimp [lo]; linarith [min_le_right r s,hs.1]
  have hi₀ : hi<R := by dsimp [hi]; linarith [max_lt hr.2 hs.2]
  have hi₁ : r<hi := by dsimp [hi]; linarith [le_max_left r s,max_lt hr.2 hs.2]
  have hi₂ : s<hi := by dsimp [hi]; linarith [le_max_right r s,max_lt hr.2 hs.2]
  let T := ℂ × ℂ
  let E₀ : T →L[ℂ] T := (ContinuousLinearMap.snd ℂ ℂ ℂ).prod 0
  let E₁ : T →L[ℂ] T := (0 : T →L[ℂ] ℂ).prod (ContinuousLinearMap.fst ℂ ℂ ℂ)
  let E₂ : T →L[ℂ] T := (0 : T →L[ℂ] ℂ).prod (ContinuousLinearMap.snd ℂ ℂ ℂ)
  let A (t : ℝ) : T →L[ℂ] T := E₀ - (((t:ℂ)^2-(n:ℂ)^2)/(t:ℂ)^2) • E₁ - ((t:ℂ)/(t:ℂ)^2) • E₂
  have npe {t : ℝ} (ht : 0<t) : (t:ℂ)^2≠0 := pow_ne_zero _ (by exact_mod_cast ht.ne')
  have cA : ContinuousOn A (Icc lo hi) := by
    intro t ht
    apply ContinuousAt.continuousWithinAt
    dsimp only [A]
    fun_prop (disch:=exact npe (lo₀.trans_le ht.1))
  obtain ⟨C,hC⟩ := isCompact_Icc.exists_bound_of_continuousOn cA
  let K := C.toNNReal
  have hsub (t : ℝ) (ht : t ∈ Ioo lo hi) : t ∈ Ioo 0 R := ⟨lo₀.trans ht.1,ht.2.trans hi₀⟩
  have ha (t : ℝ) (ht : t ∈ Ioo lo hi) : LipschitzOnWith K (A t) univ :=
    ((A t).lipschitz.weaken (by
      change ‖A t‖₊ ≤ C.toNNReal
      exact_mod_cast (hC t ⟨ht.1.le,ht.2.le⟩).trans (Real.le_coe_toNNReal _))).lipschitzOnWith
  let X (t : ℝ) := (M t,D t)
  let Y (t : ℝ) := (B*j t,B*jd t)
  have g (t : ℝ) (ht : t ∈ Ioo lo hi) (x d q : ℂ) (h : (t:ℂ)^2*q+(t:ℂ)*d+((t:ℂ)^2-(n:ℂ)^2)*x=0) :
      (d,q)=A t (x,d) := by
    apply Prod.ext
    · change d=d-(_ : ℂ)*0-(_ : ℂ)*0
      simp
    · change q = 0-(((t:ℂ)^2-(n:ℂ)^2)/(t:ℂ)^2)*x-((t:ℂ)/(t:ℂ)^2)*d
      calc
        q = (-((t:ℂ)*d+((t:ℂ)^2-(n:ℂ)^2)*x))/(t:ℂ)^2 := by
          apply (eq_div_iff (npe (hsub t ht).1)).mpr
          linear_combination h
        _ = _ := by ring
  have hx (t : ℝ) (ht : t ∈ Ioo lo hi) : HasDerivAt X (A t (X t)) t := by
    rw [show X t=(M t,D t) from rfl,← g t ht _ _ _ (ode _ (hsub _ ht))]
    exact (dM _ (hl (hsub _ ht))).prodMk (dD _ (hl (hsub _ ht)))
  have hy (t : ℝ) (ht : t ∈ Ioo lo hi) : HasDerivAt Y (A t (Y t)) t := by
    have h : (t:ℂ)^2*(B*jq t)+(t:ℂ)*(B*jd t)+((t:ℂ)^2-(n:ℂ)^2)*(B*j t)=0 := by linear_combination B*hJ t
    rw [show Y t=(B*j t,B*jd t) from rfl,← g t ht _ _ _ h]
    exact ((dj t).const_mul B).prodMk ((djd t).const_mul B)
  have H := ODE_solution_unique_of_mem_Ioo ha ⟨lo₂,hi₂⟩
    (fun t ht ↦ ⟨hx t ht,mem_univ _⟩) (fun t ht ↦ ⟨hy t ht,mem_univ _⟩) (Prod.ext hm0 hd0)
  exact congrArg Prod.fst (H ⟨lo₁,hi₁⟩)

end OneWave.RegularBessel
