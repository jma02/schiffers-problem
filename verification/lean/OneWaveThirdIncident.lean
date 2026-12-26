import OneWaveThirdTrace
import OneWaveCharts

/-!
# Herglotz realization of the regular third mode

With the negative phase in the plane-wave kernel, the density for the
positive third angular order is minus i times the third character. The
resulting jets feed directly into the physical second-harmonic readout.
-/

open Set Filter Topology Metric MeasureTheory Real AddCircle
open scoped ComplexConjugate
noncomputable section

namespace OneWave

def Density.modeThree (t : ℝ) : ℂ :=
  -Complex.I * ((cos t : ℂ) + Complex.I * (sin t : ℂ))^3

theorem Density.modeThree_continuous : Continuous modeThree := by unfold modeThree; fun_prop

namespace Reference
open RegularBessel DiskGeometry
attribute [local instance] Regular.period_positive
open private ch mean mean_ch ch_mul ch_nat_mul expF expF_sum expF_apply mean_shifted
  mean_eq_turn ch_one_real from OneWaveReferenceFourier

private theorem mean_three_product (a b : ℂ) :
    HasSum (fun n : ℕ => (a^n/(n.factorial:ℂ))*(b^(n+3)/((n+3).factorial:ℂ)))
      (mean (ch 3 * expF a 1 * expF b (-1))) := by
  have s := mean.hasSum (((expF_sum a 1).mul_left (ch 3)).mul_right (expF b (-1)))
  exact s.congr_fun fun n => by
    rw [mul_smul_comm,smul_mul_assoc,map_smul,ch_mul,mul_one]
    rw [show (3:ℤ)+(n:ℤ) = ↑((n+2)+1:ℕ) by omega,mean_shifted]
    rfl

/-- The regular third mode in Cartesian coordinates, including its value at zero. -/
def thirdMode (z : ℂ) : ℂ := (z/2)^3/6 * RegularBessel.profile 3 ((‖z‖:ℂ)^2)

/-- The normalized plane-wave average over any full turn realizes the third mode. -/
theorem third_herglotz (a : ℝ) (z : ℂ) :
    (⨍ t in Icc a (a+2*π), Density.modeThree t * incidentPhase t z) = thirdMode z := by
  let A := -Complex.I * conj z / 2
  let B := -Complex.I * z / 2
  let F := -Complex.I • (ch 3 * expF A 1 * expF B (-1))
  have h (t : ℝ) : Density.modeThree t * incidentPhase t z = F (t : AddCircle (2*π)) := by
    have hneg : ch (-1) (t : AddCircle (2*π)) = conj (ch 1 (t : AddCircle (2*π))) := fourier_neg
    have hp : incidentPhase t z = Complex.exp
        (A*ch 1 (t:AddCircle (2*π))+B*ch (-1) (t:AddCircle (2*π))) := by
      rw [hneg,ch_one_real]
      apply congrArg Complex.exp
      dsimp [A,B]
      apply Complex.ext <;> simp [Complex.mul_re,Complex.mul_im,Complex.add_re,Complex.add_im] <;> ring
    change _ = -Complex.I*(ch 3 _ * expF A 1 _ * expF B (-1) _)
    have h3 := ch_nat_mul 1 3 (t:AddCircle (2*π))
    change ch 3 (t:AddCircle (2*π)) = (ch 1 (t:AddCircle (2*π)))^3 at h3
    rw [hp,Complex.exp_add,expF_apply,expF_apply,h3,ch_one_real]
    unfold Density.modeThree
    ring
  rw [show (fun t => Density.modeThree t * incidentPhase t z) =
    (fun t : ℝ => F (t : AddCircle (2*π))) from funext h,← mean_eq_turn]
  change mean (-Complex.I • _) = _
  rw [map_smul,smul_eq_mul]
  have hab : A*B = (-1/4:ℂ)*((‖z‖:ℂ)^2) := by
    dsimp [A,B]
    rw [← Complex.ofReal_pow,Complex.sq_norm,← Complex.mul_conj]
    linear_combination (z*conj z/4)*Complex.I_sq
  have hmean : mean (ch 3 * expF A 1 * expF B (-1)) =
      B^3/6 * RegularBessel.profile 3 ((‖z‖:ℂ)^2) := by
    apply (mean_three_product A B).unique
    refine ((hasSum_profile 3 ((‖z‖:ℂ)^2)).mul_left (B^3/6)).congr_fun fun n => ?_
    change _ = (B^3/6)*((coeff 3 n:ℂ)*_)
    have eq : ((coeff 3 n : ℝ):ℂ) = (-1/4:ℂ)^n/(n.factorial:ℂ) * (6/((n+3).factorial:ℂ)) := by
      simp [coeff,add_comm,Nat.factorial]
    rw [eq,pow_add]
    calc
      _ = B^3*(A*B)^n/(n.factorial:ℂ)/((n+3).factorial:ℂ) := by rw [mul_pow]; ring
      _ = _ := by rw [hab,mul_pow]; ring
  rw [hmean,thirdMode]
  dsimp [B]
  rw [show (-Complex.I*z/2)^3 = Complex.I*(z/2)^3 by
    rw [show -Complex.I*z/2 = (-Complex.I)*(z/2) by ring,mul_pow,show (-Complex.I)^3=Complex.I by
      rw [pow_succ,neg_sq,Complex.I_sq]; ring]]
  linear_combination -((z/2)^3/6 * RegularBessel.profile 3 ((‖z‖:ℂ)^2))*Complex.I_sq

/-- Multiplying the density by the inverse incident phase centers the mode
at the chosen site. -/
theorem third_herglotz_translated (a : ℝ) (y z : ℂ) :
    (⨍ t in Icc a (a+2*π), (Density.modeThree t * incidentPhase t (-y)) * incidentPhase t z) =
      thirdMode (z-y) := by
  have phase (t : ℝ) : incidentPhase t (-y) * incidentPhase t z = incidentPhase t (z-y) := by
    unfold incidentPhase
    rw [← Complex.exp_add]
    congr 1
    push_cast
    simp only [Complex.neg_re,Complex.neg_im,Complex.sub_re,Complex.sub_im]
    push_cast
    ring
  simp_rw [mul_assoc,phase]
  exact third_herglotz a _

theorem thirdMode_radial (z : ℂ) :
    thirdMode z = (J 3 ‖z‖ : ℂ) * (z/(‖z‖:ℂ))^3 := by
  rw [Jc_ofReal,thirdMode,Jc]
  by_cases hz : z = 0
  · simp [hz]
  · have h := Complex.ofReal_ne_zero.mpr (norm_ne_zero_iff.mpr hz)
    norm_num [Nat.factorial]
    field_simp

/-- The mode decays uniformly at large distance with the usual inverse
square-root radial bound. -/
theorem thirdMode_decay_bound :
    ∃ K ≥ 0, ∀ z : ℂ, 2 ≤ ‖z‖ → ‖thirdMode z‖ ≤ K / sqrt ‖z‖ := by
  have hc : ContinuousOn (Hankel.realH 3) (Ici 2) :=
    fun _ h => (Hankel.real_analytic 3 ((show (0:ℝ)<2 by norm_num).trans_le h)).continuousAt.continuousWithinAt
  obtain ⟨K,hK,bound⟩ := (Hankel.outgoing.asymptotic_order 3).decay hc
  refine ⟨K,hK,fun z hz => ?_⟩
  have ho := (show (0:ℝ)<2 by norm_num).trans_le hz
  rw [thirdMode_radial,norm_mul,norm_pow,norm_div,Complex.norm_real (‖z‖),Real.norm_of_nonneg ho.le,
    div_self ho.ne',one_pow,mul_one,Complex.norm_real,Real.norm_eq_abs,← Hankel.regular 3 ho]
  exact (Complex.abs_re_le_norm _).trans (bound _ hz)

theorem thirdMode_decay {δ : ℝ} (hδ : 0 < δ) :
    ∃ R : ℝ, ∀ z : ℂ, R < ‖z‖ → ‖thirdMode z‖ ≤ δ := by
  obtain ⟨K,_,hK⟩ := thirdMode_decay_bound
  refine ⟨max 2 ((K/δ)^2),fun z hz => ?_⟩
  have h₂ := (le_max_left ..).trans_lt hz
  have hs := lt_sqrt_of_sq_lt ((le_max_right ..).trans_lt hz)
  apply (hK _ h₂.le).trans
  rw [div_le_iff₀ (sqrt_pos.mpr (by linarith only [h₂]))]
  linarith [(div_lt_iff₀ hδ).mp hs]

end Reference

namespace Observation
open Reference Derivative DiskGeometry
attribute [local instance] Regular.period_positive

/-- Herglotz third-mode input on the window centered at y. -/
def thirdIncident (L : ℝ) (y : ℂ) (a : ℝ) : Regular L :=
  ⨍ t in Icc a (a+2*π), Density.modeThree t • plane L y t

theorem thirdIncident_value (L : ℝ) (y : ℂ) (a : ℝ) {z : ℂ} (hz : z ∈ closedBall 0 L) :
    Regular.value (thirdIncident L y a) z = thirdMode (y+z) := by
  rw [← third_herglotz a]
  let A := (Regular.eval L z).restrictScalars ℝ
  change A (⨍ t in Icc a (a+2*π), Density.modeThree t • plane L y t) = _
  rw [setAverage_eq,setAverage_eq,map_smul,← A.integral_comp_comm
    ((Density.modeThree_continuous.smul (plane_continuous L y)).integrableOn_Icc)]
  apply congrArg
  apply integral_congr_ae
  exact ae_of_all _ fun t => by
    change (Regular.eval L z) (Density.modeThree t • plane L y t) = _
    rw [map_smul,smul_eq_mul]
    exact congrArg _ (plane_value (y:=y) t hz)

/-- The physical total in the third incident direction and any coefficient
direction restricts to the trace used by the second Fourier readout. -/
theorem total_thirdIncident {L h r : ℝ} (hr : 0 < r) (hrL : r ≤ L) (a : ℝ)
    (C : Coefficients) (θ : Regular.Angular) :
    total h L (C,thirdIncident L 0 a) (Regular.polar r θ) = thirdTrace h r C θ := by
  have hn := (Regular.norm_polar r θ).trans (abs_of_pos hr)
  change Regular.value _ _ + _ = _ + _
  rw [thirdIncident_value L 0 a (mem_closedBall_zero_iff.mpr (hn.le.trans hrL)),zero_add,
    thirdMode_radial,hn]
  congr 2
  change (((r:ℂ) * fourier 1 θ) / (r:ℂ))^3 = fourier 3 θ
  rw [mul_div_cancel_left₀ _ (Complex.ofReal_ne_zero.mpr hr.ne')]
  induction θ using QuotientAddGroup.induction_on with
  | _ t =>
    rw [Regular.character_coe,Regular.character_coe,← Complex.exp_nat_mul]
    congr 1
    push_cast
    ring

/-- Along any differentiable coupled-parameter path having this incident
direction, the physical derivative on the reference circle is the third trace. -/
theorem hasDerivAt_total_thirdIncident {L h r : ℝ} (hh : 0 < h) (hr : h ≤ r) (hrL : r ≤ L)
    (a : ℝ) {P : ℝ → Coefficients × Regular L} {C : Coefficients} {s : ℝ}
    (hP : HasDerivAt P (C,thirdIncident L 0 a) s) (θ : Regular.Angular) :
    HasDerivAt (fun t => total h L (P t) (Regular.polar r θ)) (thirdTrace h r C θ) s := by
  have rp := hh.trans_le hr
  obtain ⟨A,hA⟩ := total_linear hh L (Regular.polar r θ)
    (show h ≤ ‖Regular.polar r θ‖ by rwa [Regular.norm_polar,abs_of_pos rp])
  have hd := A.hasFDerivAt.comp_hasDerivAt s hP
  rw [← total_thirdIncident rp hrL a C θ,← hA]
  exact hd.congr_of_eventuallyEq (Eventually.of_forall fun t => (hA (P t)).symm)

/-- The second Fourier coefficient computed directly from the derivatives of
the physical total, in the positive-third-mode incident direction. -/
theorem thirdIncident_deriv_second_coefficient {L h r : ℝ} (hh : 0 < h) (hr : h ≤ r)
    (hrL : r ≤ L) (a : ℝ) {P : ℝ → Coefficients × Regular L} {C : Coefficients} {s : ℝ}
    (hP : HasDerivAt P (C,thirdIncident L 0 a) s) :
    2 * Complex.I * fourierCoeff (fun θ : Regular.Angular =>
      (((fourier (-1) θ * deriv (fun t => total h L (P t) (Regular.polar r θ)) s).im : ℝ) : ℂ)) 2 =
      Hankel.thirdBlock (C 3 / Hankel.realH 3 h) (C (-1) / Hankel.realH 1 h) r := by
  simp_rw [fun θ => (hasDerivAt_total_thirdIncident hh hr hrL a hP θ).deriv]
  exact thirdTrace_second_coefficient hh hr C

end Observation
end OneWave
