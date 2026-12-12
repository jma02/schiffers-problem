import OneWaveRegularRead
import OneWaveRegularBessel
import OneWaveDiskProbe

/-! # A first Fourier coefficient of the exponential plane kernel

We extract the constant term of w exp(Aw+B/w) on the unit circle.
The two exponential series converge in the sup norm. -/

noncomputable section
open Set Filter Topology MeasureTheory Real AddCircle
open scoped BigOperators ComplexConjugate
namespace OneWave.Reference
local instance : Fact (0<2*π) := ⟨by positivity⟩
private abbrev X := C(AddCircle (2*π),ℂ)
private abbrev ch (m : ℤ) : X := fourier m

private def mean : X →L[ℂ] ℂ :=
  LinearMap.mkContinuous {
    toFun := fun f : X => ∫ θ, f θ ∂haarAddCircle
    map_add' := fun f g => integral_add (f.continuous.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
      (g.continuous.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
    map_smul' := fun c f => integral_smul c f } 1 (fun f => by
      simpa using norm_integral_le_of_norm_le_const (μ:=haarAddCircle (T:=2*π)) (C:=‖f‖)
        (ae_of_all _ fun θ => f.norm_coe_le_norm θ))

private theorem mean_ch (m : ℤ) : mean (ch m) = if m=0 then 1 else 0 := by
  change ∫ θ : AddCircle (2*π), fourier m θ ∂haarAddCircle = _
  split_ifs with hm
  · simp [hm]
  · exact integral_eq_zero_of_add_right_eq_neg (μ:=haarAddCircle)
      (fourier_add_half_inv_index hm (by positivity))

private theorem ch_mul (m n : ℤ) : ch m * ch n = ch (m+n) := by
  ext θ
  exact fourier_add.symm

private theorem ch_nat_mul (k : ℤ) (n : ℕ) (θ : AddCircle (2*π)) : ch ((n:ℤ)*k) θ = (ch k θ)^n := by
  induction n with
  | zero => simpa only [Nat.cast_zero,zero_mul,pow_zero] using (fourier_zero (x := θ))
  | succ n ih =>
    rw [Nat.cast_succ,add_mul,one_mul,pow_succ,← ch_mul]
    change ch _ θ * ch _ θ = _
    rw [ih]

private def expF (a : ℂ) (k : ℤ) : X := ∑' n : ℕ, (a^n/(n.factorial:ℂ)) • ch ((n:ℤ)*k)

private theorem expF_sum (a : ℂ) (k : ℤ) : HasSum
    (fun n : ℕ => (a^n/(n.factorial:ℂ)) • ch ((n:ℤ)*k)) (expF a k) := by
  apply Summable.hasSum
  apply Summable.of_norm
  simpa only [norm_smul,norm_div,norm_pow,Complex.norm_natCast,ch,fourier_norm,mul_one] using
    Real.summable_pow_div_factorial ‖a‖

private theorem expF_apply (a : ℂ) (k : ℤ) (θ : AddCircle (2*π)) :
    expF a k θ = Complex.exp (a*ch k θ) := by
  rw [Complex.exp_eq_exp_ℂ]
  refine ((ContinuousMap.evalCLM ℂ θ).hasSum (expF_sum a k)).unique ?_
  refine (NormedSpace.expSeries_div_hasSum_exp ℂ (a*ch k θ)).congr_fun fun n => ?_
  change a^n/(n.factorial:ℂ) * ch ((n:ℤ)*k) θ = _
  rw [ch_nat_mul,mul_pow]
  ring

private theorem mean_shifted (b : ℂ) (n : ℕ) :
    mean (ch (n+1:ℕ) * expF b (-1)) = b^(n+1)/((n+1).factorial:ℂ) := by
  have s := mean.hasSum ((expF_sum b (-1)).mul_left (ch (n+1:ℕ)))
  apply s.unique
  refine (hasSum_ite_eq (n+1) _).congr_fun fun k => ?_
  rw [mul_smul_comm,ch_mul,map_smul,mean_ch]
  by_cases hk : k=n+1
  · have hn : (↑(n+1):ℤ)+(k:ℤ)*(-1) = 0 := by omega
    rw [if_pos hn,if_pos hk,smul_eq_mul,mul_one,hk]
  · have hn : (↑(n+1):ℤ)+(k:ℤ)*(-1) ≠ 0 := by omega
    simp only [if_neg hn,if_neg hk,smul_zero]

private theorem mean_product (a b : ℂ) :
    HasSum (fun n : ℕ => (a^n/(n.factorial:ℂ))*(b^(n+1)/((n+1).factorial:ℂ)))
      (mean (ch 1 * expF a 1 * expF b (-1))) := by
  have s := mean.hasSum (((expF_sum a 1).mul_left (ch 1)).mul_right (expF b (-1)))
  exact s.congr_fun fun n => by
    rw [mul_smul_comm,smul_mul_assoc,map_smul,ch_mul,mul_one]
    rw [show (1:ℤ)+(n:ℤ) = ↑(n+1:ℕ) by omega,mean_shifted]
    rfl

/-- This identity also holds at z=0. The factor z carries the angular order. -/
private theorem mean_first_mode (z : ℂ) :
    let a := -Complex.I * conj z / 2
    let b := -Complex.I * z / 2
    mean (ch 1 * expF a 1 * expF b (-1)) = b * RegularBessel.profile 1 ((‖z‖:ℂ)^2) := by
  intro a b
  have hab : a*b = -((‖z‖:ℂ)^2)/4 := by
    dsimp [a,b]
    rw [← Complex.ofReal_pow,Complex.sq_norm,← Complex.mul_conj]
    linear_combination (z*conj z/4)*Complex.I_sq
  apply (mean_product a b).unique
  refine ((RegularBessel.hasSum_profile 1 ((‖z‖:ℂ)^2)).mul_left b).congr_fun fun n => ?_
  change _ = b * ((RegularBessel.coeff 1 n:ℂ)* _)
  have eq : ((RegularBessel.coeff 1 n : ℝ):ℂ) = (-1/4:ℂ)^n/(n.factorial:ℂ)/((n+1).factorial:ℂ) := by
    simp [RegularBessel.coeff,add_comm,div_eq_mul_inv]
  rw [eq,pow_succ b]
  calc
    _ = b*(a*b)^n/(n.factorial:ℂ)/((n+1).factorial:ℂ) := by rw [mul_pow]; ring
    _ = _ := by rw [hab,show -((‖z‖:ℂ)^2)/4 = (-1/4)*((‖z‖:ℂ)^2) by ring,mul_pow]; ring

private theorem mean_eq_turn (F : X) (a : ℝ) :
    mean F = ⨍ t in Icc a (a+2*π), F (t : AddCircle (2*π)) := by
  have hp : a ≤ a+2*π := by linarith [pi_pos]
  have h := fourierCoeff_eq_intervalIntegral (T:=2*π) (⇑F) 0 a
  simp only [fourierCoeff,neg_zero,fourier_zero,one_smul] at h
  rw [setAverage_eq,Real.volume_real_Icc_of_le hp,integral_Icc_eq_integral_Ioc,
    ← intervalIntegral.integral_of_le hp,add_sub_cancel_left]
  exact (h.trans (by rw [one_div]))

private theorem ch_one_real (t : ℝ) : ch 1 (t : AddCircle (2*π)) =
    (cos t : ℂ) + Complex.I * (sin t:ℂ) := by
  rw [ch,fourier_coe_apply,show 2*(π:ℂ)*Complex.I*(1:ℤ)*t/(2*π:ℝ) = (t:ℂ)*Complex.I by
    push_cast; field_simp]
  rw [Complex.exp_mul_I]
  simp [mul_comm]

/-- The exact first angular mode of the plane kernel, on a full turn
starting at an arbitrary angle, for the manuscript's normalized average. -/
theorem first_herglotz (β a : ℝ) (z : ℂ) :
    (⨍ t in Icc a (a+2*π), Density.modeOne β t * DiskGeometry.incidentPhase t z) =
      (1+Complex.I*(β:ℂ))*(z/2)*RegularBessel.profile 1 ((‖z‖:ℂ)^2) := by
  let A := -Complex.I * conj z / 2
  let B := -Complex.I * z / 2
  let c := (1+Complex.I*(β:ℂ))*Complex.I
  let F := c • (ch 1 * expF A 1 * expF B (-1))
  have h (t : ℝ) : Density.modeOne β t * DiskGeometry.incidentPhase t z = F (t : AddCircle (2*π)) := by
    have hneg : ch (-1) (t : AddCircle (2*π)) = conj (ch 1 (t : AddCircle (2*π))) := fourier_neg
    have hp : DiskGeometry.incidentPhase t z = Complex.exp
        (A*ch 1 (t:AddCircle (2*π))+B*ch (-1) (t:AddCircle (2*π))) := by
      rw [hneg,ch_one_real]
      apply congrArg Complex.exp
      dsimp [A,B]
      apply Complex.ext <;> simp [Complex.mul_re,Complex.mul_im,Complex.add_re,Complex.add_im] <;> ring
    change _ = c*(ch 1 _ * expF A 1 _ * expF B (-1) _)
    rw [hp,Complex.exp_add,expF_apply,expF_apply,ch_one_real]
    unfold Density.modeOne c
    ring
  rw [show (fun t => Density.modeOne β t * DiskGeometry.incidentPhase t z) =
    (fun t : ℝ => F (t : AddCircle (2*π))) from funext h,← mean_eq_turn]
  change mean (c • _) = _
  rw [map_smul,smul_eq_mul,mean_first_mode]
  dsimp [c]
  linear_combination -(1+Complex.I*(β:ℂ))*z/2*RegularBessel.profile 1 ((‖z‖:ℂ)^2)*Complex.I_sq

theorem first_ray_coefficient (a : ℂ) (m : ℤ) :
    fourierCoeff (fun θ : AddCircle (2*π) => a * fourier 1 θ) m =
      if m=1 then a else 0 := by
  change ∫ θ : AddCircle (2*π), ch (-m) θ * (a*ch 1 θ) ∂haarAddCircle = _
  have eq (θ : AddCircle (2*π)) : ch (-m) θ * (a*ch 1 θ) = a • ch (1-m) θ := by
    change _ = a * ch (1 + -m) θ
    rw [← ch_mul]
    change _ = a*(ch 1 θ * ch (-m) θ)
    ring
  simp_rw [eq,integral_smul]
  change a • mean (ch (1-m)) = _
  rw [mean_ch]
  by_cases h : m=1
  · simp [h]
  · rw [if_neg (show 1-m ≠ 0 by omega),if_neg h,smul_zero]

end OneWave.Reference
