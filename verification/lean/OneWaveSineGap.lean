import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.LinearAlgebra.BilinearMap
import Mathlib.Topology.ContinuousMap.Algebra

/-!
# A Dirichlet energy estimate on the sine interval

Adding the first two sine modes makes a Dirichlet function vanish at both
trisection points of [0, π]. On each third, a tangent multiplier of frequency
8/3 gives a squared-frequency bound above 7. Integration by parts computes
the change in energy under each mode shift. Orthogonality keeps the pairing
with the continuous test function fixed.
-/

open Set MeasureTheory Real intervalIntegral
noncomputable section
namespace Schiffer.Square

/-- A nonsingular tangent multiplier on an interval of length at most π/3
gives an energy bound strictly above the constant 7 used in the sine gap. -/
private theorem short_interval {f : ℝ → ℝ} (hf : ContDiff ℝ 1 f) {a b : ℝ}
    (hab : a ≤ b) (width : b - a ≤ π / 3) (ha : f a = 0) (hb : f b = 0) :
    7 * (∫ x in a..b, f x ^ 2) ≤ ∫ x in a..b, (deriv f x)^2 := by
  let k : ℝ := 8 / 3
  let phase := fun x : ℝ => k * (x - (a+b)/2)
  let t := fun x => k * tan (phase x)
  have phase' (x : ℝ) : HasDerivAt phase k x := by
    simpa [phase] using ((hasDerivAt_id x).sub_const ((a+b)/2)).const_mul k
  have dt (x : ℝ) (hx : x ∈ (uIcc a b)) : HasDerivAt t (k^2 + (t x)^2) x := by
    rw [uIcc_of_le hab] at hx
    have ang : phase x ∈ Ioo (-(π/2)) (π/2) := by
      dsimp [phase,k]
      constructor <;> linarith [hx.1,hx.2,pi_pos]
    have hc := (cos_pos_of_mem_Ioo ang).ne'
    have sec : 1 / cos (phase x)^2 = 1 + tan (phase x)^2 := by
      rw [one_div,← inv_one_add_tan_sq hc,inv_inv]
    convert (((hasDerivAt_tan hc).comp x (phase' x)).const_mul k) using 1
    rw [sec]
    dsimp [t]
    ring
  have df (x : ℝ) := (hf.differentiable (by norm_num) x).hasDerivAt
  have dc : Continuous (deriv f) := hf.continuous_deriv (by norm_num)
  have tc : ContinuousOn t (uIcc a b) := fun x hx => (dt x hx).continuousAt.continuousWithinAt
  let h := fun x => (2*f x*deriv f x)*t x + (f x)^2 * (k^2 + (t x)^2)
  have dh (x : ℝ) (hx : x ∈ (uIcc a b)) :
      HasDerivAt (fun y => (f y)^2 * t y) (h x) x := by
    convert ((df x).pow 2).mul (dt x hx) using 1
    dsimp [h]
    ring
  have hi : IntervalIntegrable h volume a b := by
    apply ContinuousOn.intervalIntegrable
    exact (((continuousOn_const.mul hf.continuous.continuousOn).mul dc.continuousOn).mul tc).add
      ((hf.continuous.continuousOn.pow 2).mul (continuousOn_const.add (tc.pow 2)))
  have primitive := integral_eq_sub_of_hasDerivAt dh hi
  simp only [ha,hb,zero_pow (by decide : 2 ≠ 0),zero_mul,sub_self] at primitive
  have fi := (hf.continuous.pow 2).intervalIntegrable (μ := volume) a b
  have di := (dc.pow 2).intervalIntegrable (μ := volume) a b
  have cmp := integral_mono_on hab (fi.const_mul 7) (di.add hi) (by
    intro x _
    dsimp [h,k]
    nlinarith only [sq_nonneg (deriv f x + f x * t x), sq_nonneg (f x)])
  simpa only [intervalIntegral.integral_const_mul,Pi.add_apply,integral_add di hi,primitive,add_zero] using cmp

/-- Dirichlet functions vanishing at both interior trisection points. -/
theorem sine_trisection_gap {f : ℝ → ℝ} (hf : ContDiff ℝ 1 f) (h₀ : f 0 = 0)
    (h₁ : f (π/3) = 0) (h₂ : f (2*π/3) = 0) (h₃ : f π = 0) :
    7 * (∫ x in 0..π, f x ^ 2) ≤ ∫ x in 0..π, (deriv f x)^2 := by
  have h01 := short_interval hf (by linarith [pi_pos]) (by linarith) h₀ h₁
  have h12 := short_interval hf (by linarith [pi_pos]) (by linarith) h₁ h₂
  have h23 := short_interval hf (by linarith [pi_pos]) (by linarith) h₂ h₃
  have parts {g : ℝ → ℝ} (hg : Continuous g) :
      (∫ x in 0..π/3, g x) + (∫ x in π/3..2*π/3, g x) +
      (∫ x in 2*π/3..π, g x) = ∫ x in 0..π, g x := by
    rw [integral_add_adjacent_intervals (hg.intervalIntegrable ..) (hg.intervalIntegrable ..),
      integral_add_adjacent_intervals (hg.intervalIntegrable ..) (hg.intervalIntegrable ..)]
  linarith only [h01,h12,h23,parts (hf.continuous.pow 2),
    parts ((hf.continuous_deriv (by norm_num)).pow 2)]

private abbrev CFun := C(ℝ,ℝ)

private def mass : CFun →ₗ[ℝ] CFun →ₗ[ℝ] ℝ :=
  LinearMap.mk₂ ℝ (fun (f g : CFun) => ∫ x in 0..π, f x * g x)
    (by
      intro f g h
      simp only [ContinuousMap.add_apply,add_mul]
      exact integral_add ((f.continuous.mul h.continuous).intervalIntegrable ..)
        ((g.continuous.mul h.continuous).intervalIntegrable ..))
    (by
      intro r f g
      simp only [ContinuousMap.smul_apply,smul_eq_mul,mul_assoc,intervalIntegral.integral_const_mul])
    (by
      intro f g h
      simp only [ContinuousMap.add_apply,mul_add]
      exact integral_add ((f.continuous.mul g.continuous).intervalIntegrable ..)
        ((f.continuous.mul h.continuous).intervalIntegrable ..))
    (by
      intro r f g
      simp only [ContinuousMap.smul_apply,smul_eq_mul,mul_left_comm (f _ ) r,intervalIntegral.integral_const_mul])

private theorem mass_symm (f g : CFun) : mass f g = mass g f := by
  apply intervalIntegral.integral_congr
  intro x _
  exact mul_comm _ _

private theorem mass_nonneg (f : CFun) : 0 ≤ mass f f :=
  intervalIntegral.integral_nonneg pi_pos.le fun x _ => mul_self_nonneg (f x)

/-- The sine eigenfunctions and their first derivatives. -/
private def mode (n : ℕ) : CFun :=
  ⟨fun x => sin (n*x), continuous_sin.comp (continuous_const.mul continuous_id)⟩

private def slope (n : ℕ) : CFun :=
  ⟨fun x => n*cos (n*x), continuous_const.mul (continuous_cos.comp (continuous_const.mul continuous_id))⟩

private theorem mode_deriv (n : ℕ) (x : ℝ) : HasDerivAt (mode n) (slope n x) x := by
  simpa [mode,slope,mul_comm] using (((hasDerivAt_id x).const_mul (n:ℝ)).sin)

private theorem mode_ends (n : ℕ) : mode n 0 = 0 ∧ mode n π = 0 := by
  simp [mode,sin_nat_mul_pi]

private theorem eigen (n : ℕ) (f d : CFun) (hd : ∀ x, HasDerivAt f (d x) x)
    (h0 : f 0 = 0) (hp : f π = 0) :
    mass (slope n) d = (n:ℝ)^2 * mass (mode n) f := by
  have hs x : HasDerivAt (slope n) (-((n:ℝ)^2) * mode n x) x := by
    convert ((((hasDerivAt_id x).const_mul (n:ℝ)).cos).const_mul (n:ℝ)) using 1
    dsimp [mode]
    ring
  have ibp := integral_mul_deriv_eq_deriv_mul (fun x (_ : x ∈ uIcc 0 π) => hs x)
    (fun x _ => hd x) ((continuous_const.mul (mode n).continuous).intervalIntegrable ..)
    (d.continuous.intervalIntegrable ..)
  simp only [hp,h0,mul_zero,sub_zero,zero_sub,mul_assoc,intervalIntegral.integral_const_mul,neg_mul,intervalIntegral.integral_neg,neg_neg] at ibp
  exact ibp

private def shiftedEnergy (f d : CFun) := mass d d - 4 * mass f f

/-- Shifting by the second mode leaves the shifted energy unchanged. For
the first mode the correction is a scalar quadratic in its coefficient. -/
private theorem shift_mode (n : ℕ) (a : ℝ) (f d : CFun) (hd : ∀ x, HasDerivAt f (d x) x)
    (h0 : f 0 = 0) (hp : f π = 0) :
    shiftedEnergy (f + a • mode n) (d + a • slope n) =
      shiftedEnergy f d + ((n:ℝ)^2-4) *
        (2*a*mass (mode n) f + a^2 * mass (mode n) (mode n)) := by
  simp only [shiftedEnergy,map_add,map_smul,LinearMap.add_apply,LinearMap.smul_apply,smul_eq_mul]
  rw [mass_symm d (slope n),mass_symm f (mode n),eigen n f d hd h0 hp,
    eigen n _ _ (mode_deriv n) (mode_ends n).1 (mode_ends n).2]
  ring

private theorem mode_one_mass : mass (mode 1) (mode 1) = π/2 := by
  change (∫ x in 0..π, sin ((1:ℕ)*x) * sin ((1:ℕ)*x)) = π/2
  simp [← sq,integral_sin_sq]



private theorem trisection_correction (f : CFun) :
    ∃ a b : ℝ, (f + a • mode 1 + b • mode 2) (π/3) = 0 ∧
      (f + a • mode 1 + b • mode 2) (2*π/3) = 0 := by
  let z := sin (π/3)
  have nz : z ≠ 0 := (sin_pos_of_pos_of_lt_pi (by linarith [pi_pos]) (by linarith [pi_pos])).ne'
  have twice : sin (2*(π/3)) = z := by rw [show 2*(π/3) = π - π/3 by ring,sin_pi_sub]
  have four : sin (2*(2*π/3)) = -z := by rw [show 2*(2*π/3) = π/3 + π by ring,sin_add_pi]
  have two : sin (2*π/3) = z := by convert twice using 2; ring
  refine ⟨-(f (π/3) + f (2*π/3))/(2*z), (f (2*π/3)-f (π/3))/(2*z),?_⟩
  constructor <;>
    simp only [ContinuousMap.add_apply,ContinuousMap.smul_apply,smul_eq_mul,mode,
      ContinuousMap.coe_mk,Nat.cast_one,one_mul,Nat.cast_ofNat,twice,two,four] <;>
    dsimp only [z] at * <;> field_simp <;> ring

private theorem gap_bound (f d g : CFun) (hf : ContDiff ℝ 1 f) (hd : ∀ x, HasDerivAt f (d x) x)
    (h0 : f 0 = 0) (hp : f π = 0) (g1 : mass (mode 1) g = 0) (g2 : mass (mode 2) g = 0) :
    4 * mass f f - 3 * (2/π) * (mass (mode 1) f)^2 +
      6 * mass f g - 3 * mass g g ≤ mass d d := by
  obtain ⟨a,b,h₁,h₂⟩ := trisection_correction f
  let F := f + a • mode 1
  let D := d + a • slope 1
  let H := F + b • mode 2
  let V := D + b • slope 2
  have dF (x : ℝ) : HasDerivAt F (D x) x :=
    (hd x).add ((mode_deriv 1 x).const_mul a)
  have dH (x : ℝ) : HasDerivAt H (V x) x :=
    (dF x).add ((mode_deriv 2 x).const_mul b)
  have smooth (n : ℕ) : ContDiff ℝ 1 (mode n) :=
    contDiff_sin.comp (contDiff_const.mul contDiff_id)
  have smoothH : ContDiff ℝ 1 H :=
    (hf.add (contDiff_const.mul (smooth 1))).add (contDiff_const.mul (smooth 2))
  have fz : F 0 = 0 := by simp [F,h0,(mode_ends 1).1]
  have fp : F π = 0 := by simp [F,hp,(mode_ends 1).2]
  have hz : H 0 = 0 := by simp [H,fz,(mode_ends 2).1]
  have hp' : H π = 0 := by simp [H,fp,(mode_ends 2).2]
  have hgap : 7 * mass H H ≤ mass V V := by
    have h := sine_trisection_gap smoothH hz h₁ h₂ hp'
    simpa only [(funext fun x => (dH x).deriv : deriv (H : ℝ → ℝ) = V),sq] using h
  -- The square of H - g bounds the coupling term once the thirds are summed.
  have young := mass_nonneg (H-g)
  simp only [map_sub,LinearMap.sub_apply,mass_symm g H] at young
  have hg : mass H g = mass f g := by
    simp [H,F,g1,g2]
  have second : shiftedEnergy H V = shiftedEnergy F D := by
    simpa only [Nat.cast_ofNat, show (2 : ℝ)^2 - 4 = 0 by norm_num, zero_mul, add_zero]
      using shift_mode 2 b F D dF fz fp
  have first := shift_mode 1 a f d hd h0 hp
  change shiftedEnergy F D = _ at first
  rw [mode_one_mass] at first
  norm_num at first
  -- Completing the first-mode square removes the unknown trisection coefficient.
  have correction : 0 ≤ π / 2 * (a + (2/π)*mass (mode 1) f)^2 := by positivity
  have scalar : 0 ≤ π / 2*a^2 + 2*a*mass (mode 1) f + (2/π)*(mass (mode 1) f)^2 := by
    convert correction using 1
    field_simp [pi_ne_zero]
    ring
  unfold shiftedEnergy at first second
  rw [hg] at young
  linarith only [hgap,young,second,first,scalar]

/-- Dirichlet energy dominates the two-mode corrected expression for every
continuous test function orthogonal to the first two sine modes. -/
theorem sine_gap {f g : ℝ → ℝ} (hf : ContDiff ℝ 1 f) (h0 : f 0 = 0)
    (hp : f π = 0) (hg : Continuous g)
    (g1 : (∫ x in Icc (0:ℝ) π, g x * sin x) = 0)
    (g2 : (∫ x in Icc (0:ℝ) π, g x * sin (2*x)) = 0) :
    4 * (∫ x in Icc (0:ℝ) π, f x ^ 2) -
      3 * (2/π) * (∫ x in Icc (0:ℝ) π, f x * sin x)^2 +
      6 * (∫ x in Icc (0:ℝ) π, f x * g x) -
      3 * (∫ x in Icc (0:ℝ) π, g x ^ 2) ≤ ∫ x in Icc (0:ℝ) π, (deriv f x)^2 := by
  let F : CFun := ⟨f,hf.continuous⟩
  let D : CFun := ⟨deriv f,hf.continuous_deriv (by norm_num)⟩
  let G : CFun := ⟨g,hg⟩
  have moments (n : ℕ) (w : CFun) :
      mass (mode n) w = ∫ x in Icc (0:ℝ) π, w x * sin (n*x) := by
    rw [mass_symm]
    simp only [mass,LinearMap.mk₂_apply,mode,ContinuousMap.coe_mk,
      integral_of_le pi_pos.le,integral_Icc_eq_integral_Ioc]
  have h1 : mass (mode 1) G = 0 := by simpa [moments,G] using g1
  have h2 : mass (mode 2) G = 0 := by simpa [moments,G] using g2
  have h := gap_bound F D G hf (fun x => (hf.differentiable (by norm_num) x).hasDerivAt) h0 hp h1 h2
  rw [moments] at h
  simpa only [mass,LinearMap.mk₂_apply,F,D,G,ContinuousMap.coe_mk,integral_of_le pi_pos.le,
    integral_Icc_eq_integral_Ioc,Nat.cast_one,one_mul,sq] using h

end Schiffer.Square
