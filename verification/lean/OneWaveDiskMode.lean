import OneWaveDiskAnalytic
import FiniteRellichMoments

/-! # Directional recurrences for the planar outgoing cylindrical modes -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter InnerProductSpace
open scoped Topology ComplexConjugate RealInnerProductSpace
open private Schiffer.Rellich.dir_norm from FiniteRellichMoments
noncomputable section

/-- The positive mode equals r⁻ⁿ Hₙ(r) zⁿ; reflecting its argument gives
the corresponding negative angular mode. -/
def cylindrical (H : ℕ → ℂ → ℂ) (n : ℕ) (z : ℂ) := (H n ‖z‖/(‖z‖:ℂ)^n)*z^n

theorem cylindrical_eq_phase (H : ℕ → ℂ → ℂ) (n : ℕ) (z : ℂ) :
    cylindrical H n z = H n ‖z‖ * (angularUnit z)^n := by
  simp only [cylindrical,angularUnit,div_pow]; ring

theorem HankelAnalytic.cylindrical_analytic {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    (n : ℕ) {z : ℂ} (hz : z ≠ 0) : AnalyticAt ℝ (cylindrical H n) z := by
  have hn : AnalyticAt ℝ (fun w : ℂ => (‖w‖:ℂ)) z :=
    (Complex.ofRealCLM.analyticAt _).comp (f:=fun w : ℂ => ‖w‖) (contDiffAt_norm ℝ hz).analyticAt
  simp only [funext (cylindrical_eq_phase H n)]
  exact (((h.analytic n _ (norm_pos_iff.mpr hz)).restrictScalars).comp (f:=fun w : ℂ => (‖w‖:ℂ)) hn).mul
    ((angularUnit_analytic hz).pow n)

theorem HankelOutgoing.factor_deriv {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (n : ℕ) {r : ℝ} (hr : 0 < r) : HasDerivAt (fun s : ℝ => H n s/(s:ℂ)^n)
      (-H (n+1) r/(r:ℂ)^n) r := by
  have hn : (r:ℂ) ≠ 0 := by exact_mod_cast hr.ne'
  have dc : HasDerivAt (fun s : ℝ => (s:ℂ)) 1 r := by
    simpa using (hasDerivAt_id' r).ofReal_comp
  convert (h.deriv n r hr).div (dc.pow n) (pow_ne_zero n hn) using 1
  cases n with
  | zero => simp
  | succ n =>
    simp only [Pi.pow_apply,Nat.succ_sub_one,mul_one,Nat.cast_add,Nat.cast_one,Complex.ofReal_div,
      Complex.ofReal_add,Complex.ofReal_natCast,Complex.ofReal_one]
    field_simp
    ring

theorem HankelOutgoing.cylindrical_dir {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (n : ℕ) {z : ℂ} (hz : z ≠ 0) (v : ℂ) :
    fderiv ℝ (cylindrical H n) z v =
      (-H (n+1) ‖z‖ / (‖z‖:ℂ)^n) * (⟪v,z⟫_ℝ/‖z‖:ℝ) * z^n +
        (H n ‖z‖/(‖z‖:ℂ)^n) * ((n:ℂ)*z^(n-1)*v) := by
  have dr := ((contDiffAt_norm (n:=1) ℝ hz).differentiableAt le_rfl).hasFDerivAt
  have da := (h.factor_deriv n (norm_pos_iff.mpr hz)).hasFDerivAt.comp z dr
  have dp := hasFDerivAt_pow (𝕜:=ℝ) n (x:=z)
  have df := da.mul dp
  change fderiv ℝ (fun z : ℂ => (H n ‖z‖/(‖z‖:ℂ)^n)*z^n) z v = _
  refine (congrArg (fun L : ℂ →L[ℝ] ℂ => L v) df.fderiv).trans ?_
  have nr : fderiv ℝ norm z v = ⟪v,z⟫_ℝ/‖z‖ := Schiffer.Rellich.dir_norm hz v
  simp only [Function.comp_apply,ContinuousLinearMap.one_apply,ContinuousLinearMap.add_apply,ContinuousLinearMap.smul_apply,ContinuousLinearMap.id_apply,
    ContinuousLinearMap.comp_apply,ContinuousLinearMap.smulRight_apply,smul_eq_mul,nsmul_eq_mul,Complex.real_smul,nr]
  ring

private theorem conj_as_div {z : ℂ} (h : z ≠ 0) : conj z = (‖z‖:ℂ)^2/z := by
  apply (eq_div_iff h).mpr
  rw [mul_comm,Complex.mul_conj,←Complex.ofReal_pow,Complex.normSq_eq_norm_sq]

/-- Raising and lowering of angular order under Cartesian directional
differentiation. -/
theorem HankelOutgoing.dir_succ {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (n : ℕ) {z : ℂ} (hz : z ≠ 0) (v : ℂ) :
    fderiv ℝ (cylindrical H (n+1)) z v =
      (v*cylindrical H n z - conj v*cylindrical H (n+2) z)/2 := by
  have hr := norm_pos_iff.mpr hz
  have hn : (‖z‖:ℂ) ≠ 0 := by exact_mod_cast hr.ne'
  have order :=  h.recurrence n ‖z‖ hr
  have rel : H n ‖z‖ = ((2*((n:ℝ)+1)/‖z‖:ℝ):ℂ)*H (n+1) ‖z‖ - H (n+2) ‖z‖ := by rw [order]; ring
  rw [h.cylindrical_dir _ hz,Complex.inner,Complex.ofReal_div,Complex.re_eq_add_conj,
    map_mul,Complex.conj_conj,conj_as_div hz]
  simp only [cylindrical,Nat.add_sub_cancel,Nat.cast_add,Nat.cast_one]
  rw [rel]
  push_cast
  rw [show n+2=(n+1)+1 by omega]
  simp only [pow_succ]
  field_simp
  ring

theorem HankelOutgoing.dir_zero {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    {z : ℂ} (hz : z ≠ 0) (v : ℂ) :
    fderiv ℝ (cylindrical H 0) z v =
      -(conj v*cylindrical H 1 z + v*cylindrical H 1 (conj z))/2 := by
  have hn : (‖z‖:ℂ) ≠ 0 := by exact_mod_cast norm_ne_zero_iff.mpr hz
  rw [h.cylindrical_dir _ hz,Complex.inner,Complex.ofReal_div,Complex.re_eq_add_conj,
    map_mul,Complex.conj_conj]
  simp only [cylindrical,Complex.norm_conj,Nat.zero_add,pow_zero,div_one,zero_mul,
    mul_zero,add_zero,mul_one,pow_one,Nat.cast_zero]
  ring

/-- Reflection with the conventional sign H_{−n}=(-1)ⁿHₙ makes the
directional recurrence independent of the sign of the Fourier index. -/
def lowerCylindrical (H : ℕ → ℂ → ℂ) (n : ℕ) (z : ℂ) :=
  (-1:ℂ)^n * cylindrical H n (conj z)

def signedCylindrical (H : ℕ → ℂ → ℂ) : ℤ → ℂ → ℂ
  | .ofNat n => cylindrical H n
  | .negSucc n => lowerCylindrical H (n+1)

theorem HankelAnalytic.lower_analytic {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    (n : ℕ) {z : ℂ} (hz : z ≠ 0) : AnalyticAt ℝ (lowerCylindrical H n) z :=
  analyticAt_const.mul ((h.cylindrical_analytic n ((map_ne_zero (starRingEnd ℂ)).mpr hz)).comp
    (f:=fun w : ℂ => conj w) ((Complex.conjCLE : ℂ →L[ℝ] ℂ).analyticAt z))

theorem HankelAnalytic.signed_analytic {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    (k : ℤ) {z : ℂ} (hz : z ≠ 0) : AnalyticAt ℝ (signedCylindrical H k) z := by
  cases k with
  | ofNat n => exact h.cylindrical_analytic n hz
  | negSucc n => exact h.lower_analytic _ hz

theorem HankelOutgoing.dir_lower {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (n : ℕ) {z : ℂ} (hz : z ≠ 0) (v : ℂ) :
    fderiv ℝ (lowerCylindrical H (n+1)) z v =
      (v*lowerCylindrical H (n+2) z - conj v*lowerCylindrical H n z)/2 := by
  have hc : conj z ≠ 0 := (map_ne_zero (starRingEnd ℂ)).mpr hz
  have A := (h.cylindrical_analytic (n+1) hc).differentiableAt.hasFDerivAt.comp z
    ((Complex.conjCLE : ℂ →L[ℝ] ℂ).hasFDerivAt)
  have D := A.const_mul ((-1:ℂ)^(n+1))
  refine (congrArg (fun L : ℂ →L[ℝ] ℂ => L v) D.fderiv).trans ?_
  simp only [ContinuousLinearMap.smul_apply,smul_eq_mul,ContinuousLinearMap.comp_apply]
  change (-1:ℂ)^(n+1)*fderiv ℝ (cylindrical H (n+1)) (conj z) (conj v) = _
  rw [h.dir_succ n hc,Complex.conj_conj]
  simp only [lowerCylindrical,pow_succ]
  ring

theorem HankelOutgoing.dir_signed {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (k : ℤ) {z : ℂ} (hz : z ≠ 0) (v : ℂ) :
    fderiv ℝ (signedCylindrical H k) z v =
      (v*signedCylindrical H (k-1) z - conj v*signedCylindrical H (k+1) z)/2 := by
  cases k with
  | ofNat n =>
    cases n with
    | zero =>
      change fderiv ℝ (cylindrical H 0) z v = (v*lowerCylindrical H 1 z - conj v*cylindrical H 1 z)/2
      rw [h.dir_zero hz]
      simp only [lowerCylindrical,pow_one]
      ring
    | succ n =>
      change fderiv ℝ (cylindrical H (n+1)) z v = _
      rw [h.dir_succ n hz,show Int.ofNat (n+1)-1=Int.ofNat n by change (↑(n+1:ℕ):ℤ)-1=(n:ℤ); push_cast; ring]
      rfl
  | negSucc n =>
    cases n with
    | zero =>
      change fderiv ℝ (lowerCylindrical H 1) z v = (v*lowerCylindrical H 2 z-conj v*cylindrical H 0 z)/2
      rw [h.dir_lower 0 hz]
      simp [lowerCylindrical,cylindrical]
    | succ n =>
      change fderiv ℝ (lowerCylindrical H ((n+1)+1)) z v = _
      rw [h.dir_lower (n+1) hz]
      rfl

private theorem second_direction {f : ℂ → ℂ} {z : ℂ} (hf : ContDiffAt ℝ 2 f z) (v : ℂ) :
    iteratedFDeriv ℝ 2 f z ![v,v] = fderiv ℝ (fun y => fderiv ℝ f y v) z v := by
  rw [fderiv_clm_apply ((hf.fderiv_right (by decide : (1 : WithTop ℕ∞)+1 ≤ 2)).differentiableAt le_rfl)
    (differentiableAt_const _), iteratedFDeriv_two_apply]
  simp

private theorem signed_second {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (k : ℤ) {z : ℂ} (hz : z ≠ 0) (v : ℂ) :
    let m (i : ℤ) := signedCylindrical H i z
    fderiv ℝ (fun y => fderiv ℝ (signedCylindrical H k) y v) z v =
      (v*(v*m (k-2)-conj v*m k) - conj v*(v*m k-conj v*m (k+2)))/4 := by
  have eq : (fun w => fderiv ℝ (signedCylindrical H k) w v) =ᶠ[𝓝 z]
      (fun w => (v*signedCylindrical H (k-1) w-conj v*signedCylindrical H (k+1) w)*(2:ℂ)⁻¹) := by
    filter_upwards [eventually_ne_nhds hz] with w hw
    rw [h.dir_signed k hw,div_eq_mul_inv]
  rw [eq.fderiv_eq]
  have L := (h.signed_analytic (k-1) hz).differentiableAt.hasFDerivAt
  have U := (h.signed_analytic (k+1) hz).differentiableAt.hasFDerivAt
  have D := ((L.const_mul v).sub (U.const_mul (conj v))).mul_const ((2:ℂ)⁻¹)
  refine (congrArg (fun L : ℂ →L[ℝ] ℂ => L v) D.fderiv).trans ?_
  simp only [ContinuousLinearMap.smul_apply,ContinuousLinearMap.sub_apply,smul_eq_mul]
  rw [h.dir_signed _ hz,h.dir_signed _ hz,show k-1-1=k-2 by omega,show k-1+1=k by omega,
    show k+1-1=k by omega,show k+1+1=k+2 by omega]
  ring

/-- Each outgoing cylindrical mode solves the physical Helmholtz equation
throughout the punctured plane, from just the radial recurrences. -/
theorem HankelOutgoing.signed_pde {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (k : ℤ) {z : ℂ} (hz : z ≠ 0) :
    laplacian (signedCylindrical H k) z = -signedCylindrical H k z := by
  have reg : ContDiffAt ℝ 2 (signedCylindrical H k) z := (h.signed_analytic k hz).contDiffAt
  rw [laplacian_eq_iteratedFDeriv_complexPlane]
  change iteratedFDeriv ℝ 2 _ z ![1,1] + iteratedFDeriv ℝ 2 _ z ![Complex.I,Complex.I] = _
  rw [second_direction reg,second_direction reg,signed_second h k hz,signed_second h k hz]
  simp only [map_one,Complex.conj_I,one_mul,neg_mul]
  ring_nf
  simp [Complex.I_sq]
  ring

end
end OneWave.DiskGeometry
