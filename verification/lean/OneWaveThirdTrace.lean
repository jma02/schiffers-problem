import OneWaveThirdRay
import OneWaveLaunch
import OneWaveReferenceFourier

/-! # The second harmonic of the physical third-mode variation

After rotation by the inverse first character, taking the imaginary part
pairs the positive third coefficient of the original field with the
conjugate negative first coefficient. This identity holds for an arbitrary
absolutely summable control sequence.
-/

open Set Filter Topology MeasureTheory Real AddCircle
open scoped ComplexConjugate
noncomputable section

namespace OneWave.Observation
open Derivative Hankel
attribute [local instance] Regular.period_positive
open private OneWave.Reference.mean OneWave.Reference.mean_ch from OneWaveReferenceFourier

private abbrev CircleMaps := C(Regular.Angular,ℂ)
private abbrev e (k : ℤ) : CircleMaps := fourier k

private def readMode (k : ℤ) : CircleMaps →L[ℂ] ℂ :=
  OneWave.Reference.mean.comp (ContinuousLinearMap.mul ℂ CircleMaps (e (-k)))

private theorem readMode_single (k j : ℤ) (z : ℂ) :
    readMode k (z • e j) = if j = k then z else 0 := by
  change OneWave.Reference.mean (e (-k) * (z • e j)) = _
  rw [mul_smul_comm,map_smul,show e (-k) * e j = e (-k+j) from ContinuousMap.ext fun _ => fourier_add.symm,
    OneWave.Reference.mean_ch]
  split_ifs <;> simp_all
  omega

private theorem zpow_one_char (j : ℤ) (θ : Regular.Angular) : (e 1 θ)^j = e j θ := by
  induction θ using QuotientAddGroup.induction_on with
  | _ t =>
    change (fourier 1 (t : Regular.Angular))^j = fourier j (t : Regular.Angular)
    rw [Regular.character_coe,Regular.character_coe,← Complex.exp_int_mul]
    congr 1
    push_cast
    ring

private def radialAmplitude (h r : ℝ) (C : Coefficients) (j : ℤ) : ℂ :=
  realH j.natAbs r / realH j.natAbs h * C j

/-- The physical circle trace for regular incident mode +3 and the outgoing
field of an arbitrary normalized coefficient sequence. -/
def thirdTrace (h r : ℝ) (C : Coefficients) (θ : Regular.Angular) : ℂ :=
  (RegularBessel.J 3 r : ℂ) * fourier 3 θ + control h C (Regular.polar r θ)

/-- The rotated imaginary quadrature on the physical circle. -/
def thirdTraceQuadrature (h r : ℝ) (C : Coefficients) (θ : Regular.Angular) : ℝ :=
  (fourier (-1) θ * thirdTrace h r C θ).im

private theorem trace_expansion {h r : ℝ} (hh : 0 < h) (hr : h ≤ r) (C : Coefficients) :
    ∃ f : CircleMaps, (∀ θ, f θ = thirdTrace h r C θ) ∧ ∀ k,
      readMode k f = (if (3:ℤ) = k then (RegularBessel.J 3 r : ℂ) else 0) + radialAmplitude h r C k := by
  have rp := hh.trans_le hr
  let d := radialAmplitude h r C
  have hs : Summable (fun j : ℤ => d j • e j) := by
    obtain ⟨K,hK,bound⟩ := outgoing.real_bound (T:=r) hh
    refine Summable.of_norm_bounded ((norm_sum C).summable.mul_left K) ?_
    intro j
    rw [norm_smul,show ‖e j‖ = 1 from fourier_norm j,mul_one]
    exact (norm_mul _ _).trans_le <| mul_le_mul_of_nonneg_right
      (bound j.natAbs r ⟨hr,le_rfl⟩) (norm_nonneg _)
  let f : CircleMaps := (RegularBessel.J 3 r : ℂ) • e 3 + ∑' j, d j • e j
  refine ⟨f,?_,?_⟩
  · intro θ
    change _ + (∑' j, d j • e j : CircleMaps) θ = _ + _
    congr 1
    have he := (ContinuousMap.evalCLM ℂ θ).hasSum hs.hasSum
    apply he.unique
    have hw : ‖Regular.polar r θ‖ = r := (Regular.norm_polar r θ).trans (abs_of_pos rp)
    have hdir : Regular.polar r θ / (‖Regular.polar r θ‖:ℂ) = e 1 θ := by
      rw [hw,Regular.polar,Complex.real_smul]
      field_simp [Complex.ofReal_ne_zero.mpr rp.ne']
    have ho := Angular.outgoing_sum outgoing.toHankelAnalytic hh (z:=Regular.polar r θ) (by rwa [hw]) C
    apply ho.congr_fun
    intro j
    rw [hdir,hw,zpow_one_char]
    rfl
  · intro k
    rw [show f = _ from rfl,map_add,readMode_single]
    congr 1
    have he := (readMode k).hasSum hs.hasSum
    apply he.unique
    exact (hasSum_ite_eq k (d k)).congr_fun fun j => by
      simp only [readMode_single]; split_ifs <;> simp_all

private theorem read_quadrature (f : CircleMaps) :
    2 * Complex.I * fourierCoeff (fun θ => (((e (-1) θ * f θ).im : ℝ) : ℂ)) 2 =
      readMode 3 f - conj (readMode (-1) f) := by
  let μ := haarAddCircle (T:=2*π)
  have integrable (j : ℤ) : Integrable (fun θ => e j θ * f θ) μ :=
    ((e j).continuous.mul f.continuous).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  change _ * (∫ θ, e (-2) θ * _ ∂μ) =
    (∫ θ, e (-3) θ * f θ ∂μ) - conj (∫ θ, e 1 θ * f θ ∂μ)
  have hconj : Integrable (fun θ => conj (e 1 θ * f θ)) μ :=
    (Complex.continuous_conj.comp ((e 1).continuous.mul f.continuous)).integrable_of_hasCompactSupport
      (HasCompactSupport.of_compactSpace _)
  rw [← integral_const_mul,← integral_conj,← integral_sub (integrable _) hconj]
  apply integral_congr_ae
  apply ae_of_all
  intro θ
  have hsub := Complex.sub_conj (e (-1) θ * f θ)
  push_cast at hsub
  have hi : e (-2) θ * e (-1) θ = e (-3) θ := fourier_add.symm
  have hj : e (-2) θ * conj (e (-1) θ) = conj (e 1 θ) := by
    rw [← fourier_neg, ← fourier_neg, ← fourier_add]
    norm_num
  dsimp only
  rw [map_mul] at hsub ⊢
  linear_combination -(e (-2) θ) * hsub + (f θ) * hi - (conj (f θ)) * hj

/-- Twice i times the second Fourier coefficient of the real quadrature is
exactly the third-mode residual of the two normalized controls. -/
theorem thirdTrace_second_coefficient {h r : ℝ} (hh : 0 < h) (hr : h ≤ r) (C : Coefficients) :
    2 * Complex.I * fourierCoeff (fun θ => (thirdTraceQuadrature h r C θ : ℂ)) 2 =
      thirdBlock (C 3 / realH 3 h) (C (-1) / realH 1 h) r := by
  obtain ⟨f,he,hm⟩ := trace_expansion hh hr C
  have hf : (fun θ => (thirdTraceQuadrature h r C θ : ℂ)) =
      (fun θ => (((e (-1) θ * f θ).im : ℝ) : ℂ)) := by
    funext θ
    rw [he]; rfl
  rw [hf,read_quadrature,hm,hm]
  norm_num [thirdBlock,radialAmplitude]
  ring

private theorem thirdBlock_zero_of_quadrature {h r : ℝ} (hh : 0 < h) (hr : h ≤ r)
    (C : Coefficients) (h0 : ∀ θ, thirdTraceQuadrature h r C θ = 0) :
    thirdBlock (C 3 / realH 3 h) (C (-1) / realH 1 h) r = 0 := by
  rw [← thirdTrace_second_coefficient hh hr C]
  simp [h0,fourierCoeff]

/-- Matching the physical quadrature on two reference circles prevents an
identically vanishing quadrature on a third circle with nonzero oriented area. -/
theorem exists_nonzero_thirdTrace {h a b c β : ℝ} (hh : 0 < h) (ha : h ≤ a) (hb : h ≤ b)
    (hc : h ≤ c) (za : Reference.profile (realH 1) β a = 0)
    (zb : Reference.profile (realH 1) β b = 0) (zc : Reference.profile (realH 1) β c = 0)
    (harea : thirdArea a b c ≠ 0) (C : Coefficients)
    (wa : ∀ θ, thirdTraceQuadrature h a C θ = 0) (wb : ∀ θ, thirdTraceQuadrature h b C θ = 0) :
    ∃ θ, thirdTraceQuadrature h c C θ ≠ 0 := by
  by_contra! wall
  exact thirdBlock_ne_of_noncollinear (hh.trans_le ha) (hh.trans_le hb) (hh.trans_le hc)
    za zb zc harea _ _ (thirdBlock_zero_of_quadrature hh ha C wa)
    (thirdBlock_zero_of_quadrature hh hb C wb) (thirdBlock_zero_of_quadrature hh hc C wall)

/-- In the small-inner-wall regime the same incident mode detects every later
reference root, even if the coefficient variation has other angular orders. -/
theorem eventually_all_third_traces :
    ∀ᶠ a : ℝ in 𝓝[>] 0,
      let Z := Reference.profile (realH 1) (-(realH 1 a).re / (realH 1 a).im)
      Z a = 0 ∧ ∃ b ∈ Icc (2:ℝ) 10, a < b ∧ Z b = 0 ∧ (∀ t ∈ Ioo a b, 0 < Z t) ∧
        ∀ h > 0, h ≤ a → ∀ C : Coefficients, (∀ θ, thirdTraceQuadrature h a C θ = 0) →
          (∀ θ, thirdTraceQuadrature h b C θ = 0) →
          ∀ r > b, Z r = 0 → ∃ θ, thirdTraceQuadrature h r C θ ≠ 0 := by
  filter_upwards [eventually_all_third_blocks] with a ha
  obtain ⟨za,b,hb,hab,zb,hpos,read⟩ := ha
  refine ⟨za,b,hb,hab,zb,hpos,?_⟩
  intro h hh hha C wa wb r hr zr
  by_contra! wall
  exact read _ _ (thirdBlock_zero_of_quadrature hh hha C wa)
    (thirdBlock_zero_of_quadrature hh (hha.trans hab.le) C wb) r hr zr
    (thirdBlock_zero_of_quadrature hh ((hha.trans hab.le).trans hr.le) C wall)

/-- A single real component of the normalized Fourier coefficient detects all
later circles. The test angle rotates the extracted coefficient. -/
theorem eventually_common_third_trace_component :
    ∀ᶠ a : ℝ in 𝓝[>] 0,
      let Z := Reference.profile (realH 1) (-(realH 1 a).re / (realH 1 a).im)
      Z a = 0 ∧ ∃ b ∈ Icc (2:ℝ) 10, a < b ∧ Z b = 0 ∧ (∀ t ∈ Ioo a b, 0 < Z t) ∧
        ∃ φ ∈ ({0,Real.pi / 4} : Set ℝ), ∀ h > 0, h ≤ a → ∀ C : Coefficients,
          (∀ θ, thirdTraceQuadrature h a C θ = 0) → (∀ θ, thirdTraceQuadrature h b C θ = 0) →
          ∀ r > b, Z r = 0 →
            (Complex.exp (((2*φ : ℝ):ℂ) * Complex.I) *
              (2 * Complex.I * fourierCoeff (fun θ => (thirdTraceQuadrature h r C θ : ℂ)) 2)).im ≠ 0 := by
  filter_upwards [eventually_all_third_blocks_common_angle] with a ha
  obtain ⟨za,b,hb,hab,zb,hpos,φ,hφ,read⟩ := ha
  refine ⟨za,b,hb,hab,zb,hpos,φ,hφ,?_⟩
  intro h hh hha C wa wb r hr zr
  rw [thirdTrace_second_coefficient hh ((hha.trans hab.le).trans hr.le)]
  exact read _ _ (thirdBlock_zero_of_quadrature hh hha C wa)
    (thirdBlock_zero_of_quadrature hh (hha.trans hab.le) C wb) r hr zr

end OneWave.Observation
