import OneWaveClearPaths
import OneWaveHankelSeed
import OneWaveLevelConvergence
import Mathlib.Analysis.Complex.HasPrimitives

/-! # The order-zero disk response at its pole

The mixed Hankel–Bessel Wronskian gives the derivative of the normalized
quotient by the regular solution. Subtracting the derivative of the logarithm
leaves a holomorphic differential in the squared radius.
-/

open Set Filter Metric Topology
noncomputable section

namespace OneWave.Hankel

open RegularBessel

/-- The leading monopole multiplier for the parameter `1 / log (1 / radius)`. -/
def monopoleScale : ℂ := -Complex.I * (Real.pi : ℂ) / 2

private theorem quotient_derivative {r : ℝ} (hr : 0 < r) (hj : Jc 0 r ≠ 0) :
    HasDerivAt (fun t : ℝ ↦ monopoleScale * (H 0 t / Jc 0 t))
      (1 / ((r : ℂ) * Jc 0 r ^ 2)) r := by
  have hr' := Complex.ofReal_ne_zero.mpr hr.ne'
  have hJ : HasDerivAt (fun t : ℝ ↦ Jc 0 t) (-Jc 1 r) r := by
    simpa using (Jc_hasDerivAt 0 hr').comp_ofReal
  have hH : HasDerivAt (fun t : ℝ ↦ H 0 t) (-H 1 r) r := by
    simpa using (real_deriv 0 hr)
  have wr := mixed_wronskian outgoing zero_near_limit one_near_limit hr
  convert ((hH.div hJ hj).const_mul monopoleScale) using 1
  have hπ : (Real.pi : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr Real.pi_ne_zero
  unfold monopoleScale
  field_simp at wr ⊢
  linear_combination -Complex.I * wr + 2 * Complex.I_sq

/-- Exact local form of the normalized outgoing kernel. The regular remainder
is holomorphic in the squared radius, including at zero. -/
theorem normalized_zeroMode_log :
    ∃ A : ℂ → ℂ, AnalyticAt ℂ A 0 ∧ ∀ᶠ r : ℝ in 𝓝[>] 0,
      monopoleScale * H 0 r = Jc 0 r * (Real.log r : ℂ) + A ((r : ℂ)^2) := by
  let f := fun s : ℂ ↦ 1 / profile 0 s ^ 2
  have hf : AnalyticAt ℂ f 0 :=
    analyticAt_const.div ((profile_analytic 0 0).pow 2) (by simp)
  let q := dslope f 0
  obtain ⟨p, hp⟩ := hf
  have hq : AnalyticAt ℂ q 0 := ⟨_, hp.has_fpower_series_dslope_fslope⟩
  obtain ⟨δ, hδ, hball⟩ := hq.exists_ball_analyticOnNhd
  obtain ⟨g, hg⟩ := hball.differentiableOn.isExactOn_ball
  have hga : AnalyticAt ℂ g 0 := DifferentiableOn.analyticAt
    (fun s hs ↦ (hg s hs).differentiableAt.differentiableWithinAt) (ball_mem_nhds 0 hδ)
  let square := fun r : ℝ ↦ (r : ℂ)^2
  have squareDeriv (r : ℝ) : HasDerivAt square (2 * (r : ℂ)) r := by
    simpa [square] using (hasDerivAt_pow 2 (r : ℂ)).comp_ofReal
  have squareLim : Tendsto square (𝓝[>] 0) (𝓝 0) := by
    simpa [square] using (squareDeriv 0).continuousAt.continuousWithinAt (s := Ioi 0) |>.tendsto
  have jEq (r : ℝ) : Jc 0 r = profile 0 (square r) := by simp [Jc, square]
  have good : ∀ᶠ r : ℝ in 𝓝[>] 0, square r ∈ ball 0 δ ∧ Jc 0 r ≠ 0 := by
    filter_upwards [squareLim.eventually (ball_mem_nhds 0 hδ),
      squareLim.eventually ((profile_analytic 0 0).continuousAt.eventually_ne (by simp : profile 0 0 ≠ 0))]
      with r h₁ h₂ using ⟨h₁, jEq r ▸ h₂⟩
  obtain ⟨ε, hε, small⟩ := mem_nhdsGT_iff_exists_Ioo_subset.mp good
  let D := fun r : ℝ ↦ monopoleScale * (H 0 r / Jc 0 r) - (Real.log r : ℂ) - g (square r) / 2
  have dD (r : ℝ) (hr : r ∈ Ioo 0 ε) : HasDerivAt D 0 r := by
    obtain ⟨hs, hj⟩ := small hr
    have sub := ((quotient_derivative hr.1 hj).sub
      (Real.hasDerivAt_log hr.1.ne').ofReal_comp).sub
      (((hg _ hs).comp (r : ℂ) (hasDerivAt_pow 2 (r : ℂ))).comp_ofReal.div_const 2)
    have eqn : square r * q (square r) = 1 / Jc 0 r ^ 2 - 1 := by
      simpa [f, q, jEq, smul_eq_mul] using sub_smul_dslope f 0 (square r)
    have hr' := Complex.ofReal_ne_zero.mpr hr.1.ne'
    convert sub using 1
    simp only [Nat.cast_ofNat, Nat.reduceSub, pow_one, Complex.ofReal_inv]
    dsimp [square] at eqn
    field_simp at eqn ⊢
    linear_combination eqn
  obtain ⟨c, hc⟩ := isOpen_Ioo.exists_is_const_of_deriv_eq_zero isPreconnected_Ioo
    (fun r hr ↦ (dD r hr).differentiableAt.differentiableWithinAt) (fun _ hr ↦ (dD _ hr).deriv)
  refine ⟨fun s ↦ profile 0 s * (g s / 2 + c),
    (profile_analytic 0 0).mul ((hga.div analyticAt_const (by norm_num)).add analyticAt_const), ?_⟩
  filter_upwards [Ioo_mem_nhdsGT hε] with r hr
  have hc' := hc r hr
  dsimp [D] at hc'
  rw [← jEq]
  field_simp [(small hr).2] at hc' ⊢
  linear_combination hc'

/-- The normalized kernel in the plane has a real analytic logarithmic
coefficient equal to one at its pole. -/
theorem planar_monopole_log (z : ℂ) :
    ∃ (J : ℂ → ℝ) (A : ℂ → ℂ), AnalyticAt ℝ J z ∧ J z = 1 ∧ AnalyticAt ℝ A z ∧
      ∀ᶠ y in 𝓝[≠] z, monopoleScale * H 0 ‖y - z‖ =
        (J y * Real.log ‖y - z‖ : ℝ) + A y := by
  obtain ⟨g, hg, he⟩ := normalized_zeroMode_log
  let S := fun y : ℂ ↦ ((‖y - z‖ : ℝ) : ℂ)^2
  have hnorm : AnalyticAt ℝ (fun x : ℂ ↦ ‖x‖^2) 0 := by
    have h := ((Complex.reCLM.analyticAt 0).pow 2).add ((Complex.imCLM.analyticAt 0).pow 2)
    convert h using 1
    funext x
    rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply]
    change _ = x.re^2 + x.im^2
    ring
  have hS : AnalyticAt ℝ S z := by
    have hh : AnalyticAt ℝ (fun y : ℂ ↦ ‖y - z‖^2) z :=
      (show AnalyticAt ℝ (fun x : ℂ ↦ ‖x‖^2) (z - z) by simpa using hnorm).comp
        (f := fun y : ℂ ↦ y - z)
        (analyticAt_id.sub analyticAt_const)
    simpa [S, Function.comp_def] using (Complex.ofRealCLM.analyticAt _).comp hh
  have hS0 : S z = 0 := by simp [S]
  have hprof : AnalyticAt ℝ (fun y ↦ profile 0 (S y)) z :=
    ((profile_analytic 0 _).restrictScalars (𝕜 := ℝ)).comp hS
  refine ⟨fun y ↦ (profile 0 (S y)).re, fun y ↦ g (S y),
    (Complex.reCLM.analyticAt _).comp hprof, by simp [hS0],
    (show AnalyticAt ℝ g (S z) by rw [hS0]; exact hg.restrictScalars).comp hS, ?_⟩
  have hlim : Tendsto (fun y : ℂ ↦ ‖y - z‖) (𝓝[≠] z) (𝓝[>] 0) := by
    apply tendsto_nhdsWithin_iff.mpr
    refine ⟨?_, ?_⟩
    · simpa using ((continuous_id.sub (continuous_const (y := z))).norm.tendsto z).mono_left
        (nhdsWithin_le_nhds (s := {z}ᶜ))
    filter_upwards [self_mem_nhdsWithin (a := z) (s := {z}ᶜ)] with y hy
    exact norm_pos_iff.mpr (sub_ne_zero.mpr hy)
  filter_upwards [hlim.eventually he] with y hy
  rw [hy, ← Jc_ofReal, Complex.ofReal_mul]
  simp [J, Jc, S]

/-- A source with the direct sound-soft disk term and an analytic correction
satisfies the crossing theorem's pole hypothesis. The center dependence away
from the pole is supplied on the chosen accessible region. -/
theorem diskResponseAt_of_monopole {O : Set ℂ} {u B : ℂ → ℂ} {V : ℂ → ℂ → ℂ} {z : ℂ}
    (hV : AnalyticOnNhd ℝ (fun y ↦ V y z) (O \ {z})) (hu : AnalyticAt ℝ u z)
    (hB : AnalyticAt ℝ B z) (hlocal : ∀ᶠ y in 𝓝[≠] z,
      V y z = monopoleScale * u y * H 0 ‖y - z‖ + B y) : Many.DiskResponseAt O u V z := by
  obtain ⟨J, A, hJ, hJz, hA, he⟩ := planar_monopole_log z
  refine ⟨hV, fun y ↦ A y * u y + B y, J, (hA.mul hu).add hB, hJ, hJz ▸ one_ne_zero, ?_⟩
  filter_upwards [hlocal, he] with y hy hH
  rw [hy, mul_right_comm monopoleScale, hH, add_mul, Complex.real_smul]
  ring

/-- In an analytic background and with an analytic correction on the
accessible region the explicit kernel also supplies off-pole analyticity. -/
theorem diskResponseAt_direct {O : Set ℂ} {u : ℂ → ℂ} {B : ℂ → ℂ → ℂ} {z : ℂ}
    (hz : z ∈ O) (hu : AnalyticOnNhd ℝ u O) (hB : AnalyticOnNhd ℝ (fun y ↦ B y z) O) :
    Many.DiskResponseAt O u (fun y w ↦ monopoleScale * u y * H 0 ‖y - w‖ + B y w) z := by
  apply diskResponseAt_of_monopole (B := fun y ↦ B y z) _ (hu z hz) (hB z hz)
    (Eventually.of_forall fun _ ↦ rfl)
  intro y hy
  have hne : y - z ≠ 0 := sub_ne_zero.mpr hy.2
  have hdist : AnalyticAt ℝ (fun x : ℂ ↦ ‖x - z‖) y :=
    (OneWaveLevel.analytic_norm hne).comp (f := fun x : ℂ ↦ x - z)
      (analyticAt_id.sub analyticAt_const)
  exact ((analyticAt_const.mul (hu y hy.1)).mul
    ((real_analytic 0 (norm_pos_iff.mpr hne)).comp (f := fun x : ℂ ↦ ‖x - z‖) hdist)).add
      (hB y hy.1)

end OneWave.Hankel
