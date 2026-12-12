import Mathlib.Analysis.Distribution.AEEqOfIntegralContDiff
import Mathlib.Analysis.Calculus.Deriv.Support
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Analysis.Complex.Basic

/-!
# Strong radial equation from the weak moment identity

The derivative of a compactly supported Wronskian transfers both derivatives
from a test function to the spherical moment. The fundamental lemma of the
calculus of variations and continuity then give the radial ODE pointwise.
-/

namespace Schiffer.Rellich

open Set Filter MeasureTheory
open scoped Topology ContDiff

noncomputable section

private def residual (n l : ℕ) (k : ℝ) (M : ℝ → ℂ) (r : ℝ) :=
  deriv (deriv M) r + (((n : ℝ) - 1) / r) • deriv M r +
    (k ^ 2 - (l : ℝ) * (l + n - 2) / r ^ 2) • M r

private def testTerm (n l : ℕ) (k : ℝ) (M : ℝ → ℂ) (ψ : ℝ → ℝ) (r : ℝ) :=
  r ^ (n - 1 + l) • ((deriv (deriv ψ) r + (2 * (l : ℝ) + n - 1) / r * deriv ψ r +
    k ^ 2 * ψ r) • M r)

private def flux (m l : ℕ) (M : ℝ → ℂ) (ψ : ℝ → ℝ) (r : ℝ) :=
  r ^ m • (deriv ψ r • M r - ψ r • deriv M r) + ((l : ℝ) * (r ^ m / r)) • (ψ r • M r)

private theorem pow_slope (m : ℕ) {r : ℝ} (hr : r ≠ 0) :
    HasDerivAt (fun t : ℝ ↦ t ^ m) ((m : ℝ) * r ^ m / r) r := by
  cases m with
  | zero => simpa using hasDerivAt_const r (1 : ℝ)
  | succ m =>
    convert hasDerivAt_pow (m+1) r using 1
    rw [pow_succ]
    field_simp
    ring_nf
    congr 1
    omega

private theorem flux_derivative {n l : ℕ} (hn : 2 ≤ n) {R k r : ℝ}
    (hR : 0 < R) (hr : R < r) {M : ℝ → ℂ} (hM : ContDiffOn ℝ 2 M (Ioi R))
    {ψ : ℝ → ℝ} (hψ : ContDiff ℝ ∞ ψ) :
    HasDerivAt (flux (n-1+l) l M ψ)
      (testTerm n l k M ψ r - ψ r • (r ^ (n-1+l) • residual n l k M r)) r := by
  have hr₀ := (hR.trans hr).ne'
  have hψ₁ := (hψ.differentiable (by decide) r).hasDerivAt
  have hψ₂ := ((hψ.deriv' (n := ∞)).differentiable (by decide) r).hasDerivAt
  have hM₁ := (hM.differentiableOn (by decide) r hr).differentiableAt (isOpen_Ioi.mem_nhds hr)
  have hM₂ := ((hM.deriv_of_isOpen isOpen_Ioi (by decide : (1 : WithTop ℕ∞) + 1 ≤ 2)).differentiableOn
    le_rfl r hr).differentiableAt (isOpen_Ioi.mem_nhds hr)
  let m := n-1+l
  have hpow := pow_slope m hr₀
  have hcoef := (hasDerivAt_const r (l:ℝ)).mul (hpow.div (hasDerivAt_id r) hr₀)
  have h := (hpow.fun_smul ((hψ₂.fun_smul hM₁.hasDerivAt).sub
      (hψ₁.fun_smul hM₂.hasDerivAt))).add (hcoef.fun_smul (hψ₁.fun_smul hM₁.hasDerivAt))
  convert h using 1
  dsimp [flux, testTerm, residual]
  have hm : (m : ℝ) = (n:ℝ) - 1 + l := by
    dsimp [m]
    rw [Nat.cast_add, Nat.cast_sub (by omega), Nat.cast_one]
  simp only [Complex.ofReal_sub, Complex.ofReal_div, Complex.ofReal_pow,
    Complex.ofReal_natCast, Complex.ofReal_add, Complex.ofReal_one, Complex.ofReal_mul,
    Complex.ofReal_ofNat, mul_one, zero_mul, zero_add]
  have hrC : (r:ℂ) ≠ 0 := by exact_mod_cast hr₀
  have hmC : (m:ℂ) = (n:ℂ) - 1 + l := by exact_mod_cast hm
  change _ = _
  rw [hmC]
  dsimp [m]
  field_simp
  ring

private theorem integrable_on_test {U : Set ℝ} {ψ : ℝ → ℝ} {F : ℝ → ℂ}
    (ho : IsOpen U) (hc : HasCompactSupport ψ) (hs : tsupport ψ ⊆ U)
    (hf : ContinuousOn F U) (hz : ∀ t, t ∉ tsupport ψ → F t = 0) : Integrable F := by
  have hsub : Function.support F ⊆ tsupport ψ := fun x hx ↦ by_contra fun hn ↦ hx (hz x hn)
  have hclosed : tsupport F ⊆ tsupport ψ := closure_minimal hsub (isClosed_tsupport _)
  exact (continuous_of_tsupport fun x hx ↦ hf.continuousAt (ho.mem_nhds (hs (hclosed hx)))).integrable_of_hasCompactSupport
    (hc.mono' hsub)

/-- The radial weak equation for a homogeneous angular test implies the
classical spherical moment ODE throughout the exterior interval. -/
theorem radial_ode_of_weak {n l : ℕ} {R k : ℝ} {M : ℝ → ℂ} (hn : 2 ≤ n) (hR : 0 < R)
    (hM : ContDiffOn ℝ 2 M (Ioi R))
    (hweak : ∀ ψ : ℝ → ℝ, ContDiff ℝ ∞ ψ → HasCompactSupport ψ → tsupport ψ ⊆ Ioi R →
      (∫ r in Ioi (0:ℝ), r^(n-1+l) • ((deriv (deriv ψ) r +
        (2*(l:ℝ)+(n:ℝ)-1)/r * deriv ψ r + k^2*ψ r) • M r)) = 0) :
    ∀ r > R, deriv (deriv M) r + (((n:ℝ)-1)/r) • deriv M r +
      (k^2 - (l:ℝ)*(l+n-2)/r^2) • M r = 0 := by
  let m := n-1+l
  let H := fun r ↦ r^m • residual n l k M r
  have hMD := hM.deriv_of_isOpen isOpen_Ioi (by decide : (1 : WithTop ℕ∞)+1 ≤ 2)
  have hMDD := hMD.deriv_of_isOpen isOpen_Ioi (by decide : (0 : WithTop ℕ∞)+1 ≤ 1)
  have hNZ {r : ℝ} (hr : r ∈ Ioi R) : r ≠ 0 := (hR.trans hr).ne'
  have hHC : ContinuousOn H (Ioi R) := by
    have h₀ := hM.continuousOn
    have h₁ := hMD.continuousOn
    have h₂ := hMDD.continuousOn
    dsimp [H,residual]
    fun_prop (disch := intro t ht; first | exact hNZ ht | exact pow_ne_zero _ (hNZ ht))
  have hAE := isOpen_Ioi.ae_eq_zero_of_integral_contDiff_smul_eq_zero
    (μ := volume) (hHC.locallyIntegrableOn measurableSet_Ioi)
  have htest (ψ : ℝ → ℝ) (hψ : ContDiff ℝ ∞ ψ) (hc : HasCompactSupport ψ)
      (hs : tsupport ψ ⊆ Ioi R) : (∫ r, ψ r • H r) = 0 := by
    let J := flux m l M ψ
    let W := testTerm n l k M ψ
    let K := fun t ↦ ψ t • H t
    have hz {x : ℝ} (hx : x ∉ tsupport ψ) :
        ψ x = 0 ∧ deriv ψ x = 0 ∧ deriv (deriv ψ) x = 0 := by
      have h := notMem_tsupport_iff_eventuallyEq.mp hx
      have hd := h.deriv
      exact ⟨h.self_of_nhds, by simpa using hd.self_of_nhds, by simpa using hd.deriv_eq⟩
    have hWz {t : ℝ} (ht : t ∉ tsupport ψ) : W t = 0 := by
      obtain ⟨h₀,h₁,h₂⟩ := hz ht
      simp [W,testTerm,h₀,h₁,h₂]
    have hJz {t : ℝ} (ht : t ∉ tsupport ψ) : J t = 0 := by
      obtain ⟨h₀,h₁,-⟩ := hz ht
      simp [J,flux,h₀,h₁]
    have hKz {t : ℝ} (ht : t ∉ tsupport ψ) : K t = 0 := by simp [K,(hz ht).1]
    have hψD := (hψ.deriv' (n := ∞)).continuous
    have hψDD := ((hψ.deriv' (n := ∞)).deriv' (n := ∞)).continuous
    have hMW : ContinuousOn W (Ioi R) := by
      have h₀ := hM.continuousOn
      have hh := hψ.continuous
      unfold W testTerm
      fun_prop (disch := intro t ht; first | exact hNZ ht | exact pow_ne_zero _ (hNZ ht))
    have hMJ : ContinuousOn J (Ioi R) := by
      have h₀ := hM.continuousOn
      have h₁ := hMD.continuousOn
      have hh := hψ.continuous
      unfold J flux
      fun_prop (disch := intro t ht; first | exact hNZ ht | exact pow_ne_zero _ (hNZ ht))
    have hMK : ContinuousOn K (Ioi R) := hψ.continuous.continuousOn.smul hHC
    have hiW := integrable_on_test isOpen_Ioi hc hs hMW (fun _ ↦ hWz)
    have hiJ := integrable_on_test isOpen_Ioi hc hs hMJ (fun _ ↦ hJz)
    have hiK := integrable_on_test isOpen_Ioi hc hs hMK (fun _ ↦ hKz)
    have hder (r : ℝ) : HasDerivAt J (W r - K r) r := by
      by_cases hr : R < r
      · exact flux_derivative hn hR hr hM hψ
      · have hns : r ∉ tsupport ψ := fun h ↦ hr (hs h)
        have he : J =ᶠ[𝓝 r] 0 := Filter.Eventually.mono ((isClosed_tsupport ψ).isOpen_compl.mem_nhds hns)
          (fun _ ht ↦ hJz ht)
        rw [hWz hns, hKz hns, sub_zero]
        exact (hasDerivAt_const r (0:ℂ)).congr_of_eventuallyEq he
    have hId := integral_eq_zero_of_hasDerivAt_of_integrable hder (hiW.sub hiK) hiJ
    have hInt : (∫ t, W t) = 0 := by
      rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := Ioi 0)
        (fun t ht ↦ hWz (fun h ↦ ht (hR.trans (hs h))))]
      exact hweak ψ hψ hc hs
    rw [integral_sub hiW hiK, hInt, zero_sub, neg_eq_zero] at hId
    exact hId
  have heq : EqOn H 0 (Ioi R) := Measure.eqOn_open_of_ae_eq
    (ae_restrict_iff' measurableSet_Ioi |>.mpr (hAE htest)) isOpen_Ioi hHC continuousOn_const
  intro r hr
  have h := heq hr
  change r^m • residual n l k M r = 0 at h
  exact (smul_eq_zero.mp h).resolve_left (pow_ne_zero _ (hNZ hr))

end

end Schiffer.Rellich
