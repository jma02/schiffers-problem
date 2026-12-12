import OneWaveRegularSeries
import Mathlib.Analysis.Normed.Ring.InfiniteSum

/-! # Real analytic mixed power series in z and its conjugate -/

open Set Filter Metric Topology InnerProductSpace
open scoped ComplexConjugate BigOperators Classical NNReal ENNReal
noncomputable section

namespace OneWave.MixedSeries

private def component (d p : ℕ) (i : Fin d) : ℂ →ₗᵢ[ℝ] ℂ :=
  if (i:ℕ)<p then LinearIsometry.id else Complex.conjLIE.toLinearIsometry

private def monomial (d p : ℕ) : ℂ [×d]→L[ℝ] ℂ :=
  (ContinuousMultilinearMap.mkPiAlgebraFin ℝ d ℂ).compContinuousLinearMap
    (fun i ↦ (component d p i).toContinuousLinearMap)

private theorem monomial_norm (d p : ℕ) : ‖monomial d p‖≤1 :=
  (ContinuousMultilinearMap.norm_compContinuous_linearIsometry_le _ _).trans_eq (by simp)

private theorem monomial_apply (p q : ℕ) (z : ℂ) :
    monomial (p+q) p (fun _ ↦ z) = z^p*(conj z)^q := by
  change (ContinuousMultilinearMap.mkPiAlgebraFin ℝ (p+q) ℂ) (fun i ↦ component (p+q) p i z) = _
  simp only [ContinuousMultilinearMap.mkPiAlgebraFin_apply,List.prod_ofFn]
  rw [Fin.prod_univ_add]
  simp [component]

def series (a : ℕ × ℕ → ℂ) : FormalMultilinearSeries ℝ ℂ ℂ :=
  fun d ↦ ∑ p ∈ Finset.range (d+1), a (p,d-p) • monomial d p

theorem series_apply (a : ℕ × ℕ → ℂ) (d : ℕ) (z : ℂ) :
    series a d (fun _ ↦ z)=∑ ij ∈ Finset.antidiagonal d, a ij*z^ij.1*(conj z)^ij.2 := by
  rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  simp only [series,ContinuousMultilinearMap.sum_apply,ContinuousMultilinearMap.smul_apply,smul_eq_mul]
  apply Finset.sum_congr rfl
  intro p hp
  have h : p+(d-p)=d := Nat.add_sub_of_le (Nat.le_of_lt_succ (Finset.mem_range.mp hp))
  rw [← h] at *
  simp only [Nat.add_sub_cancel_left,monomial_apply,mul_assoc]

private theorem series_bound (a : ℕ × ℕ → ℂ) {M R : ℝ} (hM : 0≤M) (hR : 0<R)
    (bound : ∀ p q, ‖a (p,q)‖ ≤ M/R^(p+q)) (d : ℕ) : ‖series a d‖*(R/2)^d ≤ M := by
  have h : ‖series a d‖ ≤ (d+1:ℕ)*(M/R^d) := by
    apply (norm_sum_le _ _).trans
    calc
      _ ≤ ∑ _p ∈ Finset.range (d+1), M/R^d := by
        apply Finset.sum_le_sum
        intro p hp
        rw [norm_smul]
        apply (mul_le_of_le_one_right (norm_nonneg _) (monomial_norm d p)).trans
        simpa only [Nat.add_sub_of_le (Nat.le_of_lt_succ (Finset.mem_range.mp hp))] using bound p (d-p)
      _ = _ := by simp
  apply (mul_le_mul_of_nonneg_right h (by positivity)).trans
  have hd : ((d+1:ℕ):ℝ)≤2^d := by exact_mod_cast Nat.lt_two_pow_self (n:=d)
  calc
    _ ≤ 2^d*(M/R^d)*(R/2)^d := by gcongr
    _ = _ := by rw [div_pow]; field_simp

def term (a : ℕ × ℕ → ℂ) (z : ℂ) (ij : ℕ × ℕ) := a ij*z^ij.1*(conj z)^ij.2

theorem summable_term {a : ℕ × ℕ → ℂ} {M R : ℝ} (hR : 0<R)
    (bound : ∀ p q, ‖a (p,q)‖ ≤ M/R^(p+q)) {z : ℂ} (hz : ‖z‖<R) : Summable (term a z) := by
  let q := ‖z‖/R
  have hq : 0≤q := div_nonneg (norm_nonneg _) hR.le
  have hg := summable_geometric_of_lt_one hq ((div_lt_one hR).mpr hz)
  have hg' : Summable (fun n : ℕ ↦ ‖q^n‖) := by simpa [Real.norm_of_nonneg (pow_nonneg hq _)] using hg
  apply Summable.of_norm_bounded ((summable_mul_of_summable_norm hg' hg').mul_left M)
  intro ij
  obtain ⟨p,k⟩ := ij
  simp only [term,norm_mul,norm_pow,Complex.norm_conj]
  calc
    _ ≤ M/R^(p+k)*‖z‖^p*‖z‖^k := by gcongr; exact bound p k
    _ = M*(q^p*q^k) := by simp only [q,div_pow,pow_add]; ring

/-- A uniform geometric bound on the mixed Taylor coefficients is enough
to recover an honest real Fréchet power series at the center. -/
theorem hasSeries {f : ℂ → ℂ} {c : ℂ} {a : ℕ × ℕ → ℂ} {M R : ℝ} (hM : 0≤M) (hR : 0<R)
    (bound : ∀ p q, ‖a (p,q)‖ ≤ M/R^(p+q))
    (repr : ∀ z : ℂ, ‖z‖<R/2 → HasSum (term a z) (f (c+z))) :
    HasFPowerSeriesOnBall f (series a) c (ENNReal.ofReal (R/2)) := by
  let r : ℝ≥0 := ⟨R/2, (half_pos hR).le⟩
  have hr : (r:ℝ≥0∞)=ENNReal.ofReal (R/2) := (ENNReal.ofReal_eq_coe_nnreal _).symm
  refine ⟨hr ▸ (series a).le_radius_of_bound M (fun n ↦ series_bound a hM hR bound n),
    ENNReal.ofReal_pos.mpr (half_pos hR),?_⟩
  intro z hz
  have hzr : ‖z‖<R/2 := by
    rw [EMetric.mem_ball,edist_zero_right,enorm_eq_nnnorm,← hr,ENNReal.coe_lt_coe] at hz
    exact hz
  have hsum := repr z hzr
  have σ := (Finset.sigmaAntidiagonalEquivProd.hasSum_iff (f:=term a z)).mpr hsum
  have groups (d : ℕ) : HasSum (fun ij : Finset.antidiagonal d ↦ term a z ij.val)
      (series a d (fun _ ↦ z)) := by
    rw [series_apply,← Finset.sum_attach]
    exact hasSum_fintype _
  exact σ.sigma groups

theorem laplacian {f : ℂ → ℂ} {c : ℂ} {a : ℕ × ℕ → ℂ} {r : ℝ≥0∞}
    (h : HasFPowerSeriesOnBall f (series a) c r) :
    InnerProductSpace.laplacian f c=4*a (1,1) := by
  have diag (v : ℂ) : iteratedFDeriv ℝ 2 f c ![v,v] = 2 * (a (0,2)*(conj v)^2 +
      a (1,1)*v*(conj v)+a (2,0)*v^2) := by
    have E : ![v,v] = (fun _ : Fin 2 ↦ v) := by funext i; fin_cases i <;> rfl
    rw [E,← h.factorial_smul v 2,series_apply,Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
    norm_num [Finset.sum_range_succ]
    ring
  rw [laplacian_eq_iteratedFDeriv_complexPlane]
  change iteratedFDeriv ℝ 2 f c ![1,1]+iteratedFDeriv ℝ 2 f c ![Complex.I,Complex.I]=_
  rw [diag,diag]
  simp [Complex.I_sq]
  ring_nf
  rw [Complex.I_sq]
  ring

end OneWave.MixedSeries
