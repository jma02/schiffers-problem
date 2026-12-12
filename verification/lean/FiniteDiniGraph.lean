import FiniteDiniStar
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic

/-! # One-sided affine graph charts with an integral Dini modulus -/

open Set Filter Metric Topology MeasureTheory
open scoped Interval
noncomputable section

namespace Schiffer

/-- The classical integral Dini criterion on the unit interval. -/
def DiniModulus (ω : ℝ → ℝ) : Prop :=
  (∀ t ∈ Icc (0:ℝ) 1, 0 ≤ ω t) ∧ MonotoneOn ω (Icc 0 1) ∧
    IntegrableOn (fun t ↦ ω t/t) (Ioc 0 1) volume

/-- Integrating on each dyadic shell bounds its lower endpoint value by
twice the shell integral. -/
theorem DiniModulus.summable_half {ω : ℝ → ℝ} (hω : DiniModulus ω) :
    Summable (fun n : ℕ ↦ ω ((1/2:ℝ)^(n+1))) := by
  let t := fun n : ℕ ↦ (1/2:ℝ)^n
  let f := fun x ↦ ω x / x
  have ht (n : ℕ) : 0 < t n := by dsimp [t]; positivity
  have hle (n : ℕ) : t n ≤ 1 := pow_le_one₀ (by norm_num) (by norm_num)
  have he (n : ℕ) : t (n+1) = t n / 2 := by dsimp [t]; ring
  have step (n : ℕ) : t (n+1) ≤ t n := by rw [he]; linarith [ht n]
  have integ {a b : ℝ} (ha : 0≤a) (hab : a≤b) (hb : b≤1) : IntervalIntegrable f volume a b :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le hab).mpr (hω.2.2.mono_set (Ioc_subset_Ioc ha hb))
  let I := fun n ↦ ∫ x in 0..t n, f x
  have hI (n : ℕ) : 0≤I n := intervalIntegral.integral_nonneg (ht n).le
    (fun x hx ↦ div_nonneg (hω.1 _ ⟨hx.1,hx.2.trans (hle _)⟩) hx.1)
  have shell (n : ℕ) : ω (t (n+1)) ≤ 2*(I n-I (n+1)) := by
    let a := t (n+1)
    let b := t n
    have hab : a≤b := step n
    have hp : 0<b := ht _
    have heq := intervalIntegral.integral_add_adjacent_intervals
      (integ (a := 0) le_rfl (ht (n+1)).le (hle _)) (integ (ht _).le hab (hle _))
    have h := intervalIntegral.integral_mono_on hab
      (intervalIntegrable_const (μ := volume) (c := ω a / b)) (integ (ht _).le hab (hle _)) (by
        intro x hx
        change ω a/b ≤ ω x/x
        exact (div_le_div_of_nonneg_left (hω.1 _ ⟨(ht _).le,hle _⟩) ((ht _).trans_le hx.1) hx.2).trans
          (div_le_div_of_nonneg_right (hω.2.1 ⟨(ht _).le,hle _⟩
            ⟨(ht _).le.trans hx.1,hx.2.trans (hle _)⟩ hx.1) ((ht _).le.trans hx.1)))
    rw [intervalIntegral.integral_const,smul_eq_mul] at h
    have hw : (b-a)*(ω a/b) = ω a/2 := by dsimp [a,b]; rw [he]; field_simp [(ht n).ne']; ring
    rw [hw] at h
    change I (n+1) + _ = I n at heq
    dsimp [a,b] at h
    linarith
  apply summable_of_sum_range_le (c := 2*I 0) (fun n ↦ hω.1 _ ⟨(ht _).le,hle _⟩)
  intro n
  have hsum : ∑ i ∈ Finset.range n, ω (t (i+1)) ≤ 2*(I 0-I n) := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [Finset.sum_range_succ]
      linarith only [ih,shell n]
  linarith only [hsum,hI n]

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- A one-sided C¹ wall represented in affine coordinates, with a local
Dini modulus for the derivative of its graph height. -/
def GraphAt (D : Set E) (q : E) : Prop :=
  ∃ (H : Submodule ℝ E) (A : E ≃L[ℝ] (H × ℝ)) (f : H → ℝ) (ω : ℝ → ℝ),
    f 0 = 0 ∧ ContDiffAt ℝ 1 f 0 ∧
    (∀ᶠ x in 𝓝 q, x ∈ D ↔ (A (x-q)).2 ≤ f (A (x-q)).1) ∧ DiniModulus ω ∧
    ∃ ρ > 0, ∀ x ∈ ball (0:H) ρ, ∀ y ∈ ball (0:H) ρ, dist x y ≤ 1 →
      ‖fderiv ℝ f x-fderiv ℝ f y‖ ≤ ω (dist x y)

theorem GraphAt.congr {D J : Set E} {q : E} (h : GraphAt D q) (he : D =ᶠ[𝓝 q] J) : GraphAt J q := by
  obtain ⟨H,A,f,ω,hf0,hf,hw,hω,hρ⟩ := h
  refine ⟨H,A,f,ω,hf0,hf,?_,hω,hρ⟩
  filter_upwards [hw,he] with x hx heq
  exact (Iff.of_eq heq.symm).trans hx

theorem GraphAt.diniAt {D : Set E} {q : E} (h : GraphAt D q) : DiniAt D q := by
  obtain ⟨H,A,f,ω,hf0,hf,hw,hω,ρ,hρ,hmod⟩ := h
  let B := (ContinuousLinearMap.fst ℝ H ℝ).comp A.toContinuousLinearMap
  let T := (ContinuousLinearMap.snd ℝ H ℝ).comp A.toContinuousLinearMap
  let g := fun x ↦ T (x-q) - f (B (x-q))
  have hreg (x : E) (hx : ContDiffAt ℝ 1 f (B (x-q))) : ContDiffAt ℝ 1 g x :=
    (T.contDiff.comp (contDiff_id.sub contDiff_const)).contDiffAt.sub
      (hx.comp x (B.contDiff.comp (contDiff_id.sub contDiff_const)).contDiffAt)
  have hder (x : E) (hx : ContDiffAt ℝ 1 f (B (x-q))) :
      fderiv ℝ g x = T - (fderiv ℝ f (B (x-q))).comp B := by
    have hh := (T.hasFDerivAt.comp x (hasFDerivAt_sub_const (𝕜 := ℝ) q)).sub
      (((hx.differentiableAt le_rfl).hasFDerivAt).comp x
        (B.hasFDerivAt.comp x (hasFDerivAt_sub_const (𝕜 := ℝ) q)))
    simpa [g,Function.comp_def] using hh.fderiv
  have hqf : ContDiffAt ℝ 1 f (B (q-q)) := by simpa using hf
  refine ⟨g,hreg _ hqf,by simp [g,hf0],?_,?_,?_⟩
  · intro hn
    have hval := congrArg (fun L : E →L[ℝ] ℝ ↦ L (A.symm (0,1))) ((hder q hqf).symm.trans hn)
    simp [T,B] at hval
  · filter_upwards [hw] with x hx
    simpa [g,T,B,sub_nonpos] using hx
  · have hb : ContinuousAt (fun x ↦ B (x-q)) q := B.continuous.continuousAt.comp (continuousAt_id.sub continuousAt_const)
    have hb0 : B (q-q) = 0 := by simp
    have hnear := hb.tendsto
    rw [hb0] at hnear
    obtain ⟨δ,hδ,hU⟩ := Metric.mem_nhds_iff.mp (hnear (inter_mem (ball_mem_nhds (0:H) hρ)
      (hf.eventually (by decide))))
    let R := min δ (1/(2*(‖B‖+1)))
    have hR : 0<R := lt_min hδ (by positivity)
    have hK : ‖B‖*R ≤ 1/2 := by
      have hlen := (le_div_iff₀ (by positivity : 0<2*(‖B‖+1))).mp (min_le_right δ (1/(2*(‖B‖+1))))
      change R*(2*(‖B‖+1)) ≤ 1 at hlen
      nlinarith
    refine ⟨R,hR,fun n ↦ ‖B‖*ω ((1/2:ℝ)^(n+1)),fun n ↦ mul_nonneg B.opNorm_nonneg
      (hω.1 _ ⟨by positivity,pow_le_one₀ (by norm_num) (by norm_num)⟩),
      hω.summable_half.mul_left _,?_⟩
    intro x hx y hy n hxy
    have hx' := hU ((ball_subset_ball (min_le_left ..)) hx)
    have hy' := hU ((ball_subset_ball (min_le_left ..)) hy)
    have hdist : dist (B (x-q)) (B (y-q)) ≤ (1/2:ℝ)^(n+1) := by
      calc
        _ = ‖B (x-y)‖ := by rw [dist_eq_norm,← map_sub]; congr 2; abel
        _ ≤ ‖B‖ * dist x y := by rw [dist_eq_norm]; exact B.le_opNorm _
        _ ≤ ‖B‖*(R*(1/2:ℝ)^n) := mul_le_mul_of_nonneg_left hxy B.opNorm_nonneg
        _ ≤ _ := by rw [pow_succ']; nlinarith only [mul_le_mul_of_nonneg_right hK (show 0 ≤ (1/2:ℝ)^n by positivity)]
    have hone : (1/2:ℝ)^(n+1) ≤ 1 := pow_le_one₀ (by norm_num) (by norm_num)
    have hωb := (hmod _ hx'.1 _ hy'.1 (hdist.trans hone)).trans
      (hω.2.1 ⟨dist_nonneg,hdist.trans hone⟩ ⟨by positivity,hone⟩ hdist)
    rw [hder x hx'.2,hder y hy'.2,sub_sub_sub_cancel_left,← ContinuousLinearMap.sub_comp]
    apply (ContinuousLinearMap.opNorm_comp_le _ B).trans
    rw [norm_sub_rev]
    exact (mul_le_mul_of_nonneg_right hωb B.opNorm_nonneg).trans_eq (mul_comm ..)

end Schiffer
