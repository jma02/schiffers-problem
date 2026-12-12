import OneWaveLevel
import Mathlib.Analysis.Calculus.ContDiff.Bounds
import Mathlib.Analysis.Analytic.IsolatedZeros
import Mathlib.Analysis.SpecialFunctions.Complex.Analytic

/-! # Stable strictly convex walls at simple zeros of analytic radial profiles -/

open Set Filter Metric Topology
open scoped BigOperators
noncomputable section

namespace OneWaveLevel

variable {ι : Type*}

/-- Uniform convergence of values and the first two real Fréchet derivatives
to zero on the given set. The filter need not be indexed by a sequence. -/
def C2ZeroOn {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (l : Filter ι) (S : Set ℂ) (f : ι → ℂ → F) : Prop :=
  ∀ ε>0, ∀ᶠ i in l, ∀ x ∈ S, ∀ n : ℕ, n≤2 → ‖iteratedFDeriv ℝ n (f i) x‖ ≤ ε

private theorem local_product_bound {A : Type*} [NormedField A] [NormedAlgebra ℝ A] [CompleteSpace A] {m h : ℂ → A} {x : ℂ} (hm : AnalyticAt ℝ m x) (hh : AnalyticAt ℝ h x)
    {B ε : ℝ} (hB : 0≤B) (hε : 0≤ε)
    (bm : ∀ n : ℕ, n≤2 → ‖iteratedFDeriv ℝ n m x‖ ≤ B)
    (bh : ∀ n : ℕ, n≤2 → ‖iteratedFDeriv ℝ n h x‖ ≤ ε) (n : ℕ) (hn : n≤2) :
    ‖iteratedFDeriv ℝ n (fun y ↦ m y*h y) x‖ ≤ 4*(B*ε) := by
  let U := {z | AnalyticAt ℝ m z} ∩ {z | AnalyticAt ℝ h z}
  have ho : IsOpen U := (isOpen_analyticAt ℝ m).inter (isOpen_analyticAt ℝ h)
  have hx : x ∈ U := ⟨hm,hh⟩
  have h₁ : ContDiffOn ℝ 2 m U := fun _ hz ↦ hz.1.contDiffAt.contDiffWithinAt
  have h₂ : ContDiffOn ℝ 2 h U := fun _ hz ↦ hz.2.contDiffAt.contDiffWithinAt
  have H := norm_iteratedFDerivWithin_mul_le h₁ h₂ ho.uniqueDiffOn hx (show (n : WithTop ℕ∞) ≤ 2 by exact_mod_cast hn)
  simp_rw [iteratedFDerivWithin_of_isOpen _ ho hx] at H
  apply H.trans
  calc
    _ ≤ ∑ i ∈ Finset.range (n+1), (n.choose i:ℝ)*(B*ε) := by
      apply Finset.sum_le_sum
      intro i hi
      rw [mul_assoc]
      apply mul_le_mul_of_nonneg_left _ (by positivity)
      exact mul_le_mul (bm _ (by have := Finset.mem_range.mp hi; omega)) (bh _ (by omega)) (norm_nonneg _) hB
    _ = (2:ℝ)^n*(B*ε) := by rw [← Finset.sum_mul]; congr 1; exact_mod_cast Nat.sum_range_choose n
    _ ≤ _ := mul_le_mul_of_nonneg_right (by interval_cases n <;> norm_num) (mul_nonneg hB hε)

theorem C2ZeroOn.mul_fixed {A : Type*} [NormedField A] [NormedAlgebra ℝ A] [CompleteSpace A]
    {S : Set ℂ} {l : Filter ι} {f : ι → ℂ → A} {m : ℂ → A}
    (h : C2ZeroOn l S f) (hS : IsCompact S) (hm : AnalyticOnNhd ℝ m S)
    (hf : ∀ᶠ i in l, AnalyticOnNhd ℝ (f i) S) : C2ZeroOn l S (fun i x ↦ m x*f i x) := by
  have b (n : ℕ) : ∃ B : ℝ, ∀ x ∈ S, ‖iteratedFDeriv ℝ n m x‖ ≤ B :=
    hS.exists_bound_of_continuousOn (fun x hx ↦ (((hm x hx).contDiffAt (n := (n : WithTop ℕ∞))).iteratedFDeriv_right
      (m := 0) (by simp)).continuousAt.continuousWithinAt)
  choose B hB using b
  let C := |B 0|+|B 1|+|B 2|+1
  have hC : 0<C := by dsimp [C]; positivity
  have hbound (x : ℂ) (hx : x ∈ S) (n : ℕ) (hn : n≤2) : ‖iteratedFDeriv ℝ n m x‖ ≤ C := by
    apply (hB n x hx).trans
    dsimp [C]
    interval_cases n <;> linarith [abs_nonneg (B 0),abs_nonneg (B 1),abs_nonneg (B 2),
      le_abs_self (B 0),le_abs_self (B 1),le_abs_self (B 2)]
  intro ε hε
  filter_upwards [hf,h (ε/(4*C)) (by positivity)] with i hi he
  intro x hx n hn
  apply (local_product_bound (hm x hx) (hi x hx) hC.le (by positivity)
    (hbound x hx) (he x hx) n hn).trans
  apply le_of_eq
  field_simp

private theorem analytic_norm {z : ℂ} (hz : z ≠ 0) : AnalyticAt ℝ (fun x : ℂ ↦ ‖x‖) z := by
  have hs : AnalyticAt ℝ (fun x : ℂ ↦ ‖x‖^2) z := by
    have H := (((Complex.reCLM.analyticAt z).mul (Complex.reCLM.analyticAt z)).add
      ((Complex.imCLM.analyticAt z).mul (Complex.imCLM.analyticAt z)))
    convert H using 1
    funext x
    rw [← Complex.normSq_eq_norm_sq,Complex.normSq_apply]
    rfl
  have hh : AnalyticAt ℝ (fun x : ℂ ↦ Real.log (‖x‖^2)) z :=
    (analyticAt_log (sq_pos_of_pos (norm_pos_iff.mpr hz))).comp (f := fun x : ℂ ↦ ‖x‖^2) hs
  have he : AnalyticAt ℝ (fun x : ℂ ↦ Real.log (‖x‖^2)/2) z :=
    hh.div analyticAt_const (by norm_num)
  apply he.rexp'.congr
  filter_upwards [eventually_ne_nhds hz] with x hx
  simp [Real.log_pow,Real.exp_log (norm_pos_iff.mpr hx)]

private theorem profile_multiplier {p : ℝ → ℝ} {j : ℝ} (hj : 0<j)
    (hp : AnalyticAt ℝ p j) (hz : p j=0) (hd : deriv p j ≠ 0) :
    ∃ m : ℝ → ℝ, AnalyticAt ℝ m j ∧ m j ≠ 0 ∧
      ∀ᶠ t in 𝓝 j, m t*p t=t^2-j^2 := by
  let d := dslope p j
  have hd0 : d j ≠ 0 := by simpa [d,dslope_same] using hd
  obtain ⟨P,hP⟩ := hp
  have hda : AnalyticAt ℝ d j := ⟨_,hP.has_fpower_series_dslope_fslope⟩
  let m := fun t ↦ (t+j)/d t
  have hm : AnalyticAt ℝ m j := (analyticAt_id.add analyticAt_const).div hda hd0
  refine ⟨m,hm,div_ne_zero (by linarith) hd0,?_⟩
  filter_upwards [hda.continuousAt.eventually_ne hd0] with t ht
  have hp' : (t-j)*d t=p t := by simpa [d,hz,smul_eq_mul] using sub_smul_dslope p j t
  rw [← hp']
  dsimp [m]
  field_simp
  ring

private theorem compact_band (j δ : ℝ) : IsCompact (band j δ) :=
  (isCompact_closedBall (0:ℂ) (j+δ)).of_isClosed_subset
    ((isClosed_le continuous_const continuous_norm).inter (isClosed_le continuous_norm continuous_const))
    (fun z hz ↦ by simpa [mem_closedBall] using hz.2)

/-- The same chosen solids work at every smaller tolerance. Their zero
sets are those of the supplied analytic field, and their defining
functions are nonvanishing analytic rescalings of that field. -/
theorem eventually_convex_profile {p : ℝ → ℝ} {j δ : ℝ} (hj : 0<j) (hδ : 0<δ)
    (hp : AnalyticAt ℝ p j) (hp0 : p j=0) (hd : deriv p j ≠ 0)
    {l : Filter ι} {G : ι → ℂ → ℝ}
    (ha : ∀ᶠ i in l, AnalyticOnNhd ℝ (G i) (band j δ))
    (hconv : C2ZeroOn l (band j δ) (fun i z ↦ G i z-p ‖z‖)) :
    ∃ K : ι → Set ℂ,
      (∀ η>0, ∀ᶠ i in l, closedBall (0:ℂ) (j-η) ⊆ interior (K i) ∧ K i ⊆ ball 0 (j+η)) ∧
      ∀ᶠ i in l, IsCompact (K i) ∧ StrictConvex ℝ (K i) ∧ (0:ℂ) ∈ interior (K i) ∧
        ∀ z ∈ frontier (K i), G i z=0 ∧ fderiv ℝ (G i) z ≠ 0 ∧
          ∃ g : ℂ → ℝ, AnalyticAt ℝ g z ∧ g z=0 ∧ fderiv ℝ g z≠0 ∧
            ∀ᶠ x in 𝓝 z, x ∈ K i ↔ g x≤0 := by
  obtain ⟨m,hm,hm0,heq⟩ := profile_multiplier hj hp hp0 hd
  obtain ⟨R,hR,hU⟩ := Metric.mem_nhds_iff.mp (hm.eventually_analyticAt.and (hp.eventually_analyticAt.and
    ((hm.continuousAt.eventually_ne hm0).and heq.eventually_nhds)))
  let d := min (min (R/2) (j/2)) (δ/2)
  have hpos : 0<d := lt_min (lt_min (by positivity) (by positivity)) (by positivity)
  have hdR : d<R := ((min_le_left ..).trans (min_le_left ..)).trans_lt (by linarith)
  have hdj : d<j := ((min_le_left ..).trans (min_le_right ..)).trans_lt (by linarith)
  have hdδ : d<δ := (min_le_right ..).trans_lt (by linarith)
  let S := band j d
  have hsub : S ⊆ band j δ := fun z hz ↦ ⟨by linarith [hz.1],by linarith [hz.2]⟩
  have hUb {z : ℂ} (hz : z ∈ S) : ‖z‖ ∈ ball j R := by
    rw [mem_ball,Real.dist_eq,abs_lt]
    constructor <;> linarith [hz.1,hz.2]
  have hn {z : ℂ} (hz : z ∈ S) : z≠0 := by intro h; have h1 := hz.1; rw [h,norm_zero] at h1; linarith
  let M := fun z : ℂ ↦ m ‖z‖
  let W := fun i z ↦ M z*G i z
  have haM : AnalyticOnNhd ℝ M S := fun _ hz ↦ (hU (hUb hz)).1.comp (analytic_norm (hn hz))
  have hP : AnalyticOnNhd ℝ (fun z : ℂ ↦ p ‖z‖) S := fun _ hz ↦ (hU (hUb hz)).2.1.comp (analytic_norm (hn hz))
  have haG := ha.mono (fun i hi ↦ hi.mono hsub)
  have haW : ∀ᶠ i in l, AnalyticOnNhd ℝ (W i) S := haG.mono fun i hi ↦ haM.mul hi
  have hC : C2ZeroOn l S (fun i z ↦ G i z-p ‖z‖) :=
    fun ε hε ↦ (hconv ε hε).mono (fun i hi x hx ↦ hi x (hsub hx))
  have hMW := hC.mul_fixed (compact_band j d) haM (haG.mono fun i hi ↦ hi.sub hP)
  have heqE (i : ι) {z : ℂ} (hz : z ∈ S) :
      circleError j (W i) =ᶠ[𝓝 z] (fun y ↦ M y*(G i y-p ‖y‖)) := by
    filter_upwards [continuous_norm.continuousAt (hU (hUb hz)).2.2.2] with y hy
    change m ‖y‖*p ‖y‖ = ‖y‖^2-j^2 at hy
    dsimp [circleError,W,M]
    linarith only [hy]
  have hCE : C2ZeroOn l S (fun i ↦ circleError j (W i)) := by
    intro ε hε
    filter_upwards [hMW ε hε] with i hi
    intro z hz n hn
    rw [((heqE i hz).iteratedFDeriv ℝ n).self_of_nhds]
    exact hi z hz n hn
  let K := fun i ↦ levelSolid j d (W i)
  refine ⟨K,levelSolid_sandwich hpos hdj (fun ε hε ↦ (hCE ε hε).mono (fun i hi z hz ↦
    by simpa [norm_iteratedFDeriv_zero,Real.norm_eq_abs] using hi z hz 0 (by decide))),?_⟩
  obtain ⟨ε,hε,hwalls⟩ := convex_level hj hpos hdj
  filter_upwards [haW,haG,hCE ε hε] with i hai hgi hci
  have hclose : Close j d ε (W i) := by
    intro z hz
    have eqn (f : ℂ → ℝ) : ‖fderiv ℝ f z‖ = ‖iteratedFDeriv ℝ 1 f z‖ := by
      rw [← norm_iteratedFDeriv_fderiv,norm_iteratedFDeriv_zero]
    have eqn' (f : ℂ → ℝ) : ‖fderiv ℝ (fderiv ℝ f) z‖ = ‖iteratedFDeriv ℝ 2 f z‖ := by
      rw [← norm_iteratedFDeriv_fderiv,← norm_iteratedFDeriv_fderiv,norm_iteratedFDeriv_zero]
    exact ⟨by simpa [norm_iteratedFDeriv_zero,Real.norm_eq_abs] using hci z hz 0 (by decide),
      (eqn _).trans_le (hci z hz 1 (by decide)),(eqn' _).trans_le (hci z hz 2 (by decide))⟩
  obtain ⟨hc,hs,hi,ho,hh⟩ := hwalls (W i) hai hclose
  refine ⟨hc,hs,hi (mem_closedBall_self (by linarith)),?_⟩
  intro z hz
  have hzK := hc.isClosed.frontier_subset hz
  have hb : z ∈ S := by
    refine ⟨?_,?_⟩
    · by_contra! h
      exact hz.2 (hi (by simpa [mem_closedBall] using h.le))
    · simpa [mem_ball] using (mem_ball.mp (ho hzK)).le
  obtain ⟨hv,hnW,hside⟩ := hh z hz
  have hG0 := (mul_eq_zero.mp hv).resolve_left (hU (hUb hb)).2.2.1
  refine ⟨hG0,?_,W i,hai z hb,hv,hnW,hside⟩
  intro h0
  apply hnW
  dsimp [W]
  rw [fderiv_fun_mul (haM z hb).differentiableAt (hgi z hb).differentiableAt,h0,hG0]
  simp

end OneWaveLevel
