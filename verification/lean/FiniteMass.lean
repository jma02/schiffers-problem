import FiniteMassWeight
import Mathlib.MeasureTheory.Group.Integral
import FiniteDoubling
import FiniteStar
import Mathlib.MeasureTheory.Measure.Haar.NormedSpace

/-! # Weighted and ordinary boundary mass doubling -/

namespace Schiffer.Mass
open MeasureTheory MeasureTheory.Measure Set Metric Filter Topology Real
noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E]
  (μ : Measure E) [μ.IsAddHaarMeasure]

def kernel (p : E) (r : ℝ) (x : E) : ℝ := (max (r^2-‖x-p‖^2) 0)^3

def H (u : E → ℝ) (p : E) (r : ℝ) : ℝ := ∫ x, kernel p r x * u x ^ 2 ∂μ

def scaled (u : E → ℝ) (z : E) (s : ℝ) : ℝ := ∫ x, b x * u (z+s • x)^2 ∂μ

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
private theorem kernel_nonneg (p : E) (r : ℝ) (x : E) : 0 ≤ kernel p r x :=
  pow_nonneg (le_max_right ..) _

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
private theorem kernel_cont (p : E) (r : ℝ) : Continuous (kernel p r) := by
  unfold kernel
  fun_prop

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
private theorem support_kernel {p : E} {r : ℝ} (hr : 0 < r) :
    Function.support (kernel p r) ⊆ ball p r := by
  intro x hx
  by_contra h
  have h' : r ≤ ‖x-p‖ := by simpa [mem_ball,dist_eq_norm] using h
  exact hx (by simp [kernel,max_eq_right (sub_nonpos.mpr (pow_le_pow_left₀ hr.le h' 2))])

private theorem kernel_int {u : E → ℝ} (hu : Continuous u) (p : E) {r : ℝ} (hr : 0 < r) :
    Integrable (fun x => kernel p r x * u x ^ 2) μ := by
  apply ((kernel_cont p r).mul (hu.pow 2)).integrable_of_hasCompactSupport
  apply (isCompact_closedBall p r).of_isClosed_subset (isClosed_tsupport _)
  apply closure_minimal _ isClosed_closedBall
  exact ((Function.support_mul_subset_left _ _).trans (support_kernel hr)).trans ball_subset_closedBall

theorem comparison {u : E → ℝ} (hu : Continuous u) : Doubling.BallComparison (H μ u) := by
  intro p z s t hs hst
  have ht : 0 < t := by linarith [dist_nonneg (x:=p) (y:=z)]
  apply integral_mono (kernel_int μ hu p hs) (kernel_int μ hu z ht)
  intro x
  apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
  apply pow_le_pow_left₀ (le_max_right ..) _ 3
  by_cases h : ‖x-p‖ ≤ s
  · apply max_le_max_right
    have tri : ‖x-z‖ ≤ ‖x-p‖ + dist p z := by simpa only [dist_eq_norm] using dist_triangle x p z
    have h₁ := pow_le_pow_left₀ (norm_nonneg _) tri 2
    have h₂ := pow_le_pow_left₀ (add_nonneg hs.le dist_nonneg) hst 2
    have h₃ := mul_le_mul_of_nonneg_right h (dist_nonneg (x:=p) (y:=z))
    nlinarith only [h₁,h₂,h₃]
  · rw [max_eq_right (sub_nonpos.mpr (pow_le_pow_left₀ hs.le (le_of_not_ge h) 2))]
    exact le_max_right ..

theorem positive {u : E → ℝ} (hu : Continuous u) {U : Set E} (hU : IsOpen U)
    (nonzero : ∀ V : Set E, IsOpen V → V.Nonempty → V ⊆ U → ∃ x ∈ V, u x ≠ 0)
    {p : E} (hp : p ∈ closure U) {r : ℝ} (hr : 0 < r) : 0 < H μ u p r := by
  obtain ⟨a,haU,har⟩ := Metric.mem_closure_iff.mp hp r hr
  obtain ⟨x,⟨hxU,hxr⟩,hx⟩ := nonzero (U ∩ ball p r) (hU.inter isOpen_ball)
    ⟨a,haU,by simpa [dist_comm] using har⟩ inter_subset_left
  have hd : ‖x-p‖ < r := by simpa only [mem_ball,dist_eq_norm] using hxr
  have hpow : ‖x-p‖^2 < r^2 := by nlinarith [norm_nonneg (x-p),sq_pos_of_pos (sub_pos.mpr hd)]
  apply integral_pos_of_integrable_nonneg_nonzero ((kernel_cont p r).mul (hu.pow 2))
    (kernel_int μ hu _ hr) (fun y => mul_nonneg (kernel_nonneg ..) (sq_nonneg _)) (x:=x)
  exact mul_ne_zero (pow_ne_zero _ ((sub_pos.mpr hpow).trans_le (le_max_left ..)).ne') (pow_ne_zero _ hx)

theorem rescale (u : E → ℝ) (z : E) {s : ℝ} (hs : 0 < s) :
    H μ u z s = s^(Module.finrank ℝ E + 6) * scaled μ u z s := by
  let f (x : E) := kernel z s x * u x ^ 2
  have ch := integral_comp_smul_of_nonneg μ (fun y => f (z+y)) s (hR:=hs.le)
  rw [integral_add_left_eq_self (μ:=μ) f z,smul_eq_mul] at ch
  have inner (y : E) : f (z + s • y) = s^6 * (b y * u (z + s • y)^2) := by
    dsimp [f,kernel,b]
    rw [add_sub_cancel_left,norm_smul,Real.norm_of_nonneg hs.le,
      show s^2-(s*‖y‖)^2 = s^2*(1-‖y‖^2) by ring,
      ← mul_zero (s^2), ← mul_max_of_nonneg _ _ (sq_nonneg s)]
    ring
  simp_rw [inner] at ch
  rw [integral_const_mul] at ch
  change s^6 * scaled μ u z s = (s ^ Module.finrank ℝ E)⁻¹ * H μ u z s at ch
  rw [pow_add, mul_assoc, ch, ← mul_assoc, mul_inv_cancel₀ (pow_ne_zero _ hs.ne'), one_mul]

theorem convex_rescale {u : E → ℝ} {z : E} {K R : ℝ} (hp : ∀ s > 0, 0 < H μ u z s)
    (hc : ConvexOn ℝ (Iio (log R)) (fun t => log (scaled μ u z (exp t)) + K*(exp t)^2)) :
    ConvexOn ℝ (Iio (log R)) (fun t => log (H μ u z (exp t)) + K*(exp t)^2) := by
  let n := Module.finrank ℝ E + 6
  have hl := (convexOn_id (convex_Iio (log R))).smul (show 0 ≤ (n:ℝ) by positivity)
  apply (hl.add hc).congr
  intro t _
  have scale := rescale μ u z (exp_pos t)
  have h := hp (exp t) (exp_pos _)
  rw [scale] at h
  have hp' := pos_of_mul_pos_right h (pow_nonneg (exp_pos t).le _)
  change (n:ℝ) * t + (log (scaled μ u z (exp t)) + K*(exp t)^2) = log (H μ u z (exp t)) + K*(exp t)^2
  rw [scale,log_mul (pow_ne_zero _ (exp_pos _).ne') hp'.ne',log_pow,log_exp]
  dsimp [n,smul_eq_mul]
  ring

def ballMass (u : E → ℝ) (p : E) (r : ℝ) : ℝ := ∫ x in ball p r, u x ^ 2 ∂μ

private theorem square_int_ball {u : E → ℝ} (hu : Continuous u) (p : E) (r : ℝ) :
    IntegrableOn (fun x => u x^2) (ball p r) μ :=
  ((hu.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall p r)).mono_set
    ball_subset_closedBall

theorem upper {u : E → ℝ} (hu : Continuous u) (p : E) {r : ℝ} (hr : 0 < r) :
    H μ u p r ≤ r^6 * ballMass μ u p r := by
  have hfun : (ball p r).indicator (fun x => kernel p r x * u x^2) =
      (fun x => kernel p r x * u x^2) :=
    Set.indicator_eq_self.2 ((Function.support_mul_subset_left _ _).trans (support_kernel hr))
  unfold H ballMass
  rw [← hfun,integral_indicator measurableSet_ball,← integral_const_mul]
  apply setIntegral_mono_on (kernel_int μ hu p hr).integrableOn
    ((square_int_ball μ hu p r).const_mul _) measurableSet_ball
  intro x _
  apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
  rw [show r^6 = (r^2)^3 by ring]
  exact pow_le_pow_left₀ (le_max_right ..) (max_le (sub_le_self _ (sq_nonneg _)) (sq_nonneg _)) _

theorem ballMass_positive {u : E → ℝ} (hu : Continuous u) {U : Set E} (hU : IsOpen U)
    (nonzero : ∀ V : Set E, IsOpen V → V.Nonempty → V ⊆ U → ∃ x ∈ V, u x ≠ 0)
    {p : E} (hp : p ∈ closure U) {r : ℝ} (hr : 0 < r) : 0 < ballMass μ u p r :=
  pos_of_mul_pos_right ((positive μ hu hU nonzero hp hr).trans_le (upper μ hu p hr)) (by positivity)

theorem lower {u : E → ℝ} (hu : Continuous u) (p : E) {r : ℝ} (hr : 0 < r) :
    r^6 * ballMass μ u p r ≤ H μ u p (2*r) := by
  calc
    _ ≤ ∫ x in ball p r, kernel p (2*r) x * u x^2 ∂μ := by
      unfold ballMass
      rw [← integral_const_mul]
      apply setIntegral_mono_on ((square_int_ball μ hu p r).const_mul _)
        (kernel_int μ hu p (by positivity)).integrableOn measurableSet_ball
      intro x hx
      have hx' : ‖x-p‖ ≤ r := by simpa only [dist_eq_norm] using (mem_ball.mp hx).le
      have h := pow_le_pow_left₀ (norm_nonneg _) hx' 2
      apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
      rw [show r^6 = (r^2)^3 by ring]
      exact pow_le_pow_left₀ (sq_nonneg r) (le_trans (by nlinarith only [h,sq_nonneg r]) (le_max_left ..)) _
    _ ≤ _ := setIntegral_le_integral (kernel_int μ hu p (by positivity))
      (Eventually.of_forall (fun x => mul_nonneg (kernel_nonneg ..) (sq_nonneg _)))

/-- Ordinary volume doubling follows from two applications of weighted doubling. -/
theorem ordinary_of_weighted {u : E → ℝ} (hu : Continuous u) {p : E} {r D : ℝ}
    (hr : 0 < r) (hD : 0 ≤ D) (h₁ : H μ u p (2*r) ≤ D * H μ u p r)
    (h₂ : H μ u p (2*(2*r)) ≤ D * H μ u p (2*r)) :
    ballMass μ u p (2*r) ≤ D^2 * ballMass μ u p r := by
  have h := (lower μ hu p (by positivity : 0 < 2*r)).trans
    (h₂.trans <| mul_le_mul_of_nonneg_left (h₁.trans <|
      mul_le_mul_of_nonneg_left (upper μ hu p hr) hD) hD)
  have hcov := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hr.le (show r ≤ 2*r by linarith) 6)
    (show 0 ≤ ballMass μ u p (2*r) from integral_nonneg fun x => sq_nonneg _)
  apply (mul_le_mul_iff_right₀ (show 0 < r^6 by positivity)).mp
  linarith only [h,hcov]

/-- Around a fixed boundary point, log-convexity at the geometric star centers
gives a uniform L² doubling estimate for all nearby boundary points and all
smaller radii. The field is the continuous full-space extension. -/
theorem local_doubling {D : Set E} (hD : Solid D) {q : E} (hq : q ∈ frontier D)
    {u : E → ℝ} (hu : Continuous u)
    (nonzero : ∀ V : Set E, IsOpen V → V.Nonempty → V ⊆ Dᶜ → ∃ x ∈ V, u x ≠ 0)
    {η K : ℝ} (hη : 0 < η) (hK : 0 ≤ K)
    (conv : ∀ z ∈ ball q η, z ∈ Dᶜ → ∀ r > 0, r < η →
      (∀ y ∈ ball z (4*r) ∩ Dᶜ, ∀ s : ℝ, 0 ≤ s → s ≤ 1 → z+s • (y-z) ∈ Dᶜ) →
      ConvexOn ℝ (Iio (log (4*r))) (fun t => log (scaled μ u z (exp t)) + K*(exp t)^2)) :
    ∃ ρ > 0, ∃ A ≥ 1, ∀ p ∈ frontier D ∩ ball q ρ, ∀ r > 0, r ≤ ρ →
      (∫ x in ball p (2*r), u x ^ 2 ∂μ) ≤ A * ∫ x in ball p r, u x ^ 2 ∂μ := by
  obtain ⟨δ,hδ,C,hC,star⟩ := hD.local_star_centers hq
  let r₀ := min (min (δ/4) (η/4)) ((1/16)/C)
  have h0 : 0 < r₀ := lt_min (lt_min (by positivity) (by positivity)) (by positivity)
  have hrδ : r₀ ≤ δ/4 := (min_le_left ..).trans (min_le_left ..)
  have hrη : r₀ ≤ η/4 := (min_le_left ..).trans (min_le_right ..)
  have small : C*r₀ ≤ 1/16 := by
    rw [mul_comm]; exact (le_div_iff₀ hC).mp (min_le_right ..)
  let S := frontier D ∩ ball q (r₀/2)
  have comp := comparison μ hu
  have pos (z : E) (hz : z ∈ closure Dᶜ) (s : ℝ) (hs : 0 < s) : 0 < H μ u z s :=
    positive μ hu hD.compact.isClosed.isOpen_compl nonzero hz hs
  have front (z : E) (hz : z ∈ frontier D) : z ∈ closure Dᶜ :=
    frontier_subset_closure (by rwa [frontier_compl])
  have qpos := pos q (front q hq) (r₀/2) (half_pos h0)
  let B := H μ u q (3*r₀) / H μ u q (r₀/2)
  have base (p : E) (hp : p ∈ S) : H μ u p (2*r₀) ≤ B * H μ u p r₀ := by
    have hpq : dist p q < r₀/2 := hp.2
    have h₁ := comp p q (2*r₀) (3*r₀) (by positivity) (by linarith)
    have h₂ := comp q p (r₀/2) r₀ (half_pos h0) (by rw [dist_comm]; linarith)
    have hB : 0 ≤ B := div_nonneg (pos _ (front q hq) _ (by positivity)).le qpos.le
    calc
      _ ≤ H μ u q (3*r₀) := h₁
      _ = B * H μ u q (r₀/2) := by dsimp [B]; field_simp
      _ ≤ _ := mul_le_mul_of_nonneg_left h₂ hB
  have centers (p : E) (hp : p ∈ S) (r : ℝ) (hr : 0 < r) (hrr : r ≤ r₀) :
      ∃ z : E, dist p z ≤ C*r^2 ∧ (∀ s > 0, 0 < H μ u z s) ∧
        ConvexOn ℝ (Iio (log (4*r))) (fun t => log (H μ u z (exp t)) + K*(exp t)^2) := by
    have hpq : dist p q < r₀/2 := hp.2
    obtain ⟨z,hz,hs⟩ := star p ⟨hp.1,show dist p q < δ by linarith⟩ r hr (by linarith)
    have hc := (mul_le_mul_of_nonneg_left hrr hC.le).trans small
    have hz' : dist z p ≤ r := by nlinarith only [hz,mul_le_mul_of_nonneg_right hc hr.le,hr]
    obtain ⟨y,hyD,hy⟩ := Metric.mem_closure_iff.mp (front p hp.1) r hr
    have yz : y ∈ ball z (4*r) := by
      change dist y z < 4*r
      linarith only [dist_triangle y p z,dist_comm y p,dist_comm z p,hy,hz',hr]
    have hzD : z ∈ Dᶜ := by simpa using hs y ⟨yz,hyD⟩ 0 le_rfl zero_le_one
    have zq : z ∈ ball q η := by change dist z q < η; linarith [dist_triangle z p q]
    have posz := pos z (subset_closure hzD)
    exact ⟨z,by rwa [dist_comm],posz,convex_rescale μ posz (conv z zq hzD r hr (by linarith) hs)⟩
  obtain ⟨A,hA,double⟩ := Doubling.uniform_doubling comp hC.le hK h0 small
    (S := S) (fun p hp => pos p (front p hp.1)) centers base
  refine ⟨r₀/2,half_pos h0,A^2,by nlinarith,?_⟩
  intro p hp r hr hrr
  exact ordinary_of_weighted μ hu hr (by linarith) (double p hp r hr (by linarith))
    (double p hp (2*r) (by positivity) (by linarith))

end
end Schiffer.Mass
