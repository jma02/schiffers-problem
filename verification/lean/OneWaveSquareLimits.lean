import OneWaveSquareProjection

/-! # Continuity of the square mass and sine-projection pairings -/

open Set MeasureTheory Filter Topology Real
noncomputable section
namespace Schiffer.Square

private theorem bounded_on_square {f : ℕ → ℂ → ℝ} {u : ℂ → ℝ}
    (hu : Continuous u) (flim : TendstoUniformly f u atTop) :
    ∃ B, ∀ᶠ n in atTop, ∀ x ∈ edge, ∀ y ∈ edge, ‖f n ⟨x,y⟩‖ ≤ B := by
  obtain ⟨M,hM⟩ := (isCompact_Icc.prod isCompact_Icc).exists_bound_of_continuousOn
    (s := edge ×ˢ edge) (hu.comp mk_cont).continuousOn
  refine ⟨M + 1,?_⟩
  filter_upwards [(Metric.tendstoUniformly_iff.mp flim) 1 zero_lt_one] with n hn x hx y hy
  have dist := hn (⟨x,y⟩ : ℂ)
  have bound : ‖u ⟨x,y⟩‖ ≤ M := hM (x,y) ⟨hx,hy⟩
  have triangle := dist_triangle (0:ℝ) (u ⟨x,y⟩) (f n ⟨x,y⟩)
  rw [dist_zero_left,dist_zero_left] at triangle
  linarith only [triangle,bound,dist]

private theorem edge_limit {F : ℕ → ℝ → ℝ} {h : ℝ → ℝ} (hc : ∀ n, Continuous (F n))
    (bound : ∃ B, ∀ᶠ n in atTop, ∀ x ∈ edge, ‖F n x‖ ≤ B)
    (lim : ∀ x ∈ edge, Tendsto (fun n => F n x) atTop (𝓝 (h x))) :
    Tendsto (fun n => ∫ x in edge, F n x) atTop (𝓝 (∫ x in edge, h x)) := by
  apply tendsto_integral_filter_of_norm_le_const
  · exact Eventually.of_forall fun n => (hc n).aestronglyMeasurable
  · obtain ⟨B,hB⟩ := bound
    refine ⟨B,hB.mono fun n hn => ?_⟩
    filter_upwards [ae_restrict_mem (μ := volume) measurableSet_Icc] with x hx using hn x hx
  · filter_upwards [ae_restrict_mem (μ := volume) measurableSet_Icc] with x hx using lim x hx

/-- Integration of the second coordinate preserves an eventual common bound
and pointwise convergence on the first coordinate. -/
private theorem slices {F : ℕ → ℝ × ℝ → ℝ} {h : ℝ × ℝ → ℝ}
    (hc : ∀ n, Continuous (F n)) (lim : ∀ z, Tendsto (fun n => F n z) atTop (𝓝 (h z)))
    {B : ℝ} (bound : ∀ᶠ n in atTop, ∀ x ∈ edge, ∀ y ∈ edge, ‖F n (x,y)‖ ≤ B) :
    (∀ᶠ n in atTop, ∀ x ∈ edge, ‖∫ y in edge, F n (x,y)‖ ≤ B * volume.real edge) ∧
    ∀ x ∈ edge, Tendsto (fun n => ∫ y in edge, F n (x,y)) atTop (𝓝 (∫ y in edge, h (x,y))) := by
  constructor
  · exact bound.mono fun n hn x hx =>
      norm_setIntegral_le_of_norm_le_const measure_Icc_lt_top (hn x hx)
  · intro x hx
    exact edge_limit (fun n => (hc n).comp (continuous_const.prodMk continuous_id))
      ⟨B,bound.mono fun n hn => hn x hx⟩ (fun y _ => lim (x,y))

private theorem row_limits {f : ℕ → ℂ → ℝ} {u : ℂ → ℝ} (hf : ∀ n, Continuous (f n))
    (hu : Continuous u) (flim : TendstoUniformly f u atTop) :
    ∃ B, (∀ᶠ n in atTop, ∀ x ∈ edge, ‖row (f n) x‖ ≤ B) ∧
      ∀ x ∈ edge, Tendsto (fun n => row (f n) x) atTop (𝓝 (row u x)) := by
  obtain ⟨B,hb⟩ := bounded_on_square hu flim
  refine ⟨B * volume.real edge,slices (F := fun n z => f n ⟨z.1,z.2⟩ * sin z.2)
    (fun n => ((hf n).comp mk_cont).mul (continuous_sin.comp continuous_snd))
    (fun z => (flim.tendsto_at _).mul_const (sin z.2)) ?_⟩
  filter_upwards [hb] with n hn x hx y hy
  rw [norm_mul,Real.norm_eq_abs (sin y)]
  exact (mul_le_of_le_one_right (norm_nonneg _) (abs_sin_le_one _)).trans (hn x hx y hy)

/-- The first-sine pairing converges when each field converges uniformly. -/
theorem weight_limit {f g : ℕ → ℂ → ℝ} {u v : ℂ → ℝ}
    (hf : ∀ n, Continuous (f n)) (hg : ∀ n, Continuous (g n))
    (hu : Continuous u) (hv : Continuous v) (flim : TendstoUniformly f u atTop)
    (glim : TendstoUniformly g v atTop) :
    Tendsto (fun n => weight (f n) (g n)) atTop (𝓝 (weight u v)) := by
  obtain ⟨A,hA,limA⟩ := row_limits hf hu flim
  obtain ⟨B,hB,limB⟩ := row_limits hg hv glim
  apply Tendsto.const_mul (2/π)
  apply edge_limit (fun n => (row_cont (hf n)).mul (row_cont (hg n))) _
    (fun x hx => (limA x hx).mul (limB x hx))
  refine ⟨A*B,?_⟩
  filter_upwards [hA,hB] with n h₁ h₂ x hx
  rw [norm_mul]
  exact mul_le_mul (h₁ x hx) (h₂ x hx) (norm_nonneg _) ((norm_nonneg _).trans (h₁ x hx))

/-- Uniform convergence of continuous fields gives convergence of their
squared mass over the closed square. -/
theorem mass2_limit {f : ℕ → ℂ → ℝ} {u : ℂ → ℝ}
    (hf : ∀ n, Continuous (f n)) (hu : Continuous u) (flim : TendstoUniformly f u atTop) :
    Tendsto (fun n => mass2 (f n)) atTop (𝓝 (mass2 u)) := by
  obtain ⟨B,hb⟩ := bounded_on_square hu flim
  have hc (n : ℕ) := ((hf n).comp mk_cont).pow 2
  have pair := slices (F := fun n z => (f n ⟨z.1,z.2⟩)^2)
    hc (fun z => (flim.tendsto_at (⟨z.1,z.2⟩ : ℂ)).pow 2) (B := B^2) (by
      filter_upwards [hb] with n hn x hx y hy
      rw [norm_pow]
      exact pow_le_pow_left₀ (norm_nonneg _) (hn x hx y hy) 2)
  exact edge_limit (fun n => continuous_parametric_integral_of_continuous (hc n) isCompact_Icc)
    ⟨_,pair.1⟩ pair.2

end Schiffer.Square
