import OneWaveSquareLimits
import OneWaveSquareCoercive

/-!
A real Dirichlet space of dimension four cannot fit into a disk of radius 4/k.
Only the approximants need smoothness across the boundary. The three moments
are imposed on their limit, so there is no boundary regularity hypothesis.
-/

open Set Metric Filter Topology MeasureTheory Real

noncomputable section
namespace Schiffer.Square

private theorem transpose_limit {f : ℕ → ℂ → ℝ} {u : ℂ → ℝ}
    (flim : TendstoUniformly f u atTop) :
    TendstoUniformly (fun n => transpose (f n)) (transpose u) atTop :=
  flim.comp (fun z : ℂ => (⟨z.im,z.re⟩ : ℂ))

private theorem axis_limit {f : ℕ → ℂ → ℝ} {u : ℂ → ℝ}
    (hf : ∀ n, Continuous (f n)) (hu : Continuous u) (flim : TendstoUniformly f u atTop) :
    Tendsto (fun n => axis (f n) u) atTop (𝓝 (axis u u)) := by
  have base : TendstoUniformly (fun _ : ℕ => u) u atTop := by
    apply Metric.tendstoUniformly_iff.mpr
    intro ε he
    exact Eventually.of_forall fun n x => by simpa using he
  have c n := transpose_cont (hf n)
  have proj := weight_limit c c (transpose_cont hu) (transpose_cont hu)
    (transpose_limit flim) (transpose_limit flim)
  have mix := weight_limit hf (fun _ => hu) hu hu flim base
  exact ((((mass2_limit hf hu flim).const_mul 4).sub (proj.const_mul 3)).add
    (mix.const_mul 6)).sub_const (3*weight u u)

/-- The fourth Dirichlet threshold of the square is eight. Here only the
lower bound, valid for every open subset of the square, is needed. -/
theorem square_gap {k : ℝ} {U : Set ℂ} {u : ℂ → ℝ} (field : WeakEnergy.Field k U u)
    (sub : U ⊆ box) (nz : u ≠ 0) (m₁ : moment u 1 1 = 0) (m₂ : moment u 1 2 = 0)
    (m₃ : moment u 2 1 = 0) : 8 ≤ k^2 := by
  obtain ⟨f,hf,out,flim,energy⟩ := field_approx field (box_bounded.subset sub)
  have clear (x) (hx : x ∉ box) : u x = 0 := field.exterior x (fun h => hx (sub h))
  have pos := mass_pos field.continuous clear nz
  have a := axis_limit (fun n => (hf n).continuous) field.continuous flim
  have b := axis_limit (fun n => transpose_cont (hf n).continuous)
    (transpose_cont field.continuous) (transpose_limit flim)
  have lt := le_of_tendsto_of_tendsto' (a.add b) energy (fun n =>
    two_axes (hf n) field.continuous (fun z hz => out n z (fun mem => hz (sub mem))) m₁ m₂ m₃)
  have mass : (∫ x : ℂ, u x ^ 2) = mass2 u :=
    square_integral (field.continuous.pow 2) (fun x hx => by simp [clear x hx])
  apply (mul_le_mul_iff_left₀ pos).mp
  calc
    8 * (∫ x : ℂ, u x ^ 2) = axis u u + axis (transpose u) (transpose u) := by
      simp only [axis,transpose_twice,mass2_transpose field.continuous,mass]
      ring
    _ ≤ _ := lt

theorem no_four_in_disk {O : Set ℂ} {c : ℂ} {k : ℝ} (hk : 0 < k)
    (sub : O ⊆ closedBall c (4/k)) (f : (Fin 4 → ℝ) →ₗ[ℝ] (ℂ → ℝ))
    (inj : Function.Injective f) (fields : ∀ a, WeakEnergy.Field k O (f a)) : False := by
  obtain ⟨U,g,hU,ig,hg⟩ := normalize hk sub f inj fields
  obtain ⟨u,ne,field,m1,m2,m3⟩ := annihilate g ig hg
  have bad := square_gap field hU ne m1 m2 m3
  norm_num at bad

end Schiffer.Square
