import FiniteFieldScale
import Mathlib.Analysis.Real.Pi.Bounds

/-! # Rescaling a disk-supported family to the sine square -/

open Set Metric
noncomputable section
namespace Schiffer.Square

/-- The open square on which the two Cartesian sine estimates are applied. -/
def box : Set ℂ :=
  {z | z.re ∈ Ioo (0 : ℝ) Real.pi ∧ z.im ∈ Ioo (0 : ℝ) Real.pi}

/-- A field family at wave number k supported in a disk of radius 4/k
pulls back to a family at frequency 8/3 in the open sine square. -/
theorem normalize {O : Set ℂ} {c : ℂ} {k : ℝ} (hk : 0 < k)
    (sub : O ⊆ closedBall c (4/k)) (f : (Fin 4 → ℝ) →ₗ[ℝ] (ℂ → ℝ))
    (inj : Function.Injective f) (fields : ∀ a, WeakEnergy.Field k O (f a)) :
    ∃ (U : Set ℂ) (g : (Fin 4 → ℝ) →ₗ[ℝ] (ℂ → ℝ)), U ⊆ box ∧
      Function.Injective g ∧ ∀ a, WeakEnergy.Field (8/3) U (g a) := by
  let s : ℝ := 8/(3*k)
  let m : ℂ := ⟨Real.pi/2,Real.pi/2⟩
  let T (z : ℂ) := c + s • (-m + z)
  have hs : 0 < s := by dsimp [s]; positivity
  have freq : k*s = 8/3 := by dsimp [s]; field_simp
  have radius : s*(3/2) = 4/k := by dsimp [s]; ring
  have onto : Function.Surjective T := by
    intro x
    refine ⟨m + s⁻¹ • (x-c),?_⟩
    change c + s • (-m + (m + s⁻¹ • (x-c))) = x
    rw [neg_add_cancel_left,smul_smul,mul_inv_cancel₀ hs.ne',one_smul]
    abel
  let g : (Fin 4 → ℝ) →ₗ[ℝ] (ℂ → ℝ) :=
    { toFun := fun a => f a ∘ T
      map_add' := fun a b => by rw [map_add]; rfl
      map_smul' := fun r a => by rw [map_smul]; rfl }
  refine ⟨T ⁻¹' O,g,?_,?_,?_⟩
  · intro z hz
    have bound := mem_closedBall.mp (sub hz)
    change dist (c + s • (-m + z)) c ≤ 4/k at bound
    rw [dist_eq_norm,add_sub_cancel_left,norm_smul,Real.norm_of_nonneg hs.le,←radius] at bound
    have h := (mul_le_mul_iff_right₀ hs).mp bound
    have hx := abs_le.mp ((Complex.abs_re_le_norm _).trans h)
    have hy := abs_le.mp ((Complex.abs_im_le_norm _).trans h)
    simp only [Complex.add_re,Complex.neg_re,Complex.add_im,Complex.neg_im,m] at hx hy
    exact ⟨⟨by linarith [hx.1,Real.pi_gt_three],by linarith [hx.2,Real.pi_gt_three]⟩,
      ⟨by linarith [hy.1,Real.pi_gt_three],by linarith [hy.2,Real.pi_gt_three]⟩⟩
  · intro a b hab
    apply inj
    funext x
    obtain ⟨z,rfl⟩ := onto x
    exact congrFun hab z
  · intro a
    rw [← freq]
    exact (((fields a).translate c).scale s hs).translate (-m)

end Schiffer.Square
