import FiniteRankTranslation

/-! # Global C¹ approximation for bounded planar Dirichlet fields -/

noncomputable section
open Set MeasureTheory Filter InnerProductSpace
open scoped Topology RealInnerProductSpace

namespace Schiffer.Square
open WeakEnergy

/-- The squared operator norm of a real differential on the plane is the sum
of its squared values on the Cartesian unit vectors. -/
theorem norm_sq_components (A : ℂ →L[ℝ] ℝ) :
    ‖A‖^2 = (A 1)^2 + (A Complex.I)^2 := by
  obtain ⟨z,rfl⟩ := (toDual ℝ ℂ).surjective A
  rw [LinearIsometryEquiv.norm_map,Complex.sq_norm,Complex.normSq_apply]
  simp [toDual_apply,real_inner_eq_re_inner ℂ,RCLike.inner_apply,sq]

/-- Signed truncations approximate a bounded-domain field uniformly on the
entire plane and recover its Dirichlet energy. -/
theorem field_approx {k : ℝ} {O : Set ℂ} {u : ℂ → ℝ}
    (hu : Field k O u) (hb : Bornology.IsBounded O) :
    ∃ f : ℕ → ℂ → ℝ, (∀ n, ContDiff ℝ 1 (f n)) ∧
      (∀ n x, x ∉ O → f n x = 0) ∧ TendstoUniformly f u atTop ∧
      Tendsto (fun n => ∫ x : ℂ, ‖fderiv ℝ (f n) x‖^2) atTop
        (𝓝 (k^2 * (∫ x : ℂ, (u x)^2))) := by
  have hs : {x | u x ≠ 0} ⊆ O := fun x hx => by
    by_contra h
    exact hx (hu.exterior x h)
  have hc : HasCompactSupport u :=
    HasCompactSupport.of_support_subset_isCompact hb.isCompact_closure (hs.trans subset_closure)
  have energy := Rank.global_energy volume hu hc
  let F (n : ℕ) := cut (level n) ∘ u
  have cutF n := cut_comp hu.continuous ((hu.regular.of_le (by decide)).mono hs) (level_pos n)
  have norm_eq (n : ℕ) (x : ℂ) :
      ‖fderiv ℝ (F n) x‖ = slope (level n) (u x) * ‖grad u x‖ := by
    dsimp only [F]
    rw [(cutF n).2 x,norm_smul,Real.norm_of_nonneg (cut_bounds (level_pos n) _).1,
      LinearIsometryEquiv.norm_map]
  refine ⟨F,fun n => (cutF n).1,?_,?_,?_⟩
  · intro n x hx
    exact (cut_off (level_pos n) (by simp [hu.exterior x hx,level_pos])).1
  · apply Metric.tendstoUniformly_iff.mpr
    intro ε hε
    filter_upwards [tendsto_one_div_add_atTop_nhds_zero_nat.eventually_lt_const
      (show 0 < ε/2 by positivity)] with n hn x
    rw [dist_comm,Real.dist_eq]
    exact (cut_error (level_pos n) (u x)).trans_lt (by dsimp [level]; linarith)
  · rw [← energy.2]
    apply tendsto_integral_of_dominated_convergence (fun x => ‖grad u x‖^2)
    · exact fun n => (((cutF n).1.continuous_fderiv le_rfl).norm.pow 2).aestronglyMeasurable
    · exact energy.1
    · intro n
      apply ae_of_all
      intro x
      rw [Real.norm_of_nonneg (sq_nonneg _)]
      apply pow_le_pow_left₀ (norm_nonneg _)
      rw [norm_eq]
      exact mul_le_of_le_one_left (norm_nonneg _) (cut_bounds (level_pos n) _).2.1
    · apply ae_of_all
      intro x
      apply tendsto_const_nhds.congr'
      by_cases hx : u x = 0
      · exact Eventually.of_forall fun n => by simp only [norm_eq,grad,hx,if_true,norm_zero,mul_zero]
      · filter_upwards [eventually_slope hx] with n hn
        simp only [norm_eq,hn,one_mul]

end Schiffer.Square
