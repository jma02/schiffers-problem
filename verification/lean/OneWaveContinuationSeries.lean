import OneWaveContinuation

/-! # Summing analytic families of angular Laurent monomials -/

noncomputable section
open Set Filter Topology Metric
open scoped BigOperators NNReal
namespace OneWave.Angular
open Wiener

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
variable (r : Radii)

theorem smul_monomial (a : ℂ) (m : ℤ) (b : ℂ) :
    a • monomial r m b = monomial r m (a*b) := by
  rw [monomial,← UniformSpace.Completion.coe_smul]
  apply congrArg ((↑) : Poly r → A r)
  exact Finsupp.smul_single a m b

def monomialL (m : ℤ) : ℂ →L[ℂ] A r := (ContinuousLinearMap.id ℂ ℂ).smulRight (monomial r m 1)

@[simp] theorem monomialL_apply (m : ℤ) (b : ℂ) : monomialL r m b = monomial r m b := by
  change b • monomial r m 1 = _
  rw [smul_monomial,mul_one]

@[simp] theorem monomial_zero (m : ℤ) : monomial r m 0 = 0 := by rw [← monomialL_apply,map_zero]

theorem monomial_const (b : ℂ) : monomial r 0 b = b • (1 : A r) := by
  have h : monomial r 0 1 = 1 := UniformSpace.Completion.coe_one _
  rw [← h,smul_monomial,mul_one]

/-- The majorant can depend on the datum, as it must for general outgoing ℓ¹ data. -/
structure Majorized (e : ℤ → ℤ) (a : ℤ → ℂ → V →L[ℝ] ℂ) (δ : ℝ≥0) : Prop where
  bound : ∃ M : ℝ, 0 ≤ M ∧ ∃ g : V → ℤ → ℝ, (∀ v, Summable (g v)) ∧
    (∀ v, ∑' m, g v m ≤ M * ‖v‖) ∧ ∀ v m s, s ∈ closedBall 0 (δ : ℝ) →
      ‖a m s v‖ * weight r (e m) ≤ g v m

/-- The angular sum is holomorphic on the scalar disk and has a uniform operator bound. -/
def OnDisk (F : ℂ → V →L[ℝ] A r) (δ : ℝ≥0) : Prop :=
  (∀ v, DiffContOnCl ℂ (fun s => F s v) (ball 0 (δ : ℝ))) ∧
    ∃ M : ℝ, 0 ≤ M ∧ ∀ s ∈ sphere 0 (δ : ℝ), ‖F s‖ ≤ M

theorem OnDisk.scalarFamily {F : ℂ → V →L[ℝ] A r} {δ : ℝ≥0} (h : OnDisk r F δ) (hd : 0 < δ) :
    Graph.ScalarFamily F :=
  let ⟨ha,M,hM,hb⟩ := h; ⟨δ,hd,M,hM,ha,hb⟩

theorem realize {e : ℤ → ℤ} {a : ℤ → ℂ → V →L[ℝ] ℂ} {δ : ℝ≥0}
    (ha : ∀ m v, DiffContOnCl ℂ (fun s => a m s v) (ball 0 (δ:ℝ)))
    (hm : Majorized r e a δ) :
    ∃ F : ℂ → V →L[ℝ] A r, OnDisk r F δ ∧
      ∀ v s, s ∈ closedBall 0 (δ:ℝ) →
        HasSum (fun m => monomial r (e m) (a m s v)) (F s v) := by
  classical
  obtain ⟨M,hM,g,hg,ht,hb⟩ := hm.bound
  let U (m : ℤ) (s : ℂ) := ((monomialL r (e m)).restrictScalars ℝ).comp (a m s)
  have hB (v : V) (m : ℤ) (s : ℂ) (hs : s ∈ closedBall 0 (δ:ℝ)) : ‖U m s v‖ ≤ g v m := by
    simpa [U] using hb v m s hs
  have hu (m : ℤ) (v : V) : DiffContOnCl ℂ (fun s => U m s v) (ball 0 (δ:ℝ)) :=
    ((monomialL r (e m)).differentiable.diffContOnCl (s := univ)).comp (ha m v)
      (mapsTo_univ ..)
  have hS (v : V) (s : ℂ) (hs : s ∈ closedBall 0 (δ:ℝ)) : Summable (fun m => U m s v) :=
    Summable.of_norm_bounded (hg v) fun m => hB v m s hs
  let L (s : ℂ) (hs : s ∈ closedBall 0 (δ:ℝ)) : V →ₗ[ℝ] A r := {
    toFun := fun v => ∑' m, U m s v
    map_add' := fun v w => by simp only [map_add,(hS v s hs).tsum_add (hS w s hs)]
    map_smul' := fun c v => by simp only [map_smul,RingHom.id_apply,(hS v s hs).tsum_const_smul] }
  have hL (s : ℂ) (hs : s ∈ closedBall 0 (δ:ℝ)) (v : V) : ‖L s hs v‖ ≤ M * ‖v‖ :=
    (tsum_of_norm_bounded (hg v).hasSum fun m => hB v m s hs).trans (ht v)
  let F (s : ℂ) := if h : s ∈ closedBall 0 (δ:ℝ) then (L s h).mkContinuous M (hL s h) else 0
  have hF (s : ℂ) (hs : s ∈ closedBall 0 (δ:ℝ)) (v : V) : F s v = ∑' m, U m s v := by
    simp only [F,dif_pos hs]; rfl
  refine ⟨F,⟨?_,M,hM,?_⟩,?_⟩
  · intro v
    apply DiffContOnCl.mk_ball
    · exact (Complex.differentiableOn_tsum_of_summable_norm (hg v)
        (fun m => (hu m v).differentiableOn) isOpen_ball
        (fun m s hs => hB v m s (ball_subset_closedBall hs))).congr
        (fun s hs => hF s (ball_subset_closedBall hs) v)
    · exact (continuousOn_tsum (fun m => (hu m v).continuousOn_ball) (hg v)
        (fun m s hs => hB v m s hs)).congr (fun s hs => hF s hs v)
  · intro s hs
    apply ContinuousLinearMap.opNorm_le_bound _ hM
    intro v
    rw [hF s (sphere_subset_closedBall hs)]
    exact hL s (sphere_subset_closedBall hs) v
  · intro v s hs
    simpa [U,hF s hs v] using (hS v s hs).hasSum

theorem OnDisk.combine {F G : ℂ → V →L[ℝ] A r} {δ : ℝ≥0} (hf : OnDisk r F δ)
    (hg : OnDisk r G δ) (a b : ℂ) : OnDisk r (fun s => a • F s + b • G s) δ := by
  obtain ⟨hf,M,hM,hb⟩ := hf
  obtain ⟨hg,N,hN,hc⟩ := hg
  refine ⟨fun v => ((hf v).const_smul a).add ((hg v).const_smul b),
    ‖a‖*M+‖b‖*N,by positivity,fun s hs => ?_⟩
  exact (norm_add_le _ _).trans (add_le_add
    ((norm_smul_le _ _).trans (mul_le_mul_of_nonneg_left (hb s hs) (norm_nonneg _)))
    ((norm_smul_le _ _).trans (mul_le_mul_of_nonneg_left (hc s hs) (norm_nonneg _))))

end OneWave.Angular
