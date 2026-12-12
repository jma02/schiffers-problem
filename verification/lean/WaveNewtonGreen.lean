import FiniteRellichMoments
import FiniteWeakEnergy

/-! # Green's identity with a cutoff on the field

A twice differentiable solution on an open set is multiplied by a bump
which is one near a chosen point. The result has compact support and
its Laplacian vanishes near the point. This keeps the pole of the
Newtonian potential away from the data in the representation formula.
-/

open private Schiffer.Rellich.integral_dir_zero Schiffer.Rellich.dir
  Schiffer.Rellich.dir_smooth Schiffer.Rellich.sum_dir_dir from FiniteRellichMoments

open Set Metric Filter Topology MeasureTheory InnerProductSpace
noncomputable section

namespace Schiffer.Newton
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

local notation "∂ᵥ" => Schiffer.Rellich.dir

theorem lap_continuous {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {u : E → F}
    (hu : ContDiff ℝ 2 u) : Continuous (laplacian u) := by
  have h (v : E) : ContDiff ℝ 1 (∂ᵥ u v) :=
    contDiff_iff_contDiffAt.mpr fun _ => Schiffer.Rellich.dir_smooth hu.contDiffAt v
  simp_rw [show laplacian u = fun x => ∑ i, ∂ᵥ (∂ᵥ u (stdOrthonormalBasis ℝ E i))
    (stdOrthonormalBasis ℝ E i) x from funext fun _ => (Schiffer.Rellich.sum_dir_dir hu.contDiffAt).symm]
  exact continuous_finset_sum _ fun _ _ => ((h _).continuous_fderiv le_rfl).clm_apply continuous_const

theorem lap_compact {u : E → ℂ} (hu : HasCompactSupport u) :
    HasCompactSupport (laplacian u) := by
  apply hu.mono'
  intro x hx
  by_contra h
  apply hx
  rw [(laplacian_congr_nhds (notMem_tsupport_iff_eventuallyEq.mp h)).self_of_nhds]
  simp [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,iteratedFDeriv_two_apply]

/-- Green's identity with no boundary term. Only the complex field has
to be compactly supported. -/
theorem green [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]
    {u : E → ℂ} {φ : E → ℝ} (hu : ContDiff ℝ 2 u) (hc : HasCompactSupport u)
    (hf : ContDiff ℝ 2 φ) :
    (∫ z, laplacian φ z • u z ∂μ) = ∫ z, φ z • laplacian u z ∂μ := by
  let b := stdOrthonormalBasis ℝ E
  let J (i : Fin (Module.finrank ℝ E)) (x : E) := ∂ᵥ φ (b i) x • u x - φ x • ∂ᵥ u (b i) x
  have hJ (i) : ContDiff ℝ 1 (J i) :=
    contDiff_iff_contDiffAt.mpr fun _ =>
      ((Schiffer.Rellich.dir_smooth hf.contDiffAt _).smul (hu.contDiffAt.of_le (by decide))).sub
        ((hf.contDiffAt.of_le (by decide)).smul (Schiffer.Rellich.dir_smooth hu.contDiffAt _))
  have hcJ (i) : HasCompactSupport (J i) :=
    (hc.smul_left (f:=∂ᵥ φ (b i))).sub ((hc.fderiv_apply ℝ (b i)).smul_left (f:=φ))
  have hiJ (i) : Integrable (∂ᵥ (J i) (b i)) μ :=
    (((hJ i).continuous_fderiv le_rfl).clm_apply continuous_const).integrable_of_hasCompactSupport
      ((hcJ i).fderiv_apply ℝ _)
  have iden (x : E) : laplacian φ x • u x - φ x • laplacian u x = ∑ i, ∂ᵥ (J i) (b i) x := by
    have step (i) : ∂ᵥ (J i) (b i) x =
        ∂ᵥ (∂ᵥ φ (b i)) (b i) x • u x - φ x • ∂ᵥ (∂ᵥ u (b i)) (b i) x := by
      have h₁ := ((Schiffer.Rellich.dir_smooth (hf.contDiffAt (x:=x)) (b i)).differentiableAt le_rfl).hasFDerivAt.smul
        (hu.differentiable (by decide) x).hasFDerivAt
      have h₂ := (hf.differentiable (by decide) x).hasFDerivAt.smul
        ((Schiffer.Rellich.dir_smooth hu.contDiffAt (b i)).differentiableAt le_rfl).hasFDerivAt
      change (fderiv ℝ (∂ᵥ φ (b i) • u - φ • ∂ᵥ u (b i)) x) (b i) = _
      rw [(h₁.sub h₂).fderiv]
      simp [Schiffer.Rellich.dir,add_comm]
    simp_rw [step]
    rw [Finset.sum_sub_distrib, ← Finset.sum_smul, ← Finset.smul_sum,
      Schiffer.Rellich.sum_dir_dir hf.contDiffAt, Schiffer.Rellich.sum_dir_dir hu.contDiffAt]
  have left : Integrable (fun z => laplacian φ z • u z) μ :=
    ((lap_continuous hf).smul hu.continuous).integrable_of_hasCompactSupport hc.smul_left
  have right : Integrable (fun z => φ z • laplacian u z) μ :=
    (hf.continuous.smul (lap_continuous hu)).integrable_of_hasCompactSupport (lap_compact hc).smul_left
  apply sub_eq_zero.mp
  rw [← integral_sub left right]
  simp_rw [iden]
  rw [integral_finset_sum _ (fun i _ => hiJ i)]
  exact Finset.sum_eq_zero fun i _ => Schiffer.Rellich.integral_dir_zero μ (hJ i) (hcJ i) _

theorem cutoff {G : Set E} {u : E → ℂ} (ho : IsOpen G) (hu : ContDiffOn ℝ 2 u G)
    (he : ∀ z ∈ G, laplacian u z = 0) {x : E} (hx : x ∈ G) :
    ∃ v : E → ℂ, ContDiff ℝ 2 v ∧ HasCompactSupport v ∧ v =ᶠ[𝓝 x] u ∧
      x ∉ tsupport (laplacian v) := by
  obtain ⟨r,hr,hs⟩ := nhds_basis_closedBall.mem_iff.mp (ho.mem_nhds hx)
  let η : ContDiffBump x := ⟨r/2,r,half_pos hr,half_lt_self hr⟩
  let v : E → ℂ := (η : E → ℝ) • u
  have sub : tsupport (η : E → ℝ) ⊆ G := η.tsupport_eq ▸ hs
  have near : v =ᶠ[𝓝 x] u := by
    filter_upwards [η.eventuallyEq_one_of_mem_ball (mem_ball_self (half_pos hr))] with z hz
    simp [v,hz]
  refine ⟨v,contDiff_iff_contDiffAt.mpr ?_,η.hasCompactSupport.smul_right,near,
    notMem_tsupport_iff_eventuallyEq.mpr ?_⟩
  · intro z
    by_cases hz : z ∈ G
    · exact (η.contDiff (n:=2)).contDiffAt.smul ((hu z hz).contDiffAt (ho.mem_nhds hz))
    apply (contDiffAt_const (c:=(0:ℂ))).congr_of_eventuallyEq
    filter_upwards [notMem_tsupport_iff_eventuallyEq.mp (mt (@sub z) hz)] with y hy
    simp [v,hy]
  · filter_upwards [laplacian_congr_nhds near,ho.mem_nhds hx] with z hz h
    exact hz.trans (he z h)

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] in
/-- The support separation supplies a fixed integrable majorant even as
the regularization parameter tends to zero. -/
theorem potential_limit [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]
    (m : ℕ) {g : E → ℂ} (hg : Continuous g) (hc : HasCompactSupport g)
    {x : E} (hx : x ∉ tsupport g) :
    Tendsto (fun s : ℝ => ∫ z, ((s^2 + ‖z-x‖^2)^m)⁻¹ • g z ∂μ) (𝓝[>] 0)
      (𝓝 (∫ z, ((‖z-x‖^2)^m)⁻¹ • g z ∂μ)) := by
  obtain ⟨r,hr,sub⟩ := isOpen_iff.mp (isClosed_tsupport g).isOpen_compl _ hx
  have sep (z : E) (hz : g z ≠ 0) : r ≤ ‖z-x‖ := by
    rw [← dist_eq_norm]
    exact le_of_not_gt (fun h => sub (mem_ball.mpr h) (subset_closure hz))
  let M : ℝ := ((r^2)^m)⁻¹
  refine tendsto_integral_filter_of_dominated_convergence (fun z => M * ‖g z‖) ?_ ?_
    ((hg.integrable_of_hasCompactSupport hc).norm.const_mul M) ?_
  · filter_upwards [self_mem_nhdsWithin] with s hs
    have pos : 0 < s := hs
    have h : Continuous (fun z : E => ((s^2 + ‖z-x‖^2)^m)⁻¹) :=
      ((continuous_const.add ((continuous_id.sub continuous_const).norm.pow 2)).pow m).inv₀
        (fun z => by positivity)
    exact (h.smul hg).aestronglyMeasurable
  · filter_upwards with s
    apply ae_of_all
    intro z
    by_cases hz : g z = 0
    · simp [hz]
    rw [norm_smul,Real.norm_of_nonneg (by positivity : 0 ≤ ((s^2 + ‖z-x‖^2)^m)⁻¹)]
    apply mul_le_mul_of_nonneg_right _ (norm_nonneg _)
    unfold M
    exact le_of_eq_of_le (one_div _).symm ((one_div_le_one_div_of_le (by positivity : 0 < (r^2)^m)
      (pow_le_pow_left₀ (sq_nonneg _) ((pow_le_pow_left₀ hr.le (sep z hz) 2).trans
        (le_add_of_nonneg_left (sq_nonneg s))) m)).trans_eq (one_div _))
  · apply ae_of_all
    intro z
    by_cases hz : g z = 0
    · simp [hz]
    have ht : Tendsto (fun s : ℝ => s^2+‖z-x‖^2) (𝓝[>] 0) (𝓝 (‖z-x‖^2)) := by
      simpa using (continuousWithinAt_id (s := Ioi (0:ℝ)) (x := 0)).tendsto.pow 2 |>.add_const (‖z-x‖^2)
    have hp := hr.trans_le (sep z hz)
    exact ((ht.pow m).inv₀ (by positivity)).smul tendsto_const_nhds

end Schiffer.Newton
