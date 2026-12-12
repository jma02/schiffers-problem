import Scattering
import FiniteRellichMoments
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Set

/-!
# Differentiating angular integrals on exterior annuli

The unit sphere is compact. Its radial image stays strictly inside the
exterior when the radius ranges over a sufficiently short closed interval.
This gives an integrable common bound for every radial derivative used below.
-/

open Set Filter Metric MeasureTheory Topology
open scoped RealInnerProductSpace
noncomputable section

namespace Schiffer.Rellich

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]
  {A : Type*} [NormedAddCommGroup A] [NormedSpace ℝ A]
  {R : ℝ}

private abbrev Sphere (E : Type*) [NormedAddCommGroup E] := sphere (0:E) 1

private def readout (σ : Measure (Sphere E)) (L : Sphere E → A →L[ℝ] ℂ) (u : E → A) (r : ℝ) :=
  ∫ ω, L ω (u (r • (ω : E))) ∂σ

private def radialApply (L : Sphere E → A →L[ℝ] ℂ) (ω : Sphere E) :
    (E →L[ℝ] A) →L[ℝ] ℂ := (L ω).comp ((ContinuousLinearMap.apply ℝ A) (ω :E))

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
private theorem radialApply_continuous {L : Sphere E → A →L[ℝ] ℂ} (hL : Continuous L) :
    Continuous (radialApply L) :=
  hL.clm_comp ((ContinuousLinearMap.apply ℝ A).continuous.comp continuous_subtype_val)

private theorem readout_hasDerivAt {σ : Measure (Sphere E)} [IsFiniteMeasure σ]
    {L : Sphere E → A →L[ℝ] ℂ} (hL : Continuous L)
    {u : E → A} (hu : ContDiffOn ℝ 1 u {x | R < ‖x‖}) (hR : 0 ≤ R)
    {r : ℝ} (hr : R < r) :
    HasDerivAt (readout σ L u) (readout σ (radialApply L) (fderiv ℝ u) r) r := by
  let V : Set E := {x | R < ‖x‖}
  let box : Set (ℝ × Sphere E) := Ioi R ×ˢ univ
  let rad (z : ℝ × Sphere E) : E := z.1 • (z.2:E)
  have hV : IsOpen V := isOpen_lt continuous_const continuous_norm
  have radc : Continuous rad := continuous_fst.smul (continuous_subtype_val.comp continuous_snd)
  have maps : MapsTo rad box V := by
    intro z hz
    change R < ‖z.1 • (z.2 : E)‖
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos (hR.trans_lt hz.1),
      (mem_sphere_zero_iff_norm.mp z.2.property), mul_one]
    exact hz.1
  have cF : ContinuousOn (fun z : ℝ × Sphere E => L z.2 (u (rad z))) box :=
    (hL.comp continuous_snd).continuousOn.clm_apply (hu.continuousOn.comp radc.continuousOn maps)
  have du : ContinuousOn (fderiv ℝ u) V := hu.continuousOn_fderiv_of_isOpen hV le_rfl
  have cD : ContinuousOn (fun z : ℝ × Sphere E => radialApply L z.2 (fderiv ℝ u (rad z))) box :=
    ((radialApply_continuous hL).comp continuous_snd).continuousOn.clm_apply
      (du.comp radc.continuousOn maps)
  have slice {F : ℝ × Sphere E → ℂ}
      (hF : ContinuousOn F box) {s : ℝ} (hs : R < s) : Continuous (fun ω => F (s,ω)) :=
    hF.comp_continuous (.prodMk_right s) (fun _ => ⟨hs, trivial⟩)
  obtain ⟨δ, hδ, hsub⟩ := Metric.nhds_basis_closedBall.mem_iff.mp (isOpen_Ioi.mem_nhds (show r ∈ Ioi R from hr))
  have sub : closedBall r δ ×ˢ (univ : Set (Sphere E)) ⊆ box := Set.prod_mono hsub Subset.rfl
  obtain ⟨M, hM⟩ := ((isCompact_closedBall r δ).prod (isCompact_univ (X := Sphere E))).bddAbove_image
    (cD.norm.mono sub)
  apply (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := σ) (bound := fun _ => M)
    (F := fun s ω => L ω (u (rad (s,ω)))) (F' := fun s ω => radialApply L ω (fderiv ℝ u (rad (s,ω)))) hδ
    ?_ ?_ ?_ ?_ (integrable_const M) ?_).2
  · filter_upwards [isOpen_Ioi.mem_nhds hr] with s hs
    exact (slice cF hs).aestronglyMeasurable
  · exact (slice cF hr).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  · exact (slice cD hr).aestronglyMeasurable
  · exact Eventually.of_forall fun ω s hs => hM ⟨(s,ω), ⟨ball_subset_closedBall hs, trivial⟩, rfl⟩
  · refine Eventually.of_forall fun ω s hs => ?_
    have hsV := maps (show (s,ω) ∈ box from ⟨hsub (ball_subset_closedBall hs), trivial⟩)
    have hsU := (hu _ hsV).contDiffAt (hV.mem_nhds hsV)
    have hrad : HasDerivAt (fun t : ℝ => t • (ω:E)) (ω:E) s := by
      simpa using (hasDerivAt_id s).smul_const (ω:E)
    exact (L ω).hasFDerivAt.comp_hasDerivAt s
      ((hsU.differentiableAt le_rfl).hasFDerivAt.comp_hasDerivAt s hrad)

private theorem readout_succ {σ : Measure (Sphere E)} [IsFiniteMeasure σ]
    {L : Sphere E → A →L[ℝ] ℂ} (hL : Continuous L) {u : E → A} (hR : 0 ≤ R)
    (hu : ContDiffOn ℝ 1 u {x | R < ‖x‖}) {n : ℕ}
    (h : ContDiffOn ℝ n (readout σ (radialApply L) (fderiv ℝ u)) (Ioi R)) :
    ContDiffOn ℝ (n + 1 : ℕ) (readout σ L u) (Ioi R) := by
  have hd := fun r (hr : r ∈ Ioi R) => readout_hasDerivAt (σ := σ) hL hu hR hr
  rw [Nat.cast_succ, contDiffOn_succ_iff_deriv_of_isOpen isOpen_Ioi]
  exact ⟨fun r hr => (hd r hr).differentiableAt.differentiableWithinAt, by simp,
    h.congr (fun r hr => (hd r hr).deriv)⟩

/-- Differentiation along rays commutes with integration over the unit sphere. -/
theorem moment_derivative (μ : Measure E) [μ.IsAddHaarMeasure] {l : ℕ} (a : Fin l → E)
    {u : E → ℂ} (hR : 0 ≤ R) (hu : ContDiffOn ℝ 1 u {x | R < ‖x‖}) {r : ℝ} (hr : R < r) :
    HasDerivAt (moment μ a u)
      (∫ ω : Sphere E, (∏ j, inner ℝ (a j) (ω:E)) • fderiv ℝ u (r • (ω:E)) (ω:E) ∂μ.toSphere) r := by
  let L (ω : Sphere E) : ℂ →L[ℝ] ℂ := (∏ j, inner ℝ (a j) (ω:E)) • ContinuousLinearMap.id ℝ ℂ
  have hL : Continuous L := by unfold L; fun_prop
  exact readout_hasDerivAt hL hu hR hr (σ := μ.toSphere)

/-- On every exterior interval the angular moments are C². Three derivatives
of the exterior field suffice by compact angular differentiation. -/
theorem moment_contDiffOn_two (μ : Measure E) [μ.IsAddHaarMeasure] {l : ℕ} (a : Fin l → E)
    {u : E → ℂ} (hR : 0 ≤ R) (hu : ContDiffOn ℝ 3 u {x | R < ‖x‖}) :
    ContDiffOn ℝ 2 (moment μ a u) (Ioi R) := by
  let L (ω : Sphere E) : ℂ →L[ℝ] ℂ := (∏ j, inner ℝ (a j) (ω:E)) • ContinuousLinearMap.id ℝ ℂ
  have hL : Continuous L := by unfold L; fun_prop
  have hV : IsOpen {x : E | R < ‖x‖} := isOpen_lt continuous_const continuous_norm
  have h₁ : ContDiffOn ℝ 2 (fderiv ℝ u) {x | R < ‖x‖} := hu.fderiv_of_isOpen hV (by decide)
  have h₂ : ContDiffOn ℝ 1 (fderiv ℝ (fderiv ℝ u)) {x | R < ‖x‖} :=
    h₁.fderiv_of_isOpen hV (by decide)
  apply readout_succ hL hR (hu.of_le (by decide)) (n := 1) (σ := μ.toSphere)
  apply readout_succ (radialApply_continuous hL) hR (h₁.of_le (by decide)) (n := 0)
  rw [Nat.cast_zero, contDiffOn_zero]
  exact fun r hr => (readout_hasDerivAt (radialApply_continuous (radialApply_continuous hL))
    h₂ hR hr).continuousAt.continuousWithinAt

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
/-- A uniform spatial limit at infinity holds simultaneously on all spheres
of sufficiently large radius. -/
theorem uniform_on_large_spheres {F : E → ℂ} (hF : Tendsto F (cocompact E) (𝓝 0))
    {ε : ℝ} (hε : 0 < ε) :
    ∀ᶠ r : ℝ in atTop, ∀ ω : sphere (0:E) 1, ‖F (r • (ω:E))‖ ≤ ε := by
  obtain ⟨K, hK, hs⟩ := mem_cocompact.mp (hF (ball_mem_nhds 0 hε))
  obtain ⟨M, hM⟩ := hK.isBounded.exists_norm_le
  filter_upwards [eventually_gt_atTop (max M 0)] with r hr ω
  have hn : ‖r • (ω:E)‖ = r := by
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos ((le_max_right ..).trans_lt hr),
      mem_sphere_zero_iff_norm.mp ω.property, mul_one]
  have hnot : r • (ω:E) ∉ K := fun h => ((le_max_left ..).trans_lt hr).not_ge (hn ▸ hM _ h)
  exact le_of_lt (by simpa only [mem_preimage, mem_ball, dist_zero_right] using hs hnot)

omit [BorelSpace E] in
/-- A weighted spatial far limit passes to a spherical average. The input is
uniform in direction, so the angular bound is valid on a whole sphere. -/
theorem weighted_angular_limit (σ : Measure (sphere (0:E) 1)) [IsFiniteMeasure σ]
    (weight : sphere (0:E) 1 → ℝ) (hw : Continuous weight) {f : E → ℂ}
    (hf : Tendsto (fun x => Wave.spreading x • f x) (cocompact E) (𝓝 0)) :
    Tendsto (fun r : ℝ => r ^ (((Module.finrank ℝ E : ℝ) - 1) / 2) •
      (∫ ω : sphere (0:E) 1, weight ω • f (r • (ω:E)) ∂σ)) atTop (𝓝 0) := by
  obtain ⟨B, hB⟩ := (isCompact_univ (X := sphere (0:E) 1)).bddAbove_image hw.norm.continuousOn
  let C := max B 1
  let V := max (σ.real univ) 1
  have hC : 0 < C := zero_lt_one.trans_le (le_max_right ..)
  have hV : 0 < V := zero_lt_one.trans_le (le_max_right ..)
  apply Metric.tendsto_nhds.2
  intro ε hε
  let δ := (ε / 2) / (C * V)
  have hδ : 0 < δ := div_pos (half_pos hε) (mul_pos hC hV)
  filter_upwards [eventually_gt_atTop 0, uniform_on_large_spheres hf hδ] with r hr ha
  rw [dist_zero_right, ← integral_smul]
  calc
    _ ≤ (C * δ) * σ.real univ := norm_integral_le_of_norm_le_const (Eventually.of_forall fun ω => by
      have e : Wave.spreading (r • (ω:E)) = r ^ (((Module.finrank ℝ E : ℝ) - 1) / 2) := by
        rw [Wave.spreading, norm_smul, Real.norm_eq_abs, abs_of_pos hr,
          mem_sphere_zero_iff_norm.mp ω.property, mul_one]
      rw [smul_comm, norm_smul]
      exact mul_le_mul ((hB (mem_image_of_mem _ (mem_univ ω))).trans (le_max_left ..))
        (e ▸ ha ω) (norm_nonneg _) hC.le)
    _ ≤ (C * δ) * V := mul_le_mul_of_nonneg_left (le_max_left ..) (mul_nonneg hC.le hδ.le)
    _ = ε / 2 := by dsimp [δ]; field_simp
    _ < ε := half_lt_self hε

/-- Regular entire fields have bounded angular averages of the field and its
radial derivative at the origin, by continuity even for signed radii. -/
theorem moment_regular_at_origin (μ : Measure E) [μ.IsAddHaarMeasure] {l : ℕ} (a : Fin l → E)
    {u : E → ℂ} (hu : ContDiff ℝ 1 u) :
    Continuous (moment μ a u) ∧ Continuous (fun r : ℝ => ∫ ω : sphere (0:E) 1,
      (∏ j, inner ℝ (a j) (ω:E)) • fderiv ℝ u (r • (ω:E)) (ω:E) ∂μ.toSphere) := by
  have integral {F : ℝ → Sphere E → ℂ} (h : Continuous F.uncurry) :
      Continuous (fun r => ∫ ω, F r ω ∂μ.toSphere) := by
    simpa using continuous_parametric_integral_of_continuous (μ := μ.toSphere) h isCompact_univ
  have weight : Continuous (fun ω : Sphere E => ∏ j, inner ℝ (a j) (ω:E)) := by fun_prop
  have ray : Continuous (fun z : ℝ × Sphere E => z.1 • (z.2:E)) := by fun_prop
  constructor
  · apply integral
    exact (weight.comp continuous_snd).smul (hu.continuous.comp ray)
  · apply integral
    exact (weight.comp continuous_snd).smul (((hu.continuous_fderiv le_rfl).comp ray).clm_apply
      (continuous_subtype_val.comp continuous_snd))

end Schiffer.Rellich
