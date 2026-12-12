import OneWavePhysical
import Mathlib.Analysis.Calculus.ContDiff.Basic

/-! # Spatial scaling of the full single-wave scattering experiment -/

noncomputable section
open Filter Set Metric Topology Real InnerProductSpace Schiffer
open scoped RealInnerProductSpace
namespace OneWave.Scale
open DiskGeometry

/-- The positive spatial dilation, including its inverse and differential. -/
def dilation (k : ℝ) (hk : 0<k) : ℂ ≃L[ℝ] ℂ :=
  (LinearEquiv.smulOfNeZero ℝ ℂ k hk.ne').toContinuousLinearEquiv

@[simp] theorem dilation_apply {k : ℝ} (hk : 0<k) (x : ℂ) : dilation k hk x = k • x := rfl

private theorem norm_scale {k : ℝ} (hk : 0<k) (x : ℂ) : ‖dilation k hk x‖ = k*‖x‖ := by
  rw [dilation_apply,norm_smul,Real.norm_of_nonneg hk.le]

private theorem spreading_plane (x : ℂ) : Wave.spreading x = Real.sqrt ‖x‖ := by
  rw [Wave.spreading,Complex.finrank_real_complex,Real.sqrt_eq_rpow]
  norm_num

private theorem spreading_scale {k : ℝ} (hk : 0<k) (x : ℂ) :
    Wave.spreading (dilation k hk x) = Real.sqrt k * Wave.spreading x := by
  rw [spreading_plane,spreading_plane,norm_scale,Real.sqrt_mul hk.le]

private theorem direction_scale {k : ℝ} (hk : 0<k) (x : ℂ) :
    Wave.direction (dilation k hk x) = Wave.direction x := by
  unfold Wave.direction
  rw [norm_scale,dilation_apply,smul_smul,mul_inv_rev,mul_assoc,inv_mul_cancel₀ hk.ne',mul_one]

/-- The measured planar far-field amplitude scales with the inverse square root. -/
def wave (p : Wave ℂ) (k : ℝ) (hk : 0<k) : Wave ℂ where
  k := k*p.k
  positive := mul_pos hk p.positive
  d := p.d
  unit := p.unit
  F := fun x => (Real.sqrt k)⁻¹ • p.F x

private theorem plane_scale (p : Wave ℂ) {k : ℝ} (hk : 0<k) (x : ℂ) :
    (wave p k hk).plane x = p.plane (dilation k hk x) := by
  unfold Wave.plane
  rw [dilation_apply,real_inner_smul_left]
  congr 3
  change k*p.k*⟪x,p.d⟫_ℝ = p.k*(k*⟪x,p.d⟫_ℝ)
  ring

private theorem scattered_scale (p : Wave ℂ) {k : ℝ} (hk : 0<k) (u : ℂ → ℂ) :
    (wave p k hk).scattered (u ∘ dilation k hk) = (p.scattered u) ∘ dilation k hk :=
  funext fun x => by simp only [Wave.scattered,Function.comp_apply,plane_scale]

theorem laplacian_scale {k : ℝ} (hk : 0<k) (u : ℂ → ℂ) (x : ℂ) :
    laplacian (u ∘ dilation k hk) x = k^2 • laplacian u (dilation k hk x) := by
  let e := dilation k hk
  have h := e.iteratedFDerivWithin_comp_right u (s := univ) uniqueDiffOn_univ (x := x) (mem_univ _) 2
  simp only [preimage_univ,iteratedFDerivWithin_univ] at h
  simp only [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,Finset.smul_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [h,ContinuousMultilinearMap.compContinuousLinearMap_apply]
  change (iteratedFDeriv ℝ 2 u (e x)) (fun _ => k • _) = _
  simpa only [Finset.prod_const,Finset.card_univ,Fintype.card_fin] using
    (iteratedFDeriv ℝ 2 u (e x)).map_smul_univ (fun _ => k) ![stdOrthonormalBasis ℝ ℂ i, stdOrthonormalBasis ℝ ℂ i]

private theorem sommerfeld_scale (p : Wave ℂ) {k : ℝ} (hk : 0<k) (u : ℂ → ℂ) (x : ℂ) :
    (wave p k hk).sommerfeld (u ∘ dilation k hk) x =
      (k/Real.sqrt k) • p.sommerfeld u (dilation k hk x) := by
  unfold Wave.sommerfeld
  rw [scattered_scale,(dilation k hk).comp_right_fderiv,ContinuousLinearMap.comp_apply,
    direction_scale,spreading_scale,smul_smul]
  change _ • (fderiv ℝ (p.scattered u) _ (k • _) - Complex.I*((k*p.k:ℝ):ℂ)*_) = _
  rw [map_smul]
  have h : k/Real.sqrt k * (Real.sqrt k*Wave.spreading x) = k*Wave.spreading x := by
    field_simp [(Real.sqrt_pos.mpr hk).ne']
  rw [h]
  simp only [Function.comp_apply,Complex.real_smul,Complex.ofReal_mul]
  ring

private theorem farError_scale (p : Wave ℂ) {k : ℝ} (hk : 0<k) (u : ℂ → ℂ) (x : ℂ) :
    (wave p k hk).farError (u ∘ dilation k hk) x =
      (Real.sqrt k)⁻¹ • p.farError u (dilation k hk x) := by
  unfold Wave.farError
  rw [scattered_scale,direction_scale,spreading_scale,norm_scale,smul_sub,smul_smul]
  change _ - (Real.sqrt k)⁻¹ • p.F _ = _
  rw [← mul_assoc,inv_mul_cancel₀ (Real.sqrt_pos.mpr hk).ne',one_mul]
  change _ • (Complex.exp (-((k*p.k*‖x‖:ℝ):ℂ)*Complex.I)*_) - _ = _
  rw [show k*p.k*‖x‖ = p.k*(k*‖x‖) by ring]
  rfl

/-- Classical PDE, radiation and full measured pattern are preserved by
this simultaneous change of spatial and wave-number scales. -/
theorem solves_scale {p : Wave ℂ} {D : Set ℂ} {u : ℂ → ℂ} (hd : p.Solves D u)
    {k : ℝ} (hk : 0<k) :
    (wave p k hk).Solves ((dilation k hk) ⁻¹' D) (u ∘ dilation k hk) := by
  let e := dilation k hk
  have hlim := e.toHomeomorph.isClosedEmbedding.tendsto_cocompact
  refine ⟨hd.continuous.comp e.continuous,fun x hx => hd.zero (e x) hx,
    fun x hx => (hd.analytic _ hx).comp (e.toContinuousLinearMap.analyticAt x),?_,?_⟩
  · intro x hx
    rw [laplacian_scale,hd.pde _ hx,smul_smul]
    change (k^2 * -(p.k^2)) • _ = -((k*p.k)^2) • _
    congr 1
    ring
  · constructor
    · rw [scattered_scale]
      exact hd.far.decay.comp hlim
    · change Tendsto (fun x => (wave p k hk).sommerfeld (u ∘ dilation k hk) x) _ _
      simp_rw [sommerfeld_scale]
      simpa only [smul_zero] using (hd.far.outgoing.comp hlim).const_smul (k/Real.sqrt k)
    · change Tendsto (fun x => (wave p k hk).farError (u ∘ dilation k hk) x) _ _
      simp_rw [farError_scale]
      simpa only [smul_zero] using (hd.far.pattern.comp hlim).const_smul (Real.sqrt k)⁻¹

/-- Under dilation the coefficient of the remainder is divided by k^(3/2). -/
theorem expansion_scale {p : Wave ℂ} {u : ℂ → ℂ} (h : p.FarExpansion u)
    {k : ℝ} (hk : 0<k) : (wave p k hk).FarExpansion (u ∘ dilation k hk) := by
  obtain ⟨C,hC⟩ := h
  refine ⟨(Real.sqrt k)⁻¹ * C / k,?_⟩
  have hlim := (dilation k hk).toHomeomorph.isClosedEmbedding.tendsto_cocompact
  filter_upwards [hlim.eventually hC] with x hx
  change ‖p.farError u (dilation k hk x)‖ ≤ C / ‖dilation k hk x‖ at hx
  rw [norm_scale] at hx
  rw [farError_scale,norm_smul,Real.norm_of_nonneg (by positivity : 0 ≤ (Real.sqrt k)⁻¹)]
  exact (mul_le_mul_of_nonneg_left hx (by positivity : 0 ≤ (Real.sqrt k)⁻¹)).trans_eq (by ring)

/-- Material observed after the spatial change x ↦ kx. -/
def pull (k : ℝ) (D : Set ℂ) := (fun x : ℂ => k • x) ⁻¹' D

private theorem wall_scale {D : Set ℂ} {k : ℝ} (hk : 0<k) {x : ℂ}
    (h : AnalyticWall D (dilation k hk x)) : AnalyticWall (pull k D) x := by
  obtain ⟨g,hg,h₀,h₁,hw⟩ := h
  let e := dilation k hk
  refine ⟨g ∘ e,hg.comp (e.toContinuousLinearMap.analyticAt x),h₀,?_,(e.continuousAt.tendsto.eventually hw)⟩
  rw [e.comp_right_fderiv]
  intro h
  apply h₁
  ext v
  have hh := DFunLike.congr_fun h (e.symm v)
  simpa only [ContinuousLinearMap.comp_apply,ContinuousLinearEquiv.coe_coe,
    ContinuousLinearEquiv.apply_symm_apply,ContinuousLinearMap.zero_apply] using hh

private theorem scaled_walls {D : Set ℂ} {k : ℝ} (hk : 0<k)
    (h : ∀ x ∈ frontier D, AnalyticWall D x) : ∀ x ∈ frontier (pull k D), AnalyticWall (pull k D) x := by
  let e := (dilation k hk).toHomeomorph
  intro x hx
  apply wall_scale hk (h _ ?_)
  change x ∈ e ⁻¹' frontier D
  rwa [e.preimage_frontier]

private theorem solid_scale {D : Set ℂ} {k : ℝ} (hk : 0<k) (h : Solid D)
    (hw : ∀ x ∈ frontier D, AnalyticWall D x) : Solid (pull k D) := by
  let e := (dilation k hk).toHomeomorph
  refine ⟨e.isCompact_preimage.mpr h.compact,?_,e.isPreconnected_preimage.mpr h.exterior,
    fun x hx => ((scaled_walls hk hw x hx).c2At).diniAt⟩
  change e ⁻¹' D ⊆ closure (interior (e ⁻¹' D))
  rw [← e.preimage_interior,← e.preimage_closure]
  exact preimage_mono h.regular

private theorem piece_scale {K : Set ℂ} {k : ℝ} (hk : 0<k) (h : Piece K) : Piece (pull k K) := by
  let e := dilation k hk
  refine ⟨e.toHomeomorph.isCompact_preimage.mpr h.compact,
    h.convex.linear_preimage e.toLinearEquiv.toLinearMap e.continuous e.injective,?_,scaled_walls hk h.wall⟩
  change (interior (e.toHomeomorph ⁻¹' K)).Nonempty
  rw [← e.toHomeomorph.preimage_interior]
  exact e.surjective.nonempty_preimage.mpr h.inside

theorem nested_scale {L k : ℝ} (hk : 0<k) {K W : Set ℂ} (h : Nested L K W) :
    Nested (L/k) (pull k K) (pull k W) := by
  let e := (dilation k hk).toHomeomorph
  refine ⟨piece_scale hk h.inner,piece_scale hk h.outer,?_,?_,?_⟩
  · change 0 ∈ interior (e ⁻¹' K)
    rw [← e.preimage_interior]
    change k • (0:ℂ) ∈ interior K
    simpa using h.origin
  · change e ⁻¹' K ⊆ interior (e ⁻¹' W)
    rw [← e.preimage_interior]
    exact preimage_mono h.inside
  · intro x hx
    have hh : ‖dilation k hk x‖ ≤ L := mem_closedBall_zero_iff.mp (h.bound hx)
    rw [norm_scale] at hh
    exact mem_closedBall_zero_iff.mpr ((le_div_iff₀ hk).mpr (by linarith only [hh,mul_comm k ‖x‖]))

theorem pull_disk {k : ℝ} (hk : 0<k) (c : ℂ) (r : ℝ) :
    pull k (closedBall c r) = closedBall (k⁻¹ • c) (r/k) := by
  ext x
  change dist (k • x) c ≤ r ↔ dist x (k⁻¹ • c) ≤ r/k
  have hc : k • (k⁻¹ • c) = c := by rw [smul_smul,mul_inv_cancel₀ hk.ne',one_smul]
  nth_rw 1 [← hc]
  rw [dist_eq_norm,← smul_sub,norm_smul,Real.norm_of_nonneg hk.le,dist_eq_norm,le_div_iff₀ hk,mul_comm]

theorem pull_material {L k : ℝ} (hk : 0<k) (S : Configuration L) (K : Set ℂ) :
    pull k (material S K) = pull k K ∪ ⋃ d ∈ S.val, closedBall (k⁻¹ • d.center) (d.radius/k) := by
  unfold material disksOf
  change (fun x : ℂ => k • x) ⁻¹' (K ∪ _) = _
  rw [preimage_union,preimage_iUnion₂]
  simp only [← pull_disk hk]
  rfl

/-- The two solids share all outer disks and the same full far field.
Their central pieces are strictly nested after spatial scaling. -/
structure PairAt (k : ℝ) (d : ℂ) (L : ℝ) (S : Configuration L) (K W : Set ℂ) (p : Wave ℂ) : Prop where
  reference : Nested L K W
  nested : Nested (L/k) (pull k K) (pull k W)
  frequency : p.k = k
  direction : p.d = d
  strict : pull k (material S K) ⊂ pull k (material S W)
  innerWall : ∀ x ∈ frontier (pull k (material S K)), AnalyticWall (pull k (material S K)) x
  outerWall : ∀ x ∈ frontier (pull k (material S W)), AnalyticWall (pull k (material S W)) x
  innerCandidate : pull k (material S K) ∈ p.candidates
  outerCandidate : pull k (material S W) ∈ p.candidates
  common : ∃ u v : ℂ → ℂ, p.Solves (pull k (material S K)) u ∧ p.Solves (pull k (material S W)) v ∧
    EqOn u v (pull k (material S W))ᶜ ∧ p.FarExpansion u ∧ p.FarExpansion v
  size : 2 ≤ p.candidates.ncard
  finite : p.candidates.Finite

theorem exists_pair_at (base : ∀ θ : ℝ, ∃ L, Pair L θ) (k : ℝ) (hk : 0<k) (d : ℂ) (hd : ‖d‖=1) :
    ∃ (L : ℝ) (S : Configuration L) (K W : Set ℂ) (p : Wave ℂ), PairAt k d L S K W p := by
  classical
  let θ := (-d).arg
  have hn : -d ≠ 0 := norm_ne_zero_iff.mp (by rw [norm_neg,hd]; norm_num)
  have he : -polar 1 θ = d := by
    have h : polar 1 θ = -d := by
      apply Complex.ext <;> simp [polar,θ,Complex.cos_arg hn,Complex.sin_arg (-d),norm_neg,hd]
    rw [h,neg_neg]
  obtain ⟨L,S,K,W,nest,lt,F,u,v,hu,hv,eq,ru,rv⟩ := base θ
  let p := wave (experiment θ F) k hk
  let e := dilation k hk
  let D := material S K
  let J := material S W
  have sd := material_solid S nest.inner (nest.strict.1.trans nest.bound)
  have sj := material_solid S nest.outer nest.bound
  have hs₁ : p.Solves (pull k D) (u ∘ e) := solves_scale hu hk
  have hs₂ : p.Solves (pull k J) (v ∘ e) := solves_scale hv hk
  have hd₁ : pull k D ∈ p.candidates :=
    ⟨⟨0,Or.inl (by change k • (0:ℂ) ∈ K; simpa using interior_subset nest.origin)⟩,
      solid_scale hk sd.1 sd.2,_,hs₁⟩
  have hd₂ : pull k J ∈ p.candidates :=
    ⟨⟨0,Or.inl (by change k • (0:ℂ) ∈ W; simpa using nest.strict.1 (interior_subset nest.origin))⟩,
      solid_scale hk sj.1 sj.2,_,hs₂⟩
  have hlt : pull k D ⊂ pull k J := by
    refine ⟨preimage_mono lt.1,fun h => lt.2 fun x hx => ?_⟩
    obtain ⟨y,rfl⟩ := e.surjective x
    exact h (show y ∈ pull k J from hx)
  have hf := p.candidates_finite (by rw [Complex.finrank_real_complex])
  refine ⟨L,S,K,W,p,nest,nested_scale hk nest,by simp [p,wave,experiment],he,hlt,
    scaled_walls hk sd.2,scaled_walls hk sj.2,hd₁,hd₂,⟨_,_,hs₁,hs₂,(fun x hx => eq hx),
      expansion_scale ru hk,expansion_scale rv hk⟩,?_,hf⟩
  have sub : ({pull k D,pull k J} : Set (Set ℂ)) ⊆ p.candidates :=
    insert_subset hd₁ (singleton_subset_iff.mpr hd₂)
  simpa only [ncard_pair hlt.ne] using ncard_le_ncard sub hf

end OneWave.Scale
