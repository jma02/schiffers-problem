import OneWaveFluidDomain

/-! # Far-field access for a refitted disk array -/

open Set Metric Filter Topology Schiffer InnerProductSpace
open scoped Classical RealInnerProductSpace
noncomputable section
namespace OneWave.Many
open DiskGeometry

namespace ArraySetup
variable {q : ℕ} {h L a : ℝ} (D : ArraySetup q h L a)

/-- Along the incident direction the only term surviving subtraction of the unit
plane is the outgoing scattered field, which decays. -/
theorem field_ray (v : D.State) :
    Tendsto (fun t : ℝ => D.field v (t • (experiment a 0).d) - Complex.exp (t * Complex.I))
      atTop (𝓝 0) := by
  let p := experiment a 0
  have escape : Tendsto (fun t : ℝ => t • p.d) atTop (cocompact ℂ) := by
    rw [← Metric.cobounded_eq_cocompact, ← tendsto_norm_atTop_iff_cobounded]
    apply tendsto_id.congr'
    filter_upwards [eventually_gt_atTop (0:ℝ)] with t ht
    simp [p.unit, Real.norm_of_nonneg ht.le]
  have inc (t : ℝ) : incidentPhase a (t • p.d) = Complex.exp (t * Complex.I) := by
    rw [← experiment_plane a 0]
    change p.plane (t • p.d) = _
    simp only [Wave.plane,real_inner_smul_left,real_inner_self_eq_norm_sq,p.unit,one_pow,mul_one,
      show p.k = 1 from rfl,one_mul]
  apply ((D.emitted v).far.1.comp escape).congr'
  exact Eventually.of_forall fun t => by simp only [field, Pi.add_apply, inc, add_sub_cancel_left,
    Function.comp_apply,p]

/-- One radius encloses all old solids and the central sites. Outside it both the
old modulus and access to the exterior of all reporting windows are controlled. -/
structure FarRadius (v : D.State) (R : ℝ) : Prop where
  positive : 0 < R
  central : D.B ≤ R
  solids : D.solids ⊆ closedBall 0 R
  windows : ∀ x, R < ‖x‖ → x ∈ windowDomain L D.s D.A.centers
  lower : ∀ x, R < ‖x‖ → 1/2 < ‖D.field v x‖

theorem farRadius_exists (v : D.State) : ∃ R, D.FarRadius v R := by
  have small : ∀ᶠ x in cocompact ℂ, D.scatter v x ∈ ball 0 (1/2) :=
    (D.emitted v).far.1 (ball_mem_nhds 0 (by norm_num))
  obtain ⟨K,hK,off⟩ := mem_cocompact.mp small
  obtain ⟨C,hC,bound⟩ := (hK.union D.compact_solids).isBounded.exists_pos_norm_le
  obtain ⟨W,_,windows⟩ := D.windowDomain_exterior.far
  let R := max D.B (max C W)
  have hc : C ≤ R := (le_max_left _ _).trans (le_max_right _ _)
  have hw : W ≤ R := (le_max_right _ _).trans (le_max_right _ _)
  refine ⟨R,hC.trans_le hc,le_max_left ..,fun x hx => mem_closedBall_zero_iff.mpr
    ((bound x (Or.inr hx)).trans hc), fun x hx => windows x (hw.trans_lt hx), ?_⟩
  intro x hx
  have hs : ‖D.scatter v x‖ < 1/2 :=
    mem_ball_zero_iff.mp (off (fun hk => hx.not_ge ((bound x (Or.inl hk)).trans hc)))
  have inc : ‖incidentPhase a x‖ = 1 := by
    rw [← experiment_plane a 0]
    exact Wave.norm_plane _ _
  have lower := norm_sub_norm_le (incidentPhase a x) (-(D.scatter v x))
  rw [inc, norm_neg,sub_neg_eq_add] at lower
  change 1/2 < ‖incidentPhase a x + D.scatter v x‖
  linarith

variable {D} {v : D.State} {R : ℝ}

/-- Fix the anchor before choosing the disk. Every center farther than R+2
leaves it in the exterior of both closed reporting disks. -/
theorem FarRadius.anchor (far : D.FarRadius v R) :
    ∃ x ∈ windowDomain L D.s D.A.centers, R < ‖x‖ ∧ D.field v x ≠ 0 ∧
      ∀ y : ℂ, R+2 < ‖y‖ → x ∈ (closedBall (0:ℂ) R ∪ closedBall y 1)ᶜ := by
  let x : ℂ := R+1
  have nx : ‖x‖ = R+1 := by
    change ‖(R:ℂ)+1‖ = R+1
    rw [← Complex.ofReal_one, ← Complex.ofReal_add,Complex.norm_real,Real.norm_of_nonneg]
    linarith [far.positive]
  have hx : R < ‖x‖ := by linarith
  refine ⟨x,far.windows _ hx,hx, norm_pos_iff.mp (lt_trans (by norm_num) (far.lower _ hx)),?_⟩
  intro y hy h
  rcases h with h | h
  · exact hx.not_ge (mem_closedBall_zero_iff.mp h)
  · have hxy := mem_closedBall.mp h
    rw [dist_comm,dist_eq_norm] at hxy
    linarith only [norm_sub_norm_le y x,nx,hxy,hy]

/-- The incident-plane lower bound and unbounded-region uniform convergence imply
the eventual exterior inclusion needed for a disk stage. -/
theorem FarRadius.exterior_of_uniform {I : Type*} {l : Filter I} {y : ℂ}
    {T : I → Set ℂ} {f : I → ℂ → ℂ} (far : D.FarRadius v R)
    (fit : ∀ᶠ t in l, closure (T t) ⊆ (D.solids ∪ ⋃ i, closedBall (D.s i) L) ∪ closedBall y 1)
    (conv : TendstoUniformlyOn f (D.field v) l (D.solidsᶜ ∩ {x | 1 ≤ dist x y})) :
    ∀ᶠ t in l, (closedBall (0:ℂ) R ∪ closedBall y 1)ᶜ ⊆ Wave.exteriorNonzero (T t) (f t) := by
  filter_upwards [fit,Metric.tendstoUniformlyOn_iff.mp conv (1/2) (by norm_num)] with t ht hclose
  intro x hx
  have outside : R < ‖x‖ := lt_of_not_ge (fun h => hx (Or.inl (mem_closedBall_zero_iff.mpr h)))
  have away : 1 < dist x y := lt_of_not_ge (fun h => hx (Or.inr (mem_closedBall.mpr h)))
  have fluid : x ∉ D.solids := fun h => hx (Or.inl (far.solids h))
  constructor
  · intro h
    rcases ht h with (solid|site)|fresh
    · exact fluid solid
    · obtain ⟨i,hi⟩ := mem_iUnion.mp site
      apply hx (Or.inl ?_)
      apply closedBall_subset_closedBall' _ hi
      rw [dist_zero_right,add_comm L]
      exact (D.inside i).le.trans far.central
    · exact hx (Or.inr fresh)
  · intro zero
    have e := hclose x ⟨fluid,away.le⟩
    rw [zero,dist_zero_right] at e
    exact e.not_ge (far.lower x outside).le

end ArraySetup

/-- A whole open unit ball of possible centers can be chosen after the compact
access set. Each new closed unit window clears the prescribed disk and compact
set. Any additional condition holding near infinity can be imposed simultaneously. -/
theorem remote_source_ball (R : ℝ) {K : Set ℂ} (compact : IsCompact K) {P : ℂ → Prop}
    (eventual : ∀ᶠ y in cocompact ℂ, P y) :
    ∃ c : ℂ, IsOpen (ball c 1) ∧ IsConnected (ball c 1) ∧ Disjoint (ball c 1) K ∧
      ∀ y ∈ ball c 1, P y ∧ closedBall y 1 ⊆ (closedBall (0:ℂ) R ∪ K)ᶜ := by
  obtain ⟨C,hC,good⟩ := mem_cocompact.mp eventual
  obtain ⟨b,hb,bound⟩ := (((isCompact_closedBall (0:ℂ) R).union compact).union hC).isBounded.exists_pos_norm_le
  let c : ℂ := b+3
  have normc : ‖c‖ = b+3 := by
    change ‖(b:ℂ)+3‖ = b+3
    norm_cast
    rw [Real.norm_of_nonneg (by linarith)]
  have gap (y : ℂ) (hy : y ∈ ball c 1) : b+2 < ‖y‖ := by
    have near := mem_ball.mp hy
    rw [dist_comm,dist_eq_norm] at near
    linarith only [norm_sub_norm_le c y,near,normc]
  refine ⟨c,isOpen_ball,(convex_ball c 1).isConnected ⟨c,mem_ball_self zero_lt_one⟩,
    disjoint_left.mpr (fun y hy hk => ?_),?_⟩
  · linarith only [gap y hy,bound y (Or.inl (Or.inr hk))]
  · intro y hy
    refine ⟨good (fun hc => ?_),?_⟩
    · linarith only [gap y hy,bound y (Or.inr hc)]
    · intro x hx hbad
      have near := mem_closedBall.mp hx
      rw [dist_comm,dist_eq_norm] at near
      linarith only [gap y hy,bound x (Or.inl hbad),near,norm_sub_norm_le y x]

namespace ArraySetup
variable {q : ℕ} {h L a : ℝ} {D : ArraySetup q h L a} {v : D.State} {R : ℝ}

/-- The open source ball may satisfy every receiving-window clearance condition
and the anchor's distance threshold at once. -/
theorem FarRadius.source_ball (far : D.FarRadius v R) {K : Set ℂ} (compact : IsCompact K)
    (threshold : ℝ) :
    ∃ c : ℂ, IsOpen (ball c 1) ∧ IsConnected (ball c 1) ∧ Disjoint (ball c 1) K ∧
      ∀ y ∈ ball c 1, threshold < ‖y‖ ∧ R+2 < ‖y‖ ∧ 2*D.B+3 ≤ ‖y‖ ∧
        (∀ i, L+2 < ‖y-D.s i‖) ∧ (∀ w : ↥D.A.centers, 3 < ‖y-w.val‖) ∧
        closedBall y 1 ⊆ windowDomain L D.s D.A.centers ∩ Kᶜ := by
  have remote (x : ℂ) (r : ℝ) : ∀ᶠ y in cocompact ℂ, r < ‖y-x‖ :=
    ((tendsto_norm_cocompact_atTop (E := ℂ)).comp
      (IsometryEquiv.subRight x).toHomeomorph.isClosedEmbedding.tendsto_cocompact).eventually_gt_atTop r
  have radii := tendsto_norm_cocompact_atTop (E := ℂ)
  have sites : ∀ᶠ y in cocompact ℂ, ∀ i, L+2 < ‖y-D.s i‖ :=
    eventually_all.mpr fun i => remote (D.s i) (L+2)
  have disks : ∀ᶠ y in cocompact ℂ, ∀ w : ↥D.A.centers, 3 < ‖y-w.val‖ :=
    eventually_all.mpr fun w => remote w.val 3
  obtain ⟨c,op,conn,dis,ok⟩ := remote_source_ball R compact
    ((radii.eventually_gt_atTop threshold).and ((radii.eventually_gt_atTop (R+2)).and
      ((radii.eventually_ge_atTop (2*D.B+3)).and (sites.and disks))))
  refine ⟨c,op,conn,dis,?_⟩
  intro y hy
  obtain ⟨⟨target,distR,loc,central,report⟩,away⟩ := ok y hy
  refine ⟨target,distR,loc,central,report,fun x hx => ?_⟩
  exact ⟨far.windows x (lt_of_not_ge fun h => away hx (Or.inl (mem_closedBall_zero_iff.mpr h))),
    fun hk => away hx (Or.inr hk)⟩

end ArraySetup
end OneWave.Many
