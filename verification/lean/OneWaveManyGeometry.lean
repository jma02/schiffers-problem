import OneWavePieces

/-! # Closed materials at finitely many separated sites -/

open Set Metric Topology Schiffer
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry

/-- A closed body specified by finitely many disjoint convex analytic pieces. -/
def Body (D : Set ℂ) : Prop :=
  ∃ (ι : Type) (_ : Fintype ι) (C : ι → Set ℂ),
    D = ⋃ i, C i ∧ (∀ i, Piece (C i)) ∧ Pairwise (fun i j => Disjoint (C i) (C j))

theorem Body.solid_walls {D : Set ℂ} (h : Body D) :
    Solid D ∧ ∀ x ∈ frontier D, AnalyticWall D x := by
  obtain ⟨ι,inst,C,rfl,hC,dis⟩ := h
  letI := inst
  simpa using pieces_solid (Finset.univ : Finset ι) C (fun i _ => hC i)
    (fun i _ j _ hij => dis hij)

theorem Body.iUnion {ι : Type} [Fintype ι] {D : ι → Set ℂ}
    (h : ∀ i, Body (D i)) (dis : Pairwise fun i j => Disjoint (D i) (D j)) :
    Body (⋃ i, D i) := by
  classical
  choose J inst C eq pieces apart using h
  letI (i : ι) : Fintype (J i) := inst i
  let f (s : Σ i, J i) := C s.1 s.2
  refine ⟨Σ i, J i, inferInstance, f, ?_, fun s => pieces s.1 s.2, ?_⟩
  · rw [Set.iUnion_sigma]
    exact iUnion_congr eq
  · rintro ⟨i,x⟩ ⟨j,y⟩ hne
    by_cases hij : i = j
    · subst j
      exact apart i (fun hxy => hne (congrArg (Sigma.mk i) hxy))
    · have sub (i : ι) (x : J i) : C i x ⊆ D i := eq i ▸ subset_iUnion (C i) x
      exact (dis hij).mono (sub i x) (sub j y)

theorem ofPiece {D : Set ℂ} (h : Piece D) : Body D := by
  refine ⟨Unit,inferInstance,fun _ => D,?_,fun _ => h,?_⟩
  · exact subset_antisymm (subset_iUnion (fun _ : Unit => D) ()) (iUnion_subset fun _ => Subset.rfl)
  exact fun i j hij => (hij (Subsingleton.elim i j)).elim

/-- Attach one fixed array of remote disks to a union of central pieces. -/
theorem Body.material {L : ℝ} (S : Configuration L) {K : Set ℂ}
    (body : Body K) (hs : K ⊆ closedBall 0 L) : Body (material S K) := by
  classical
  obtain ⟨ι,inst,P,eq,pieces,apart⟩ := body
  letI := inst
  let C : ι ⊕ ↥S.val → Set ℂ
    | .inl i => P i
    | .inr d => closedBall d.val.center d.val.radius
  have hd (i : ι) (d : ↥S.val) : Disjoint (P i) (C (.inr d)) :=
    (disjoint_center S).mono (((eq ▸ subset_iUnion P i) : P i ⊆ K).trans hs)
      (fun _ hx => mem_iUnion₂.mpr ⟨d.val,d.property,hx⟩)
  refine ⟨ι ⊕ ↥S.val, inferInstance, C, ?_, ?_, ?_⟩
  · ext z
    constructor
    · rintro (hz|hz)
      · obtain ⟨i,hi⟩ := mem_iUnion.mp (eq ▸ hz)
        exact mem_iUnion.mpr ⟨.inl i,hi⟩
      obtain ⟨d,h,hz⟩ := mem_iUnion₂.mp hz
      exact mem_iUnion.mpr ⟨.inr ⟨d,h⟩,hz⟩
    · intro hz
      obtain ⟨i|d,h⟩ := mem_iUnion.mp hz
      · exact Or.inl (eq ▸ mem_iUnion.mpr ⟨i,h⟩)
      exact Or.inr (mem_iUnion₂.mpr ⟨d.val,d.property,h⟩)
  · rintro (i|d)
    · exact pieces i
    exact Piece.closedDisk _ (S.property.1 _ d.property).1
  · rintro (i|d) (j|e) hne
    · exact apart (fun he => hne (congrArg Sum.inl he))
    · exact hd i e
    · exact (hd j d).symm
    · exact S.property.disjoint d.property e.property (fun he => hne (congrArg Sum.inr (Subtype.ext he)))

theorem material_body {L : ℝ} (S : Configuration L) {K : Set ℂ}
    (hK : Piece K) (hs : K ⊆ closedBall 0 L) : Body (material S K) :=
  (ofPiece hK).material S hs

/-- The physical material whose centered coordinates are measured from z. -/
def shift (z : ℂ) (D : Set ℂ) : Set ℂ := (fun x => x-z) ⁻¹' D

private def offset (z : ℂ) : ℂ ≃ₜ ℂ := (IsometryEquiv.subRight z).toHomeomorph

theorem mem_frontier_shift {z x : ℂ} {D : Set ℂ} :
    x ∈ frontier (shift z D) ↔ x-z ∈ frontier D := by
  change x ∈ frontier (offset z ⁻¹' D) ↔ x ∈ offset z ⁻¹' frontier D
  rw [(offset z).preimage_frontier]

theorem shift_piece {D : Set ℂ} (h : Piece D) (z : ℂ) : Piece (shift z D) := by
  let e := offset z
  refine ⟨e.isCompact_preimage.mpr h.compact, ?_, ?_, ?_⟩
  · simpa only [shift, sub_eq_add_neg] using h.convex.preimage_add_left (-z)
  · change (interior (e ⁻¹' D)).Nonempty
    rw [← e.preimage_interior]
    exact e.surjective.nonempty_preimage.mpr h.inside
  · intro x hx
    obtain ⟨g,ha,hzero,hd,hw⟩ := h.wall _ (mem_frontier_shift.mp hx)
    let t := fun y : ℂ => y-z
    have hdiff : HasFDerivAt t (ContinuousLinearMap.id ℝ ℂ) x := (hasFDerivAt_id x).sub_const z
    have ht : AnalyticAt ℝ t x := analyticAt_id.sub analyticAt_const
    change AnalyticAt ℝ g (t x) at ha
    refine ⟨g ∘ t,ha.comp ht,hzero,?_,hdiff.continuousAt.tendsto.eventually hw⟩
    simpa only [(ha.differentiableAt.hasFDerivAt.comp x hdiff).fderiv,
      ContinuousLinearMap.comp_id] using hd

theorem Body.shift {D : Set ℂ} (h : Body D) (z : ℂ) : Body (shift z D) := by
  obtain ⟨ι,inst,C,rfl,hC,dis⟩ := h
  refine ⟨ι,inst,fun i => Many.shift z (C i),preimage_iUnion,fun i => shift_piece (hC i) z,?_⟩
  exact fun i j hij => (dis hij).preimage _

/-- A positive dilation acts on the entire material through a linear change of coordinates. -/
theorem Body.linear_preimage {D : Set ℂ} (h : Body D) (e : ℂ ≃L[ℝ] ℂ) :
    Body (e ⁻¹' D) := by
  obtain ⟨ι,inst,C,rfl,hC,dis⟩ := h
  refine ⟨ι,inst,fun i => e ⁻¹' C i,preimage_iUnion,?_,fun _ _ hij => (dis hij).preimage e⟩
  intro i
  have p := hC i
  refine ⟨e.toHomeomorph.isCompact_preimage.mpr p.compact,
    p.convex.linear_preimage e.toLinearEquiv.toLinearMap e.continuous e.injective,?_,?_⟩
  · change (interior (e.toHomeomorph ⁻¹' C i)).Nonempty
    rw [← e.toHomeomorph.preimage_interior]
    exact e.surjective.nonempty_preimage.mpr p.inside
  · intro x hx
    change x ∈ frontier (e.toHomeomorph ⁻¹' C i) at hx
    rw [← e.toHomeomorph.preimage_frontier] at hx
    obtain ⟨g,hg,hzero,hd,wall⟩ := p.wall (e x) hx
    refine ⟨g ∘ e,hg.comp (e.toContinuousLinearMap.analyticAt x),hzero,?_,
      e.continuousAt.tendsto.eventually wall⟩
    rw [e.comp_right_fderiv]
    intro hzero'
    apply hd
    ext v
    have hv := DFunLike.congr_fun hzero' (e.symm v)
    simpa using hv

end OneWave.Many
