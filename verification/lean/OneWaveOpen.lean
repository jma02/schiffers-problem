import OneWaveCounterexample
import Mathlib.Analysis.Convex.GaugeRescale

/-! # The counterexample as a pair of bounded open sound-soft obstacles

The interiors of the two convex pieces are analytic Jordan domains. The
ambient homeomorphisms identify their interiors, closures and boundaries
with the open unit disk, the closed unit disk and the unit circle. -/

noncomputable section
open Set Metric Topology Filter Schiffer InnerProductSpace
namespace OneWave.Open
open DiskGeometry Scale

/-- A Jordan domain with strictly convex closure and regular real-analytic boundary. -/
structure JordanDomain (U : Set ℂ) : Prop where
  isOpen : IsOpen U
  connected : IsConnected U
  compactClosure : IsCompact (closure U)
  strictConvex : StrictConvex ℝ (closure U)
  analytic : ∀ z ∈ frontier U, AnalyticWall (closure U) z
  disk : ∃ e : ℂ ≃ₜ ℂ, e '' ball 0 1 = U ∧ e '' closedBall 0 1 = closure U ∧
    e '' sphere 0 1 = frontier U

theorem jordan_interior {K : Set ℂ} (h : Piece K) : JordanDomain (interior K) := by
  have hf : frontier (interior K) = frontier K := by
    simp only [frontier,h.regular,interior_interior,h.compact.isClosed.closure_eq]
  obtain ⟨e,hi,hc,hf'⟩ := exists_homeomorph_image_interior_closure_frontier_eq_unitBall
    h.convex.convex h.inside h.compact.isBounded
  refine ⟨isOpen_interior,h.convex.convex.interior.isConnected h.inside,(by simpa only [h.regular] using h.compact),
    (by simpa only [h.regular] using h.convex),?_,⟨e.symm,?_,?_,?_⟩⟩
  · simpa only [hf,h.regular] using h.wall
  · rw [← hi,e.image_symm,e.preimage_image]
  · rw [← hc,e.image_symm,e.preimage_image,h.compact.isClosed.closure_eq,h.regular]
  · rw [← hf',e.image_symm,e.preimage_image,hf]

/-- A finite union of open remote disks, specified by their actual centers and radii. -/
def disks (S : Finset Disk) := ⋃ d ∈ S, ball d.center d.radius

private def closedDisks (S : Finset Disk) := ⋃ d ∈ S, closedBall d.center d.radius

private theorem interior_disjoint_union {D J : Set ℂ} (hd : IsClosed D) (hj : IsClosed J)
    (h : Disjoint D J) : interior (D ∪ J) = interior D ∪ interior J := by
  apply le_antisymm _ subset_interior_union
  intro x hx
  rcases interior_subset hx with hd'|hj'
  · exact Or.inl (interior_union_inter_interior_compl_right_subset
      ⟨hx,hj.isOpen_compl.interior_eq.symm ▸ fun hj' => disjoint_left.mp h hd' hj'⟩)
  · exact Or.inr (interior_union_inter_interior_compl_left_subset
      ⟨hx,hd.isOpen_compl.interior_eq.symm ▸ fun hd' => disjoint_left.mp h hd' hj'⟩)

private theorem disks_interior (S : Finset Disk) (hp : ∀ d ∈ S, 0<d.radius)
    (hd : (S:Set Disk).PairwiseDisjoint fun d => closedBall d.center d.radius) :
    interior (closedDisks S) = disks S := by
  classical
  apply Subset.antisymm
  · intro x hx
    obtain ⟨i,hi,hxi⟩ := mem_iUnion₂.mp (interior_subset hx)
    let T := ⋃ j ∈ S.erase i, closedBall j.center j.radius
    have hc : IsClosed T := isClosed_biUnion_finset fun _ _ => isClosed_closedBall
    have hn : x ∉ T := by
      intro hh
      obtain ⟨j,hj,hxj⟩ := mem_iUnion₂.mp hh
      exact disjoint_left.mp (hd hi (Finset.mem_of_mem_erase hj) (Finset.ne_of_mem_erase hj).symm) hxi hxj
    apply mem_iUnion₂.mpr
    refine ⟨i,hi,?_⟩
    rw [← interior_closedBall _ (hp i hi).ne',mem_interior_iff_mem_nhds]
    filter_upwards [mem_interior_iff_mem_nhds.mp hx,hc.isOpen_compl.mem_nhds hn] with y hy hyt
    obtain ⟨j,hj,hyj⟩ := mem_iUnion₂.mp hy
    by_cases he : j=i
    · simpa [he] using hyj
    · exact (hyt (mem_iUnion₂.mpr ⟨j,Finset.mem_erase.mpr ⟨he,hj⟩,hyj⟩)).elim
  · intro x hx
    obtain ⟨i,hi,hx⟩ := mem_iUnion₂.mp hx
    exact interior_mono (fun _ hz => mem_iUnion₂.mpr ⟨i,hi,hz⟩) (ball_subset_interior_closedBall hx)

/-- The PDE and the homogeneous Dirichlet condition in open-obstacle terminology. -/
structure AcousticField (p : Wave ℂ) (D : Set ℂ) (u : ℂ → ℂ) : Prop where
  continuous : Continuous u
  dirichlet : ∀ z ∈ frontier D, u z = 0
  analytic : AnalyticOnNhd ℝ u (closure D)ᶜ
  helmholtz : ∀ z ∈ (closure D)ᶜ, laplacian u z = -p.k^2 • u z
  radiationAndPattern : p.AtInfinity u
  expansion : p.FarExpansion u

/-- Open material, its boundary and its connected exterior. -/
structure Obstacle (D : Set ℂ) : Prop where
  isOpen : IsOpen D
  nonempty : D.Nonempty
  compactClosure : IsCompact (closure D)
  regular : interior (closure D) = D
  exterior : IsConnected (closure D)ᶜ
  wall : ∀ z ∈ frontier D, AnalyticWall (closure D) z

/-- Two planar obstacles for the same wave number, incidence and full complex pattern. -/
structure OpenPairAt (k : ℝ) (d : ℂ) (S : Finset Disk) (K W : Set ℂ) (p : Wave ℂ) : Prop where
  frequency : p.k = k
  direction : p.d = d
  innerJordan : JordanDomain K
  outerJordan : JordanDomain W
  compactInclusion : closure K ⊆ W
  positiveRadii : ∀ e ∈ S, 0<e.radius
  diskDisjoint : (S:Set Disk).PairwiseDisjoint fun e => closedBall e.center e.radius
  away : ∀ e ∈ S, Disjoint (closure W) (closedBall e.center e.radius)
  smaller : Obstacle (disks S ∪ K)
  larger : Obstacle (disks S ∪ W)
  strict : disks S ∪ K ⊂ disks S ∪ W
  fields : ∃ u v, AcousticField p (disks S ∪ K) u ∧ AcousticField p (disks S ∪ W) v ∧
    EqOn u v (closure (disks S ∪ W))ᶜ

private def resize (k : ℝ) (d : Disk) : Disk := ⟨k⁻¹ • d.center,d.radius/k⟩

private theorem combine {p : Wave ℂ} {Q D : Set ℂ} (hs : D ∈ p.candidates)
    (hw : ∀ z ∈ frontier D, AnalyticWall D z) (hQ : Q=interior D) : Obstacle Q ∧ closure Q = D := by
  obtain ⟨h₀,hD,_⟩ := hs
  have he : closure (interior D) = D := subset_antisymm
    (closure_minimal interior_subset hD.compact.isClosed) hD.regular
  subst Q
  have hf : frontier (interior D) = frontier D := by simp [frontier,he,hD.compact.isClosed.closure_eq]
  have hi : (interior D).Nonempty := by
    by_contra! hi
    simp [hi] at he
    exact h₀.ne_empty he.symm
  refine ⟨⟨isOpen_interior,hi,(by simpa only [he] using hD.compact),by rw [he],?_,?_⟩,he⟩
  · rw [he]
    exact ⟨(nonempty_compl.mpr hD.compact.ne_univ),hD.exterior⟩
  · simpa only [hf,he] using hw

theorem open_pair_of_scaled {k L : ℝ} {d : ℂ} {S : Configuration L} {K W : Set ℂ} {p : Wave ℂ}
    (h : PairAt k d L S K W p) :
    ∃ (T : Finset Disk) (U V : Set ℂ), OpenPairAt k d T U V p := by
  classical
  have hk : 0<k := h.frequency ▸ p.positive
  let T := S.val.image (resize k)
  have hp : ∀ e ∈ T, 0<e.radius := by
    intro e he
    obtain ⟨a,ha,rfl⟩ := Finset.mem_image.mp he
    exact div_pos (S.property.1 a ha).1 hk
  have hd : (T:Set Disk).PairwiseDisjoint fun e => closedBall e.center e.radius := by
    rintro x hx y hy hxy
    obtain ⟨a,ha,rfl⟩ := Finset.mem_image.mp hx
    obtain ⟨b,hb,rfl⟩ := Finset.mem_image.mp hy
    change Disjoint (closedBall (k⁻¹ • a.center) (a.radius/k)) (closedBall (k⁻¹ • b.center) (b.radius/k))
    rw [← pull_disk hk,← pull_disk hk]
    exact (S.property.disjoint ha hb (fun he => hxy (congrArg (resize k) he))).preimage _
  have he (J : Set ℂ) : pull k (material S J) = pull k J ∪ closedDisks T := by
    rw [pull_material hk]
    simp [closedDisks,T,resize]
  have hsep (e : Disk) (he : e ∈ T) : Disjoint (pull k W) (closedBall e.center e.radius) := by
    obtain ⟨a,ha,rfl⟩ := Finset.mem_image.mp he
    change Disjoint (pull k W) (closedBall (k⁻¹ • a.center) (a.radius/k))
    rw [← pull_disk hk]
    exact ((disjoint_center S).mono h.reference.bound (fun _ hx => mem_iUnion₂.mpr ⟨a,ha,hx⟩)).preimage _
  have sep : Disjoint (pull k W) (closedDisks T) :=
    disjoint_iUnion₂_right.mpr fun e he => hsep e he
  have htotal {J : Set ℂ} (hJ : Piece (pull k J)) (sub : pull k J ⊆ pull k W) :
      disks T ∪ interior (pull k J) = interior (pull k (material S J)) := by
    have hcl : IsClosed (closedDisks T) := isClosed_biUnion_finset fun _ _ => isClosed_closedBall
    rw [he,interior_disjoint_union hJ.compact.isClosed hcl (sep.mono_left sub),disks_interior T hp hd,union_comm]
  have h₁ := htotal h.nested.inner h.nested.strict.1
  have h₂ := htotal h.nested.outer (subset_refl _)
  obtain ⟨sm,sm'⟩ := combine h.innerCandidate h.innerWall h₁
  obtain ⟨lg,lg'⟩ := combine h.outerCandidate h.outerWall h₂
  obtain ⟨u,v,hu,hv,eq,eu,ev⟩ := h.common
  have conv {Q D : Set ℂ} {f : ℂ → ℂ} (he : closure Q=D) (hs : p.Solves D f)
      (hr : p.FarExpansion f) : AcousticField p Q f := by
    refine ⟨hs.continuous,fun z hz => hs.zero z (he ▸ frontier_subset_closure hz),he ▸ hs.analytic,
      he ▸ hs.pde,hs.far,hr⟩
  refine ⟨T,interior (pull k K),interior (pull k W),h.frequency,h.direction,jordan_interior h.nested.inner,
    jordan_interior h.nested.outer,(by rw [h.nested.inner.regular]; exact h.nested.inside),hp,hd,?_,sm,lg,?_,
    ⟨u,v,conv sm' hu eu,conv lg' hv ev,lg' ▸ eq⟩⟩
  · simpa only [h.nested.outer.regular] using hsep
  · refine ⟨?_,fun rev => h.strict.2 (lg' ▸ sm' ▸ closure_mono rev)⟩
    exact union_subset_union_right _ (interior_mono h.nested.strict.1)

theorem exists_open_pair (base : ∀ θ : ℝ, ∃ L, Pair L θ) (k : ℝ) (hk : 0<k) (d : ℂ) (hd : ‖d‖=1) :
    ∃ (S : Finset Disk) (K W : Set ℂ) (p : Wave ℂ), OpenPairAt k d S K W p := by
  obtain ⟨_,_,_,_,p,h⟩ := exists_pair_at base k hk d hd
  obtain ⟨S,K,W,hs⟩ := open_pair_of_scaled h
  exact ⟨S,K,W,p,hs⟩

/-- For every prescribed incident plane wave, distinct bounded open obstacles
with analytic boundary have the same full complex far field. -/
theorem counterexample (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1) :
    ∃ (S : Finset Disk) (K W : Set ℂ) (p : Wave ℂ), OpenPairAt k d S K W p :=
  exists_open_pair unit_pair k hk d hd

end OneWave.Open
