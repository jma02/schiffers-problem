import OneWaveOneDisk
import Mathlib.Analysis.Real.Pi.Bounds

/-! # Four translated segments guard a unit reporting disk -/

open Set Metric Topology Schiffer
open scoped Classical
noncomputable section
namespace OneWave.Many.SquareGuard

/-- Leave room on each side for a small translation of the square. -/
def halfSide : ℝ := 51 / 50
theorem halfSide_bounds : 1 < halfSide ∧ halfSide < 1.05 := by norm_num [halfSide]

private def signCoord (b : Bool) : ℝ := if b then halfSide else -halfSide
def corner (i j : Bool) : ℂ := ⟨signCoord i, signCoord j⟩

private def base : Set ℂ := Complex.reProdIm (Ioo (-halfSide) halfSide) (Ioo (-halfSide) halfSide)
def square (c : ℂ) : Set ℂ := (fun x => x - c) ⁻¹' base
def edge (c : ℂ) : Bool × Bool → ℂ × ℂ
  | (false,j) => (c + corner false j, c + corner true j)
  | (true,i) => (c + corner i false, c + corner i true)
def edges (c : ℂ) : Finset (ℂ × ℂ) := Finset.univ.image (edge c)

def annulus (w : ℂ) : Set ℂ := ball w (149 / 100) \ closedBall w 1

private theorem span_horizontal (y : ℝ) (z : ℂ) :
    z ∈ segment ℝ (Complex.mk (-halfSide) y) ⟨halfSide,y⟩ ↔
      z.re ∈ Icc (-halfSide) halfSide ∧ z.im = y := by
  rw [← segment_eq_Icc (show -halfSide ≤ halfSide by norm_num [halfSide])]
  constructor
  · rintro ⟨a,b,ha,hb,hab,rfl⟩
    refine ⟨⟨a,b,ha,hb,hab,?_⟩,?_⟩
    · simp
    · simp only [Complex.add_im, Complex.smul_im, smul_eq_mul, ← add_mul, hab, one_mul]
  · rintro ⟨⟨a,b,ha,hb,hab,hr⟩,hi⟩
    refine ⟨a,b,ha,hb,hab,Complex.ext ?_ ?_⟩
    · simpa [Complex.smul_re] using hr
    · simp only [Complex.add_im, Complex.smul_im, smul_eq_mul, ← add_mul, hab, one_mul, hi]

private theorem span_vertical (x : ℝ) (z : ℂ) :
    z ∈ segment ℝ (Complex.mk x (-halfSide)) ⟨x,halfSide⟩ ↔
      z.re = x ∧ z.im ∈ Icc (-halfSide) halfSide := by
  rw [← segment_eq_Icc (show -halfSide ≤ halfSide by norm_num [halfSide])]
  constructor
  · rintro ⟨a,b,ha,hb,hab,rfl⟩
    refine ⟨?_,⟨a,b,ha,hb,hab,?_⟩⟩
    · simp only [Complex.add_re, Complex.smul_re, smul_eq_mul, ← add_mul, hab, one_mul]
    · simp
  · rintro ⟨hr,⟨a,b,ha,hb,hab,hi⟩⟩
    refine ⟨a,b,ha,hb,hab,Complex.ext ?_ ?_⟩
    · simp only [Complex.add_re, Complex.smul_re, smul_eq_mul, ← add_mul, hab, one_mul, hr]
    · simpa [Complex.smul_im] using hi

private theorem base_front (z : ℂ) : z ∈ frontier base ↔
    (z.re ∈ Icc (-halfSide) halfSide ∧ (z.im = -halfSide ∨ z.im = halfSide)) ∨
    ((z.re = -halfSide ∨ z.re = halfSide) ∧ z.im ∈ Icc (-halfSide) halfSide) := by
  have lt : -halfSide < halfSide := by norm_num [halfSide]
  simp only [base, Complex.frontier_reProdIm, closure_Ioo lt.ne, frontier_Ioo lt,
    mem_union, Complex.mem_reProdIm, mem_insert_iff, mem_singleton_iff]

private theorem shift_front (c z : ℂ) : z ∈ frontier (square c) ↔ z-c ∈ frontier base := by
  let e := (IsometryEquiv.subRight c).toHomeomorph
  change z ∈ frontier (e ⁻¹' base) ↔ z ∈ e ⁻¹' frontier base
  rw [e.preimage_frontier]

private theorem translated_segment (c b d x : ℂ) :
    x ∈ segment ℝ (c+b) (c+d) ↔ x-c ∈ segment ℝ b d := by
  simpa only [add_sub_cancel] using (mem_segment_translate ℝ c (x := x-c) (b := b) (c := d))

/-- The four closed segments are exactly the frontier of the open square. -/
theorem frontier_eq (c : ℂ) : frontier (square c) = ⋃ e ∈ edges c, segment ℝ e.1 e.2 := by
  ext x
  rw [shift_front,base_front]
  simp only [edges, Finset.mem_image, Finset.mem_univ, true_and, mem_iUnion, exists_prop]
  constructor
  · rintro (⟨h,hm|hp⟩ | ⟨hm|hp,h⟩)
    · exact ⟨_, ⟨(false,false),rfl⟩, (translated_segment ..).mpr ((span_horizontal ..).mpr ⟨h,hm⟩)⟩
    · exact ⟨_, ⟨(false,true),rfl⟩, (translated_segment ..).mpr ((span_horizontal ..).mpr ⟨h,hp⟩)⟩
    · exact ⟨_, ⟨(true,false),rfl⟩, (translated_segment ..).mpr ((span_vertical ..).mpr ⟨hm,h⟩)⟩
    · exact ⟨_, ⟨(true,true),rfl⟩, (translated_segment ..).mpr ((span_vertical ..).mpr ⟨hp,h⟩)⟩
  · rintro ⟨_,⟨⟨i,j⟩,rfl⟩,hx⟩
    cases i
    · obtain ⟨hr,hi⟩ := (span_horizontal ..).mp ((translated_segment ..).mp hx)
      exact Or.inl ⟨hr,by cases j <;> simp_all [signCoord]⟩
    · obtain ⟨hr,hi⟩ := (span_vertical ..).mp ((translated_segment ..).mp hx)
      exact Or.inr ⟨by cases j <;> simp_all [signCoord],hi⟩

theorem isOpen_square (c : ℂ) : IsOpen (square c) :=
  (isOpen_Ioo.reProdIm isOpen_Ioo).preimage (continuous_id.sub continuous_const)

private theorem corner_front (c : ℂ) (i j : Bool) : c + corner i j ∈ frontier (square c) := by
  rw [shift_front,add_sub_cancel_left,base_front]
  left
  cases i <;> cases j <;> norm_num [corner,signCoord,halfSide]

private theorem norm_bound {z : ℂ} (hr : z.re ∈ Icc (-halfSide) halfSide)
    (hi : z.im ∈ Icc (-halfSide) halfSide) : ‖z‖ ≤ 1.46 := by
  have hx := mul_nonneg (sub_nonneg.mpr hr.2) (show 0 ≤ halfSide + z.re by linarith [hr.1])
  have hy := mul_nonneg (sub_nonneg.mpr hi.2) (show 0 ≤ halfSide + z.im by linarith [hi.1])
  have h := Complex.sq_norm z
  rw [Complex.normSq_apply] at h
  unfold halfSide at hx hy
  nlinarith

private theorem both (x : ℝ) (h : x = -halfSide ∨ x = halfSide) :
    x ∈ Icc (-halfSide) halfSide ∧ |x| = halfSide := by
  rcases h with rfl | rfl <;> norm_num [halfSide]

/-- The displacement bound gives strict clearance at both radial ends. -/
theorem frontier_annulus {w c : ℂ} (close : dist c w < 1/100) :
    frontier (square c) ⊆ annulus w := by
  intro x hx
  have h := (base_front _).mp ((shift_front ..).mp hx)
  have bound : ‖x-c‖ ≤ 1.46 ∧ halfSide ≤ ‖x-c‖ := by
    rcases h with ⟨hr,hi⟩ | ⟨hr,hi⟩
    · exact ⟨norm_bound hr (both _ hi).1, (both _ hi).2 ▸ Complex.abs_im_le_norm (x-c)⟩
    · exact ⟨norm_bound (both _ hr).1 hi, (both _ hr).2 ▸ Complex.abs_re_le_norm (x-c)⟩
  rw [← dist_eq_norm] at bound
  change dist x w < 149/100 ∧ ¬dist x w ≤ 1
  refine ⟨by linarith [dist_triangle x c w,bound.1],?_⟩
  rw [dist_comm c w] at close
  unfold halfSide at bound
  linarith [dist_triangle x w c,bound.2]

theorem contains_disk {c w : ℂ} (close : dist c w < 1/100) : closedBall w 1 ⊆ square c := by
  intro x hx
  have near : ‖x-c‖ < halfSide := by
    rw [← dist_eq_norm,halfSide]
    rw [dist_comm c w] at close
    linarith [dist_triangle x w c,mem_closedBall.mp hx]
  exact ⟨abs_lt.mp ((Complex.abs_re_le_norm _).trans_lt near),
    abs_lt.mp ((Complex.abs_im_le_norm _).trans_lt near)⟩

theorem square_bound {c w : ℂ} (close : dist c w < 1/100) : square c ⊆ closedBall w (3/2) := by
  intro x hx
  change (x-c).re ∈ Ioo (-halfSide) halfSide ∧ (x-c).im ∈ Ioo (-halfSide) halfSide at hx
  have bound := norm_bound ⟨hx.1.1.le,hx.1.2.le⟩ ⟨hx.2.1.le,hx.2.2.le⟩
  rw [← dist_eq_norm] at bound
  exact mem_closedBall.mpr (by linarith [dist_triangle x c w])

/-- Translating the same square makes all four vertices land in the specified
open set, as long as that set is dense throughout the annulus. -/
theorem choose_center (w : ℂ) {N : Set ℂ} (op : IsOpen N) (dense : annulus w ⊆ closure N) :
    ∃ c, dist c w < 1/100 ∧ ∀ i j, c + corner i j ∈ N := by
  have select (F : Finset (Bool × Bool)) :
      ∃ U : Set ℂ, IsOpen U ∧ U.Nonempty ∧ U ⊆ ball w (1/100) ∧
        ∀ c ∈ U, ∀ t ∈ F, c + corner t.1 t.2 ∈ N := by
    induction F using Finset.induction_on with
    | empty =>
      exact ⟨_, isOpen_ball, ⟨w, mem_ball_self (by norm_num)⟩, Subset.rfl, by simp⟩
    | insert t _ _ ih =>
      obtain ⟨U, hU, ⟨x,hx⟩, inside, good⟩ := ih
      let e := Homeomorph.addRight (corner t.1 t.2)
      have contact : x ∈ closure (e ⁻¹' N) := by
        rw [← e.preimage_closure]
        exact dense (frontier_annulus (inside hx) (corner_front x t.1 t.2))
      obtain ⟨y,hy,hn⟩ := mem_closure_iff.mp contact U hU hx
      refine ⟨U ∩ e ⁻¹' N, hU.inter (op.preimage e.continuous), ⟨y,hy,hn⟩,
        inter_subset_left.trans inside, ?_⟩
      intro c hc i hi
      rcases Finset.mem_insert.mp hi with rfl | hi
      · exact hc.2
      · exact good c hc.1 i hi
  obtain ⟨_,_,⟨c,hc⟩,small,good⟩ := select Finset.univ
  exact ⟨c, small hc, fun i j => good c hc (i,j) (Finset.mem_univ _)⟩

theorem edge_ends {N : Set ℂ} {c : ℂ} (vertices : ∀ i j, c + corner i j ∈ N)
    {e : ℂ × ℂ} (he : e ∈ edges c) : e.1 ∈ N ∧ e.2 ∈ N := by
  obtain ⟨⟨i,j⟩,_,rfl⟩ := Finset.mem_image.mp he
  cases i <;> exact ⟨vertices ..,vertices ..⟩

theorem edge_annulus {w c : ℂ} (close : dist c w < 1/100) {e : ℂ × ℂ}
    (he : e ∈ edges c) : segment ℝ e.1 e.2 ⊆ annulus w := by
  apply Subset.trans _ (frontier_annulus close)
  rw [frontier_eq]
  exact subset_iUnion₂_of_subset e he Subset.rfl

private theorem joined_mem_component {G : Set ℂ} {a x : ℂ} (joined : JoinedIn G a x) :
    x ∈ connectedComponentIn G a := by
  obtain ⟨γ,inside⟩ := joined
  exact (isPreconnected_range γ.continuous).subset_connectedComponentIn γ.source_mem_range
    (range_subset_iff.mpr inside) γ.target_mem_range

/-- Once one endpoint of each of the four segments is joined to the anchor,
the guard covers the closed unit disk for every admissible wave number. -/
theorem guarded_disk {w c a : ℂ} {P : Finset (ℂ × ℂ)} {k : ℝ}
    (close : dist c w < 1/100) (wave : k * (3/2) < Real.pi / 2)
    (sides : edges c ⊆ P)
    (reach : ∀ G : Set ℂ, a ∈ G → (∀ e ∈ P, segment ℝ e.1 e.2 ⊆ G) →
      ∀ e ∈ edges c, JoinedIn G a e.1) : closedBall w 1 ⊆ guarded P a k := by
  intro x hx
  refine ⟨square c,w,3/2,isOpen_square c,contains_disk close hx,by norm_num,wave,square_bound close,?_⟩
  intro G ha hp
  rw [frontier_eq]
  apply iUnion₂_subset
  intro e he
  rw [connectedComponentIn_eq (joined_mem_component (reach G ha hp e he))]
  exact (convex_segment ..).isPreconnected.subset_connectedComponentIn (left_mem_segment ..)
    (hp e (sides he))

theorem unit_radius : (1 : ℝ) * (3/2) < Real.pi / 2 := by linarith [Real.pi_gt_three]

/-- Separation by three keeps the entire guard annulus outside all unit windows. -/
theorem annulus_disjoint_windows {ι : Type*} (w : ι → ℂ)
    (apart : ∀ i j, i ≠ j → 3 ≤ dist (w i) (w j)) (i : ι) :
    Disjoint (annulus (w i)) (⋃ j, closedBall (w j) 1) := by
  apply disjoint_left.mpr
  intro x hx hm
  obtain ⟨j,hj⟩ := mem_iUnion.mp hm
  by_cases he : i = j
  · subst j; exact hx.2 hj
  · have hi := mem_ball.mp hx.1
    rw [dist_comm x (w i)] at hi
    linarith [dist_triangle (w i) x (w j), apart i j he, mem_closedBall.mp hj]

private theorem analytic_nonzero_dense {Ω : Set ℂ} {u : ℂ → ℂ} (op : IsOpen Ω)
    (conn : IsPreconnected Ω) (hu : AnalyticOnNhd ℝ u Ω) (ne : ∃ a ∈ Ω, u a ≠ 0) :
    IsOpen (Ω ∩ {z | u z ≠ 0}) ∧ Ω ⊆ closure (Ω ∩ {z | u z ≠ 0}) := by
  refine ⟨hu.continuousOn.isOpen_inter_preimage op (isOpen_compl_singleton (x := (0:ℂ))), ?_⟩
  obtain ⟨a,ha,hn⟩ := ne
  intro x hx
  by_contra h
  have zero : u =ᶠ[𝓝 x] (fun _ => 0) := by
    filter_upwards [op.mem_nhds hx,isClosed_closure.isOpen_compl.mem_nhds h] with y hy hn
    exact not_not.mp (fun he => hn (subset_closure ⟨hy,he⟩))
  exact hn (hu.eqOn_of_preconnected_of_eventuallyEq analyticOnNhd_const conn hx zero ha)

/-- Analyticity turns a single known nonzero value anywhere in the connected
domain into simultaneous nonvanishing at four vertices of a translated square. -/
theorem choose_analytic_center (w : ℂ) {Ω : Set ℂ} {u : ℂ → ℂ} (op : IsOpen Ω)
    (conn : IsPreconnected Ω) (hu : AnalyticOnNhd ℝ u Ω) (ne : ∃ a ∈ Ω, u a ≠ 0)
    (ring : annulus w ⊆ Ω) :
    ∃ c, dist c w < 1/100 ∧ ∀ i j, u (c + corner i j) ≠ 0 := by
  obtain ⟨hN,dense⟩ := analytic_nonzero_dense op conn hu ne
  obtain ⟨c,small,ends⟩ := choose_center w hN (ring.trans dense)
  exact ⟨c,small,fun i j => (ends i j).2⟩

/-- Guard a finite family of windows with one polygonal path system. Each added
access segment avoids the given exceptional set. -/
theorem window_paths {ι : Type*} [Finite ι] (w : ι → ℂ) {Ω N Z : Set ℂ} {a : ℂ}
    (op : IsOpen Ω) (conn : IsPreconnected Ω) (hN : IsOpen N) (inc : N ⊆ Ω)
    (dense : Ω ⊆ closure N) (bad : Z.Countable) (avoid : Disjoint N Z)
    (anchor : a ∈ N) (rings : ∀ i, annulus (w i) ⊆ Ω \ Z) :
    ∃ P : Finset (ℂ × ℂ), (∀ e ∈ P, e.1 ∈ N ∧ e.2 ∈ N ∧ segment ℝ e.1 e.2 ⊆ Ω \ Z) ∧
      ∀ i, closedBall (w i) 1 ⊆ guarded P a 1 := by
  classical
  letI := Fintype.ofFinite ι
  choose c close corners using fun i => choose_center (w i) hN
    (((rings i).trans diff_subset).trans dense)
  let v (t : ι × (Bool × Bool)) := c t.1 + corner t.2.1 t.2.2
  obtain ⟨Q,hQ,reach⟩ := finite_access_paths v op conn hN inc dense bad avoid anchor
    (fun t => corners t.1 t.2.1 t.2.2)
  let P := Q ∪ Finset.univ.biUnion (fun i => edges (c i))
  have subset (i : ι) : edges (c i) ⊆ P := fun _ he =>
    Finset.mem_union_right _ (Finset.mem_biUnion.mpr ⟨i,Finset.mem_univ _,he⟩)
  refine ⟨P,?_,?_⟩
  · intro e he
    rcases Finset.mem_union.mp he with h | h
    · exact hQ e h
    obtain ⟨i,_,hi⟩ := Finset.mem_biUnion.mp h
    exact ⟨(edge_ends (corners i) hi).1, (edge_ends (corners i) hi).2,
      (edge_annulus (close i) hi).trans (rings i)⟩
  · intro i
    apply guarded_disk (close i) unit_radius (subset i)
    intro G ha hP e he
    have join := reach G ha (fun e he => hP e (Finset.mem_union_left _ he))
    obtain ⟨⟨b,j⟩,_,rfl⟩ := Finset.mem_image.mp he
    cases b
    · exact join (i,false,j)
    · exact join (i,j,false)

/-- Prepare the initial cores and augment their access paths with guards for
all excluded windows. Only zeros in the response region require a variation. -/
theorem prepare_guarded_access {ι : Type*} [Finite ι] (w : ι → ℂ) {Ω O : Set ℂ}
    {u : ℂ → ℂ} {a : ℂ} (op : IsOpen Ω) (conn : IsPreconnected Ω)
    (hu : AnalyticOnNhd ℝ u Ω) (exceptions : {z ∈ Ω | u z = 0 ∧ z ∉ O}.Countable)
    (fluid : a ∈ Ω) (anchor : u a ≠ 0) (rings : ∀ i, annulus (w i) ⊆ Ω ∩ O)
    (R : ℝ) {ε : ℝ} (pos : 0 < ε) :
    ∃ A : AccessPlan Ω O u a R ε, ∀ i, closedBall (w i) 1 ⊆ guarded A.paths a 1 := by
  classical
  obtain ⟨A⟩ := prepare_access op conn hu exceptions fluid anchor R pos
  let N := Ω ∩ {z | u z ≠ 0}
  let Z := {z ∈ Ω | u z = 0 ∧ z ∉ O}
  have n := analytic_nonzero_dense op conn hu ⟨a,fluid,anchor⟩
  have avoid : Disjoint N Z := disjoint_left.mpr (fun _ hn hz => hn.2 hz.2.1)
  obtain ⟨P,hP,covered⟩ := window_paths w op conn n.1 inter_subset_left n.2 exceptions avoid
    ⟨fluid,anchor⟩ (fun i z hz => ⟨(rings i hz).1, fun hb => hb.2.2 (rings i hz).2⟩)
  let K := A.K ∪ ⋃ e ∈ P, segment ℝ e.1 e.2
  have newCompact : IsCompact K := A.compact.union (P.isCompact_biUnion (fun e _ => by
    rw [segment_eq_image_lineMap]
    exact isCompact_Icc.image (by fun_prop)))
  refine ⟨⟨K,newCompact,union_subset A.inside (iUnion₂_subset fun e he =>
    (hP e he).2.2.trans diff_subset), Or.inl A.anchor, A.cores, ?_, A.small,
    A.paths ∪ P, ?_, ?_, ?_, ?_⟩, ?_⟩
  · intro C hC
    obtain ⟨hc,hn,hs⟩ := A.core C hC
    exact ⟨hc,hn,fun z hz => ⟨Or.inl (hs hz).1,(hs hz).2⟩⟩
  · intro e he
    rcases Finset.mem_union.mp he with he | he
    · exact A.ends e he
    · exact ⟨(hP e he).1.2,(hP e he).2.1.2⟩
  · intro e he z hz
    rcases Finset.mem_union.mp he with he | he
    · exact Or.inl (A.segments e he hz)
    · exact Or.inr (mem_iUnion₂.mpr ⟨e,he,hz⟩)
  · intro e he z hz zero
    rcases Finset.mem_union.mp he with he | he
    · exact A.zeros e he z hz zero
    · have ok := (hP e he).2.2 hz
      exact not_not.mp (fun miss => ok.2 ⟨ok.1,zero,miss⟩)
  · intro G ha all
    exact A.joins G ha (fun e he => all e (Finset.mem_union_left _ he))
  · intro i z hz
    obtain ⟨W,c,r,hw,hm,hr,hk,sub,wall⟩ := covered i hz
    exact ⟨W,c,r,hw,hm,hr,hk,sub,fun G ha all => wall G ha
      (fun e he => all e (Finset.mem_union_right _ he))⟩

end OneWave.Many.SquareGuard
