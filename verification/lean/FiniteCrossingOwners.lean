import FiniteCrossingNormals
import FiniteCrossingDirections

/-!
# From physical wall normals to crossing charts

A common strict fluid direction yields one affine coordinate system for all
the owner graphs. The field comparison in a two-wall graph box shows that
equal graph differentials would identify entire physical components. The
common-direction hypothesis concerns only the original defining functions.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

open private split_axis affine_height make_cylinder from FiniteGraphCharts

variable {E V : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
  [NormedAddCommGroup V] [NormedSpace ℝ V]

omit [NormedSpace ℝ V] in
/-- A centered graph height is unique as a germ in a fixed affine chart. -/
private theorem same_height_germ {f g : V → ℝ} (hf : ContinuousAt f 0) (hg : ContinuousAt g 0)
    (hf0 : f 0 = 0) (hg0 : g 0 = 0)
    (he : ∀ᶠ z : V × ℝ in 𝓝 (0,0), f z.1 < z.2 ↔ g z.1 < z.2) :
    f =ᶠ[𝓝 0] g := by
  have ray (h : V → ℝ) (hh : ContinuousAt h 0) (zero : h 0 = 0) :
      Tendsto (fun y => (y,h y)) (𝓝 0) (𝓝 (0,0)) := by
    simpa [zero] using (continuousAt_id.prodMk hh).tendsto
  filter_upwards [(ray f hf hf0).eventually he,(ray g hg hg0).eventually he] with y h h'
  exact le_antisymm (le_of_not_gt fun hy => (lt_irrefl _) (h.mpr hy))
    (le_of_not_gt fun hy => (lt_irrefl _) (h'.mp hy))

/-- Construct a physical chart from a common vertical for a finite family of
one-sided defining functions. Distinct components force distinct slopes,
even if all field derivatives at the contact vanish. -/
theorem physical_chart_of_common_vertical {X ι : Type*} [NormedAddCommGroup X]
    [InnerProductSpace ℝ X] [FiniteDimensional ℝ X] [Fintype ι] [Nonempty ι]
    (p : Wave X) {q a : X} (D : ι → Set X) (u : ι → X → ℂ)
    (solid : ∀ i, Solid (D i)) (solves : ∀ i, p.Solves (D i) (u i))
    (anchor : ∀ i, a ∉ D i) (wall : ∀ i, q ∈ frontier (D i))
    (approach : ∀ i j, q ∈ closure (sea a {D i,D j}))
    (agree : ∀ i j, EqOn (u i) (u j) (sea a {D i,D j}))
    (distinct : Function.Injective (fun i => connectedComponentIn (D i) q))
    (g : ι → X → ℝ) (smooth : ∀ i, ContDiffAt ℝ 1 (g i) q) (zero : ∀ i, g i q = 0)
    (side : ∀ i, ∀ᶠ x in 𝓝 q, x ∈ D i ↔ g i x ≤ 0)
    (v : X) (vertical : ∀ i, 0 < fderiv ℝ (g i) q v) :
    ∃ H : Submodule ℝ X, Nonempty (CrossingChart H q D) := by
  let j₀ : ι := Classical.arbitrary ι
  let H := LinearMap.ker (fderiv ℝ (g j₀) q).toLinearMap
  obtain ⟨A,hA⟩ := split_axis (fderiv ℝ (g j₀) q) v (vertical j₀)
  letI : CompleteSpace H := FiniteDimensional.complete ℝ H
  have each (i : ι) : ∃ f : H → ℝ, f 0 = 0 ∧ ContDiffAt ℝ 1 f 0 ∧
      ∀ᶠ z : H × ℝ in 𝓝 0, q + A z ∉ D i ↔ f z.1 < z.2 :=
    affine_height A (smooth i) (zero i) (hA ▸ vertical i) (side i)
  choose f f0 sf fluid using each
  let e := A.toHomeomorph.trans (Homeomorph.addLeft q)
  have inj : Function.Injective (fun i => fderiv ℝ (f i) 0) := by
    intro i j he
    obtain ⟨c,aff,center,cf,cg⟩ := make_cylinder A (f0 i) (f0 j) (sf i) (sf j) (fluid i) (fluid j)
    have hb : (0 : H) ∈ c.base := by simpa [center] using c.center.1
    have band : ∀ᶠ z : H × ℝ in 𝓝 0, z ∈ c.base ×ˢ Ioo c.low c.high :=
      (c.baseOpen.prod isOpen_Ioo).mem_nhds (center ▸ c.center)
    have hfzero := c.frontier_height c.center (by simpa using wall i)
    have hgzero := c.swap.frontier_height c.swap.center (by simpa using wall j)
    change (c.coord.symm q).2 = c.g (c.coord.symm q).1 at hgzero
    rw [center] at hfzero hgzero
    have left : c.f =ᶠ[𝓝 0] f i := by
      apply same_height_germ ((cf.continuousOn).continuousAt (c.baseOpen.mem_nhds hb))
        (sf i).continuousAt hfzero.symm (f0 i)
      filter_upwards [band,fluid i] with z hz he'
      simpa only [aff] using (c.fluidD z hz).symm.trans (by simpa only [aff] using he')
    have right : c.g =ᶠ[𝓝 0] f j := by
      apply same_height_germ ((cg.continuousOn).continuousAt (c.baseOpen.mem_nhds hb))
        (sf j).continuousAt hgzero.symm (f0 j)
      filter_upwards [band,fluid j] with z hz he'
      exact (c.fluidJ z hz).symm.trans (by simpa only [aff] using he')
    apply distinct
    apply p.same_piece_of_tangent_chart (solid i) (solid j) (solves i) (solves j)
      (agree i j) (anchor i) (anchor j) (approach i j) (wall i) (wall j) H A c aff cf cg
    rw [center]
    exact (right.fderiv_eq (𝕜 := ℝ)).trans (he.symm.trans (left.fderiv_eq (𝕜 := ℝ)).symm)
  refine ⟨H,⟨e,by simp [e],f,f0,?_,_,fun i => ((sf i).differentiableAt (by decide)).hasFDerivAt,
    inj,?_⟩⟩
  · intro i
    exact ((sf i).eventually (by decide)).mono fun _ h => h.continuousAt
  · intro i
    filter_upwards [fluid i] with z hz
    exact not_iff_not.mp (by simpa [e,not_le] using hz)

end Schiffer.FiniteList

namespace Schiffer.FiniteList
open private positive_ray height_zero split_axis affine_height make_cylinder from FiniteGraphCharts

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]

/-- At a regular wall, the negative of a defining function defines the
closure of its fluid side. -/
private theorem dual_wall_germ {q v : X} {g : X → ℝ} {D : Set X}
    (hg : ContDiffAt ℝ 1 g q) (pos : 0 < fderiv ℝ g q v)
    (side : ∀ᶠ y in 𝓝 q, y ∈ D ↔ g y ≤ 0) :
    ∀ᶠ y in 𝓝 q, y ∈ closure Dᶜ ↔ -g y ≤ 0 := by
  have deriv := (hg.fderiv_right (by decide : (0 : WithTop ℕ∞)+1 ≤ 1)).continuousAt.clm_apply
    (continuousAt_const (y := v))
  filter_upwards [hg.eventually (by decide),deriv (lt_mem_nhds pos),eventually_eventually_nhds.mpr side]
    with x hx hd hs
  constructor
  · intro cl
    by_contra! neg
    have lt : g x < 0 := by linarith
    obtain ⟨y,⟨hy,he⟩,hyD⟩ := mem_closure_iff_nhds.mp cl _ ((hx.continuousAt.tendsto.eventually_lt_const lt).and hs)
    exact hyD (he.mpr hy.le)
  · intro h
    rcases lt_or_eq_of_le (show 0 ≤ g x by linarith) with hpos | eq
    · exact subset_closure (fun hxD => hpos.not_ge (hs.self_of_nhds.mp hxD))
    have positive := positive_ray (hx.differentiableAt (by decide)) eq.symm hd
    have ray : Tendsto (fun s : ℝ => x + s • v) (𝓝[>] 0) (𝓝 x) := by
      have cont : Continuous (fun t : ℝ => x + t • v) := by fun_prop
      simpa using (cont.tendsto (0 : ℝ)).mono_left
        (nhdsWithin_le_nhds (s := Ioi 0))
    apply mem_closure_of_tendsto ray
    filter_upwards [ray.eventually hs,positive] with t ht hp
    exact fun hD => hp.not_ge (ht.mp hD)

omit [NormedSpace ℝ X] in
/-- The original open fluid lies strictly below the graph of its closed
complementary side. Regular closedness rules out an extra interior sheet. -/
private theorem below_dual {H : Type*} [NormedAddCommGroup H] {D J : Set X} {q : X}
    (c : GraphCylinder H q D (closure Jᶜ)) (closed : IsClosed J) (regular : J ⊆ closure (interior J))
    {z : H × ℝ} (hz : z ∈ c.base ×ˢ Ioo c.low c.high) :
    c.coord z ∉ J ↔ z.2 < c.g z.1 := by
  have reg : closure (interior J) = J := Subset.antisymm (closure_minimal interior_subset closed) regular
  have dual : interior (closure Jᶜ) = Jᶜ := by rw [closure_compl,interior_compl,reg]
  have mem := Set.ext_iff.mp dual (c.coord z)
  constructor
  · intro outside
    have inside : c.coord z ∈ interior (closure Jᶜ) := mem.mpr outside
    have le : z.2 ≤ c.g z.1 := le_of_not_gt (fun h => (c.fluidJ _ hz).mpr h (interior_subset inside))
    apply lt_of_le_of_ne le
    intro he
    have hf := c.swap.graph_point_frontier hz.1
    have hz' : c.coord z ∈ frontier (closure Jᶜ) := by
      convert hf using 1
      change c.coord z = c.coord (z.1,c.g z.1)
      exact congrArg c.coord (Prod.ext rfl he)
    exact hz'.2 inside
  · intro lt
    apply mem.mp
    apply mem_interior_iff_mem_nhds.mpr
    rw [← c.coord.map_nhds_eq]
    change ∀ᶠ w in 𝓝 z, c.coord w ∈ closure Jᶜ
    have gcont := (c.gCont.continuousAt (c.baseOpen.mem_nhds hz.1)).comp (x := z) continuous_fst.continuousAt
    filter_upwards [(c.baseOpen.prod isOpen_Ioo).mem_nhds hz,
      continuous_snd.continuousAt.tendsto.eventually_lt gcont.tendsto lt] with w hw hw'
    exact by_contra fun hn => hw'.not_gt ((c.fluidJ _ hw).mp hn)

/-- The defining differential annihilates the tangent vectors to a
locally parametrized physical wall. -/
private theorem graph_tangent_kernel {H : Type*} [NormedAddCommGroup H] [NormedSpace ℝ H]
    {q : X} {D J : Set X} (c : GraphCylinder H q D J) (A : (H×ℝ) ≃L[ℝ] X)
    (aff : ∀ z, c.coord z = q + A z) (center : c.coord.symm q = 0)
    (hq : q ∈ frontier D) (hf : ContDiffOn ℝ 1 c.f c.base) {g : X → ℝ}
    (hg : ContDiffAt ℝ 1 g q) (side : ∀ᶠ x in 𝓝 q, x ∈ D ↔ g x ≤ 0) :
    ∀ y : H, fderiv ℝ g q (A (y,fderiv ℝ c.f 0 y)) = 0 := by
  have f0 := c.frontier_height c.center (by simpa using hq)
  rw [center] at f0
  have hb : (0 : H) ∈ c.base := by simpa [center] using c.center.1
  have smooth := (hf _ hb).contDiffAt (c.baseOpen.mem_nhds hb)
  let P := fun b : H => q + A (b,c.f b)
  have p0 : P 0 = q := by simp [P,show c.f 0 = 0 from f0.symm]
  have dp := (A.toContinuousLinearMap.hasFDerivAt.comp 0
    ((hasFDerivAt_id 0).prodMk (smooth.differentiableAt (by decide)).hasFDerivAt)).const_add q
  have dP : HasFDerivAt P _ 0 := dp
  have lim : Tendsto P (𝓝 0) (𝓝 q) := p0 ▸ dP.continuousAt.tendsto
  have eq : g ∘ P =ᶠ[𝓝 0] (fun _ => 0) := by
    filter_upwards [c.baseOpen.mem_nhds hb,lim.eventually (hg.eventually (by decide)),
      lim.eventually (eventually_eventually_nhds.mpr side)] with b hb hg' side'
    apply height_zero _ hg'.continuousAt side'
    simpa [P,aff] using c.graph_point_frontier hb
  have dg : HasFDerivAt g (fderiv ℝ g q) (P 0) := p0 ▸ (hg.differentiableAt (by decide)).hasFDerivAt
  have ident := ((dg.comp 0 dP).congr_of_eventuallyEq eq.symm).unique
    (hasFDerivAt_const (0 : ℝ) 0)
  intro y
  exact congrArg (fun F : H →L[ℝ] ℝ => F y) ident

end Schiffer.FiniteList

namespace Schiffer.FiniteList
open private split_axis affine_height make_cylinder from FiniteGraphCharts

variable {X : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X] [FiniteDimensional ℝ X]

omit [FiniteDimensional ℝ X] in
private theorem positive_vector {L : X →L[ℝ] ℝ} (hn : L ≠ 0) : ∃ v : X, 0 < L v := by
  by_contra! h
  apply hn
  ext x
  exact le_antisymm (h x) (by simpa using h (-x))

/-- Positive proportionality of the defining differentials gives equal graph
slopes in a common affine chart. The vertical is chosen from the first wall. -/
private theorem tangent_chart_of_positive_proportional {D J : Set X} {q : X} {f g : X → ℝ}
    (hf : ContDiffAt ℝ 1 f q) (hg : ContDiffAt ℝ 1 g q) (hf0 : f q = 0) (hg0 : g q = 0)
    (hn : fderiv ℝ f q ≠ 0) (d : ∀ᶠ x in 𝓝 q, x ∈ D ↔ f x ≤ 0)
    (j : ∀ᶠ x in 𝓝 q, x ∈ J ↔ g x ≤ 0) (qd : q ∈ frontier D) (qj : q ∈ frontier J)
    {t : ℝ} (pos : 0 < t) (proportional : fderiv ℝ g q = t • fderiv ℝ f q) :
    ∃ (H : Submodule ℝ X) (A : (H×ℝ) ≃L[ℝ] X) (c : GraphCylinder H q D J),
      (∀ z, c.coord z = q + A z) ∧ ContDiffOn ℝ 1 c.f c.base ∧ ContDiffOn ℝ 1 c.g c.base ∧
      fderiv ℝ c.g (c.coord.symm q).1 = fderiv ℝ c.f (c.coord.symm q).1 := by
  let L := fderiv ℝ f q
  let H := LinearMap.ker L.toLinearMap
  obtain ⟨v,hv⟩ := positive_vector hn
  have gv : 0 < fderiv ℝ g q v := by rw [proportional]; exact mul_pos pos hv
  obtain ⟨A,hA⟩ := split_axis L v hv
  letI : CompleteSpace H := FiniteDimensional.complete ℝ H
  obtain ⟨F,F0,sF,FD⟩ := affine_height A hf hf0 (hA ▸ hv) d
  obtain ⟨G,G0,sG,GJ⟩ := affine_height A hg hg0 (hA ▸ gv) j
  obtain ⟨c,aff,center,cf,cg⟩ := make_cylinder A F0 G0 sF sG FD GJ
  have testD := graph_tangent_kernel c A aff center qd cf hf d
  have testJ := graph_tangent_kernel c.swap A aff center qj cg hg j
  refine ⟨H,A,c,aff,cf,cg,?_⟩
  rw [center]
  apply ContinuousLinearMap.ext
  intro y
  let u := fderiv ℝ c.f 0 y
  let w := fderiv ℝ c.g 0 y
  have lhs : L (A (y,u)) = 0 := testD y
  have eq := testJ y
  rw [proportional] at eq
  have rhs : L (A (y,w)) = 0 := (mul_eq_zero.mp eq).resolve_left pos.ne'
  have hvec : (y,w) - (y,u) = (w-u) • ((0,1) : H×ℝ) := by ext <;> simp
  have hcalc := congrArg (fun z : H×ℝ => L (A z)) hvec
  simp only [map_sub,map_smul,hA,lhs,rhs,sub_self,smul_eq_mul] at hcalc
  exact sub_eq_zero.mp ((mul_eq_zero.mp hcalc.symm).resolve_right hv.ne')

/-- Distinct component owners of a physical pair have projectively distinct
defining differentials at any point approached from their anchored common
exterior. In particular antiparallel normals are impossible. -/
theorem physical_owner_differentials_nonproportional (p : Wave X) {q a : X}
    {D J : Set X} {u v : X → ℂ}
    (hD : Solid D) (hJ : Solid J) (hu : p.Solves D u) (hv : p.Solves J v)
    (agree : EqOn u v (sea a {D,J})) (haD : a ∉ D) (haJ : a ∉ J)
    (hq : q ∈ closure (sea a {D,J})) (qd : q ∈ frontier D) (qj : q ∈ frontier J)
    (different : connectedComponentIn D q ≠ connectedComponentIn J q)
    {f g : X → ℝ} (hf : ContDiffAt ℝ 1 f q) (hg : ContDiffAt ℝ 1 g q)
    (hf0 : f q = 0) (hg0 : g q = 0) (fn : fderiv ℝ f q ≠ 0) (gn : fderiv ℝ g q ≠ 0)
    (d : ∀ᶠ x in 𝓝 q, x ∈ D ↔ f x ≤ 0) (j : ∀ᶠ x in 𝓝 q, x ∈ J ↔ g x ≤ 0) :
    ∀ t : ℝ, fderiv ℝ g q ≠ t • fderiv ℝ f q := by
  intro t proportional
  rcases lt_trichotomy t 0 with neg | rfl | pos
  · obtain ⟨v',pv⟩ := positive_vector gn
    have dual := dual_wall_germ hg pv j
    have reg := Subset.antisymm (closure_minimal interior_subset hJ.compact.isClosed) hJ.regular
    have dualInt : interior (closure Jᶜ) = Jᶜ := by rw [closure_compl,interior_compl,reg]
    have dualFront : frontier (closure Jᶜ) = frontier J := by
      ext x
      rw [frontier,frontier,closure_closure,dualInt,closure_compl,hJ.compact.isClosed.closure_eq]
      simp [and_comm]
    have pr : fderiv ℝ (fun x => -g x) q = (-t) • fderiv ℝ f q := by
      rw [fderiv_fun_neg,proportional,neg_smul]
    obtain ⟨H,A,c,aff,cf,cg,sl⟩ := tangent_chart_of_positive_proportional hf hg.neg hf0
      (by simp [hg0]) fn d dual qd (dualFront ▸ qj) (neg_pos.mpr neg) pr
    have h1 := c.frontier_height c.center (by simpa using qd)
    have atDual : q ∈ frontier (closure Jᶜ) := dualFront ▸ qj
    have h2 := c.swap.frontier_height c.swap.center (by simpa only [Homeomorph.apply_symm_apply] using atDual)
    exact p.no_opposite_tangent_chart hD hJ hu hv agree hq qd H A c aff cf cg (h2.symm.trans h1) sl
      (fun _ hz => below_dual c hJ.compact.isClosed hJ.regular hz)
  · exact gn (by simpa using proportional)
  · obtain ⟨H,A,c,aff,cf,cg,sl⟩ := tangent_chart_of_positive_proportional hf hg hf0 hg0 fn d j qd qj pos proportional
    exact different (p.same_piece_of_tangent_chart hD hJ hu hv agree haD haJ hq qd qj H A c aff cf cg sl)

end Schiffer.FiniteList

namespace Schiffer.FiniteList

open Set Filter Topology

variable {X ι : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X]
  [FiniteDimensional ℝ X] {r : Data X} {S : Finset (Set X)} {q : X}

omit [FiniteDimensional ℝ X] in
private theorem physical_owner_pair {D : ι → Set X} (valid : ∀ D ∈ S, D ∈ r.fiber)
    (hq : q ∈ frontier (sea r.anchor S)) (ho : ∀ i, D i ∈ owners S q) (i j : ι) :
    q ∈ closure (sea r.anchor {D i,D j}) ∧
      EqOn (r.field (D i)) (r.field (D j)) (sea r.anchor {D i,D j}) := by
  have sub : ({D i,D j} : Finset _) ⊆ S := by
    intro K hk
    simp only [Finset.mem_insert,Finset.mem_singleton] at hk
    rcases hk with rfl | rfl
    · exact (mem_owners.mp (ho i)).1
    · exact (mem_owners.mp (ho j)).1
  have ok : ∀ K ∈ ({D i,D j} : Finset _), K ∈ r.fiber := fun _ h => valid _ (sub h)
  have m := Data.field_spec (valid _ (mem_owners.mp (ho i)).1)
  have n := Data.field_spec (valid _ (mem_owners.mp (ho j)).1)
  exact ⟨closure_mono (sea_anti _ sub) (frontier_subset_closure hq),
    (m.agree n sea_conn (Data.far_sea ok r.remote) (fun _ hx => sea_sub hx _ (by simp))
      (fun _ hx => sea_sub hx _ (by simp))).mono subset_closure⟩

/-- Every selection of distinct component owners at a physical finite-family
frontier has regular defining functions with pairwise nonproportional
oriented differentials. No free member or common vertical is required. -/
theorem physical_owner_defining_functions (p : Wave X) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (physical : ∀ D ∈ S, Solid D ∧ p.Solves D (r.field D))
    (hq : q ∈ frontier (sea r.anchor S)) (D : ι → Set X) (ho : ∀ i, D i ∈ owners S q)
    (different : Function.Injective (fun i => connectedComponentIn (D i) q)) :
    ∃ g : ι → X → ℝ, (∀ i, ContDiffAt ℝ 1 (g i) q ∧ g i q = 0 ∧ fderiv ℝ (g i) q ≠ 0 ∧
      ∀ᶠ x in 𝓝 q, x ∈ D i ↔ g i x ≤ 0) ∧
      ∀ i j, i ≠ j → ∀ t : ℝ, fderiv ℝ (g i) q ≠ t • fderiv ℝ (g j) q := by
  have mem (i : ι) := (mem_owners.mp (ho i)).1
  have wall (i : ι) := wall_of_owner (mem i) (physical _ (mem i)).1.compact.isClosed
    (frontier_subset_closure hq) (mem_owners.mp (ho i)).2
  choose g smooth zero regular side _ using fun i => (physical _ (mem i)).1.wall q (wall i)
  refine ⟨g,fun i => ⟨smooth i,zero i,regular i,side i⟩,?_⟩
  intro i j ne
  obtain ⟨cl,eq⟩ := physical_owner_pair valid hq ho j i
  exact physical_owner_differentials_nonproportional p
    (physical _ (mem j)).1 (physical _ (mem i)).1 (physical _ (mem j)).2 (physical _ (mem i)).2
    eq (Data.field_spec (valid _ (mem j))).outside (Data.field_spec (valid _ (mem i))).outside
    cl (wall j) (wall i) (fun h => ne.symm (different h)) (smooth j) (smooth i) (zero j) (zero i)
    (regular j) (regular i) (side j) (side i)

/-- A physical two-owner crossing admits a common affine graph chart with
distinct slopes. All four strict patterns occur for two nonparallel linear
forms, giving in particular a common positive vertical. -/
theorem physical_two_owner_chart (p : Wave X) (valid : ∀ D ∈ S, D ∈ r.fiber)
    (physical : ∀ D ∈ S, Solid D ∧ p.Solves D (r.field D))
    (hq : q ∈ frontier (sea r.anchor S)) (D : Fin 2 → Set X) (ho : ∀ i, D i ∈ owners S q)
    (different : Function.Injective (fun i => connectedComponentIn (D i) q)) :
    ∃ H : Submodule ℝ X, Nonempty (CrossingChart H q D) := by
  obtain ⟨g,hg,proj⟩ := physical_owner_defining_functions p valid physical hq D ho different
  obtain ⟨v,w,P,hcard,rays,_⟩ := two_plane_sign_patterns (fun i => fderiv ℝ (g i) q)
    (fun i => (hg i).2.2.1) proj
  have all : P = Finset.univ := Finset.eq_univ_of_card P (by simpa using hcard)
  obtain ⟨s,t,positive⟩ := rays ∅ (by simp [all])
  have mem (i : Fin 2) := (mem_owners.mp (ho i)).1
  apply physical_chart_of_common_vertical p D (fun i => r.field (D i))
    (fun i => (physical _ (mem i)).1) (fun i => (physical _ (mem i)).2)
    (fun i => (Data.field_spec (valid _ (mem i))).outside)
    (fun i => wall_of_owner (mem i) (physical _ (mem i)).1.compact.isClosed
      (frontier_subset_closure hq) (mem_owners.mp (ho i)).2)
    (fun i j => (physical_owner_pair valid hq ho i j).1) (fun i j => (physical_owner_pair valid hq ho i j).2)
    different g (fun i => (hg i).1) (fun i => (hg i).2.1) (fun i => (hg i).2.2.2)
    (s • v + t • w)
  exact fun i => (positive i).2 (by simp)

end Schiffer.FiniteList

namespace Schiffer.FiniteList

open Set Filter Topology Metric
open private GraphCylinder.upper GraphCylinder.upper_connected from FiniteContactChart
open private split_axis affine_height make_cylinder from FiniteGraphCharts

/-- A product graph box can be shrunk about its center inside any prescribed
neighborhood while its common fluid stays connected. -/
private theorem pair_box_inside {H X : Type*} [NormedAddCommGroup H] [NormedSpace ℝ H]
    [NormedAddCommGroup X] {q : X} {D J : Set X} (c : GraphCylinder H q D J)
    (center : c.coord.symm q = 0) (hD : q ∈ frontier D) (hJ : q ∈ frontier J)
    {V : Set X} (hv : V ∈ 𝓝 q) :
    ∃ W ∈ 𝓝 q, W ⊆ V ∧ IsPreconnected (W ∩ Dᶜ ∩ Jᶜ) := by
  have zero : c.coord 0 = q := by rw [← center,c.coord.apply_symm_apply]
  have old' : ((0,0) : H×ℝ) ∈ c.base ×ˢ Ioo c.low c.high := by simpa [center] using c.center
  have neigh : c.coord ⁻¹' V ∈ 𝓝 (0 : H×ℝ) := (c.coord.continuous.continuousAt (x := 0)) (by rwa [zero])
  obtain ⟨r,hr,sub⟩ := Metric.mem_nhds_iff.mp
    (inter_mem neigh ((c.baseOpen.prod isOpen_Ioo).mem_nhds old'))
  have fzero := c.frontier_height c.center (by simpa using hD)
  have gzero := c.swap.frontier_height c.swap.center (by simpa using hJ)
  change (c.coord.symm q).2 = c.g (c.coord.symm q).1 at gzero
  rw [center] at fzero gzero
  have band := Ioo_mem_nhds (neg_lt_zero.mpr hr) hr
  have fband : ∀ᶠ b in 𝓝 (0:H), c.f b ∈ Ioo (-r) r := (c.fCont.continuousAt
    (c.baseOpen.mem_nhds old'.1)) (fzero ▸ band)
  have gband : ∀ᶠ b in 𝓝 (0:H), c.g b ∈ Ioo (-r) r := (c.gCont.continuousAt
    (c.baseOpen.mem_nhds old'.1)) (gzero ▸ band)
  obtain ⟨s,hs,small⟩ := Metric.mem_nhds_iff.mp (inter_mem (ball_mem_nhds (0:H) hr)
    (inter_mem (c.baseOpen.mem_nhds old'.1) (fband.and gband)))
  let B := ball (0:H) s
  let box := B ×ˢ Ioo (-r) r
  have boxsub {z : H×ℝ} (hz : z ∈ box) : z ∈ ball 0 r := by
    change max (dist z.1 0) (dist z.2 0) < r
    exact max_lt (small hz.1).1 (by rw [Real.dist_0_eq_abs,abs_lt]; exact hz.2)
  let C : GraphCylinder H q D J := {
    coord := c.coord, base := B, baseOpen := isOpen_ball, baseConn := (convex_ball _ _).isPreconnected
    low := -r, high := r, f := c.f, g := c.g
    fCont := c.fCont.mono (fun _ h => (small h).2.1), gCont := c.gCont.mono (fun _ h => (small h).2.1)
    fRange := fun _ h => (small h).2.2.1, gRange := fun _ h => (small h).2.2.2
    center := by rw [center]; exact ⟨mem_ball_self hs,neg_lt_zero.mpr hr,hr⟩
    fluidD := fun z hz => c.fluidD z (sub (boxsub hz)).2
    fluidJ := fun z hz => c.fluidJ z (sub (boxsub hz)).2 }
  let W := c.coord '' box
  have inside : W ⊆ V := by rintro _ ⟨z,hz,rfl⟩; exact (sub (boxsub hz)).1
  have wq : q ∈ W := ⟨0,⟨mem_ball_self hs,neg_lt_zero.mpr hr,hr⟩,zero⟩
  refine ⟨W,(c.coord.isOpenMap _ (isOpen_ball.prod isOpen_Ioo)).mem_nhds wq,inside,?_⟩
  have regions : W ∩ Dᶜ ∩ Jᶜ = c.coord '' (GraphCylinder.upper C) := by
    ext x
    constructor
    · rintro ⟨⟨⟨z,hz,rfl⟩,hd⟩,hj⟩
      exact ⟨z,⟨hz.1,max_lt ((C.fluidD z hz).mp hd) ((C.fluidJ z hz).mp hj),hz.2.2⟩,rfl⟩
    · rintro ⟨z,⟨hb,hlo,hhi⟩,rfl⟩
      obtain ⟨hf,hg⟩ := max_lt_iff.mp hlo
      have hz : z ∈ box := ⟨hb,((C.fRange hb).1).trans hf,hhi⟩
      exact ⟨⟨⟨z,hz,rfl⟩,(C.fluidD _ hz).mpr hf⟩,(C.fluidJ _ hz).mpr hg⟩
  rw [regions]
  exact (GraphCylinder.upper_connected C).image _ c.coord.continuous.continuousOn

/-- Two independent wall covectors have a common strictly positive
direction. The perturbation along the first kernel preserves its sign. -/
private theorem common_positive_of_nonproportional {X : Type*} [NormedAddCommGroup X]
    [InnerProductSpace ℝ X] {L M : X →L[ℝ] ℝ} (hL : L ≠ 0) (ind : ∀ t : ℝ, M ≠ t • L) :
    ∃ v : X, 0 < L v ∧ 0 < M v := by
  obtain ⟨v,hv⟩ := positive_vector hL
  let t := M v / L v
  let F := M - t • L
  have hn : F ≠ 0 := fun h => ind t (sub_eq_zero.mp h)
  obtain ⟨y,hy⟩ := positive_vector hn
  let z := y - (L y / L v) • v
  have lz : L z = 0 := by simp [z,smul_eq_mul,div_mul_cancel₀ _ hv.ne']
  have mz : 0 < M z := by
    change 0 < M y - t * L y at hy
    dsimp [t] at hy
    simp only [z,map_sub,map_smul,smul_eq_mul]
    convert hy using 1
    ring
  use v + ((|M v|+1)/M z) • z
  simp only [map_add,map_smul,smul_eq_mul,lz,mul_zero,add_zero,div_mul_cancel₀ _ mz.ne']
  exact ⟨hv,by linarith [neg_abs_le (M v)]⟩

/-- Two nonproportional regular wall differentials at a shared frontier
point yield a basis of neighborhoods with connected common fluid. -/
theorem local_two_wall_fluid {X : Type*} [NormedAddCommGroup X] [InnerProductSpace ℝ X]
    [FiniteDimensional ℝ X] {D J : Set X} {q : X} {f g : X → ℝ}
    (hf : ContDiffAt ℝ 1 f q) (hg : ContDiffAt ℝ 1 g q) (hf0 : f q = 0) (hg0 : g q = 0)
    (hn : fderiv ℝ f q ≠ 0) (ind : ∀ t : ℝ, fderiv ℝ g q ≠ t • fderiv ℝ f q)
    (d : ∀ᶠ x in 𝓝 q, x ∈ D ↔ f x ≤ 0) (j : ∀ᶠ x in 𝓝 q, x ∈ J ↔ g x ≤ 0)
    (qd : q ∈ frontier D) (qj : q ∈ frontier J) {V : Set X} (hv : V ∈ 𝓝 q) :
    ∃ W ∈ 𝓝 q, W ⊆ V ∧ IsPreconnected (W ∩ Dᶜ ∩ Jᶜ) := by
  obtain ⟨v,fd,gd⟩ := common_positive_of_nonproportional hn ind
  let H := LinearMap.ker (fderiv ℝ f q).toLinearMap
  obtain ⟨A,hA⟩ := split_axis (fderiv ℝ f q) v fd
  letI : CompleteSpace H := FiniteDimensional.complete ℝ H
  obtain ⟨F,F0,sF,FD⟩ := affine_height A hf hf0 (hA ▸ fd) d
  obtain ⟨G,G0,sG,GJ⟩ := affine_height A hg hg0 (hA ▸ gd) j
  obtain ⟨c,_,center,_,_⟩ := make_cylinder A F0 G0 sF sG FD GJ
  exact pair_box_inside c center qd qj hv

end Schiffer.FiniteList

namespace Schiffer.FiniteList
open private positive_ray from FiniteGraphCharts
open Set Filter Topology

/-- Strict first-order signs along a ray persist on ambient open sets
arbitrarily close to the original joint point. -/
theorem crossingPattern_of_strict_direction {X ι : Type*}
    [NormedAddCommGroup X] [NormedSpace ℝ X] [Finite ι] {q v : X}
    {D : ι → Set X} {g : ι → X → ℝ} (smooth : ∀ i, ContDiffAt ℝ 1 (g i) q)
    (zero : ∀ i, g i q = 0) (side : ∀ i, ∀ᶠ x in 𝓝 q, x ∈ D i ↔ g i x ≤ 0)
    {P : Set ι} (strict : ∀ i, (i ∈ P → fderiv ℝ (g i) q v < 0) ∧
      (i ∉ P → 0 < fderiv ℝ (g i) q v)) : CrossingPattern q D P := by
  let ray := fun t : ℝ => q + t • v
  have lim : Tendsto ray (𝓝[>] 0) (𝓝 q) := by
    have cont : Continuous ray := continuous_const.add (continuous_id.smul continuous_const)
    simpa [ray] using (cont.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
  have near : ∀ᶠ x in 𝓝 q, ∀ i,
      (∀ᶠ y in 𝓝 x, y ∈ D i ↔ g i y ≤ 0) ∧ ContinuousAt (g i) x :=
    Filter.eventually_all.mpr fun i => (eventually_eventually_nhds.mpr (side i)).and
      (((smooth i).eventually (by decide)).mono fun _ h => h.continuousAt)
  have signs : ∀ᶠ t in 𝓝[>] 0, ∀ i,
      (i ∈ P → g i (ray t) < 0) ∧ (i ∉ P → 0 < g i (ray t)) := by
    apply Filter.eventually_all.mpr
    intro i
    have dh := (smooth i).differentiableAt (by decide)
    by_cases h : i ∈ P
    · have df : 0 < fderiv ℝ (fun y => -g i y) q v := by simpa [fderiv_fun_neg] using (strict i).1 h
      have neg := positive_ray dh.neg (by simp [zero i]) df
      exact neg.mono fun _ ht => ⟨fun _ => neg_pos.mp ht,fun h' => (h' h).elim⟩
    · exact (positive_ray dh (zero i) ((strict i).2 h)).mono fun _ ht =>
        ⟨fun h' => (h h').elim,fun _ => ht⟩
  apply mem_closure_of_tendsto lim
  filter_upwards [lim.eventually near,signs] with t ht hs
  apply mem_interior_iff_mem_nhds.mpr
  apply Filter.eventually_all.mpr
  intro i
  by_cases h : i ∈ P
  · filter_upwards [(ht i).1,(ht i).2.tendsto.eventually_lt_const ((hs i).1 h)] with y hy hn
    exact ⟨fun _ => h,fun _ => hy.mpr hn.le⟩
  · filter_upwards [(ht i).1,(ht i).2.tendsto.eventually_const_lt ((hs i).2 h)] with y hy hp
    exact ⟨fun h' => (hp.not_ge (hy.mp h')).elim,fun h' => (h h').elim⟩

end Schiffer.FiniteList
