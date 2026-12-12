import FiniteWalls
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Analytic.Uniqueness
import Mathlib.Analysis.NormedSpace.Connected

/-!
# Matching fields and replacement of one shared piece

The field is extended by zero on the closed material. A local rule can
specify the allowed boundary charts or the differential equation in the
fluid. A solution of the local rule at x means that the set and field agree
near x with an allowed pair. This lets us prove closure under replacement
instead of postulating that the new obstacle belongs to the fiber.

The exterior datum is a common total field away from a closed region. The
passage from a far field to this datum is separate.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList
variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]

structure Data (X : Type*) [NormedAddCommGroup X] where
  region : Set X
  closed : IsClosed region
  far_conn : IsPreconnected regionᶜ
  anchor : X
  remote : anchor ∉ region
  profile : X → ℂ
  nonzero : profile anchor ≠ 0
  allow : X → Set X → (X → ℂ) → Prop

namespace Data
variable {r : Data X} {D J B O K : Set X} {u v : X → ℂ} {x : X} {S : Finset (Set X)}

def Local (r : Data X) (D : Set X) (u : X → ℂ) (x : X) : Prop :=
  ∃ T w, r.allow x T w ∧ ∀ᶠ y in 𝓝 x, (y ∈ D ↔ y ∈ T) ∧ u y = w y

structure Match (r : Data X) (D : Set X) (u : X → ℂ) : Prop where
  closed : IsClosed D
  confined : D ⊆ r.region
  exterior : IsPreconnected Dᶜ
  continuous : Continuous u
  zero : ∀ x ∈ D, u x = 0
  analytic : AnalyticOnNhd ℝ u Dᶜ
  local_rule : ∀ x, r.Local D u x
  far : EqOn u r.profile r.regionᶜ

def fiber (r : Data X) : Set (Set X) := {D | ∃ u, r.Match D u}

def field (r : Data X) (D : Set X) : X → ℂ :=
  if hd : D ∈ r.fiber then Classical.choose hd else 0

theorem field_spec (hd : D ∈ r.fiber) : r.Match D (r.field D) := by
  rw [field, dif_pos hd]
  exact Classical.choose_spec hd

theorem Match.outside (h : r.Match D u) : r.anchor ∉ D := fun hd => r.remote (h.confined hd)

theorem Match.germ (h : r.Match D u) : u =ᶠ[𝓝 r.anchor] r.profile :=
  h.far.eventuallyEq.filter_mono (le_principal_iff.mpr (r.closed.isOpen_compl.mem_nhds r.remote))

theorem Match.agree (h : r.Match D u) (j : r.Match J v) (hc : IsPreconnected O)
    (ha : r.anchor ∈ O) (hd : O ⊆ Dᶜ) (hj : O ⊆ Jᶜ) : EqOn u v (closure O) := by
  apply EqOn.closure _ h.continuous j.continuous
  exact (h.analytic.mono hd).eqOn_of_preconnected_of_eventuallyEq
    (j.analytic.mono hj) hc ha (h.germ.trans j.germ.symm)

theorem Match.unique (h : r.Match D u) (j : r.Match D v) : u = v := by
  funext x
  by_cases hx : x ∈ D
  · exact (h.zero x hx).trans (j.zero x hx).symm
  exact h.agree j h.exterior h.outside Subset.rfl Subset.rfl (subset_closure hx)

theorem Match.nonzero_in (h : r.Match D u) (ho : IsOpen O)
    (hne : O.Nonempty) (sub : O ⊆ Dᶜ) : ∃ x ∈ O, u x ≠ 0 := by
  by_contra bad
  obtain ⟨x,hx⟩ := hne
  have hz : u =ᶠ[𝓝 x] 0 := by
    filter_upwards [ho.mem_nhds hx] with y hy
    exact not_not.mp fun hn => bad ⟨y,hy,hn⟩
  have hu := h.analytic.eqOn_zero_of_preconnected_of_eventuallyEq_zero
    h.exterior (sub hx) hz h.outside
  exact r.nonzero ((h.far r.remote).symm.trans hu)

theorem far_fluid (hs : ∀ D ∈ S, D ∈ r.fiber) : r.regionᶜ ⊆ fluid S :=
  fun _ hx _ hd hy => hx ((field_spec (hs _ hd)).confined hy)

theorem far_sea (hs : ∀ D ∈ S, D ∈ r.fiber) : r.regionᶜ ⊆ sea r.anchor S :=
  r.far_conn.subset_connectedComponentIn r.remote (far_fluid hs)

theorem closed_family (hs : ∀ D ∈ S, D ∈ r.fiber) : ∀ D ∈ S, IsClosed D :=
  fun _ hd => (field_spec (hs _ hd)).closed

/-- This applies to *any* matching solid with the joint exterior in its
fluid. It need not itself be a member of the finite subfamily. -/
theorem zero_frontier (hs : ∀ D ∈ S, D ∈ r.fiber)
    (h : r.Match K u) (sub : sea r.anchor S ⊆ Kᶜ)
    (hx : x ∈ frontier (sea r.anchor S)) : u x = 0 := by
  obtain ⟨J,hj,hxj⟩ := occupied_frontier (closed_family hs) hx
  have j := field_spec (hs J hj)
  have he := h.agree j sea_conn (far_sea hs r.remote) sub (fun _ hy => sea_sub hy J hj)
  exact (he (frontier_subset_closure hx)).trans (j.zero x hxj)

/-- The replacement agrees with a valid pair on a neighborhood of each
point. This gives the analytic, boundary and local-rule requirements. -/
theorem match_of_local (hconf : K ⊆ r.region) (hc : IsPreconnected Kᶜ)
    (h : ∀ x, ∃ D u, r.Match D u ∧
      ∀ᶠ y in 𝓝 x, (y ∈ K ↔ y ∈ D) ∧ v y = u y) : r.Match K v := by
  constructor
  · apply isClosed_iff_frequently.mpr
    intro x hx
    obtain ⟨D,u,hd,he⟩ := h x
    exact he.self_of_nhds.1.mpr (isClosed_iff_frequently.mp hd.closed x
      (hx.mp (he.mono fun _ hy => hy.1.mp)))
  · exact hconf
  · exact hc
  · apply continuous_iff_continuousAt.mpr
    intro x
    obtain ⟨D,u,hd,he⟩ := h x
    exact hd.continuous.continuousAt.congr (he.mono fun _ hy => hy.2.symm)
  · intro x hx
    obtain ⟨D,u,hd,he⟩ := h x
    exact he.self_of_nhds.2.trans (hd.zero x (he.self_of_nhds.1.mp hx))
  · intro x hx
    obtain ⟨D,u,hd,he⟩ := h x
    exact (hd.analytic x (mt he.self_of_nhds.1.mpr hx)).congr (he.mono fun _ hy => hy.2.symm)
  · intro x
    obtain ⟨D,u,hd,he⟩ := h x
    obtain ⟨T,w,ht,hw⟩ := hd.local_rule x
    refine ⟨T,w,ht,?_⟩
    filter_upwards [he,hw] with y ey wy
    exact ⟨ey.1.trans wy.1,ey.2.trans wy.2⟩
  · intro x hx
    obtain ⟨D,u,hd,he⟩ := h x
    exact he.self_of_nhds.2.trans (hd.far hx)

end Data

def replace (B J D : Set X) : Set X := (D \ B) ∪ (J ∩ B)

variable {D J B O : Set X} {x a q : X}

omit [NormedAddCommGroup X] [NormedSpace ℝ X] in
theorem replace_sub (hb : B ⊆ D) : replace B J D ⊆ D := by
  rintro _ (⟨hd,_⟩|⟨_,hb'⟩)
  · exact hd
  · exact hb hb'

omit [NormedAddCommGroup X] [NormedSpace ℝ X] in
theorem replace_inj (hb : B ⊆ D) (hb' : B ⊆ O) (he : replace B J D = replace B J O) :
    D = O := by
  have recover (D : Set X) (h : B ⊆ D) : replace B J D ∪ B = D := by
    refine Subset.antisymm (union_subset (replace_sub h) h) ?_
    intro y hy
    by_cases h' : y ∈ B
    · exact Or.inr h'
    · exact Or.inl (Or.inl ⟨hy,h'⟩)
  rw [← recover D hb,he,recover O hb']

omit [NormedAddCommGroup X] [NormedSpace ℝ X] in
theorem replace_free (hx : x ∈ B) (hj : x ∉ J) : x ∉ replace B J D := by
  rintro (⟨_,hn⟩|⟨h,_⟩)
  · exact hn hx
  · exact hj h

/-- Old fluid is connected. Every newly opened point lies in the same
component: within the connected fluid of J the component, together with
the outside of B, is both open and relatively closed. -/
theorem replace_connected (hd : Shape D) (hj : IsPreconnected Jᶜ) (hjc : IsClosed J)
    (ha : a ∉ D) (ha' : a ∉ J) (hq : q ∈ D) (he : connectedComponentIn D q = B) :
    IsPreconnected (replace B J D)ᶜ := by
  have hb : B ⊆ D := he ▸ connectedComponentIn_subset D q
  have hbc : IsClosed B := he ▸ closed_piece hd.closed hq
  have halo : B ⊆ interior (B ∪ Dᶜ) := by
    intro y hy
    subst B
    apply mem_interior_iff_mem_nhds.mpr
    filter_upwards [piece_near hd hy] with z hz
    exact or_iff_not_imp_right.mpr fun h => hz (not_not.mp h)
  have hclosed : IsClosed (D \ B) := by
    apply isClosed_iff_frequently.mpr
    intro x hx
    refine ⟨isClosed_iff_frequently.mp hd.closed x (hx.mono fun _ h => h.1),?_⟩
    intro hxb
    obtain ⟨y,⟨hyD,hyB⟩,hy⟩ := (hx.and_eventually
      (mem_interior_iff_mem_nhds.mp (halo hxb))).exists
    exact hyB (hy.resolve_right fun hn => hn hyD)
  have openK : IsOpen (replace B J D)ᶜ := by
    exact (hclosed.union (hjc.inter hbc)).isOpen_compl
  let U := connectedComponentIn (replace B J D)ᶜ a
  have op : IsOpen U := openK.connectedComponentIn
  have old : Dᶜ ⊆ U := hd.exterior.subset_connectedComponentIn ha (compl_subset_compl.mpr (replace_sub hb))
  have new : Jᶜ ⊆ U ∪ Bᶜ := by
    apply hj.subset_of_closure_inter_subset (op.union hbc.isOpen_compl) ⟨a,ha',Or.inl (old ha)⟩
    rintro y ⟨hy,hyJ⟩
    by_cases hyb : y ∈ B
    · left
      have yk : y ∈ (replace B J D)ᶜ := replace_free hyb hyJ
      have yc : y ∈ closure U := by
        rw [closure_union] at hy
        rcases hy with hy|hy
        · exact hy
        have hw : y ∈ frontier B := by
          rw [frontier_eq_closure_inter_closure]
          exact ⟨subset_closure hyb,hy⟩
        have hw' := piece_frontier_sub hd hq (he.symm ▸ hw)
        rw [frontier_eq_closure_inter_closure] at hw'
        exact closure_mono old hw'.2
      obtain ⟨z,hz,hz'⟩ := mem_closure_iff_nhds.mp yc _
        (connectedComponentIn_mem_nhds (openK.mem_nhds yk))
      unfold U at *
      rw [connectedComponentIn_eq hz', ← connectedComponentIn_eq hz]
      exact mem_connectedComponentIn yk
    · exact Or.inr hyb
  have cov : (replace B J D)ᶜ ⊆ U := by
    intro y hy
    by_cases hyb : y ∈ B
    · exact (new (show y ∉ J from fun h => hy (Or.inr ⟨h,hyb⟩))).resolve_right (fun h => h hyb)
    · exact old (show y ∉ D from fun h => hy (Or.inl ⟨h,hyb⟩))
  rw [Subset.antisymm cov (connectedComponentIn_subset _ _)]
  exact isPreconnected_connectedComponentIn

/-- Pasting the two fields gives a genuine matching solid if the joint
exterior contains an outside collar of B. -/
theorem Data.replacement {r : Data X} (hd : D ∈ r.fiber) (hj : J ∈ r.fiber)
    (shape : Shape D) (hq : q ∈ D) (he : connectedComponentIn D q = B)
    (collar : B ⊆ interior (B ∪ sea r.anchor {D,J})) :
    replace B J D ∈ r.fiber := by
  have d := Data.field_spec hd
  have j := Data.field_spec hj
  have hb : B ⊆ D := he ▸ connectedComponentIn_subset D q
  have hc : IsClosed B := he ▸ closed_piece shape.closed hq
  have hag : EqOn (r.field D) (r.field J) (closure (sea r.anchor {D,J})) := by
    have hf : r.anchor ∈ fluid {D,J} := by
      intro T ht
      simp only [Finset.mem_insert, Finset.mem_singleton] at ht
      rcases ht with rfl | rfl
      · exact d.outside
      · exact j.outside
    exact d.agree j sea_conn (sea_anchor hf) (fun _ h => sea_sub h D (by simp))
      (fun _ h => sea_sub h J (by simp))
  refine ⟨B.piecewise (r.field J) (r.field D),
    Data.match_of_local ((replace_sub hb).trans d.confined)
      (replace_connected shape j.exterior j.closed d.outside j.outside hq he) ?_⟩
  intro x
  by_cases hx : x ∈ B
  · refine ⟨J,_,j,?_⟩
    filter_upwards [mem_interior_iff_mem_nhds.mp (collar hx)] with y hy
    by_cases hb' : y ∈ B
    · simp [replace,hb',Set.piecewise]
    · have hy' := hy.resolve_left hb'
      have hd' := sea_sub hy' D (by simp)
      have hj' := sea_sub hy' J (by simp)
      simp [replace,hb',hd',hj',Set.piecewise,hag (subset_closure hy')]
  · refine ⟨D,_,d,?_⟩
    filter_upwards [hc.isOpen_compl.mem_nhds hx] with y hy
    have hy' : y ∉ B := hy
    simp [replace,hy',Set.piecewise]

end Schiffer.FiniteList
