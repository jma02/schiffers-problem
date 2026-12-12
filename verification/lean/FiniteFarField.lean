import Scattering
import FiniteList
import OneWaveExterior

/-!
# From one measured pattern to the common far exterior

One reference field gives one compact ball for every possible rival.
Agreement near infinity for a pair may start arbitrarily far from that
ball. Analytic continuation and the zero wall condition bring agreement
all the way in. No uniform Rellich radius is assumed.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

open FiniteList
namespace Wave

variable {p : Wave E} {D J : Set E} {u v : E → ℂ}

/-- The equation and the regular wall are local conditions. -/
def site (p : Wave E) (x : E) (D : Set E) (u : E → ℂ) : Prop :=
  (x ∈ D → x ∈ closure (interior D)) ∧ (x ∈ frontier D → DiniAt D x) ∧
    (x ∉ D → laplacian u x = -(p.k^2) • u x)

theorem site_congr {x : E} (hh : p.site x J v)
    (h : ∀ᶠ y in 𝓝 x, (y ∈ D ↔ y ∈ J) ∧ u y = v y) : p.site x D u := by
  have hs : D =ᶠ[𝓝 x] J := h.mono fun _ he => propext he.1
  have hx := h.self_of_nhds.1
  have hi : ∀ᶠ y in 𝓝 x, y ∈ interior D ↔ y ∈ interior J :=
    hs.eventually_nhds.mono fun _ hy => EventuallyEq.mem_interior_iff hy
  refine ⟨?_,?_,?_⟩
  · intro hd
    exact mem_closure_iff_frequently.mpr
      ((mem_closure_iff_frequently.mp (hh.1 (hx.mp hd))).mp (hi.mono fun _ e => e.mpr))
  · intro hw
    have hcl : x ∈ closure J := mem_closure_iff_frequently.mpr
      ((mem_closure_iff_frequently.mp hw.1).mp (h.mono fun _ e => e.1.mp))
    obtain ⟨g,hg,hz,hn,he,hmod⟩ := hh.2.1 ⟨hcl,mt hi.self_of_nhds.mpr hw.2⟩
    refine ⟨g,hg,hz,hn,?_,hmod⟩
    filter_upwards [h,he] with y hy hy' using hy.1.trans hy'
  · intro hd
    have eq : u =ᶠ[𝓝 x] v := h.mono fun _ e => e.2
    have he : laplacian u x = laplacian v x := by
      simp only [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,
        (eq.iteratedFDeriv ℝ 2).self_of_nhds]
    rw [he,hh.2.2 (mt hx.mpr hd),eq.self_of_nhds]

/-- The exterior of one closed ball is preconnected in dimension at least two. -/
theorem outside_ball (hn : 2 ≤ Module.finrank ℝ E) {R : ℝ} (hr : 0 < R) :
    IsPreconnected (closedBall (0 : E) R)ᶜ := by
  have h := OneWaveExterior.isPathConnected_compl_biUnion ({()} : Finset Unit)
    (fun _ => closedBall (0 : E) R) (Module.one_lt_rank_of_one_lt_finrank hn)
    (fun _ _ => isCompact_closedBall _ _) (fun _ _ => convex_closedBall _ _)
    (fun _ _ => ⟨0, ball_subset_interior_closedBall (mem_ball_self hr)⟩)
    (by intro i _ j _ h; exact (h (Subsingleton.elim _ _)).elim)
  simpa [iInter_const] using h.isConnected.isPreconnected

/-- An arbitrary nonvanishing open region reached from infinity contains
no rival wall. This is the first-contact argument, with no path choice. -/
theorem Solves.extend_agreement {O : Set E} (h : p.Solves D u) (j : p.Solves J v)
    (hj : IsClosed J) (ho : IsOpen O) (hc : IsPreconnected O) (hd : O ⊆ Dᶜ)
    (hn : ∀ x ∈ O, u x ≠ 0) {a : E} (ha : a ∈ O) (haj : a ∉ J)
    (he : u =ᶠ[𝓝 a] v) : O ⊆ Jᶜ ∧ EqOn u v O := by
  let V := connectedComponentIn (O ∩ Jᶜ) a
  have va : a ∈ V := mem_connectedComponentIn ⟨ha,haj⟩
  have vs : V ⊆ O ∩ Jᶜ := connectedComponentIn_subset _ _
  have op := ho.inter hj.isOpen_compl
  have eq := (h.analytic.mono (vs.trans (inter_subset_left.trans hd))).eqOn_of_preconnected_of_eventuallyEq
    (j.analytic.mono (vs.trans inter_subset_right)) isPreconnected_connectedComponentIn va he
  have sub : O ⊆ V := by
    apply hc.subset_of_closure_inter_subset op.connectedComponentIn ⟨a,ha,va⟩
    rintro y ⟨hy,hyo⟩
    have hyj : y ∉ J := fun h' => hn y hyo ((eq.closure h.continuous j.continuous hy).trans (j.zero y h'))
    have hy' : y ∈ O ∩ Jᶜ := ⟨hyo,hyj⟩
    obtain ⟨z,hz,hz'⟩ := mem_closure_iff_nhds.mp hy _
      (connectedComponentIn_mem_nhds (op.mem_nhds hy'))
    unfold V at *
    rw [connectedComponentIn_eq hz',← connectedComponentIn_eq hz]
    exact mem_connectedComponentIn hy'
  exact ⟨sub.trans (vs.trans inter_subset_right),eq.mono sub⟩

/-- Shrink a possibly pair-dependent far-field agreement region to the
fixed complement of K. -/
theorem Solves.confine [NoncompactSpace E] {K : Set E}
    (h : p.Solves D u) (j : p.Solves J v) (hj : IsCompact J)
    (hc : IsCompact K) (hK : IsPreconnected Kᶜ) (hd : D ⊆ K)
    (hn : ∀ x ∉ K, u x ≠ 0) (he : u =ᶠ[cocompact E] v) :
    J ⊆ K ∧ EqOn v u Kᶜ := by
  obtain ⟨L,hl,hs⟩ := mem_cocompact.mp he
  obtain ⟨a,ha,haj,hal⟩ := (show ∀ᶠ x in cocompact E, x ∈ Kᶜ ∧ x ∈ Jᶜ ∧ x ∈ Lᶜ from
    inter_mem hc.compl_mem_cocompact (inter_mem hj.compl_mem_cocompact hl.compl_mem_cocompact)).exists
  have hlocal : u =ᶠ[𝓝 a] v := by
    filter_upwards [hl.isClosed.isOpen_compl.mem_nhds hal] with y hy using hs hy
  have h' := h.extend_agreement j hj.isClosed hc.isClosed.isOpen_compl hK
    (compl_subset_compl.mpr hd) hn ha haj hlocal
  exact ⟨compl_subset_compl.mp h'.1,h'.2.symm⟩

theorem Solves.control_ball (h : p.Solves D u) (hd : IsCompact D) :
    ∃ R > 0, D ⊆ closedBall (0 : E) R ∧ ∀ x ∉ closedBall (0 : E) R, u x ≠ 0 := by
  obtain ⟨K,hk,hs⟩ := mem_cocompact.mp h.far.nonzero
  obtain ⟨r,hr⟩ := (hd.union hk).isBounded.subset_closedBall (0 : E)
  have hK := hr.trans (closedBall_subset_closedBall (le_max_left r 1))
  exact ⟨_,lt_of_lt_of_le zero_lt_one (le_max_right r 1),
    subset_union_left.trans hK,fun _ hx => hs (fun h' => hx (hK (Or.inr h')))⟩

/-- No empty material can match an attainable nonempty scatterer once the
entire outgoing uniqueness and Rellich inputs are supplied. -/
theorem Solves.exclude_empty (h : p.Solves D u) (hd : Solid D) (hD : D.Nonempty)
    (rel : p.Rellich) (free : p.FreeSpace) (hv : p.Solves ∅ v) : False := by
  haveI : Nontrivial E := ⟨p.d,0,fun e => by simpa [e] using p.unit⟩
  have hs : Solid (∅ : Set E) := by
    refine ⟨isCompact_empty,empty_subset _,?_,?_⟩
    · simpa using (isPreconnected_univ : IsPreconnected (Set.univ : Set E))
    · simp
  obtain ⟨L,hl,hl'⟩ := mem_cocompact.mp (rel _ _ _ _ hd hs h hv)
  obtain ⟨a,ha⟩ := nonempty_compl.mpr (hl.union hd.compact).ne_univ
  have he : u =ᶠ[𝓝 a] v := by
    filter_upwards [(hl.union hd.compact).isClosed.isOpen_compl.mem_nhds ha] with y hy
    exact hl' fun hy' => hy (Or.inl hy')
  have eq := h.analytic.eqOn_of_preconnected_of_eventuallyEq
    (hv.analytic.mono (compl_subset_compl.mpr (empty_subset _))) hd.exterior
    (show a ∈ Dᶜ from fun h' => ha (Or.inr h')) he
  have hw : (frontier D).Nonempty := by
    exact nonempty_frontier_iff.mpr ⟨hD,hd.compact.ne_univ⟩
  obtain ⟨x,hx⟩ := hw
  have eqx := eq.closure h.continuous hv.continuous
    (show x ∈ closure Dᶜ from by rw [frontier_eq_closure_inter_closure] at hx; exact hx.2)
  rw [h.zero x (hd.compact.isClosed.frontier_subset hx),free _ hv] at eqx
  have := p.norm_plane x
  simp [← eqx] at this

/-- Physical candidates and the matching extensions are equivalent for
one fixed exterior datum. The ball is chosen once from a reference field. -/
theorem reduction (hn : 2 ≤ Module.finrank ℝ E) (hne : p.candidates.Nonempty)
    (rel : p.Rellich) (free : p.FreeSpace) :
    ∃ r : Data E, IsCompact r.region ∧ (∀ x ∉ r.region, r.profile x ≠ 0) ∧
      ∀ J v, r.Match J v ↔ J.Nonempty ∧ Solid J ∧ p.Solves J v := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  obtain ⟨D,hD,hd,u,h⟩ := hne
  obtain ⟨R,hr,hsub,hfar⟩ := h.control_ball hd.compact
  let K := closedBall (0:E) R
  have hc : IsCompact K := isCompact_closedBall _ _
  have hk : IsPreconnected Kᶜ := outside_ball hn hr
  obtain ⟨a,ha⟩ := nonempty_compl.mpr hc.ne_univ
  let r : Data E := ⟨K,hc.isClosed,hk,a,ha,u,hfar a ha,p.site⟩
  refine ⟨r,hc,hfar,fun J v => ⟨?_,?_⟩⟩
  · intro hj
    have hs (x : E) : p.site x J v := by
      obtain ⟨T,w,ht,he⟩ := hj.local_rule x
      exact site_congr ht he
    have hjc : IsCompact J := hc.of_isClosed_subset hj.closed hj.confined
    have hj' : Solid J :=
      ⟨hjc,fun x => (hs x).1,hj.exterior,fun x => (hs x).2.1⟩
    have he : u =ᶠ[cocompact E] v := by
      filter_upwards [hc.compl_mem_cocompact] with x hx using (hj.far hx).symm
    have hv : p.Solves J v := ⟨hj.continuous,hj.zero,hj.analytic,
      fun x => (hs x).2.2,h.far.congr he⟩
    refine ⟨?_,hj',hv⟩
    by_contra h0
    rw [not_nonempty_iff_eq_empty.mp h0] at hv
    exact h.exclude_empty hd hD rel free hv
  · rintro ⟨_,hj,hv⟩
    obtain ⟨hJ,he⟩ := h.confine hv hj.compact hc hk hsub hfar (rel _ _ _ _ hd hj h hv)
    refine ⟨hj.compact.isClosed,hJ,hj.exterior,hv.continuous,hv.zero,hv.analytic,?_,he⟩
    intro x
    have siteJ : p.site x J v := ⟨fun hx => hj.regular hx,hj.wall x,hv.pde x⟩
    exact ⟨J,v,siteJ,Eventually.of_forall fun _ => ⟨Iff.rfl,rfl⟩⟩

end Wave
end Schiffer
