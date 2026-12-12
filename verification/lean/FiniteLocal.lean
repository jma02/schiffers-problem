import FiniteTheorem

/-!
# Requiring a particular class of boundary charts

Finiteness passes to any subfamily. The two witness statements say more,
as their witnesses must still lie in the chosen class. We verify this for
any class specified locally at the wall, including C².
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric
open scoped Classical RealInnerProductSpace
noncomputable section

namespace Schiffer
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- A wall condition depends only on which side is occupied near the point. -/
def IsWallRule {X : Type*} [TopologicalSpace X] (W : Set X → X → Prop) : Prop :=
  ∀ ⦃D J : Set X⦄ ⦃x : X⦄, D =ᶠ[𝓝 x] J → W D x → W J x

namespace FiniteList.Data

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]

def impose (r : Data X) (W : Set X → X → Prop) : Data X :=
  {r with allow := fun x D u => r.allow x D u ∧ (x ∈ frontier D → W D x)}

omit [NormedSpace ℝ X] in
private theorem transfer_frontier {D J : Set X} {x : X} (he : D =ᶠ[𝓝 x] J)
    (hx : x ∈ frontier D) : x ∈ frontier J := by
  refine ⟨?_,mt he.mem_interior_iff.mpr hx.2⟩
  exact mem_closure_iff_frequently.mpr ((mem_closure_iff_frequently.mp hx.1).mp
    (he.mono fun y hy => fun h => (show y ∈ D ↔ y ∈ J from Iff.of_eq hy).mp h))

theorem match_impose {W : Set X → X → Prop} (hw : IsWallRule W)
    {r : Data X} {D : Set X} {u : X → ℂ} :
    (r.impose W).Match D u ↔ r.Match D u ∧ ∀ x ∈ frontier D, W D x := by
  constructor
  · intro h
    refine ⟨⟨h.closed,h.confined,h.exterior,h.continuous,h.zero,h.analytic,?_,h.far⟩,?_⟩
    · intro x
      obtain ⟨T,w,⟨ha,_⟩,ht⟩ := h.local_rule x
      exact ⟨T,w,ha,ht⟩
    · intro x hx
      obtain ⟨T,w,⟨_,ha⟩,ht⟩ := h.local_rule x
      have he : D =ᶠ[𝓝 x] T := ht.mono fun _ hy => propext hy.1
      exact hw he.symm (ha (transfer_frontier he hx))
  · rintro ⟨h,hb⟩
    refine ⟨h.closed,h.confined,h.exterior,h.continuous,h.zero,h.analytic,?_,h.far⟩
    intro x
    obtain ⟨T,w,ha,ht⟩ := h.local_rule x
    have he : D =ᶠ[𝓝 x] T := ht.mono fun _ hy => propext hy.1
    exact ⟨T,w,⟨ha,fun hx => hw he (hb x (transfer_frontier he.symm hx))⟩,ht⟩

end FiniteList.Data

open FiniteList
namespace Wave

/-- The material is compact, equal to the closure of its interior, with
connected exterior. The only wall regularity here is the displayed W. -/
def candidatesWith (p : Wave E) (W : Set E → E → Prop) : Set (Set E) :=
  {D | D.Nonempty ∧ IsCompact D ∧ D ⊆ closure (interior D) ∧ IsPreconnected Dᶜ ∧
    (∀ x ∈ frontier D, W D x) ∧ ∃ u, p.Solves D u}

theorem candidatesWith_subset (p : Wave E) {W : Set E → E → Prop}
    (hd : ∀ D x, W D x → DiniAt D x) : p.candidatesWith W ⊆ p.candidates := by
  rintro D ⟨hne,hc,hr,he,hw,h⟩
  exact ⟨hne,⟨hc,hr,he,fun x hx => hd _ _ (hw _ hx)⟩,h⟩

theorem finite_list_with (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {W : Set E → E → Prop} (hw : IsWallRule W) (hd : ∀ D x, W D x → DiniAt D x) :
    ∃ (u : Set E → E → ℂ) (m : ℕ), (∀ D ∈ p.candidatesWith W, p.Solves D (u D)) ∧
      ListResult (p.candidatesWith W) u m := by
  rcases (p.candidatesWith W).eq_empty_or_nonempty with he | hne
  · rw [he]
    refine ⟨0,0,by simp,?_⟩
    constructor <;> simp [connectedMembers]
  letI : MeasurableSpace E := borel E
  letI : BorelSpace E := ⟨rfl⟩
  obtain ⟨r,eq,hk,hfar,hr,h⟩ :=
    physical_reduction hn p.wallContact (hne.mono (p.candidatesWith_subset hd))
  let s := r.impose W
  have sub : s.fiber ⊆ r.fiber := by
    rintro D ⟨u,hu⟩
    exact ⟨u,((Data.match_impose hw).mp hu).1⟩
  have heq : s.fiber = p.candidatesWith W := by
    ext D
    constructor
    · rintro ⟨u,hu⟩
      obtain ⟨hm,hb⟩ := (Data.match_impose hw).mp hu
      obtain ⟨hD,hs,hh⟩ := h D ⟨u,hm⟩
      exact ⟨hD,hs.compact,hs.regular,hs.exterior,hb,_,hh⟩
    · intro hD
      have hm : D ∈ r.fiber := eq.symm ▸ p.candidatesWith_subset hd hD
      exact ⟨_,(Data.match_impose hw).mpr ⟨Data.field_spec hm,hD.2.2.2.2.1⟩⟩
  have reg : Regular s := ⟨fun _ hx => hr.shape _ (sub hx),
    fun _ hx _ hy => hr.contact _ (sub hx) _ (sub hy)⟩
  have sol (D : Set E) (hD : D ∈ s.fiber) : D.Nonempty ∧ Solid D ∧ p.Solves D (s.field D) := by
    have he : s.field D = r.field D := ((Data.match_impose hw).mp
      (Data.field_spec hD)).1.unique (Data.field_spec (sub hD))
    rw [he]
    exact h D (sub hD)
  rw [← heq]
  exact ⟨_,_,fun D hD => (sol D hD).2.2,physical_finite_list Measure.addHaar reg hn hk hfar sol⟩

/-- The full witness statement when the list itself is restricted to C² walls. -/
theorem finite_list_C2 (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) :
    ∃ (u : Set E → E → ℂ) (m : ℕ), (∀ D ∈ p.candidatesWith C2At, p.Solves D (u D)) ∧
      ListResult (p.candidatesWith C2At) u m := by
  apply p.finite_list_with hn _ (fun _ _ h => h.diniAt)
  rintro D J x he ⟨g,hg,hz,hnz,hw⟩
  refine ⟨g,hg,hz,hnz,?_⟩
  filter_upwards [he,hw] with y hy h
  exact (Iff.of_eq hy.symm).trans h

end Wave
end Schiffer
