import OneWaveManyOrder
import OneWaveScaledMask
import OneWaveScale
import WaveOpenObstacle

/-! # Independent fillings with one physical far field -/

open Set Metric Topology Filter Schiffer InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry

private theorem frontier_union_piece {ι : Type*} [Finite ι] {C : ι → Set ℂ}
    (hc : ∀ i, IsClosed (C i)) {x : ℂ} (hx : x ∈ frontier (⋃ i, C i)) :
    ∃ i, x ∈ frontier (C i) := by
  obtain ⟨i,hi⟩ := mem_iUnion.mp ((isClosed_iUnion_of_finite hc).frontier_subset hx)
  exact ⟨i,subset_closure hi,fun h => hx.2 (interior_mono (subset_iUnion C i) h)⟩

private theorem Body.regular {D : Set ℂ} (body : Body D) : closure (interior D) = D := by
  have solid := body.solid_walls.1
  exact subset_antisymm (closure_minimal interior_subset solid.compact.isClosed) solid.regular

private theorem Body.openObstacle {D : Set ℂ} (body : Body D) (ne : D.Nonempty) :
    OpenObstacle (interior D) := by
  obtain ⟨solid,wall⟩ := body.solid_walls
  have reg := body.regular
  have front : frontier (interior D) = frontier D := by
    simp only [frontier,reg,interior_interior,solid.compact.isClosed.closure_eq]
  have hne : (interior D).Nonempty := by
    by_contra! hempty
    rw [hempty,closure_empty] at reg
    exact ne.ne_empty reg.symm
  refine ⟨isOpen_interior,hne,solid.compact.isBounded.subset interior_subset,?_,?_⟩
  · rw [reg]
    exact ⟨nonempty_compl.mpr solid.compact.ne_univ,solid.exterior⟩
  · intro x hx
    exact ((wall x (front ▸ hx)).c2At).interior

/-- One common classical field for the choices, and no other match
contained in the largest one. Other matches can extend outside it. -/
def CompleteBelow (p : Wave ℂ) (q : ℕ) : Prop :=
  ∃ (U : Set (Fin q) ↪o Set ℂ) (u : ℂ → ℂ),
    (∀ t, OpenObstacle (U t) ∧ p.ClassicalField (closure (U t)) u ∧
      ∀ x ∈ frontier (closure (U t)), AnalyticWall (closure (U t)) x) ∧
    Wave.Exhausted p U u

/-- A classical exterior field can use any representative agreeing on the closed fluid. -/
private theorem classicalField_of_eqOn {p : Wave ℂ} {D : Set ℂ} {u v : ℂ → ℂ}
    (compact : IsCompact D) (sol : p.Solves D u) (exp : p.FarExpansion u)
    (eq : EqOn v u (closure Dᶜ)) : p.ClassicalField D v := by
  have localEq (x : ℂ) (hx : x ∈ Dᶜ) : v =ᶠ[𝓝 x] u :=
    mem_of_superset (compact.isClosed.isOpen_compl.mem_nhds hx) (fun _ hy => eq (subset_closure hy))
  have farEq : u =ᶠ[cocompact ℂ] v :=
    mem_of_superset compact.compl_mem_cocompact (fun _ hx => (eq (subset_closure hx)).symm)
  refine ⟨sol.continuous.continuousOn.congr eq,
    fun x hx => ((sol.analytic x hx).congr (localEq x hx).symm).contDiffAt.contDiffWithinAt,
    ?_, ?_, (sol.far.congr farEq).outgoing, exp.congr farEq⟩
  · intro x hx
    have outside : x ∈ closure Dᶜ := ((frontier_eq_closure_inter_closure (s := D)) ▸ hx).2
    exact (eq outside).trans (sol.zero x (compact.isClosed.frontier_subset hx))
  · intro x hx
    rw [(laplacian_congr_nhds (localEq x hx)).self_of_nhds, sol.pde x hx,
      (localEq x hx).self_of_nhds]

/-- Retain the selected material and the physical field after dilation. -/
theorem many_open_common_geometry_scaled {q : ℕ} (hq : 0 < q) (a : ℝ) {L : ℝ} (S : Configuration L)
    (A B : Fin q → Set ℂ) (inner : ∀ i, Piece (A i)) (outer : ∀ i, Piece (B i))
    (strict : ∀ i, A i ⊂ B i) (inside : ∀ i, B i ⊆ closedBall 0 L)
    (sep : Pairwise fun i j => Disjoint (B i) (B j))
    (s : Fin q → ℂ) (incl : ∀ i, A i ⊆ interior (B i))
    (narrow : ∀ i, A i ⊆ closedBall (s i) 1)
    (conn : ∀ i, IsPreconnected (wallGap (A i) (B i)))
    (w : ℂ → ℂ) (emit : Emitted ((⋃ i, A i) ∪ disksOf S) w)
    (zero : ∀ i z, z ∈ frontier (A i) ∨ z ∈ frontier (B i) → (incidentPhase a + w) z = 0)
    (clear : ∀ i z, z ∈ wallGap (A i) (B i) → (incidentPhase a + w) z ≠ 0)
    (aux : ∀ d ∈ S.val, ∀ z, dist z d.center = d.radius → (incidentPhase a + w) z = 0)
    (k : ℝ) (hk : 0 < k) :
    ∃ (F : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      (∀ t, closure (U t) = (Scale.dilation k hk) ⁻¹' material S (⋃ i, if i ∈ t then B i else A i)) ∧
      (∀ t, OpenObstacle (U t) ∧ (Scale.wave (experiment a F) k hk).ClassicalField (closure (U t))
          ((incidentPhase a + w) ∘ Scale.dilation k hk) ∧
        ∀ x ∈ frontier (closure (U t)), AnalyticWall (closure (U t)) x) ∧
      Wave.Exhausted (Scale.wave (experiment a F) k hk) U ((incidentPhase a + w) ∘ Scale.dilation k hk) ∧
      Wave.CompactExhausted (Scale.wave (experiment a F) k hk) U
        ((incidentPhase a + w) ∘ Scale.dilation k hk) := by
  classical
  let select (b : Set (Fin q)) (i : Fin q) := if i ∈ b then B i else A i
  let D (b : Set (Fin q)) := material S (⋃ i, select b i)
  let small := material S (⋃ i, A i)
  have between (b : Set (Fin q)) (i : Fin q) :
      A i ⊆ select b i ∧ select b i ⊆ B i := by
    dsimp only [select]
    split <;> simp [((strict i).1)]
  have selected (b : Set (Fin q)) (i : Fin q) : Piece (select b i) := by
    dsimp only [select]
    split
    · exact outer i
    · exact inner i
  have bodies (b : Set (Fin q)) : Body (D b) :=
    (Body.iUnion (fun i => ofPiece (selected b i))
      (fun i j h => (sep h).mono (between b i).2 (between b j).2)).material S
        (iUnion_subset fun i => (between b i).2.trans (inside i))
  have base : Body small :=
    (Body.iUnion (fun i => ofPiece (inner i))
      (fun i j h => (sep h).mono (strict i).1 (strict j).1)).material S
        (iUnion_subset fun i => (strict i).1.trans (inside i))
  have small_ne : small.Nonempty := ((inner ⟨0,hq⟩).inside.mono interior_subset).mono
    ((subset_iUnion A _).trans subset_union_left)
  have sub (b : Set (Fin q)) : small ⊆ D b :=
    union_subset_union (iUnion_mono fun i => (between b i).1) (Subset.refl _)
  have basezero (z : ℂ) (hz : z ∈ frontier small) : (incidentPhase a + w) z = 0 := by
    rcases material_frontier S _ hz with hz' | ⟨d,hd,hz'⟩
    · obtain ⟨i,hi⟩ := frontier_union_piece (fun i => (inner i).compact.isClosed) hz'
      exact zero i z (Or.inl hi)
    · exact aux d hd z hz'
  obtain ⟨F,sol,exp⟩ := emit.solve a base.solid_walls.1.compact basezero
  let e := Scale.dilation k hk
  have geo (b : Set (Fin q)) : Body (e ⁻¹' D b) := (bodies b).linear_preimage e
  let p := Scale.wave (experiment a F) k hk
  let u := (incidentPhase a + w) ∘ e
  have basegeo := base.linear_preimage e
  have initial : p.ClassicalField (e ⁻¹' small) u := by
    apply classicalField_of_eqOn basegeo.solid_walls.1.compact
      (Scale.solves_scale sol hk) (Scale.expansion_scale exp hk)
    intro x hx
    have hx' : e x ∈ closure smallᶜ := by
      change x ∈ e.toHomeomorph ⁻¹' closure smallᶜ
      rwa [e.toHomeomorph.preimage_closure]
    rw [closure_eq_self_union_frontier,frontier_compl] at hx'
    change (incidentPhase a + w) (e x) = smallᶜ.indicator (incidentPhase a + w) (e x)
    rcases hx' with he | he
    · rw [indicator_of_mem he]
    · simp only [indicator, basezero _ he, ite_self]
  let Y := scaledChoiceOrder S A B inner outer strict inside sep k hk
  have matchAll (b : Set (Fin q)) :
      OpenObstacle (Y b) ∧ p.ClassicalField (closure (Y b)) u ∧
        ∀ x ∈ frontier (closure (Y b)), AnalyticWall (closure (Y b)) x := by
    have vanish (z : ℂ) (hz : z ∈ frontier (D b)) : (incidentPhase a + w) z = 0 := by
      rcases material_frontier S _ hz with hlocal | ⟨d,hd,hwall⟩
      · obtain ⟨i,hi⟩ := frontier_union_piece (fun i => (selected b i).compact.isClosed) hlocal
        apply zero i z
        dsimp only [select] at hi
        split at hi
        · exact Or.inr hi
        · exact Or.inl hi
      · exact aux d hd z hwall
    have out : (e ⁻¹' D b)ᶜ ⊆ (e ⁻¹' small)ᶜ :=
      compl_subset_compl.mpr (preimage_mono (sub b))
    refine ⟨(geo b).openObstacle (e.surjective.nonempty_preimage.mpr (small_ne.mono (sub b))),?_⟩
    have cl : closure (Y b) = e ⁻¹' D b := (geo b).regular
    rw [cl]
    refine ⟨⟨initial.continuous.mono (closure_mono out),initial.regular.mono out,?_,
      fun x hx => initial.helmholtz x (out hx),initial.outgoing,initial.expansion⟩,
      (geo b).solid_walls.2⟩
    intro x hx
    change x ∈ frontier (e.toHomeomorph ⁻¹' D b) at hx
    rw [← e.toHomeomorph.preimage_frontier] at hx
    exact vanish _ hx
  refine ⟨F,Y,fun t => (geo t).regular,matchAll,?_⟩
  refine scaled_exhaust S A B s inner outer incl inside sep narrow conn k hk p
    (by simp [p,Scale.wave,experiment]) u (fun b => ⟨(matchAll b).1,u,(matchAll b).2.1⟩)
    (fun t => (matchAll t).2.1) ?_
  intro i x hx
  exact clear i (e x) hx

/-- The indexed obstacles use the same field even on the unfilled
shells. This gives the information needed to classify smaller rivals. -/
theorem many_open_common_order {q : ℕ} (hq : 0 < q) (a : ℝ) {L : ℝ} (S : Configuration L)
    (A B : Fin q → Set ℂ) (inner : ∀ i, Piece (A i)) (outer : ∀ i, Piece (B i))
    (strict : ∀ i, A i ⊂ B i) (inside : ∀ i, B i ⊆ closedBall 0 L)
    (sep : Pairwise fun i j => Disjoint (B i) (B j))
    (s : Fin q → ℂ) (incl : ∀ i, A i ⊆ interior (B i))
    (narrow : ∀ i, A i ⊆ closedBall (s i) 1)
    (conn : ∀ i, IsPreconnected (wallGap (A i) (B i)))
    (w : ℂ → ℂ) (emit : Emitted ((⋃ i, A i) ∪ disksOf S) w)
    (zero : ∀ i z, z ∈ frontier (A i) ∨ z ∈ frontier (B i) → (incidentPhase a + w) z = 0)
    (clear : ∀ i z, z ∈ wallGap (A i) (B i) → (incidentPhase a + w) z ≠ 0)
    (aux : ∀ d ∈ S.val, ∀ z, dist z d.center = d.radius → (incidentPhase a + w) z = 0)
    (k : ℝ) (hk : 0 < k) :
    ∃ F, CompleteBelow (Scale.wave (experiment a F) k hk) q := by
  obtain ⟨F, U, _, matchAll, exhaust, _⟩ := many_open_common_geometry_scaled hq a S A B inner outer
    strict inside sep s incl narrow conn w emit zero clear aux k hk
  exact ⟨F, U, _, matchAll, exhaust⟩

end OneWave.Many
