import OneWaveManyOrder
import OneWaveAssembly
import OneWaveScale
import WaveOpenObstacle

/-! # Independent fillings with one physical far field -/

open Set Metric Topology Filter Schiffer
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

/-- The indexed obstacles are actual open sets. Every bit vector solves the same experiment. -/
theorem many_open_common_order {q : ℕ} (hq : 0 < q) (a : ℝ) {L : ℝ} (S : Configuration L)
    (A B : Fin q → Set ℂ) (inner : ∀ i, Piece (A i)) (outer : ∀ i, Piece (B i))
    (strict : ∀ i, A i ⊂ B i) (inside : ∀ i, B i ⊆ closedBall 0 L)
    (sep : Pairwise fun i j => Disjoint (B i) (B j))
    (w : ℂ → ℂ) (emit : Emitted ((⋃ i, A i) ∪ disksOf S) w)
    (zero : ∀ i z, z ∈ frontier (A i) ∨ z ∈ frontier (B i) → (incidentPhase a + w) z = 0)
    (aux : ∀ d ∈ S.val, ∀ z, dist z d.center = d.radius → (incidentPhase a + w) z = 0)
    (k : ℝ) (hk : 0 < k) :
    ∃ (F : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      ∀ t, U t ∈ (Scale.wave (experiment a F) k hk).openList := by
  classical
  let select (b : Fin q → Bool) (i : Fin q) := if b i then B i else A i
  let D (b : Fin q → Bool) := material S (⋃ i, select b i)
  let small := material S (⋃ i, A i)
  have between (b : Fin q → Bool) (i : Fin q) :
      A i ⊆ select b i ∧ select b i ⊆ B i := by
    dsimp only [select]
    split <;> simp [((strict i).1)]
  have selected (b : Fin q → Bool) (i : Fin q) : Piece (select b i) := by
    dsimp only [select]
    split
    · exact outer i
    · exact inner i
  have bodies (b : Fin q → Bool) : Body (D b) :=
    (Body.iUnion (fun i => ofPiece (selected b i))
      (fun i j h => (sep h).mono (between b i).2 (between b j).2)).material S
        (iUnion_subset fun i => (between b i).2.trans (inside i))
  have base : Body small :=
    (Body.iUnion (fun i => ofPiece (inner i))
      (fun i j h => (sep h).mono (strict i).1 (strict j).1)).material S
        (iUnion_subset fun i => (strict i).1.trans (inside i))
  have small_ne : small.Nonempty := ((inner ⟨0,hq⟩).inside.mono interior_subset).mono
    ((subset_iUnion A _).trans subset_union_left)
  have sub (b : Fin q → Bool) : small ⊆ D b :=
    union_subset_union (iUnion_mono fun i => (between b i).1) (Subset.refl _)
  have basezero (z : ℂ) (hz : z ∈ frontier small) : (incidentPhase a + w) z = 0 := by
    rcases material_frontier S _ hz with hz' | ⟨d,hd,hz'⟩
    · obtain ⟨i,hi⟩ := frontier_union_piece (fun i => (inner i).compact.isClosed) hz'
      exact zero i z (Or.inl hi)
    · exact aux d hd z hz'
  obtain ⟨F,sol,exp⟩ := emit.solve a base.solid_walls.1.compact basezero
  let e := Scale.dilation k hk
  let U (b : Fin q → Bool) := interior (e ⁻¹' D b)
  have geo (b : Fin q → Bool) : Body (e ⁻¹' D b) := (bodies b).linear_preimage e
  have matchAll (b : Fin q → Bool) : U b ∈ (Scale.wave (experiment a F) k hk).openList := by
    let t := smallᶜ.indicator (incidentPhase a + w)
    have hc := (bodies b).solid_walls.1.compact
    have vanish (z : ℂ) (hz : z ∈ frontier (D b)) : t z = 0 := by
      have hz' : (incidentPhase a + w) z = 0 := by
        rcases material_frontier S _ hz with hlocal | ⟨d,hd,hwall⟩
        · obtain ⟨i,hi⟩ := frontier_union_piece (fun i => (selected b i).compact.isClosed) hlocal
          apply zero i z
          dsimp only [select] at hi
          split at hi
          · exact Or.inr hi
          · exact Or.inl hi
        · exact aux d hd z hwall
      simp only [t,indicator,hz',ite_self]
    have fill := sol.fill hc (sub b) vanish
    have exp' := exp.congr (mem_of_superset hc.compl_mem_cocompact
      (fun _ hx => (indicator_of_mem hx t).symm))
    have scaled := Scale.solves_scale fill hk
    have rate := Scale.expansion_scale exp' hk
    refine ⟨(geo b).openObstacle (e.surjective.nonempty_preimage.mpr (small_ne.mono (sub b))),
      ((D b)ᶜ.indicator t) ∘ e,?_⟩
    change (Scale.wave (experiment a F) k hk).ClassicalField (closure (interior (e ⁻¹' D b))) _
    rw [(geo b).regular]
    exact scaled.classicalField (geo b).solid_walls.1.compact.isClosed rate
  refine ⟨F, scaledChoiceOrder S A B inner outer strict inside sep k hk, fun t => ?_⟩
  change scaledChoice S A B k hk t ∈ _
  simpa only [scaledChoice, U, D, select, e, decide_eq_true_eq] using
    matchAll (fun i => decide (i ∈ t))

end OneWave.Many
