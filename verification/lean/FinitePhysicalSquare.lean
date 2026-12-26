import FiniteCrossingBudget
import FiniteComponentOpen

/-!
# Weighted square bounds for the physical one-wave lists

Choose a global inclusion-minimal candidate whose field has the most bounded
chambers among the minima. This single chamber budget controls every finite
subfamily of candidates with at most two components, at every weight.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.Wave
open FiniteList MaterialGraph DegreeGraph

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- The same minimal field supplies the numerical certificate of every
one- or two-component subfamily of a physical comparison family. -/
theorem square_subfamilies (p : Wave E)
    {r : Data E} (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (physical : ∀ D ∈ r.fiber, Solid D ∧ p.Solves D (r.field D))
    (ne : ∀ D ∈ r.fiber, D.Nonempty) (ha : r.fiber.Nonempty) :
    ∃ H, Minimal (· ∈ r.fiber) H ∧ ∀ S : Finset (Set E),
      (∀ D ∈ S, D ∈ membersAtMost r.fiber 2) →
        Count (chambers (r.field H)).ncard (singles S).card S.card := by
  obtain ⟨H,hm,budget⟩ := greatest_minimal_budget hf hc ha
  refine ⟨H,hm,fun S hs => ?_⟩
  exact count_of_crossing_costs hr hk hf hc ne (physical_crossing_costs p hr hk hf hc physical)
    (fun D hd => (hs D hd).1) (fun D hd => ⟨ne D (hs D hd).1,(hs D hd).2⟩) (budget _)

omit [FiniteDimensional ℝ E] in
private theorem count_members {r : Data E} {h : ℕ} (hf : r.fiber.Finite)
    (counts : ∀ S : Finset (Set E), (∀ D ∈ S, D ∈ membersAtMost r.fiber 2) →
      Count h (singles S).card S.card) :
    Count h (membersAtMost r.fiber 1).ncard (membersAtMost r.fiber 2).ncard := by
  have fin (s : ℕ) : (membersAtMost r.fiber s).Finite := hf.subset fun _ hd => hd.1
  let S := (fin 2).toFinset
  have single : singles S = (fin 1).toFinset := by
    ext D
    change (D ∈ S.filter Single) ↔ _
    rw [Finset.mem_filter,(fin 2).mem_toFinset,(fin 1).mem_toFinset]
    exact ⟨fun ⟨hd,hs⟩ => ⟨hd.1,hs⟩,fun hd => ⟨⟨hd.1,hd.2.trans (by decide)⟩,hd.2⟩⟩
  have bound := counts S (fun _ hd => (fin 2).mem_toFinset.mp hd)
  rwa [single,← Set.ncard_eq_toFinset_card _ (fin 1),
    ← Set.ncard_eq_toFinset_card _ (fin 2)] at bound

/-- The comparison field already vanishes on its material, so extending its
classical exterior solution by zero gives the same field. -/
private theorem comparison_solves {p : Wave E} (hn : 2 ≤ Module.finrank ℝ E)
    {r : Data E} (sub : r.fiber ⊆ p.classicalList)
    (fields : ∀ D ∈ r.fiber, p.ClassicalField D (r.field D)) :
    ∀ D ∈ r.fiber, Solid D ∧ p.Solves D (r.field D) := by
  intro D hd
  have measured := p.classicalList_eq hn ▸ sub hd
  have solid : Solid D := measured.2.1
  have eq : Dᶜ.indicator (r.field D) = r.field D := by
    funext x
    by_cases hx : x ∈ D
    · simp [hx,(Data.field_spec hd).zero x hx]
    · simp [hx]
  exact ⟨solid,eq ▸ ((fields D hd).extend hn solid.compact).1⟩

/-- All integer weights and their optimized bound use the same global
minimum of the full classical list. -/
theorem classical_square (p : Wave E)
    (hn : 2 ≤ Module.finrank ℝ E) (ha : p.classicalList.Nonempty) :
    ∃ H u, Minimal (· ∈ p.classicalList) H ∧ p.ClassicalField H u ∧
      (boundedChambers H u).Finite ∧
      let h := (boundedChambers H u).ncard
      let x := (membersAtMost p.classicalList 1).ncard
      let y := (membersAtMost p.classicalList 2).ncard
      x ≤ h+1 ∧ (∀ w : ℕ, 4*(y+w*x) ≤ (h+w+2)^2) ∧ (h+2 ≤ 2*x → y ≤ x*(h+2-x)) := by
  obtain ⟨r,eq,hr,hk,hf,ne,hc,fields⟩ := p.classical_comparison_data hn ha
  have physical := comparison_solves hn eq.ge (fun D hd => (fields D hd).1)
  rw [eq] at ha ⊢
  obtain ⟨H,hm,counts⟩ := p.square_subfamilies hr hk hf hc physical ne ha
  obtain ⟨hu,he⟩ := fields H hm.1
  refine ⟨H,r.field H,hm,hu,?_⟩
  rw [he]
  have count := count_members hf counts
  exact ⟨hc H hm.1,count.quarter.1,count.quarter.2,count.optimized⟩

/-- For the open C² list, both the minimum and the component counts refer
to open obstacles. Its exterior field supplies the chamber budget. -/
theorem open_square (p : Wave E)
    (hn : 2 ≤ Module.finrank ℝ E) (ha : p.openList.Nonempty) :
    ∃ H u, Minimal (· ∈ p.openList) H ∧ p.ClassicalField (closure H) u ∧
      (boundedChambers (closure H) u).Finite ∧
      let h := (boundedChambers (closure H) u).ncard
      let x := (membersAtMost p.openList 1).ncard
      let y := (membersAtMost p.openList 2).ncard
      x ≤ h+1 ∧ (∀ w : ℕ, 4*(y+w*x) ≤ (h+w+2)^2) ∧ (h+2 ≤ 2*x → y ≤ x*(h+2-x)) := by
  obtain ⟨r,eq,hr,hk,hf,hc,fields⟩ := p.open_comparison_data hn ha
  have sub := eq.ge.trans (p.closure_open_classical hn)
  have physical := comparison_solves hn sub (fun D hd => (fields D hd).1)
  have ne : ∀ D ∈ r.fiber, D.Nonempty := fun _ hd => (sub hd).1
  obtain ⟨K,hm,counts⟩ := p.square_subfamilies hr hk hf hc physical ne
    ((ha.image closure).mono eq.le)
  obtain ⟨H,hH,rfl⟩ := eq.ge hm.1
  have minimal : Minimal (· ∈ p.openList) H := by
    refine ⟨hH,fun J hj le => ?_⟩
    have incl := hm.2 (eq.le ⟨J,hj,rfl⟩) (closure_mono le)
    simpa only [hH.1.regular,hj.1.regular] using interior_mono incl
  obtain ⟨hu,he⟩ := fields _ hm.1
  refine ⟨H,r.field (closure H),minimal,hu,?_⟩
  rw [he]
  have cardinal (s : ℕ) : (membersAtMost r.fiber s).ncard = (membersAtMost p.openList s).ncard := by
    rw [← eq,← p.closure_open_members hn]
    exact Set.ncard_image_of_injOn (fun _ hD _ hJ => hD.1.1.eq_of_closure_eq hJ.1.1)
  have count := count_members hf counts
  rw [cardinal 1,cardinal 2] at count
  exact ⟨hc _ hm.1,count.quarter.1,count.quarter.2,count.optimized⟩

end Schiffer.Wave
