import FiniteWitness

/-!
# The finite-list conclusion, including a single inclusion-minimal witness

Theorem 1 in the paper is stated here with an exterior field prescribed
outside a compact set. The key geometric input in this file is Regular:
each wall has the listed shape properties, and local agreement of two
exposed walls persists at every limit point. There is no assumption of a
comparison tree, charged path, finite fiber, or uniform budget of chambers
in the classical Helmholtz theorem.
-/

namespace Schiffer.FiniteList

open Set ChamberCost MeasureTheory InnerProductSpace
open scoped Classical
noncomputable section
variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]
  {r : Data X} {H : Set X} {m : ℕ}

/-- On finite-dimensional real spaces, compact closure is equivalent to boundedness. -/
def chambers (u : X → ℂ) : Set (Set X) :=
  {B | IsChamber u B ∧ IsCompact (closure B)}

def connectedMembers (F : Set (Set X)) := {D ∈ F | IsConnected D}

/-- The bound is written using powers to avoid conventions about log 0.
Finiteness of each chamber set is explicit, since ncard of an infinite set
would otherwise be zero. -/
structure ListResult (F : Set (Set X)) (u : Set X → X → ℂ) (m : ℕ) : Prop where
  finite : F.Finite
  capacity : ∀ D ∈ F, (chambers (u D)).Finite ∧ (chambers (u D)).ncard ≤ m
  total : F.ncard ≤ 2 ^ m
  connected : (connectedMembers F).ncard ≤ m + 1
  minimal : F.Nonempty → ∃ H, Minimal (· ∈ F) H ∧ F.ncard ≤ 2 ^ (chambers (u H)).ncard
  spine : (connectedMembers F).Nonempty → ∃ H ∈ connectedMembers F,
    (connectedMembers F).ncard ≤ (chambers (u H)).ncard + 1

omit [NormedAddCommGroup X] [NormedSpace ℝ X] in
theorem minimal_below {F : Set (Set X)} (hf : F.Finite) (hd : H ∈ F) :
    ∃ K ∈ F, K ⊆ H ∧ Minimal (· ∈ F) K := by
  have fin : {K ∈ F | K ⊆ H}.Finite := hf.subset fun _ h => h.1
  obtain ⟨K,⟨hk,le⟩,min⟩ := fin.exists_minimal ⟨H,hd,Subset.rfl⟩
  exact ⟨K,hk,le,hk,fun {_} hj hjk => min ⟨hj,Subset.trans hjk le⟩ hjk⟩

theorem Witness.card_le {S C : Finset (Set X)} (w : Witness r S H C)
    (hs : ∀ D ∈ S, D ∈ r.fiber) (hc : IsCompact r.region)
    (finite : (chambers (r.field H)).Finite) :
    C.card ≤ (chambers (r.field H)).ncard := by
  rw [← Set.ncard_coe_finset C]
  apply Set.ncard_le_ncard _ finite
  intro B hb
  have h := w.compact_region hs B hb
  exact ⟨h.1,hc.of_isClosed_subset isClosed_closure h.2⟩

theorem comparison_theorem (hr : Regular r) (hc : IsCompact r.region)
    (budget : ∀ H ∈ r.fiber, (chambers (r.field H)).Finite ∧
      (chambers (r.field H)).ncard ≤ m) : ListResult r.fiber r.field m := by
  have every (S : Finset (Set X)) (hs : ∀ D ∈ S, D ∈ r.fiber) : S.card ≤ 2 ^ m := by
    by_cases hn : S.Nonempty
    · obtain ⟨H,C,w,_,h⟩ := binary_witness hr (fun _ => True)
        (fun D hd => ⟨D,hd,Subset.rfl,trivial⟩) hs hn
      have cost := budget H w.valid
      exact h.trans (Nat.pow_le_pow_right (by decide) ((w.card_le hs hc cost.1).trans cost.2))
    · exact (Nat.eq_zero_of_not_pos (mt Finset.card_pos.mp hn)).le.trans (Nat.zero_le _)
  have hf : r.fiber.Finite := by
    by_contra h
    obtain ⟨S,hs,he⟩ := Set.Infinite.exists_subset_card_eq h (2 ^ m + 1)
    have hle := every S (fun _ hd => hs hd)
    omega
  have hs : ∀ D ∈ hf.toFinset, D ∈ r.fiber := fun _ hd => hf.mem_toFinset.mp hd
  have fl : (connectedMembers r.fiber).Finite := hf.subset fun _ h => h.1
  have chain (hn : (connectedMembers r.fiber).Nonempty) :
      ∃ H ∈ connectedMembers r.fiber,
        (connectedMembers r.fiber).ncard ≤ (chambers (r.field H)).ncard + 1 := by
    have ht : ∀ D ∈ fl.toFinset, D ∈ r.fiber := fun _ hd => (fl.mem_toFinset.mp hd).1
    obtain ⟨H,C,w,hcon,h⟩ := connected_witness hr ht
      (fun _ hd => (fl.mem_toFinset.mp hd).2) (fl.toFinset_nonempty.mpr hn)
    rw [Set.ncard_eq_toFinset_card _ fl]
    exact ⟨H,⟨w.valid,hcon⟩,h.trans (Nat.add_le_add_right
      (w.card_le ht hc (budget H w.valid).1) 1)⟩
  refine ⟨hf,budget,?_,?_,?_,chain⟩
  · rw [Set.ncard_eq_toFinset_card _ hf]
    exact every _ hs
  · rcases (connectedMembers r.fiber).eq_empty_or_nonempty with he | hn
    · simp [he]
    obtain ⟨H,hH,h⟩ := chain hn
    exact h.trans (Nat.add_le_add_right (budget H hH.1).2 1)
  · intro hn
    obtain ⟨H,C,w,hmin,h⟩ := binary_witness hr (Minimal (· ∈ r.fiber))
      (fun _ hd => minimal_below hf hd) hs (hf.toFinset_nonempty.mpr hn)
    rw [Set.ncard_eq_toFinset_card _ hf]
    exact ⟨H,hmin,h.trans (Nat.pow_le_pow_right (by decide)
      (w.card_le hs hc (budget H w.valid).1))⟩

/-- No bounded chamber can intersect the common nonvanishing far region. -/
theorem compact_chamber_confined [NoncompactSpace X]
    (hc : IsCompact r.region) (hn : ∀ x ∉ r.region, r.profile x ≠ 0)
    (hd : H ∈ r.fiber) {B : Set X} (hb : B ∈ chambers (r.field H)) :
    closure B ⊆ r.region := by
  apply closure_minimal _ r.closed
  obtain ⟨⟨x,_,rfl⟩,compact⟩ := hb
  intro y hy
  by_contra h
  have hsub : r.regionᶜ ⊆ {z | r.field H z ≠ 0} := by
    intro z hz
    exact fun he => hn z hz (((Data.field_spec hd).far hz).symm.trans he)
  have hs := r.far_conn.subset_connectedComponentIn h hsub
  rw [← connectedComponentIn_eq hy] at hs
  exact (hc.union compact).ne_univ (compl_subset_iff_union.mp (hs.trans subset_closure))

section Helmholtz
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

/-- An explicit, nonsharp bound from the first-order Sobolev inequality. -/
def capacity (μ : Measure E) [μ.IsAddHaarMeasure] (H : Set E) (k : ℝ) : ℕ :=
  ⌊μ.real H / rayleighVolume μ (2*k)⌋₊

/-- Finite list for the classical interior equation at a single wave number
with common far data. The inputs about geometry and boundary contact appear
in Regular, not in a hypothesis about the number of chambers. -/
theorem classical_finite_list {r : Data E} (hr : Regular r)
    (hn : 2 ≤ Module.finrank ℝ E) {k : ℝ} (hk : 0 < k) (hc : IsCompact r.region)
    (hfar : ∀ x ∉ r.region, r.profile x ≠ 0)
    (hpde : ∀ D ∈ r.fiber, ∀ x ∉ D, laplacian (r.field D) x = -(k^2) • r.field D x) :
    ListResult r.fiber r.field (capacity μ r.region k) := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  apply comparison_theorem hr hc
  intro D hd
  have h := Data.field_spec hd
  have sub : {x | r.field D x ≠ 0} ⊆ Dᶜ := fun x hx hxd => hx (h.zero x hxd)
  have reg : ContDiffOn ℝ 2 (r.field D) {x | r.field D x ≠ 0} :=
    fun x hx => (h.analytic x (sub hx)).contDiffAt.contDiffWithinAt
  have eq := fun x (hx : r.field D x ≠ 0) => hpde D hd x (sub hx)
  have sub' : chambers (r.field D) ⊆ {B | IsChamber (r.field D) B ∧ closure B ⊆ r.region} :=
    fun _ hb => ⟨hb.1,compact_chamber_confined hc hfar hd hb⟩
  have f := (classical_chambers_finite μ h.continuous reg hk eq hn hc).subset sub'
  refine ⟨f,?_⟩
  rw [Set.ncard_eq_toFinset_card _ f]
  exact classical_chamber_capacity μ h.continuous reg hk eq hn hc _
    (fun _ hb => sub' (f.mem_toFinset.mp hb))

end Helmholtz
end
end Schiffer.FiniteList
