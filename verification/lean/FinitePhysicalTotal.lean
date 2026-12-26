import FiniteTopProfile
import FinitePhysicalSquare

/-!
# One field controlling the total count, the component code and the square

The maximum is taken over inclusion-minimal members of the entire
physical list. Every stated bound uses its actual chamber count, even
when the maximizing member has many material components. The open
version counts the original open obstacles throughout.
-/

open Set
open scoped Classical
noncomputable section

namespace Schiffer.FiniteList

/-- N is the size of the unrestricted list and L is its cumulative
component count. In particular L 1 is the connected count. -/
structure JointCounts (h N : ℕ) (L : ℕ → ℕ) : Prop where
  binary : N ≤ 2^h
  cutoff : ∀ s, L s ≤ binomBound h s
  connected : L 1 ≤ h+1
  total : 1 ≤ L 1 → N ≤ L 1 * 2^(h+1-L 1)
  square : ∀ w : ℕ, 4*(L 2+w*L 1) ≤ (h+w+2)^2
  optimized : h+2 ≤ 2*L 1 → L 2 ≤ L 1*(h+2-L 1)

theorem JointCounts.saturated {h N : ℕ} {L : ℕ → ℕ} (c : JointCounts h N L)
    (eq : L 1 = h+1) : N ≤ L 1 := by
  simpa only [eq,Nat.sub_self,pow_zero,mul_one] using c.total (by omega)

variable {X : Type*} [TopologicalSpace X]

def componentCounts (F : Set (Set X)) (s : ℕ) := (membersAtMost F s).ncard

/-- At the connected endpoint the full list consists of its connected members. -/
theorem JointCounts.all_connected {h : ℕ} {F : Set (Set X)}
    (c : JointCounts h F.ncard (componentCounts F)) (fin : F.Finite)
    (ne : ∀ D ∈ F, D.Nonempty) (sat : (membersAtMost F 1).ncard = h+1) :
    ∀ D ∈ F, IsConnected D := by
  have eq : membersAtMost F 1 = F :=
    Set.eq_of_subset_of_ncard_le (fun _ hd => hd.1) (c.saturated sat) fin
  intro D hd
  obtain ⟨x,hx⟩ := ne D hd
  have m : D ∈ membersAtMost F 1 := eq.symm ▸ hd
  have hs : MaterialGraph.Small D := ⟨⟨x,hx⟩,m.2.trans (by decide)⟩
  have p : connectedComponentIn D x ∈ materialPieces D := ⟨x,hx,rfl⟩
  rw [MaterialGraph.single_pieces hs m.2,Set.mem_singleton_iff] at p
  exact ⟨⟨x,hx⟩,p ▸ isPreconnected_connectedComponentIn⟩

end Schiffer.FiniteList

namespace Schiffer.Wave
open FiniteList MaterialGraph DegreeGraph
open private comparison_solves count_members from FinitePhysicalSquare

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- Choose a single maximum before passing to any subfamily or cutoff. -/
theorem physical_joint_counts (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    {r : Data E} (hr : Regular r) (hk : IsCompact r.region) (hf : r.fiber.Finite)
    (hc : ∀ M ∈ r.fiber, (chambers (r.field M)).Finite)
    (sub : r.fiber ⊆ p.classicalList) (ha : r.fiber.Nonempty)
    (fields : ∀ D ∈ r.fiber, p.ClassicalField D (r.field D) ∧
      boundedChambers D (r.field D) = chambers (r.field D)) :
    ∃ H u, Minimal (· ∈ r.fiber) H ∧ p.ClassicalField H u ∧
      (boundedChambers H u).Finite ∧
      (∀ M v, Minimal (· ∈ r.fiber) M → p.ClassicalField M v →
        (boundedChambers M v).ncard ≤ (boundedChambers H u).ncard) ∧
      JointCounts (boundedChambers H u).ncard r.fiber.ncard (componentCounts r.fiber) ∧
      TopProfile (boundedChambers H u).ncard r.fiber := by
  have ne : ∀ D ∈ r.fiber, D.Nonempty := fun _ hd => (sub hd).1
  have phys := comparison_solves hn sub (fun D hd => (fields D hd).1)
  have costs := physical_crossing_costs p hr hk hf hc phys
  obtain ⟨H,hm,budget⟩ := greatest_minimal_budget hf hc ha
  obtain ⟨hu,he⟩ := fields H hm.1
  let h := (chambers (r.field H)).ncard
  refine ⟨H,r.field H,hm,hu,?_⟩
  rw [he]
  refine ⟨hc H hm.1,?_,?_⟩
  · intro M v hM hv
    obtain ⟨hfM,eq⟩ := fields M hM.1
    rw [hv.boundedChambers_congr hfM hn (sub hM.1),eq]
    have all := budget Set.univ M hM (Set.subset_univ _)
    simpa [inPiece] using all
  let S := hf.toFinset
  have valid : ∀ D ∈ S, D ∈ r.fiber := fun _ hd => hf.mem_toFinset.mp hd
  have full : Full r S := fun _ hd _ => hf.mem_toFinset.mpr hd
  have fn : S.card = r.fiber.ncard := (Set.ncard_eq_toFinset_card _ hf).symm
  have sc : componentCounts r.fiber 1 = (singles S).card := by
    have eq : membersAtMost r.fiber 1 = (singles S : Set (Set E)) := by
      ext D
      simp only [membersAtMost,singles,S,Finset.mem_coe,Finset.mem_filter,
        hf.mem_toFinset,Set.mem_setOf_eq,Single,Nat.cast_one]
    rw [componentCounts,eq,Set.ncard_coe_finset]
  have counts : Count h (componentCounts r.fiber 1) (componentCounts r.fiber 2) :=
    count_members hf (fun T hs => count_of_crossing_costs hr hk hf hc ne costs
      (fun _ hd => (hs _ hd).1) (fun _ hd => ⟨ne _ (hs _ hd).1,(hs _ hd).2⟩) (budget _))
  have total := total_with_gap hr hk hf hc ne costs valid full (show HullBudget r S h from budget _)
  constructor
  case right =>
    have coe : (S : Set (Set E)) = r.fiber := hf.coe_toFinset
    change TopProfile h r.fiber
    unfold TopProfile
    change (membersAtMost r.fiber 1).ncard = (singles S).card at sc
    rw [sc,← fn]
    intro _ _ two big
    have covered := (total (by omega)).2 two big
    have profile := profile_of_anchor hr hk hf hc ne valid full (budget _) covered big
    rwa [coe] at profile
  refine ⟨fn ▸ inside_binary hr hk hf hc valid (budget _),?_,counts.quarter.1,?_,
    counts.quarter.2,counts.optimized⟩
  · intro s
    have fin : (membersAtMost r.fiber s).Finite := hf.subset fun _ hd => hd.1
    let T := fin.toFinset
    have v : ∀ D ∈ T, D ∈ r.fiber := fun _ hd => (fin.mem_toFinset.mp hd).1
    rw [componentCounts,Set.ncard_eq_toFinset_card _ fin]
    rcases T.eq_empty_or_nonempty with e | nt
    · change T.card ≤ _
      simp [e]
    have pieces : PieceBudget T s := PieceBudget.of_encard fun _ hd => (fin.mem_toFinset.mp hd).2
    obtain ⟨M,C,w,hM,b⟩ := component_witness hr hf v nt pieces
    have cap : HullBudget r T h := budget _
    exact b.trans (binomBound_mono (cap.witness hk hc v M C w hM) _)
  · rw [sc,← fn]
    exact fun pos => (total pos).1

/-- The maximum and all the counts refer to the full classical list. -/
theorem classical_total (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E)
    (ha : p.classicalList.Nonempty) :
    p.classicalList.Finite ∧ ∃ H u, Minimal (· ∈ p.classicalList) H ∧ p.ClassicalField H u ∧
      (boundedChambers H u).Finite ∧
      (∀ M v, Minimal (· ∈ p.classicalList) M → p.ClassicalField M v →
        (boundedChambers M v).ncard ≤ (boundedChambers H u).ncard) ∧
      JointCounts (boundedChambers H u).ncard p.classicalList.ncard
        (componentCounts p.classicalList) ∧
      TopProfile (boundedChambers H u).ncard p.classicalList := by
  obtain ⟨r,eq,hr,hk,hf,_,hc,fields⟩ := p.classical_comparison_data hn ha
  rw [eq] at ha ⊢
  exact ⟨hf,p.physical_joint_counts hn hr hk hf hc eq.ge ha fields⟩

/-- The original open C² formulation. Count each open obstacle
once, independently of the extension of its field into the material. -/
theorem open_total (p : Wave E) (hn : 2 ≤ Module.finrank ℝ E) (ha : p.openList.Nonempty) :
    p.openList.Finite ∧ ∃ H u, Minimal (· ∈ p.openList) H ∧ p.ClassicalField (closure H) u ∧
      (boundedChambers (closure H) u).Finite ∧
      (∀ M v, Minimal (· ∈ p.openList) M → p.ClassicalField (closure M) v →
        (boundedChambers (closure M) v).ncard ≤ (boundedChambers (closure H) u).ncard) ∧
      JointCounts (boundedChambers (closure H) u).ncard p.openList.ncard
        (componentCounts p.openList) ∧
      TopProfile (boundedChambers (closure H) u).ncard p.openList := by
  obtain ⟨r,eq,hr,hk,hf,hc,fields⟩ := p.open_comparison_data hn ha
  have sub := eq.ge.trans (p.closure_open_classical hn)
  obtain ⟨K,u,hm,hu,finite,big,counts,top⟩ := p.physical_joint_counts hn hr hk hf hc sub
    ((ha.image closure).mono eq.le) fields
  obtain ⟨H,hH,rfl⟩ := eq.ge hm.1
  have minimal : Minimal (· ∈ p.openList) H := by
    refine ⟨hH,fun J hj le => ?_⟩
    have incl := hm.2 (eq.le ⟨J,hj,rfl⟩) (closure_mono le)
    simpa only [hH.1.regular,hj.1.regular] using interior_mono incl
  refine ⟨p.openList_finite hn,H,u,minimal,hu,finite,?_,?_⟩
  · intro M v hM hv
    apply big _ _ _ hv
    refine ⟨eq.le ⟨M,hM.1,rfl⟩,fun J hj le => ?_⟩
    obtain ⟨D,hd,rfl⟩ := eq.ge hj
    apply closure_mono
    exact hM.2 hd (by simpa only [hd.1.regular,hM.1.1.regular] using interior_mono le)
  have size : r.fiber.ncard = p.openList.ncard := by
    rw [← eq]
    exact Set.ncard_image_of_injOn (fun _ hd _ hj => hd.1.eq_of_closure_eq hj.1)
  have cut : componentCounts r.fiber = componentCounts p.openList := by
    funext s
    rw [componentCounts,componentCounts,← eq,← p.closure_open_members hn]
    exact Set.ncard_image_of_injOn (fun _ hd _ hj => hd.1.1.eq_of_closure_eq hj.1.1)
  refine ⟨?_,?_⟩
  · rwa [size,cut] at counts
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  have cover : HasMatchingPiece r.fiber ↔ HasMatchingPiece p.openList := by
    constructor
    · intro closed D hd
      obtain ⟨P,⟨hp,part⟩,unique⟩ := closed (closure D) (eq.le ⟨D,hd,rfl⟩)
      obtain ⟨J,hj,rfl⟩ := eq.ge hp
      rw [hd.1.pieces_closure] at part
      obtain ⟨C,hc,same⟩ := part
      have equal : C = J :=
        (hd.1.interior_closure_piece hc).symm.trans ((congrArg interior same).trans hj.1.regular)
      refine ⟨J,⟨hj,equal ▸ hc⟩,?_⟩
      rintro K ⟨hk,kd⟩
      exact hk.1.eq_of_closure_eq hj.1
        (unique (closure K) ⟨eq.le ⟨K,hk,rfl⟩,hd.1.closure_piece kd⟩)
    intro op D hd
    obtain ⟨K,hk,rfl⟩ := eq.ge hd
    obtain ⟨P,⟨hp,part⟩,unique⟩ := op K hk
    refine ⟨closure P,⟨eq.le ⟨P,hp,rfl⟩,hk.1.closure_piece part⟩,?_⟩
    rintro J ⟨hj,jd⟩
    obtain ⟨M,hm,rfl⟩ := eq.ge hj
    rw [hk.1.pieces_closure] at jd
    obtain ⟨C,hc,same⟩ := jd
    have equal : C = M :=
      (hk.1.interior_closure_piece hc).symm.trans ((congrArg interior same).trans hm.1.regular)
    exact congrArg closure (unique M ⟨hm,equal ▸ hc⟩)
  have layers : exactLayer r.fiber = exactLayer p.openList := by
    funext j
    let A := {D ∈ p.openList | (materialPieces D).encard = ↑(j+1 : ℕ)}
    have cl : {D ∈ r.fiber | (materialPieces D).encard = ↑(j+1 : ℕ)} = closure '' A := by
      ext D
      constructor
      · rintro ⟨hd,layer⟩
        obtain ⟨K,hk,rfl⟩ := eq.ge hd
        exact ⟨K,⟨hk,by rwa [hk.1.pieces_encard] at layer⟩,rfl⟩
      rintro ⟨K,⟨hk,layer⟩,rfl⟩
      exact ⟨eq.le ⟨K,hk,rfl⟩,by rwa [hk.1.pieces_encard]⟩
    rw [exactLayer,exactLayer,cl]
    exact Set.ncard_image_of_injOn (s := A) (fun _ hd _ hj => hd.1.1.eq_of_closure_eq hj.1.1)
  have connected : (membersAtMost r.fiber 1).ncard = (membersAtMost p.openList 1).ncard :=
    congrFun cut 1
  unfold TopProfile at top ⊢
  rwa [connected,size,layers,cover] at top

end Schiffer.Wave
