import OneWaveJointInterval
import ProblemOneCompact
import OneWaveSources

/-!
# Every new direction separates the constructed lists

At any prescribed incidence one can realize arbitrarily large exact
one-wave lists with just one exceptional direction, namely the incident
direction itself. The two fields determine the interior even if compact
competitors with thin additions are allowed.
-/

open Set Metric OneWave.DiskGeometry
open scoped Classical
noncomputable section

namespace Schiffer

private theorem exceptional_self {p : Wave ℂ} {q : ℕ} (hq : 0 < q)
    {U : Set (Fin q) ↪o Set ℂ} (members : ∀ t, U t ∈ p.openList)
    (all : ∀ r : Wave ℂ, r.k = p.k → r.d ≠ p.d → p.JointDetermination r) :
    p.exceptional = {p.d} := by
  haveI : Nonempty (Fin q) := ⟨⟨0,hq⟩⟩
  have mem (t) : closure (U t) ∈ p.candidates :=
    p.measured_subset (Wave.closure_mem_measured (by simp) (members t))
  apply Subset.antisymm
  · rintro _ ⟨r,hk,rfl,diff⟩
    exact show r.d = p.d from by_contra fun hd => diff (all r hk hd).unique
  · apply singleton_subset_iff.mpr
    refine ⟨p,rfl,rfl,?_⟩
    intro sub
    have strict : U ∅ ⊂ U univ := U.lt_iff_lt.mpr (empty_ssubset.mpr univ_nonempty)
    exact strict.ne ((members ∅).1.eq_of_closure_eq (members univ).1
      (sub ⟨mem ∅,mem ∅⟩ ⟨mem univ,mem univ⟩))

/-- For each prescribed first wave and positive rank q there is a nonzero
pattern with exactly 2^q regular compact matches. Every other direction,
including the opposite one, separates this entire list. Without regular
closedness, the two zero-extended fields and the common interior are still
unique. JointInterval describes exactly which thin additions are possible.
At any prescribed second frequency, the second pattern also identifies
the direction and nonzero complex scale of the incident plane. -/
theorem problem_one_separation (k : ℝ) (hk : 0 < k) (d : ℂ) (hd : ‖d‖ = 1)
    (q : ℕ) (hq : 0 < q) :
    ∃ (F u : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
      (∀ t, OpenObstacle (U t) ∧ p.ClassicalField (closure (U t)) u ∧
        ∀ x ∈ frontier (closure (U t)), AnalyticWall (closure (U t)) x) ∧
      (∃ w, ‖w‖ = 1 ∧ F w ≠ 0) ∧ p.openList = range U ∧ p.openList.ncard = 2^q ∧
      p.measured = closure '' range U ∧ p.regularCompactList = closure '' range U ∧
      p.regularCompactList.Finite ∧ p.regularCompactList.ncard = 2^q ∧
      p.ClassifiesCompact U u ∧ p.exceptional = {d} ∧ p.DeterminesSource ∧
      ∀ r : Wave ℂ, r.k = k → r.d ≠ d →
        p.JointDetermination r ∧ p.JointInterval r ∧ (p.openList ∩ r.openList).Subsingleton ∧
        (p.regularCompactList ∩ r.compactList).Subsingleton ∧
        (interior '' (p.compactList ∩ r.compactList)).Subsingleton := by
  obtain ⟨F,u,U,fields,nz,_,list,count,empty,gaps,shared,compact,_⟩ :=
    problem_one_exact_of_angle k hk d hd q (fun θ => OneWave.Many.exact_all_scales q hq θ k hk)
  let p : Wave ℂ := ⟨k,hk,d,hd,F⟩
  have h : p.ClassifiesCompact U u := compact
  have obs (t) := (fields t).1
  have sol (t) := (fields t).2.1
  obtain ⟨reg,meas,fin,card⟩ := h.lists obs sol
  have members (t) : U t ∈ p.openList := ⟨obs t,u,sol t⟩
  have joint (r : Wave ℂ) (freq : r.k = p.k) (dir : r.d ≠ p.d) : p.JointDetermination r :=
    h.joint obs (sol univ) empty gaps freq dir
  refine ⟨F,u,U,fields,nz,list,count,meas,reg,fin,card,h,exceptional_self hq members joint,
    h.source (obs univ) (sol univ) empty shared,?_⟩
  intro r freq dir
  have det := joint r freq dir
  refine ⟨det,h.interval obs (sol univ) empty gaps freq dir,det.unique_open,det.unique_regular,?_⟩
  rintro _ ⟨J,j,rfl⟩ _ ⟨K,k,rfl⟩
  exact det.same_interior j k

namespace Incidence

private theorem eq_of_data {a b : Incidence ℂ} (hk : b.k = a.k) (hd : b.d = a.d) : b = a := by
  cases a
  cases b
  dsimp only at hk hd
  cases hk
  cases hd
  rfl

/-- Exact first fiber and the precise criterion for a second measurement
to be injective on the members that admit this second experiment. -/
theorem exact_separated_fibers (a : Incidence ℂ) (q : ℕ) (hq : 0 < q) :
    ∃ F : ℂ → ℂ, let f := (sphere (0:ℂ) 1).restrict F
      let S := {D : a.domain | a.farField D = f}
      f ≠ 0 ∧ S.Finite ∧ S.ncard = 2^q ∧ Nonempty (Set (Fin q) ≃o S) ∧
      ∀ b : Incidence ℂ, b.k = a.k →
        (InjOn b.farField (survivors (a.record F) b) ↔ b.d ≠ a.d) := by
  obtain ⟨F,_,U,fields,nz,_,_,meas,_,_,_,_,exceptional,_⟩ :=
    problem_one_separation a.k a.positive a.d a.unit q hq
  obtain ⟨nonzero,fin,count,iso,V,_,list⟩ :=
    a.exact_fiber_of_measured_eq F U (fun t => (fields t).1) nz meas
  refine ⟨F,nonzero,fin,count,iso,?_⟩
  intro b hk
  constructor
  · intro inj hd
    have ba := eq_of_data hk hd
    subst b
    have here (t) : a.farField (V t) = (sphere (0:ℂ) 1).restrict F := by
      change V t ∈ {D : a.domain | a.farField D = (sphere (0:ℂ) 1).restrict F}
      rw [list]
      exact mem_range_self t
    have survives (t) : V t ∈ survivors (a.record F) a :=
      (a.mem_measured_iff (V t) F).mpr (here t)
    haveI : Nonempty (Fin q) := ⟨⟨0,hq⟩⟩
    have unequal : (∅ : Set (Fin q)) ≠ univ := (empty_ssubset.mpr univ_nonempty).ne
    exact unequal (V.injective (inj (survives ∅) (survives univ) ((here ∅).trans (here univ).symm)))
  · intro hd
    apply b.separates hk
    change (a.record F).exceptional = {a.d} at exceptional
    rw [exceptional]
    exact hd

end Incidence
end Schiffer
