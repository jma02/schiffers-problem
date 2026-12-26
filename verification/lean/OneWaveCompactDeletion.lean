import OneWaveSmallDeletion

/-! # Recovering a classical field across small deletions from its material -/

open Set Metric MeasureTheory InnerProductSpace
open scoped RealInnerProductSpace
noncomputable section

namespace Schiffer.Wave
open ChamberCost FiniteList Quadratures
open private Schiffer.Wave.strip_test Schiffer.Wave.subset_one_piece from OneWaveSmallDeletion

variable {p : Wave ℂ} {J D : Set ℂ} {v u : ℂ → ℂ}

/-- A bounded chamber of any zero-extended solution has width at least π/k
in each direction. Regularity of the material is unnecessary. -/
theorem Solves.boundedChamber_not_in_strip (solved : p.Solves J v) {A : Set ℂ}
    (hA : A ∈ chambers v) {e : ℂ} (unit : ‖e‖ = 1) (c : ℝ) {w : ℝ} (pos : 0 < w)
    (narrow : p.k*w < Real.pi/2) : ¬ ∀ x ∈ A, |⟪e,x⟫_ℝ - c| ≤ w := by
  intro inside
  obtain ⟨ω,kω,ωw⟩ := exists_between ((lt_div_iff₀ pos).mpr narrow)
  obtain ⟨K,kK,Kω⟩ := exists_between kω
  have fluid : {x | v x ≠ 0} ⊆ Jᶜ := fun x hx hJ ↦ hx (solved.zero x hJ)
  obtain ⟨x,hx,eq⟩ := hA.1
  have hxA : x ∈ A := eq ▸ mem_connectedComponentIn (F := {y | v y ≠ 0}) hx
  let P := toDual ℝ ℂ (v x)
  have hp : 0 < P (v x) := by
    simp only [P,toDual_apply,real_inner_self_eq_norm_sq]
    positivity
  have test := projected_positive_tests volume solved.continuous
    (fun y hy ↦ (solved.analytic y (fluid hy)).contDiffAt.contDiffWithinAt) p.positive
    (fun y hy ↦ solved.pde y (fluid hy)) hA.1 hA.2 P hxA hp kK
  apply Schiffer.Wave.strip_test Kω e unit c _ test
  intro y hy
  have hω := p.positive.trans kω
  rw [abs_mul,abs_of_pos hω]
  exact (mul_le_mul_of_nonneg_left (inside y hy.1) hω.le).trans_lt ((lt_div_iff₀ pos).mp ωw)

/-- Exterior agreement determines the whole zero extension when each potential
deletion is confined to a separated compact piece in a narrow strip. -/
theorem Solves.eq_indicator_of_strip_deletion {ι : Type*} [Finite ι]
    (solved : p.Solves J v) (obs : OpenObstacle D) (field : p.ClassicalField (closure D) u)
    (eq : EqOn v u (closure D)ᶜ) (K : ι → Set ℂ) (compact : ∀ i, IsCompact (K i))
    (apart : Pairwise fun i j ↦ Disjoint (K i) (K j)) (cover : D \ J ⊆ ⋃ i, K i)
    (strips : ∀ i, ∃ (e : ℂ) (c w : ℝ), ‖e‖ = 1 ∧ 0 < w ∧ p.k*w < Real.pi/2 ∧
      ∀ x ∈ K i, |⟪e,x⟫_ℝ - c| ≤ w) :
    v = (closure D)ᶜ.indicator u := by
  let u₀ := (closure D)ᶜ.indicator u
  have ext : p.Solves (closure D) u₀ := (field.extend (by simp) obs.solid.compact).1
  have onFluid : EqOn v u₀ (closure D)ᶜ := fun x hx ↦ (eq hx).trans (indicator_of_mem hx u).symm
  have onOutside : EqOn v u₀ Dᶜ := by
    simpa only [closure_compl,obs.regular] using onFluid.closure solved.continuous ext.continuous
  let N := {x | v x ≠ 0}
  have split : N ⊆ D ∪ (closure D)ᶜ := by
    intro x hx
    by_cases hin : x ∈ D
    · exact Or.inl hin
    · exact Or.inr (fun hcl ↦ hx ((onOutside hin).trans (ext.zero x hcl)))
  funext x
  by_cases hx : x ∈ D
  · change v x = u₀ x
    rw [ext.zero x (subset_closure hx)]
    by_contra hn
    let A := connectedComponentIn N x
    have nx : x ∈ N := hn
    have xA : x ∈ A := mem_connectedComponentIn nx
    have conn : IsConnected A := isConnected_connectedComponentIn_iff.mpr nx
    have nonzero : A ⊆ N := connectedComponentIn_subset N x
    have dis : Disjoint D (closure D)ᶜ := disjoint_compl_right_iff_subset.mpr subset_closure
    have inside := (conn.isPreconnected.subset_or_subset obs.isOpen isClosed_closure.isOpen_compl
      dis (nonzero.trans split)).resolve_right (fun out ↦ out xA (subset_closure hx))
    have gap : A ⊆ D \ J := fun y hy ↦ ⟨inside hy,fun hj ↦ nonzero hy (solved.zero y hj)⟩
    obtain ⟨i,sub⟩ := Schiffer.Wave.subset_one_piece conn K compact apart (gap.trans cover)
    obtain ⟨e,c,w,unit,pos,narrow,thin⟩ := strips i
    have chamber : A ∈ chambers v :=
      ⟨⟨x,nx,rfl⟩,(compact i).of_isClosed_subset isClosed_closure (closure_minimal sub (compact i).isClosed)⟩
    exact solved.boundedChamber_not_in_strip chamber unit c pos narrow (fun y hy ↦ thin y (sub hy))
  · exact onOutside hx

/-- Disk form of the deletion theorem, for a common radius with 2kr < π. -/
theorem Solves.eq_indicator_of_disk_deletion {ι : Type*} [Finite ι]
    (solved : p.Solves J v) (obs : OpenObstacle D) (field : p.ClassicalField (closure D) u)
    (eq : EqOn v u (closure D)ᶜ) (K : ι → Set ℂ) (compact : ∀ i, IsCompact (K i))
    (apart : Pairwise fun i j ↦ Disjoint (K i) (K j)) (cover : D \ J ⊆ ⋃ i, K i)
    (c : ι → ℂ) {r : ℝ} (pos : 0 < r) (disks : ∀ i, K i ⊆ closedBall (c i) r)
    (narrow : 2*p.k*r < Real.pi) : v = (closure D)ᶜ.indicator u := by
  apply solved.eq_indicator_of_strip_deletion obs field eq K compact apart cover
  intro i
  refine ⟨1,⟪(1:ℂ),c i⟫_ℝ,r,norm_one,pos,by linarith,?_⟩
  intro x hx
  rw [← inner_sub_right]
  have bound := abs_real_inner_le_norm (1:ℂ) (x-c i)
  rw [norm_one,one_mul] at bound
  exact bound.trans (by simpa only [mem_closedBall,dist_eq_norm] using disks i hx)

/-- The interior of the zero set identifies the interior of compact material
with preconnected exterior, even when the material has additional thin parts. -/
theorem Solves.interior_zero_set (solved : p.Solves J v) (compact : IsCompact J)
    (conn : IsPreconnected Jᶜ) : interior {x | v x = 0} = interior J := by
  apply Subset.antisymm _ (interior_mono (fun x hx ↦ solved.zero x hx))
  apply interior_maximal _ isOpen_interior
  intro x hx
  by_contra hj
  let B := interior {x | v x = 0} ∩ Jᶜ
  have openB : IsOpen B := isOpen_interior.inter compact.isClosed.isOpen_compl
  have h := quadrature_independence solved.analytic conn (inter_subset_right (s := interior {x | v x = 0}))
    openB ⟨x,hx,hj⟩ (solved.ray_phases compact) (a := 1) (b := 0) (by
      intro y hy
      have zero : v y = 0 := (interior_subset (s := {x | v x = 0})) hy.1
      simp [zero])
  exact one_ne_zero h.1

/-- Equal zero-extended fields determine the same open material for a compact
rival with preconnected exterior and a classical open obstacle. -/
theorem Solves.interior_eq_of_eq_indicator (solved : p.Solves J v) (compact : IsCompact J)
    (conn : IsPreconnected Jᶜ) (obs : OpenObstacle D) (field : p.ClassicalField (closure D) u)
    (eq : v = (closure D)ᶜ.indicator u) : interior J = D := by
  have ext := (field.extend (by simp) obs.solid.compact).1
  rw [← solved.interior_zero_set compact conn,eq,ext.interior_zero_set obs.solid.compact obs.exterior.2,
    obs.regular]

end Schiffer.Wave
