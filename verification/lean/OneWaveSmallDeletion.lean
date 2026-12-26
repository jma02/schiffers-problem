import WaveNestedPair
import FinitePhysicalCost
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls
import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv

/-! # Excluding deletions inside small separated pieces

A strict inclusion between two members of the same classical list traps a
bounded chamber in the open gap. If the gap is covered by finitely many
pairwise disjoint compact sets, one of those sets must pay the entire
two-sign chamber volume cost. This condition only bounds the pieces where
material may be missing. A separate strip test gives the geometric width
threshold π/k, with a possibly different strip for each piece.
-/

open Set Metric MeasureTheory MeasureTheory.Measure Filter Topology InnerProductSpace
open scoped RealInnerProductSpace ENNReal
noncomputable section

namespace Schiffer.Wave
open ChamberCost FiniteList Quadratures

private theorem subset_one_piece {X ι : Type*} [TopologicalSpace X] [T2Space X] [Finite ι]
    {A : Set X} (conn : IsConnected A) (K : ι → Set X) (compact : ∀ i, IsCompact (K i))
    (apart : Pairwise fun i j => Disjoint (K i) (K j)) (cover : A ⊆ ⋃ i, K i) :
    ∃ i, A ⊆ K i := by
  obtain ⟨x,hx⟩ := conn.nonempty
  obtain ⟨i,hi⟩ := mem_iUnion.mp (cover hx)
  let rest := ⋃ j : {j : ι // j ≠ i}, K j
  have closed : IsClosed rest := isClosed_iUnion_of_finite fun j => (compact j).isClosed
  have separated : Disjoint (K i) rest := Set.disjoint_left.mpr fun y hy hr => by
    obtain ⟨j,hj⟩ := mem_iUnion.mp hr
    exact (Set.disjoint_left.mp (apart j.property.symm)) hy hj
  have unionCover : A ⊆ K i ∪ rest := by
    intro y hy
    obtain ⟨j,hj⟩ := mem_iUnion.mp (cover hy)
    by_cases eq : j = i
    · exact Or.inl (eq ▸ hj)
    · exact Or.inr (mem_iUnion.mpr ⟨⟨j,eq⟩,hj⟩)
  rcases isPreconnected_iff_subset_of_disjoint_closed.mp conn.isPreconnected _ _
      (compact i).isClosed closed unionCover (by simp [Set.disjoint_iff_inter_eq_empty.mp separated])
      with sub | sub
  · exact ⟨i,sub⟩
  · exact (Set.disjoint_left.mp separated hi (sub hx)).elim

variable {p : Wave ℂ} {D T : Set ℂ}

/-- Every bounded chamber of a classical planar candidate has the two-sign
volume lower bound at the observed frequency. -/
theorem ClassicalField.boundedChamber_volume {u : ℂ → ℂ} (field : p.ClassicalField (closure D) u)
    (obstacle : OpenObstacle D) {A : Set ℂ} (hA : A ∈ boundedChambers (closure D) u) :
    2 * rayleighVolume (volume : Measure ℂ) p.k ≤ volume.real A := by
  have hn : 2 ≤ Module.finrank ℝ ℂ := by simp
  have solved := (field.extend hn obstacle.solid.compact).1
  let v := (closure D)ᶜ.indicator u
  have fluid : {x | v x ≠ 0} ⊆ (closure D)ᶜ := fun x hx hz => hx (solved.zero x hz)
  have chamber : IsChamber v A := hA.1
  have sub : A ⊆ (closure D)ᶜ := by
    obtain ⟨x,_,rfl⟩ := chamber
    exact (connectedComponentIn_subset _ _).trans fluid
  exact two_sign_at_frequency volume solved.continuous
    (fun x hx => (solved.analytic x (fluid hx)).contDiffAt.contDiffWithinAt) p.positive
    (fun x hx => solved.pde x (fluid hx)) hn solved.analytic obstacle.exterior.2 sub
    hA.1 hA.2 (solved.ray_phases obstacle.solid.compact)

private theorem nested_deletion_piece {ι : Type*} [Finite ι] (d : OpenObstacle D)
    (t : OpenObstacle T) {u v : ℂ → ℂ} (hu : p.ClassicalField (closure D) u)
    (hv : p.ClassicalField (closure T) v) (sub : D ⊂ T) (K : ι → Set ℂ)
    (compact : ∀ i, IsCompact (K i)) (apart : Pairwise fun i j => Disjoint (K i) (K j))
    (cover : T \ closure D ⊆ ⋃ i, K i) :
    ∃ A ∈ boundedChambers (closure D) u, ∃ i, A ⊆ K i := by
  obtain ⟨A,hA,gap⟩ := (hu.nested (by simp) d t sub hv).2.2
  have conn : IsConnected A := by
    obtain ⟨x,hx,e⟩ := hA.1
    exact e ▸ isConnected_connectedComponentIn_iff.mpr hx
  exact ⟨A,hA,subset_one_piece conn K compact apart (gap.trans cover)⟩

/-- A contained matching obstacle equals its host if each possible deletion
piece has less than the volume needed by one bounded physical chamber. -/
theorem openList_eq_of_small_deletion {ι : Type*} [Finite ι] (hD : D ∈ p.openList)
    (hT : T ∈ p.openList) (sub : D ⊆ T) (K : ι → Set ℂ)
    (compact : ∀ i, IsCompact (K i)) (apart : Pairwise fun i j => Disjoint (K i) (K j))
    (cover : T \ closure D ⊆ ⋃ i, K i)
    (small : ∀ i, volume.real (K i) < 2 * rayleighVolume (volume : Measure ℂ) p.k) :
    D = T := by
  by_contra ne
  obtain ⟨d,u,hu⟩ := hD
  obtain ⟨t,v,hv⟩ := hT
  obtain ⟨A,hA,i,inside⟩ :=
    nested_deletion_piece d t hu hv (sub.ssubset_of_ne ne) K compact apart cover
  exact (small i).not_ge ((hu.boundedChamber_volume d hA).trans
    (measureReal_mono inside (compact i).measure_lt_top.ne))

/-- A common disk radius is sufficient, irrespective of the number of pieces
or their centers. Only the material pieces must be pairwise disjoint. -/
theorem openList_eq_of_small_disk_deletion {ι : Type*} [Finite ι] (hD : D ∈ p.openList)
    (hT : T ∈ p.openList) (sub : D ⊆ T) (K : ι → Set ℂ)
    (compact : ∀ i, IsCompact (K i)) (apart : Pairwise fun i j => Disjoint (K i) (K j))
    (cover : T \ closure D ⊆ ⋃ i, K i) (c : ι → ℂ) {r : ℝ} (nonneg : 0 ≤ r)
    (disks : ∀ i, K i ⊆ closedBall (c i) r)
    (small : Real.pi * r^2 < 2 * rayleighVolume (volume : Measure ℂ) p.k) :
    D = T := by
  apply openList_eq_of_small_deletion hD hT sub K compact apart cover
  intro i
  have area : volume.real (closedBall (c i) r) = Real.pi * r^2 := by
    simp [Measure.real, Complex.volume_closedBall, ENNReal.toReal_ofReal nonneg, mul_comm]
  exact (measureReal_mono (disks i) (isCompact_closedBall _ _).measure_lt_top.ne).trans_lt
    (area.trans_lt small)

open private Schiffer.ChamberCost.integral_fderiv_compact Schiffer.ChamberCost.lp_two_sq from FiniteChamberCost

/-- On a strip where the cosine is positive, integrating the derivative
of ω tan(ω h) f² and completing the square bounds the Rayleigh quotient. -/
private theorem strip_test {B : Set ℂ} {K ω : ℝ} (lt : K < ω)
    (e : ℂ) (unit : ‖e‖ = 1) (c : ℝ)
    (strip : ∀ x ∈ B, |ω * (⟪e,x⟫_ℝ - c)| < Real.pi/2) :
    ¬ HasRayleighTest volume B K := by
  rintro ⟨f,hf,hc,support,nonzero,cost⟩
  let L := toDual ℝ ℂ e
  let h := fun x : ℂ => ω * (L x - c)
  let a := fun x : ℂ => ω * Real.tan (h x)
  let g := fun x : ℂ => a x * (f x * f x)
  have cosNe (x : ℂ) (hx : x ∈ tsupport f) : Real.cos (h x) ≠ 0 :=
    (Real.cos_pos_of_mem_Ioo (abs_lt.mp (strip x (support hx)))).ne'
  have dh (x : ℂ) : HasFDerivAt h (ω • L) x := (L.hasFDerivAt.sub_const c).const_smul ω
  have da (x : ℂ) (hx : x ∈ tsupport f) :
      HasFDerivAt a ((ω^2 + (a x)^2) • L) x := by
    have H := (((Real.hasDerivAt_tan (cosNe x hx)).comp_hasFDerivAt x (dh x)).const_smul ω)
    convert H using 1
    simp only [smul_smul, ← Real.inv_one_add_tan_sq (cosNe x hx), one_div, inv_inv, a]
    congr 1
    ring
  have cg : ContDiff ℝ 1 g := contDiff_iff_contDiffAt.mpr fun x => by
    by_cases hx : x ∈ tsupport f
    · have ch : ContDiff ℝ 1 h := contDiff_const.mul (L.contDiff.sub contDiff_const)
      exact (contDiffAt_const.mul ((Real.contDiffAt_tan.mpr (cosNe x hx)).comp x ch.contDiffAt)).mul
        (hf.contDiffAt.mul hf.contDiffAt)
    · apply (contDiffAt_const (c := (0:ℝ))).congr_of_eventuallyEq
      filter_upwards [notMem_tsupport_iff_eventuallyEq.mp hx] with y hy
      simp [g,hy]
  have cgSupport : HasCompactSupport g := hc.mul_right.mul_left
  have lengths (x : ℂ) : (fderiv ℝ f x e)^2 ≤ ‖fderiv ℝ f x‖^2 := by
    have hle := (fderiv ℝ f x).le_opNorm e
    rw [unit,mul_one,Real.norm_eq_abs] at hle
    simpa only [sq_abs] using pow_le_pow_left₀ (abs_nonneg _) hle 2
  have est (x : ℂ) : ω^2 * ‖f x‖^2 ≤ fderiv ℝ g x e + ‖fderiv ℝ f x‖^2 := by
    rw [Real.norm_eq_abs,sq_abs]
    by_cases hx : x ∈ tsupport f
    · have df := hf.differentiable le_rfl x
      have dg := ((da x hx).mul (df.hasFDerivAt.mul df.hasFDerivAt)).fderiv
      have eval := congrArg (fun F : ℂ →L[ℝ] ℝ => F e) dg
      change fderiv ℝ g x e = _ at eval
      simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, smul_eq_mul, L,
        toDual_apply, real_inner_self_eq_norm_sq, unit, one_pow, mul_one, Pi.mul_apply] at eval
      rw [eval]
      nlinarith only [lengths x, sq_nonneg (a x * f x + fderiv ℝ f x e)]
    · have hg : x ∉ tsupport g := fun hxg => hx (tsupport_mul_subset_left (tsupport_mul_subset_right hxg))
      rw [(notMem_tsupport_iff_eventuallyEq.mp hx).self_of_nhds, fderiv_of_notMem_tsupport ℝ hg]
      simp
  have fint : Integrable (fun x => ‖f x‖^2) volume :=
    by simpa only [sq] using (hf.continuous.norm.mul hf.continuous.norm).integrable_of_hasCompactSupport
        (hc.norm.mul_right (f' := fun x => ‖f x‖))
  have dc := hf.continuous_fderiv le_rfl
  have dfint : Integrable (fun x => ‖fderiv ℝ f x‖^2) volume :=
    by simpa only [sq] using (dc.norm.mul dc.norm).integrable_of_hasCompactSupport
        ((hc.fderiv ℝ).norm.mul_right (f' := fun x => ‖fderiv ℝ f x‖))
  have dgint : Integrable (fun x => fderiv ℝ g x e) volume :=
    ((cg.continuous_fderiv le_rfl).clm_apply continuous_const).integrable_of_hasCompactSupport
      (cgSupport.fderiv_apply ℝ e)
  have lb := integral_mono (fint.const_mul (ω^2)) (dgint.add dfint) est
  simp only [Pi.add_apply,integral_const_mul,integral_add dgint dfint,
    Schiffer.ChamberCost.integral_fderiv_compact volume cg cgSupport e,zero_add] at lb
  have fLp : MemLp f 2 volume := hf.continuous.memLp_of_hasCompactSupport hc
  have fpos : 0 < (eLpNorm f 2 volume).toReal := by
    apply ENNReal.toReal_pos _ fLp.eLpNorm_lt_top.ne
    intro zero
    exact nonzero (eq_of_ae_eq ((eLpNorm_eq_zero_iff hf.continuous.aestronglyMeasurable
      (by norm_num)).mp zero) hf.continuous continuous_zero)
  have dfLp : MemLp (fderiv ℝ f) 2 volume := dc.memLp_of_hasCompactSupport (hc.fderiv ℝ)
  rw [← Schiffer.ChamberCost.lp_two_sq volume fLp, ← Schiffer.ChamberCost.lp_two_sq volume dfLp, ← mul_pow] at lb
  exact (mul_lt_mul_of_pos_right lt fpos).not_ge ((le_of_sq_le_sq lb
    ENNReal.toReal_nonneg).trans cost)

/-- A bounded physical chamber cannot fit in a slab of width less than π/k. -/
theorem ClassicalField.boundedChamber_not_in_strip {u : ℂ → ℂ}
    (field : p.ClassicalField (closure D) u) (obstacle : OpenObstacle D)
    {A : Set ℂ} (hA : A ∈ boundedChambers (closure D) u)
    {e : ℂ} (unit : ‖e‖ = 1) (c : ℝ) {w : ℝ} (pos : 0 < w)
    (narrow : p.k*w < Real.pi/2) : ¬ ∀ x ∈ A, |⟪e,x⟫_ℝ - c| ≤ w := by
  intro inside
  obtain ⟨ω,kω,ωw⟩ := exists_between ((lt_div_iff₀ pos).mpr narrow)
  obtain ⟨K,kK,Kω⟩ := exists_between kω
  let v := (closure D)ᶜ.indicator u
  have solved := (field.extend (by simp) obstacle.solid.compact).1
  have fluid : {x | v x ≠ 0} ⊆ (closure D)ᶜ := fun x hx hz => hx (solved.zero x hz)
  have chamber : IsChamber v A := hA.1
  obtain ⟨x,hx,eq⟩ := chamber
  have hxA : x ∈ A := eq ▸ mem_connectedComponentIn (F := {y | v y ≠ 0}) hx
  let P := toDual ℝ ℂ (v x)
  have hp : 0 < P (v x) := by
    simp only [P,toDual_apply,real_inner_self_eq_norm_sq]
    positivity
  have test := projected_positive_tests volume solved.continuous
    (fun y hy => (solved.analytic y (fluid hy)).contDiffAt.contDiffWithinAt) p.positive
    (fun y hy => solved.pde y (fluid hy)) hA.1 hA.2 P hxA hp kK
  apply strip_test Kω e unit c _ test
  intro y hy
  have posω := p.positive.trans kω
  rw [abs_mul,abs_of_pos posω]
  exact (mul_le_mul_of_nonneg_left (inside y hy.1) posω.le).trans_lt ((lt_div_iff₀ pos).mp ωw)

/-- Possible deletions may be long, provided each piece fits in its own slab
of width less than π/k. Its direction and width may vary with the piece. -/
theorem openList_eq_of_strip_deletion {ι : Type*} [Finite ι] (hD : D ∈ p.openList)
    (hT : T ∈ p.openList) (sub : D ⊆ T) (K : ι → Set ℂ)
    (compact : ∀ i, IsCompact (K i)) (apart : Pairwise fun i j => Disjoint (K i) (K j))
    (cover : T \ closure D ⊆ ⋃ i, K i)
    (strips : ∀ i, ∃ (e : ℂ) (c w : ℝ), ‖e‖ = 1 ∧ 0 < w ∧ p.k*w < Real.pi/2 ∧
      ∀ x ∈ K i, |⟪e,x⟫_ℝ - c| ≤ w) :
    D = T := by
  by_contra ne
  obtain ⟨d,u,hu⟩ := hD
  obtain ⟨t,v,hv⟩ := hT
  obtain ⟨A,hA,i,inside⟩ :=
    nested_deletion_piece d t hu hv (sub.ssubset_of_ne ne) K compact apart cover
  obtain ⟨e,c,w,unit,pos,narrow,strip⟩ := strips i
  exact hu.boundedChamber_not_in_strip d hA unit c pos narrow (fun x hx => strip x (inside hx))

/-- In particular a common disk radius r with 2kr < π suffices. -/
theorem openList_eq_of_disk_diameter {ι : Type*} [Finite ι] (hD : D ∈ p.openList)
    (hT : T ∈ p.openList) (sub : D ⊆ T) (K : ι → Set ℂ)
    (compact : ∀ i, IsCompact (K i)) (apart : Pairwise fun i j => Disjoint (K i) (K j))
    (cover : T \ closure D ⊆ ⋃ i, K i) (c : ι → ℂ) {r : ℝ} (pos : 0 < r)
    (disks : ∀ i, K i ⊆ closedBall (c i) r) (narrow : 2*p.k*r < Real.pi) :
    D = T := by
  apply openList_eq_of_strip_deletion hD hT sub K compact apart cover
  intro i
  refine ⟨1,⟪(1:ℂ), c i⟫_ℝ,r,norm_one,pos,by linarith,?_⟩
  intro x hx
  rw [← inner_sub_right]
  have bound := abs_real_inner_le_norm (1:ℂ) (x-c i)
  rw [norm_one,one_mul] at bound
  exact bound.trans (by simpa only [mem_closedBall,dist_eq_norm] using disks i hx)

end Schiffer.Wave
