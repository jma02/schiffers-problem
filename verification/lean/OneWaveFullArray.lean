import OneWaveManyArray
import OneWaveDiskLimit

/-!
# One fixed array with independent regular inputs at every remote position

The physical array solving the approximation problem has a bounded linear
solution operator on the entire product of its local incident spaces. This
also allows incident fields arriving from a new source after the array
geometry has been fixed. No smallness is asserted for this larger operator.
-/

open Set Metric Topology Filter MeasureTheory
open scoped Classical
noncomputable section
namespace OneWave
open DiskGeometry Observation Derivative Hankel Real

variable {M : Single}

theorem Observation.Isolated.linear_exterior (m : Isolated M)
    (d : Disk) (h : 0 < d.radius) (h' : d.radius < 1) :
    LinearAt (closedBall d.center d.radius)ᶜ (M.scatter d) := by
  intro x hx
  have ht := (abs_of_pos h).trans_le h'.le
  have ext : d.radius < dist x d.center := lt_of_not_ge (by exact hx)
  obtain ⟨L,hL⟩ := outgoing.toHankelAnalytic.diskScatter_clm d h ht x ext
  refine ⟨L.restrictScalars ℝ,fun f => ?_⟩
  change L f = _
  rw [hL,m.scatter_eq_diskScatter d h h' f ext,Observation.trace,dif_pos ht]
  rfl

variable {V : Type} [NormedAddCommGroup V] [NormedSpace ℝ V]
  {Y : Type} [NormedAddCommGroup Y] [NormedSpace ℝ Y] {K : Set ℂ}

theorem Observation.LinearAt.comp {u : V → ℂ → ℂ} (H : LinearAt K u)
    (L : Y →L[ℝ] V) : LinearAt K (fun y => u (L y)) := by
  intro z hz
  obtain ⟨A,hA⟩ := H z hz
  exact ⟨A.comp L,fun y => hA (L y)⟩

theorem Observation.LinearAt.sum {ι : Type} {J : Finset ι} {u : ι → V → ℂ → ℂ}
    (H : ∀ i ∈ J, LinearAt K (u i)) : LinearAt K (fun y => ∑ i ∈ J, u i y) := by
  intro z hz
  have H' : ∀ i ∈ J, ∃ A : V →L[ℝ] ℂ, ∀ v, A v = u i v z :=
    fun i hi => H i hi z hz
  choose! A hA using H'
  refine ⟨∑ i ∈ J, A i,fun v => ?_⟩
  dsimp only
  rw [ContinuousLinearMap.sum_apply,Finset.sum_apply]
  exact Finset.sum_congr rfl fun i hi => hA i hi v

namespace Many

private theorem continuous_inverse [CompleteSpace V] (T : V →L[ℝ] V)
    (h : ∃ R : V → V, ∀ f u, f + T u = u ↔ R f = u) :
    ∃ R : V →L[ℝ] V, ∀ f u, f + T u = u ↔ R f = u := by
  obtain ⟨R,hR⟩ := h
  let L := ContinuousLinearMap.id ℝ V - T
  have eq (f u : V) : L u = f ↔ R f = u := by
    change u - T u = f ↔ _
    rw [← hR,sub_eq_iff_eq_add,eq_comm]
  have hk : LinearMap.ker L.toLinearMap = ⊥ := by
    apply LinearMap.ker_eq_bot.mpr
    intro x y hxy
    exact ((eq (L y) x).mp hxy).symm.trans ((eq (L y) y).mp rfl)
  have hr : LinearMap.range L.toLinearMap = ⊤ :=
    LinearMap.range_eq_top.mpr fun f => ⟨R f,(eq _ _).mpr rfl⟩
  let A := ContinuousLinearEquiv.ofBijective L hk hr
  refine ⟨A.symm.toContinuousLinearMap,fun f u => ?_⟩
  rw [hR,← eq]
  exact eq_comm.trans A.symm_apply_eq.symm

abbrev Reports (W : Finset ℂ) := (↥W → Input)

/-- The remote positions include the inactive sites of the chosen rings.
The field is generated only by the actual solid disks. -/
structure FullArray (B : ℝ) where
  config : Configuration B
  centers : Finset ℂ
  apart : ∀ x ∈ centers, ∀ y ∈ centers, x ≠ y → 3 ≤ dist x y
  remote : ∀ x ∈ centers, 2*B+3 ≤ ‖x‖
  included : ∀ d ∈ config.val, d.center ∈ centers
  receive : Reports centers →L[ℝ] Regular B
  wave : Reports centers → ℂ → ℂ
  scattered : ∀ f, Emitted (disksOf config) (wave f)
  linear : LinearAt (disksOf config)ᶜ wave
  central : ∀ f z, z ∈ closedBall (0:ℂ) B → Regular.value (receive f) z = wave f z
  wall : ∀ f d (hd : d ∈ config.val) x, dist x d.center = d.radius →
    wave f x = -Regular.value (f ⟨d.center,included d hd⟩) (x-d.center)

variable {B h : ℝ} {q : ℕ}

namespace FullArray
variable (A : FullArray B)

def planeData (θ : ℝ) : Reports A.centers := fun y => plane 1 y θ

def background (θ : ℝ) := plane B 0 θ + A.receive (A.planeData θ)

def launchData (hh : 0 < h) (hh' : h ≤ 1) (E : Emitter h) (s : Fin q → ℂ) :
    Inputs q →L[ℝ] Reports A.centers :=
  ContinuousLinearMap.pi fun y => sumLaunch hh hh' E s y

def returned (hh : 0 < h) (hh' : h ≤ 1) (E : Emitter h) (s : Fin q → ℂ) :
    Inputs q →L[ℝ] Regular B := A.receive.comp (A.launchData hh hh' E s)

end FullArray

private theorem local_values (W : Finset ℂ)
    (apart : ∀ x ∈ W, ∀ y ∈ W, x ≠ y → 3 ≤ dist x y)
    (f : Reports W) :
    ∃ inc : ℂ → ℂ, ∀ y (hy : y ∈ W) x, dist x y ≤ 1 →
      inc x = Regular.value (f ⟨y,hy⟩) (x-y) := by
  refine ⟨fun x => ∑ w : ↥W, if dist x w.val ≤ 1 then Regular.value (f w) (x-w.val)
    else 0,fun y hy x hx => ?_⟩
  dsimp only
  rw [Fintype.sum_eq_single (⟨y,hy⟩ : ↥W)]
  · exact if_pos hx
  · intro w hw
    apply if_neg
    intro h
    have far := apart w.val w.property y hy (fun e => hw (Subtype.ext e))
    linarith only [far,dist_triangle_left w.val y x,h,hx]

open Angular

set_option maxHeartbeats 1800000 in
theorem full_array_family (m : Isolated M) (a : ℝ) (hB : 0 ≤ B) (hh : 0 < h)
    (hh' : h ≤ 1) (E : Emitter h) (s : Fin q → ℂ) (inside : ∀ i, ‖s i‖ < B)
    (density : ℝ → ℂ) (hc : Continuous density) :
    Realization.ArrayFamily (plane B 0 a)
      (⨍ t in Icc a (a+2*π), density t • plane B 0 t)
      (fun A : FullArray B => A.background a) (fun A C => A.returned hh hh' E s C) := by
  let D := manySystem m hB hh hh' E a s inside
  let regs := manyFields m hB hh hh' E a s inside
  let charts := manyCharts m hB hh hh' E a s inside
  have cent := central_reads m hB hh hh' E a
  have loc := local_reads m hB hh hh' E a
  have val := center_value m hB hh hh' E a
  apply D.buildFamily κ_ne rfl hc rfl amplitude_expansion
    (cent.expansion _ _ _ zero_outgoing charts.incident_norm val)
    (fun z => (loc z).expansion _ _ _ zero_outgoing charts.incident_norm val)
    (charts.density_decay loc)
  intro g v N hN n mono good pair inverse
  let S : Configuration B := ⟨v.disks N n,v.valid hN κ_ne n good pair⟩
  let W := Finset.univ.biUnion (fun r : Fin N => Finset.univ.image (v.center (n r)))
  have mem (x : ℂ) : x ∈ W ↔ ∃ (r : Fin N) (j : Fin (n r)), v.center (n r) j = x := by
    simp [W]
  have apart (x : ℂ) (hx : x ∈ W) (y : ℂ) (hy : y ∈ W) (hne : x ≠ y) :
      3 ≤ dist x y := by
    obtain ⟨r,j,rfl⟩ := (mem x).mp hx
    obtain ⟨t,i,rfl⟩ := (mem y).mp hy
    apply v.separated_sites n pair t r i j
    by_cases e : t = r
    · subst t
      exact Or.inr fun e => hne (congrArg (v.center (n r)) (Fin.ext e.symm))
    · exact Or.inl e
  have remote (x : ℂ) (hx : x ∈ W) : 2*B+3 ≤ ‖x‖ := by
    obtain ⟨r,j,rfl⟩ := (mem x).mp hx
    rw [v.norm_center]
    exact (good r).trans (le_add_of_nonneg_right (v.shift_nonneg ..))
  have included (d : Disk) (hd : d ∈ S.val) : d.center ∈ W := by
    obtain ⟨r,j,_,rfl⟩ := (v.mem_disks n d).mp hd
    exact (mem _).mpr ⟨r,j,rfl⟩
  let I := ∀ r : Fin N, Fin (n r) → Input
  obtain ⟨R,solve⟩ := continuous_inverse _ inverse
  let feed : Reports W →L[ℝ] I := .pi fun r => .pi fun j =>
    .proj ⟨v.center (n r) j,(mem _).mpr ⟨r,j,rfl⟩⟩
  let solved := R.comp feed
  let receive : Reports W →L[ℝ] Regular B :=
    ∑ r, (D.centerMap v N (n r)).comp ((ContinuousLinearMap.proj r).comp solved)
  let wave := fun f => summed v M.scatter n (solved f)
  have read_eq (f : Reports W) :
      receive f = ∑ r, D.centerMap v N (n r) (solved f r) := by
    dsimp only [receive]
    rw [ContinuousLinearMap.sum_apply]
    rfl
  have physical (f : Reports W) :
      (∀ d (hd : d ∈ S.val) x, dist x d.center = d.radius →
        wave f x = -Regular.value (f ⟨d.center,included d hd⟩) (x-d.center)) ∧
      ∀ z ∈ closedBall (0:ℂ) B, Regular.value (receive f) z = wave f z := by
    obtain ⟨inc,exactAt⟩ := local_values W apart f
    have data (r : Fin N) (j : Fin (n r)) (z : ℂ) (hz : ‖z‖ ≤ 1) :
        regs.localValue (feed f r j) z = inc (v.center (n r) j + z) := by
      rw [exactAt _ ((mem _).mpr ⟨r,j,rfl⟩) _ (by simpa using hz),add_sub_cancel_left]
      rfl
    have id := regs.sum_identity v D hN κ_ne n mono good pair inc (feed f) (solved f)
      data ((solve _ _).mpr rfl)
    constructor
    · intro d hd x hx
      exact (id.1 d hd x hx).trans (congrArg Neg.neg
        (exactAt _ (included d hd) x (hx.trans_le (S.property.1 _ hd).2.1.le)))
    · intro z hz
      rw [read_eq]
      exact (id.2 z hz).symm
  have linear : LinearAt (disksOf S)ᶜ wave := by
    unfold wave summed
    apply LinearAt.sum
    intro r _
    apply LinearAt.sum
    intro j hj
    let d := v.site N (n r) j
    have hd : d ∈ S.val := (v.mem_disks n d).mpr ⟨r,j,(Finset.mem_filter.mp hj).2,rfl⟩
    have hv := S.property.1 _ hd
    let read : Reports W →L[ℝ] Input :=
      (ContinuousLinearMap.proj j).comp ((ContinuousLinearMap.proj r).comp solved)
    have lin := (m.linear_exterior d hv.1 hv.2.1).comp read
    intro x hx
    exact lin x (fun h => hx (mem_iUnion₂.mpr ⟨d,hd,h⟩))
  have emitted (f : Reports W) : Emitted (disksOf S) (wave f) := by
    have compact : IsCompact (disksOf S) :=
      S.val.isCompact_biUnion fun _ _ => isCompact_closedBall ..
    apply emitted_of_span compact _ (summed_mem v M.scatter n (solved f))
    rintro _ ⟨d,hd,u,rfl⟩
    have hv := S.property.1 d hd
    exact (m.source d hv.1 hv.2.1 u).restrict (fun _ hz => mem_iUnion₂.mpr ⟨d,hd,hz⟩)
  let A : FullArray B := ⟨S,W,apart,remote,included,receive,wave,emitted,linear,
    fun f => (physical f).2,fun f => (physical f).1⟩
  refine ⟨A,?_,?_⟩
  · intro u hu
    change plane B 0 a + receive (A.planeData a) = _
    rw [read_eq]
    have he : solved (A.planeData a) = u := (solve _ _).mp hu
    rw [he]
    rfl
  · intro c u hu
    change receive (A.launchData hh hh' E s c) = _
    rw [read_eq]
    have he : solved (A.launchData hh hh' E s c) = u := (solve _ _).mp hu
    rw [he]

/-- This array approximates the desired background and has small return on
the original collection of central sources. Its full solution map remains
available for inputs arriving from other sources. -/
theorem many_full_array (m : Isolated M) (a : ℝ) (hB : 0 ≤ B) (hh : 0 < h)
    (hh' : h ≤ 1) (E : Emitter h) (s : Fin q → ℂ) (inside : ∀ i, ‖s i‖ < B)
    (density : ℝ → ℂ) (hc : Continuous density) {ε : ℝ} (pos : 0 < ε) :
    ∃ A : FullArray B,
      ‖A.background a - (⨍ t in Icc a (a+2*π), density t • plane B 0 t)‖ < ε ∧
      ‖A.returned hh hh' E s‖ < ε := by
  have family := full_array_family m a hB hh hh' E s inside density hc
  obtain ⟨A,T,hT,hb,ht⟩ := Realization.simultaneous_approximation family pos
  have eq : A.returned hh hh' E s = T := by
    apply ContinuousLinearMap.ext
    exact fun x => (hT x).symm
  exact ⟨A,hb,eq.symm ▸ ht⟩

end Many
end OneWave
