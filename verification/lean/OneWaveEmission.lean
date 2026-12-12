import OneWaveLaunch

/-!
# Physical interpretation of the outgoing angular series

The far field is insensitive to an arbitrary extension inside the source
disk. The boundary value is retained when passing to a different formula
for the same series.
-/

open Set Metric Filter Topology MeasureTheory InnerProductSpace Schiffer
open scoped Classical
noncomputable section

namespace OneWave.DiskGeometry
variable {D : Set ℂ} {u v : ℂ → ℂ}

theorem Emitted.congr (hu : Emitted D u) (hd : IsCompact D) (he : EqOn v u (closure Dᶜ)) :
    Emitted D v := by
  have hv (x : ℂ) (hx : x ∈ Dᶜ) : v =ᶠ[𝓝 x] u :=
    mem_of_superset (hd.isClosed.isOpen_compl.mem_nhds hx) (fun _ h => he (subset_closure h))
  have ho : v =ᶠ[cocompact ℂ] u :=
    mem_of_superset hd.compl_mem_cocompact (fun _ h => he (subset_closure h))
  refine ⟨hu.continuous.congr he,fun x hx => (hu.analytic x hx).congr (hv x hx).symm,?_,?_⟩
  · intro x hx
    have h : laplacian v x = laplacian u x := by
      simp only [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,((hv x hx).iteratedFDeriv ℝ 2).self_of_nhds]
    rw [h,hu.pde x hx,(hv x hx).self_of_nhds]
  obtain ⟨dec,out,F,far⟩ := hu.far
  refine ⟨dec.congr' ho.symm,out.congr' ?_,F,far.congr' ?_⟩
  · filter_upwards [hd.compl_mem_cocompact] with x hx
    rw [(hv x hx).fderiv_eq,(hv x hx).self_of_nhds]
  · filter_upwards [ho] with x hx using by rw [hx]

theorem Emitted.disk_congr {c : ℂ} {r : ℝ} (hu : Emitted (closedBall c r) u)
    (he : ∀ x : ℂ, r ≤ dist x c → v x = u x) : Emitted (closedBall c r) v := by
  apply hu.congr (isCompact_closedBall ..)
  intro x hx
  apply he
  apply closure_minimal (s:= (closedBall c r)ᶜ) (t:={x | r ≤ dist x c}) _
    (isClosed_le continuous_const (continuous_id.dist continuous_const)) hx
  exact fun z hz => (lt_of_not_ge (show ¬dist z c ≤ r from hz)).le

end OneWave.DiskGeometry

namespace OneWave.Observation
open DiskGeometry Derivative Hankel Real
local instance : Fact (0 < 2*π) := ⟨by positivity⟩

def SeriesRadiate : Prop :=
  ∀ t : ℝ, 0 < t → t ≤ 1 → ∀ (c : ℤ → ℂ), Summable c → ∀ y : ℂ,
    Emitted (closedBall y t) (angularField H t c y)

theorem SeriesRadiate.central (s : SeriesRadiate) (t : ℝ) (ht : 0 < t) (ht' : t ≤ 1) :
    Emitter t := by
  intro v
  apply (s t ht ht' v (norm_sum v).summable.of_norm 0).disk_congr
  intro x hx
  rw [dist_zero_right] at hx
  exact control_eq t v (norm_pos_iff.mp (ht.trans_le hx))

theorem SeriesRadiate.disk (s : SeriesRadiate) (d : Disk) (ht : 0 < d.radius) (ht' : d.radius ≤ 1)
    (g : C(Angle,ℂ)) (hs : Summable (fourierCoeff g)) :
    Emitted (closedBall d.center d.radius) (diskScatter realH g d) := by
  have h := (s d.radius ht ht' (fourierCoeff g) hs d.center).smul (-1) (isCompact_closedBall ..)
  apply h.disk_congr
  intro x hx
  rw [Pi.smul_apply,neg_one_smul]
  exact outgoing.diskScatter_eq_neg_angularField g d ht hs hx

end OneWave.Observation
