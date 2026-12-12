import OneWaveAngularField
import OneWaveRegularRead

/-! # Bounded evaluation of the scattered field of a regular unit-disk datum -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter AddCircle
open scoped Topology
noncomputable section
local instance : Fact (0 < 2*π) := ⟨by positivity⟩

/-- At a fixed observation point outside a disk, the scattered field is a
bounded complex-linear functional on the regular incident data. The proof
estimates its Fourier readout functionals before summing the series; it
uses only exterior separation and the compact radial bound. -/
private theorem scatter_clm_generic {U : Type} [NormedAddCommGroup U] [NormedSpace ℂ U] {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    (d : Disk) (ht : 0 < d.radius) (read : ℤ → U →L[ℂ] ℂ) (norm_read : ∀ k, ‖read k‖ ≤ 1)
    (trace : U → C(Angle,ℂ)) (read_eq : ∀ k f, read k f = fourierCoeff (trace f) k) (x : ℂ)
    (hx : d.radius < dist x d.center) :
    ∃ L : U →L[ℂ] ℂ, ∀ f, L f =
      diskScatter (fun n (r:ℝ) => H n r) (trace f) d x := by
  let R := dist x d.center
  let t := d.radius
  let θ : Angle := (x-d.center).arg
  have hr : 0 < R := ht.trans hx
  have subs : ({(R:ℂ)}:Set ℂ) ⊆ {z | 0 < z.re} := by rintro _ ⟨⟩; exact hr
  obtain ⟨C,hC,b⟩ := h.compact_ratio {(R:ℂ)} isCompact_singleton subs t ht
  let ratio (n : ℕ) := H n R/H n t
  let pos (n : ℕ) : ℤ := (n:ℤ)+1
  let term (n : ℕ) := (-ratio (n+1) * fourier (pos n) θ) • read (pos n) +
    (-ratio (n+1) * fourier (-(pos n)) θ) • read (-(pos n))
  have one (n : ℕ) (k : ℤ) : ‖(-ratio n * fourier k θ) • read k‖ ≤ C*(t/R)^n := by
    have p : 0 ≤ t/R := div_nonneg ht.le hr.le
    apply ContinuousLinearMap.opNorm_le_bound _ (mul_nonneg hC (pow_nonneg p _))
    intro f
    change ‖(-ratio n*fourier k θ)*(read k f)‖ ≤ _
    rw [norm_mul,norm_mul,norm_neg,show ‖fourier k θ‖=1 from Circle.norm_coe _,mul_one]
    apply mul_le_mul _ _ (norm_nonneg _) (mul_nonneg hC (pow_nonneg p _))
    · simpa only [ratio,Complex.norm_real,Real.norm_of_nonneg hr.le] using b n _ (mem_singleton _)
    · exact ((read k).le_opNorm f).trans (mul_le_of_le_one_left (norm_nonneg _) (norm_read k))
  have geo := (summable_nat_add_iff 1).mpr (summable_geometric_of_lt_one (div_nonneg ht.le hr.le) ((div_lt_one hr).mpr hx))
  have sum : Summable term := (geo.mul_left (2*C)).of_norm_bounded (fun n => by
    exact (norm_add_le ..).trans ((add_le_add (one _ _) (one _ _)).trans_eq (by ring)))
  refine ⟨(-ratio 0) • read 0 + ∑' n, term n,?_⟩
  intro f
  change (-ratio 0)*(read 0 f)+(∑' n, term n) f = _
  have es := ((ContinuousLinearMap.apply ℂ ℂ f).hasSum sum.hasSum).tsum_eq
  change (∑' n, term n f)=(∑' n, term n) f at es
  rw [←es]
  rw [read_eq]
  change -ratio 0 * fourierCoeff (trace f) 0 + (∑' n, term n f) =
    -fourierCoeff _ 0 * ratio 0 + ∑' n, pairTerm _ _ t R θ n
  congr 1
  · ring
  · apply tsum_congr
    intro n
    change (-ratio (n+1)*fourier (pos n) θ)*(read (pos n) f) +
      (-ratio (n+1)*fourier (-(pos n)) θ)*(read (-(pos n)) f) = _
    rw [read_eq,read_eq]
    dsimp only [pairTerm,pos,ratio]
    ring

theorem HankelAnalytic.diskScatter_clm {H : ℕ → ℂ → ℂ} (h : HankelAnalytic H)
    (d : Disk) (ht : 0 < d.radius) (hs : |d.radius| ≤ 1) (x : ℂ)
    (hx : d.radius < dist x d.center) :
    ∃ L : OneWave.Regular 1 →L[ℂ] ℂ, ∀ f, L f =
      diskScatter (fun n (r:ℝ) => H n r) (OneWave.Regular.trace f d.radius hs) d x :=
  scatter_clm_generic h d ht (OneWave.Regular.read 1 d.radius hs)
    (OneWave.Regular.norm_read_le hs) (fun f => OneWave.Regular.trace f d.radius hs)
    (fun _ _ => rfl) x hx

end
end OneWave.DiskGeometry
