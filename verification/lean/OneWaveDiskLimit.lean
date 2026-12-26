import OneWaveCounterexample
import OneWaveManyGeometry
import WaveForwardUniqueness

/-! # First variation of the physical response to a small disk

The radius is exponentially small in the reciprocal of the perturbation
parameter. At any fixed positive separation from the disk center the
leading response is uniform in the center, observation point and incident
field in the unit ball of the completed input space.
-/

open Set Metric Filter Topology Real
open scoped Classical
noncomputable section

namespace OneWave.Observation
open DiskGeometry Hankel

local instance : Fact (0 < 2*π) := ⟨by positivity⟩
open private trace_eq trace_sum trace_at from OneWaveIsolated

/-- The exterior field of any physical isolated-disk model agrees with the
Fourier series for the prescribed boundary trace. -/
theorem Isolated.scatter_eq_diskScatter {M : Single} (hM : Isolated M)
    (d : Disk) (ht : 0 < d.radius) (ht' : d.radius < 1) (f : Input) {x : ℂ}
    (hx : d.radius < dist x d.center) :
    M.scatter d f x = diskScatter realH (trace d.radius f) d x := by
  let D := closedBall d.center d.radius
  have hD := (Many.ofPiece (Piece.closedDisk d.center ht)).solid_walls.1
  let v := diskScatter realH (trace d.radius f) d
  let g := plane 1 d.center 0 - f
  let w := M.scatter d g
  have addWall {b : ℂ → ℂ} (wall : ∀ z, dist z d.center = d.radius →
      b z = -Regular.value f (z-d.center)) :
      ∀ z ∈ frontier D, (incidentPhase 0 + (w + b)) z = 0 := by
    intro z hz
    have hr : dist z d.center = d.radius := by
      simpa only [D,frontier_closedBall _ ht.ne', mem_sphere] using hz
    have hsub : z - d.center ∈ closedBall (0:ℂ) 1 := by
      rw [mem_closedBall_zero_iff, ← dist_eq_norm, hr]
      exact ht'.le
    have hg : Regular.value g (z - d.center) =
        Regular.value (plane 1 d.center 0) (z-d.center) - Regular.value f (z-d.center) :=
      map_sub (Regular.eval 1 (z-d.center)) _ _
    simp only [Pi.add_apply,w,hM.wall d ht ht' g z hr,hg,plane_value 0 hsub,
      add_sub_cancel,wall z hr]
    abel
  have hv := all_series_radiate.disk d ht ht'.le (trace d.radius f) (trace_sum ht ht' f)
  have hw := hM.source d ht ht' g
  obtain ⟨F,hu,_⟩ := (hw.add (hM.source d ht ht' f) hD.compact).solve 0 hD.compact
    (addWall (hM.wall d ht ht' f))
  obtain ⟨G,hv',_⟩ := (hw.add hv hD.compact).solve 0 hD.compact (addWall (b:=v) (by
    intro z hz
    rw [show v z = diskScatter realH (trace d.radius f) d z from rfl,
      diskScatter_wall _ _ (trace_sum ht ht' f) (fun n => nonzero n ht) hz,
      trace_at ht ht' f (by rwa [← dist_eq_norm])]))
  have eq := (hu.forward_unique (by simp) hD hv' rfl rfl).1
  have hi : x ∈ (closedBall d.center d.radius)ᶜ := not_le.mpr hx
  have val := congrFun eq x
  simp only [indicator_of_mem hi,Pi.add_apply,add_right_inj] at val
  exact val

/-- Bound the ratios of all positive orders with both radii varying. -/
private theorem bounded_radius_ratios :
    ∃ K ≥ 0, ∀ n : ℕ, ∀ r ∈ Ioc (0:ℝ) 2, ∀ t ∈ Ioc (0:ℝ) 1,
      ‖realH (n+1) r / realH (n+1) t‖ ≤ K*(t/r)^(n+1) := by
  obtain ⟨A,hA,up⟩ := real_upper 2
  obtain ⟨B,hB,inv⟩ := real_inverse (R:=1) zero_lt_one
  refine ⟨A*B,by positivity,fun n r hr t ht => ?_⟩
  have e : realH (n+1) r / realH (n+1) t =
      (D (n+1) r * (D (n+1) t)⁻¹) * (((t:ℂ)/(r:ℂ))^(n+1)) := by
    unfold realH D
    rw [div_pow]
    field_simp [Complex.ofReal_ne_zero.mpr hr.1.ne', Complex.ofReal_ne_zero.mpr ht.1.ne',
      scale_ne, Hankel.nonzero (n+1) ht.1]
  rw [e,norm_mul,norm_pow,norm_div,Complex.norm_real,Complex.norm_real,
    Real.norm_of_nonneg ht.1.le, Real.norm_of_nonneg hr.1.le,norm_mul]
  exact mul_le_mul_of_nonneg_right
    (mul_le_mul (up n r hr.1 hr.2) (inv n t ht.1 ht.2) (norm_nonneg _) (by positivity))
    (pow_nonneg (div_nonneg ht.1.le hr.1.le) _)

private theorem annulus_remainder {ρ : ℝ} (hρ : 0 < ρ) :
    ∃ C ≥ 0, ∃ τ > 0, ∀ d : Disk, 0 < d.radius → d.radius < τ →
      ∀ f : Input, ∀ x : ℂ, dist x d.center ∈ Icc ρ 2 →
      ‖diskScatter realH (trace d.radius f) d x -
        (amplitude d.radius * Regular.value f 0) * realH 0 (dist x d.center)‖ ≤
        C*d.radius^2*‖f‖ := by
  obtain ⟨K,hK,ratios⟩ := bounded_radius_ratios
  obtain ⟨A,hA,osc⟩ := Regular.oscillation (L:=1) zero_lt_one
  let c := min 1 ρ
  have hc : 0 < c := lt_min zero_lt_one hρ
  have hc1 : c ≤ 1 := min_le_left ..
  refine ⟨16*A*K/c^2,by positivity,c/4,by positivity,?_⟩
  intro d ht ht' f x hR
  let t := d.radius
  let r := dist x d.center
  have hr : 0 < r := hρ.trans_le hR.1
  have ht1 : t < 1/2 := by dsimp [t]; linarith
  have ht1' : t < 1 := ht1.trans (by norm_num)
  have qt : t ≤ t/c := (le_div_iff₀ hc).mpr (mul_le_of_le_one_right ht.le hc1)
  have qsmall : t/c ≤ 1/4 := (div_le_iff₀ hc).mpr (by dsimp [t]; linarith)
  let H' := fun n (v : ℝ) => realH n (v*c)
  have reduce (a : ℝ) : a/c*c = a := div_mul_cancel₀ _ hc.ne'
  have ratio (n : ℕ) :
      ‖H' (n+1) (r/c) / H' (n+1) (t/c)‖ ≤ K*((n:ℝ)+1)*(2*(t/c))^(n+1) := by
    simp only [H',reduce]
    apply (ratios n r ⟨hr,hR.2⟩ t ⟨ht,ht1'.le⟩).trans
    have divle := div_le_div_of_nonneg_left ht.le hc ((min_le_right 1 ρ).trans hR.1)
    apply mul_le_mul _ (pow_le_pow_left₀ (by positivity) (divle.trans (by linarith [div_pos ht hc])) _)
      (by positivity) (by positivity)
    exact le_mul_of_one_le_right hK (by linarith [Nat.cast_nonneg (α:=ℝ) n])
  have oscill (θ : Angle) : ‖trace d.radius f θ - Regular.value f 0‖ ≤ (A*‖f‖)*(t/c) := by
    rw [trace_eq ht ht1']
    exact (osc t ⟨ht.le,ht1.le⟩ f θ).trans (mul_le_mul_of_nonneg_left qt (by positivity))
  have tail := (diskScatter_tail (H:=H') (trace d.radius f) (Regular.value f 0)
    (div_pos ht hc) qsmall (mul_nonneg hA (norm_nonneg f)) hK oscill ratio
    ((x-d.center).arg:Angle)).2
  simp only [pairTerm,H',reduce] at tail
  have mean : fourierCoeff (trace d.radius f) 0 = RegularBessel.Jc 0 t * Regular.value f 0 := by
    rw [trace_eq ht ht1']
    exact Regular.read_zero f ⟨ht,ht1'⟩
  unfold diskScatter
  rw [mean]
  change ‖-(RegularBessel.Jc 0 t * Regular.value f 0) * (realH 0 r / realH 0 t) + _ -
    (amplitude t * Regular.value f 0) * realH 0 r‖ ≤ _
  rw [show -(RegularBessel.Jc 0 t * Regular.value f 0) * (realH 0 r / realH 0 t) =
    (amplitude t * Regular.value f 0) * realH 0 r by unfold amplitude; ring, add_sub_cancel_left]
  exact tail.trans_eq (by dsimp [t]; ring)


/-- The physical nonconstant modes have a quadratic radius remainder on the
whole complement of any fixed disk about the source. -/
theorem Isolated.separated_remainder {M : Single} (hM : Isolated M) {ρ : ℝ} (hρ : 0 < ρ) :
    ∃ C ≥ 0, ∃ τ > 0, ∀ d : Disk, 0 < d.radius → d.radius < τ →
      ∀ f : Input, ∀ x : ℂ, ρ ≤ dist x d.center →
      ‖M.scatter d f x - (amplitude d.radius * Regular.value f 0) * realH 0 (dist x d.center)‖ ≤
        C*d.radius^2*‖f‖ := by
  obtain ⟨A,hA,τ,hτ,near⟩ := annulus_remainder hρ
  obtain ⟨B,hB,σ,hσ,far⟩ := M.remainder
  refine ⟨max A B,hA.trans (le_max_left ..),min (min τ σ) (min ρ 1),
    lt_min (lt_min hτ hσ) (lt_min hρ zero_lt_one),?_⟩
  intro d ht hs f x hr
  obtain ⟨⟨ha,hb⟩,hsep,hsmall⟩ := (and_congr lt_min_iff lt_min_iff).mp (lt_min_iff.mp hs)
  by_cases hx : 2 ≤ dist x d.center
  · have b := far d ht hb f x hx
    rw [hM.center] at b
    exact b.trans (mul_le_mul_of_nonneg_right
      ((div_le_self (mul_nonneg hB (sq_nonneg _)) (Real.one_le_sqrt.mpr (one_le_two.trans hx))).trans
        (mul_le_mul_of_nonneg_right (le_max_right A B) (sq_nonneg _))) (norm_nonneg _))
  · rw [hM.scatter_eq_diskScatter d ht hsmall f (hsep.trans_le hr)]
    exact (near d ht ha f x ⟨hr,(lt_of_not_ge hx).le⟩).trans (by gcongr; exact le_max_left ..)

private theorem zeroMode_bound {ρ : ℝ} (hρ : 0 < ρ) :
    ∃ G ≥ 0, ∀ r ≥ ρ, ‖realH 0 r‖ ≤ G := by
  have hc : ContinuousOn (realH 0) (Icc ρ 2) := fun _ h =>
    (real_analytic 0 (hρ.trans_le h.1)).continuousAt.continuousWithinAt
  obtain ⟨A,ha⟩ := isCompact_Icc.exists_bound_of_continuousOn hc
  obtain ⟨B,hB,hb⟩ := common_decay
  refine ⟨max A B,hB.trans (le_max_right ..),fun r hr => ?_⟩
  by_cases h : 2 ≤ r
  · exact ((hb r h).1.trans (div_le_self hB (Real.one_le_sqrt.mpr (one_le_two.trans h)))).trans
      (le_max_right ..)
  · exact (ha r ⟨hr,(lt_of_not_ge h).le⟩).trans (le_max_left ..)

/-- The normalized single-disk error is at most a constant times the
perturbation parameter times the input norm, uniformly beyond radius ρ. -/
theorem Isolated.scaled_disk_error {M : Single} (hM : Isolated M) {ρ : ℝ} (hρ : 0 < ρ) :
    ∃ C ≥ 0, ∃ δ > 0, ∀ s ∈ Ioo (0:ℝ) δ, ∀ y x : ℂ, ρ ≤ dist x y → ∀ f : Input,
      ‖s⁻¹ • M.scatter ⟨y,exp (-s⁻¹)⟩ f x -
        (-Complex.I * (π:ℂ) / 2) * Regular.value f 0 * realH 0 (dist x y)‖ ≤
        C*s*‖f‖ := by
  obtain ⟨A,hA,τ,hτ,tail⟩ := hM.separated_remainder hρ
  obtain ⟨B,hB,σ,hσ,coef⟩ := amplitude_expansion
  obtain ⟨G,hG,green⟩ := zeroMode_bound hρ
  refine ⟨A+B*G,by positivity,min τ σ,lt_min hτ hσ,?_⟩
  intro s hs y x hr f
  let t := exp (-s⁻¹)
  have ht : 0 < t := exp_pos _
  have hts : t ≤ s := by
    dsimp [t]
    rw [exp_neg]
    exact inv_le_of_inv_le₀ hs.1 ((lt_add_one s⁻¹).le.trans (add_one_le_exp _))
  have logt : log (1/t) = s⁻¹ := by simp [t,one_div,log_inv,log_exp]
  let c : ℂ := -Complex.I * (π:ℂ)/2
  let v := Regular.value f 0
  let g := realH 0 (dist x y)
  have sc := coef t ht (hts.trans_lt (hs.2.trans_le (min_le_right ..)))
  have phase : -Complex.I * ((π / (2 * log (1/t)):ℝ):ℂ) = (s:ℂ)*c := by
    rw [logt]; push_cast; dsimp [c]; ring_nf; simp
  rw [phase, logt, inv_inv] at sc
  have rem := tail ⟨y,t⟩ ht (hts.trans_lt (hs.2.trans_le (min_le_left ..))) f x hr
  have scaled : ‖(amplitude t*v)*g-(((s:ℂ)*c)*v)*g‖ ≤ (B*s^2)*‖f‖*G := by
    rw [← sub_mul,← sub_mul,norm_mul,norm_mul]
    exact mul_le_mul (mul_le_mul sc (Regular.norm_value_le f 0) (norm_nonneg _) (by positivity))
      (green _ hr) (norm_nonneg _) (by positivity)
  have total := (norm_sub_le_norm_sub_add_norm_sub (M.scatter ⟨y,t⟩ f x) ((amplitude t*v)*g)
    ((((s:ℂ)*c)*v)*g)).trans (add_le_add rem scaled)
  have bound : ‖M.scatter ⟨y,t⟩ f x - (((s:ℂ)*c)*v)*g‖ ≤ (A+B*G)*s^2*‖f‖ := by
    apply total.trans
    calc
      A*t^2*‖f‖ + B*s^2*‖f‖*G ≤ A*s^2*‖f‖ + B*s^2*‖f‖*G := by
        gcongr
      _ = _ := by ring
  have sNe : (s:ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hs.1.ne'
  change ‖s⁻¹ • M.scatter ⟨y,t⟩ f x - c*v*g‖ ≤ _
  rw [show s⁻¹ • M.scatter ⟨y,t⟩ f x - c*v*g =
    s⁻¹ • (M.scatter ⟨y,t⟩ f x - (((s:ℂ)*c)*v)*g) by
    simp only [Complex.real_smul,Complex.ofReal_inv]; field_simp]
  rw [norm_smul,Real.norm_of_nonneg (inv_nonneg.mpr hs.1.le)]
  exact (mul_le_mul_of_nonneg_left bound (inv_nonneg.mpr hs.1.le)).trans_eq
    (by field_simp [hs.1.ne'])

/-- Uniform convergence on every separated exterior and the entire input unit ball. -/
theorem Isolated.uniform_scaled_disk_limit {M : Single} (hM : Isolated M) {ρ : ℝ}
    (hρ : 0 < ρ) {ε : ℝ} (hε : 0 < ε) :
    ∀ᶠ s : ℝ in 𝓝[>] 0, ∀ y x : ℂ, ρ ≤ dist x y → ∀ f : Input, ‖f‖ ≤ 1 →
      ‖s⁻¹ • M.scatter ⟨y,exp (-s⁻¹)⟩ f x -
        (-Complex.I * (π:ℂ) / 2) * Regular.value f 0 * realH 0 (dist x y)‖ < ε := by
  obtain ⟨C,hC,δ,hδ,bound⟩ := hM.scaled_disk_error hρ
  have pos : 0 < ε/(C+1) := by positivity
  filter_upwards [self_mem_nhdsWithin,
    mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (lt_min hδ pos))] with s hs hs' y x hr f hf
  have lim := lt_min_iff.mp hs'
  have small := (lt_div_iff₀ (show 0 < C+1 by positivity)).mp lim.2
  exact ((bound s ⟨hs,lim.1⟩ y x hr f).trans
    (mul_le_of_le_one_right (mul_nonneg hC (le_of_lt hs)) hf)).trans_lt (by nlinarith)


/-- The rank-one derivative on a receiving window reads the incident field at
the source center and emits the outgoing order-zero mode. -/
def diskDerivative (R : ℝ) (z y : ℂ) : Input →L[ℝ] Regular R :=
  ((-Complex.I * (π:ℂ) / 2) • (Regular.eval 1 0).smulRight (point R z y)).restrictScalars ℝ

/-- The same first variation holds in operator norm on every receiving
window allowed by the physical probe, uniformly in the window and source. -/
theorem Isolated.scaled_emit_error {M : Single} (hM : Isolated M) :
    ∃ C ≥ 0, ∃ δ > 0, ∀ s ∈ Ioo (0:ℝ) δ, ∀ R : ℝ, ∀ z y : ℂ, Far R z y →
      ‖s⁻¹ • emit hM R z ⟨y,exp (-s⁻¹)⟩ - diskDerivative R z y‖ ≤ C*s := by
  obtain ⟨C,hC,δ,hδ,bound⟩ := hM.scaled_disk_error (ρ:=2) zero_lt_two
  refine ⟨C,hC,δ,hδ,?_⟩
  intro s hs R z y far
  let d : Disk := ⟨y,exp (-s⁻¹)⟩
  have allowed' : allowed R z d := ⟨exp_pos _,Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr
    (inv_pos.mpr hs.1)),far⟩
  apply ContinuousLinearMap.opNorm_le_bound _ (mul_nonneg hC hs.1.le)
  intro f
  apply sup_bound (mul_nonneg (mul_nonneg hC hs.1.le) (norm_nonneg f))
  intro q hq
  have mem := translated_mem (y:=z) hq
  have point' := point_value far mem
  rw [add_sub_cancel_left] at point'
  have deriv : Regular.value (diskDerivative R z y f) q =
      (-Complex.I * (π:ℂ) / 2) * Regular.value f 0 * realH 0 (dist (z+q) y) := by
    change (Regular.eval R q) ((-Complex.I * (π:ℂ) / 2) •
      ((Regular.eval 1 0) f • point R z y)) = _
    rw [map_smul,map_smul,smul_eq_mul,smul_eq_mul]
    change _ * (Regular.value f 0 * Regular.value (point R z y) q) = _
    rw [point',mul_assoc]
  change ‖((Regular.eval R q).restrictScalars ℝ)
    (s⁻¹ • (emit hM R z d f) - diskDerivative R z y f)‖ ≤ _
  rw [map_sub,map_smul]
  change ‖s⁻¹ • Regular.value (emit hM R z d f) q - Regular.value (diskDerivative R z y f) q‖ ≤ _
  rw [emit_value hM allowed' f hq,deriv]
  exact bound s hs y (z+q) (far _ mem) f

end OneWave.Observation
