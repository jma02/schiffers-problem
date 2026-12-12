import OneWaveDiskGeometry
import OneWaveRealization

/-! # Absolute transfer bounds for isolated disks in the circular array -/

namespace OneWave.DiskGeometry
open Real Metric Filter Set
open scoped Topology BigOperators
noncomputable section

variable {a : ℝ} {g : ℝ → ℂ} {κ : ℂ} (v : Layout a g κ)

def strength (d : Disk) := (log (1/d.radius))⁻¹ + d.radius^2

/-- Inverse logarithmic strength, including the higher modes, with a constant
fixed before m or the number of sites is selected. -/
theorem Layout.strength_bound (hg : Density.SupportedInside a (a+2*π) g) (hκ : κ ≠ 0) :
    ∃ B : ℝ, 1 ≤ B ∧ ∀ m : ℕ, 0 < m → ∀ n (j : Fin n), g (θ a n j) ≠ 0 →
      strength (v.site m n j) ≤ B / (m*sqrt n) := by
  obtain ⟨G,hG⟩ := hg.compact.exists_bound_of_continuousOn hg.1.continuous.continuousOn
  let A := 2 * (max G 1 / ‖κ‖) / π
  have pA : 0 ≤ A := by dsimp [A]; positivity
  refine ⟨1+A+A^2,by nlinarith [sq_nonneg A],?_⟩
  intro m hm n j hj
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hn' : (1:ℝ) ≤ n := by exact_mod_cast j.pos
  have hm₀ : (0:ℝ) < m := zero_lt_one.trans_le hm'
  have hn₀ : (0:ℝ) < n := zero_lt_one.trans_le hn'
  have hs : 1 ≤ sqrt n := Real.one_le_sqrt.mpr hn'
  have hs₀ : 0 < sqrt n := zero_lt_one.trans_le hs
  let d := v.site m n j
  let α := ‖g (θ a n j)‖/‖κ‖
  let t := m*sqrt (n:ℝ)
  have ht : 1 ≤ t := one_le_mul_of_one_le_of_one_le hm' hs
  have ht' := zero_lt_one.trans_le ht
  have hα : 0 ≤ 2*α/π := by dsimp [α]; positivity
  have hab : 2*α/π ≤ A := by
    dsimp [A,α]; gcongr; exact (hG _ (subset_tsupport g hj)).trans (le_max_left ..)
  have ⟨_,_,logt,rad⟩ := v.radii hm j hκ hj
  have hlog : (log (1/d.radius))⁻¹ = (2*α/π)/t := by
    change π/(2*log (1/d.radius)) = α/t at logt
    calc
      _ = (2/π)*(π/(2*log (1/d.radius))) := by field_simp [pi_ne_zero]
      _ = _ := by rw [logt]; ring
  have hrad : d.radius^2 ≤ (2*α/π)^2/t^2 := by
    convert rad using 1
    dsimp [t,α]; field_simp; rw [sq_sqrt hn₀.le]
  have h₁ := div_le_div_of_nonneg_right hab ht'.le
  have h₂ := div_le_div_of_nonneg_right (pow_le_pow_left₀ hα hab 2) (sq_nonneg t)
  have h₃ : A^2/t^2 ≤ A^2/t := div_le_div_of_nonneg_left (sq_nonneg A) ht' (by nlinarith [mul_nonneg ht'.le (sub_nonneg.mpr ht)])
  change (log (1/d.radius))⁻¹ + d.radius^2 ≤ (1+A+A^2)/t
  rw [hlog,add_div,add_div]
  linarith only [hrad,h₁,h₂,h₃,one_div_pos.mpr ht']

theorem sqrt_nat_atTop : Tendsto (fun n : ℕ => sqrt (n:ℝ)) atTop atTop := by
  apply Filter.tendsto_atTop.2
  intro b
  filter_upwards [tendsto_natCast_atTop_atTop.eventually_ge_atTop (b^2)] with n hn
  exact le_sqrt_of_sq_le hn

theorem Layout.small_radii {m : ℕ} (hm : 0 < m) (hκ : κ ≠ 0)
    {B : ℝ} (bound : ∀ n (j : Fin n), g (θ a n j) ≠ 0 →
      strength (v.site m n j) ≤ B/((m:ℝ)*sqrt n)) {τ : ℝ} (hτ : 0 < τ) :
    ∀ᶠ n : ℕ in atTop, ∀ j : Fin n, g (θ a n j) ≠ 0 → (v.site m n j).radius < τ := by
  have hm' : (0:ℝ) < m := by exact_mod_cast hm
  have ht : Tendsto (fun n : ℕ => (m:ℝ)*sqrt n) atTop atTop :=
    sqrt_nat_atTop.const_mul_atTop hm'
  filter_upwards [(tendsto_const_nhds.div_atTop (a := B) ht).eventually_lt_const (sq_pos_of_pos hτ)]
    with n hn j hj
  have h := (bound n j hj).trans_lt hn
  obtain ⟨hr,hr',_,_⟩ := v.radii hm j hκ hj
  have hlog : 0 ≤ (log (1/(v.site m n j).radius))⁻¹ :=
    inv_nonneg.mpr (log_nonneg (by rw [le_div_iff₀ hr]; simpa using hr'.le))
  unfold strength at h
  nlinarith only [h,hlog,hr,hτ]

variable {U Y : Type*} [NormedAddCommGroup U] [NormedSpace ℝ U]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y]

/-- Sum of individual restricted outgoing waves. The site selector omits
inactive disks, and can omit the receiver itself. -/
def collectSites {n : ℕ} (emit : Fin n → U →L[ℝ] Y) (keep : Fin n → Prop) :
    (Fin n → U) →L[ℝ] Y := by
  classical
  exact ∑ j ∈ Finset.univ.filter keep, (emit j).comp (.proj j)

theorem collectSites_apply {n : ℕ} (emit : Fin n → U →L[ℝ] Y) (keep : Fin n → Prop)
    [DecidablePred keep] (x : Fin n → U) : collectSites emit keep x = ∑ j ∈ Finset.univ.filter keep, emit j (x j) := by
  classical
  simp [collectSites,ContinuousLinearMap.sum_apply]
  congr 1
  ext j
  simp

theorem collectSites_norm {n : ℕ} (emit : Fin n → U →L[ℝ] Y) (keep : Fin n → Prop)
    (C : Fin n → ℝ) (hC : ∀ j, 0 ≤ C j) (h : ∀ j, keep j → ‖emit j‖ ≤ C j) :
    ‖collectSites emit keep‖ ≤ ∑ j, C j := by
  classical
  apply ContinuousLinearMap.opNorm_le_bound _ (Finset.sum_nonneg fun j _ => hC j)
  intro x
  rw [collectSites_apply,Finset.sum_mul]
  refine (norm_sum_le_of_le _ (fun j hj => ((emit j).le_of_opNorm_le (h j (Finset.mem_filter.mp hj).2) _).trans
    (mul_le_mul_of_nonneg_left (norm_le_pi_norm x j) (hC j)))).trans ?_
  exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset ..) (fun j _ _ => mul_nonneg (hC _) (norm_nonneg _))

/-- The absolute row sum from the same ring is bounded independently of the
number of sites, including any omissions dictated by the angular density. -/
theorem Layout.same_ring_norm {n : ℕ} (i : Fin n) {m C : ℝ} (hm : 0 < m) (hC : 0 ≤ C)
    (emit : Fin n → U →L[ℝ] Y) (keep : Fin n → Prop) (omitSelf : ∀ j, keep j → j ≠ i)
    (decay : ∀ j, keep j → 3 ≤ dist (v.center n j) (v.center n i) →
      ‖emit j‖ ≤ (C/(m*sqrt n))/sqrt (dist (v.center n j) (v.center n i)-1)) :
    ‖collectSites emit keep‖ ≤ (4*C)/m := by
  haveI : NeZero n := ⟨i.pos.ne'⟩
  have hn : 0 < sqrt (n:ℝ) := sqrt_pos.mpr (by exact_mod_cast i.pos)
  let c := C/(m*sqrt n)
  have hc : 0 ≤ c := div_nonneg hC (by positivity)
  calc
    _ ≤ ∑ j : Fin n, c * invRoot (gap n (j-i).val) := by
      apply collectSites_norm _ _ _ (fun j => mul_nonneg hc (invRoot_nonneg _))
      intro j hj
      have gp : 1 ≤ (gap n (j-i).val:ℝ) := by exact_mod_cast gap_pos i j (omitSelf j hj)
      have he := v.separation i j
      dsimp [invRoot]
      rw [← div_eq_mul_inv]
      exact (decay j hj (by linarith)).trans (div_le_div_of_nonneg_left hc
        (sqrt_pos.mpr (by linarith)) (sqrt_le_sqrt (by linarith)))
    _ ≤ c*(4*sqrt n) := by rw [← Finset.mul_sum]; exact mul_le_mul_of_nonneg_left (sum_gap n i) hc
    _ = _ := by dsimp [c]; field_simp

/-- At an observation distance at least N/4 from each source the N site
bounds add to at most 2 C/m. -/
theorem far_ring_norm {n : ℕ} (hn : 0 < n) {m C : ℝ} (hm : 0 < m) (hC : 0 ≤ C)
    (emit : Fin n → U →L[ℝ] Y) (keep : Fin n → Prop) (d : Fin n → ℝ)
    (far : ∀ j, keep j → (n:ℝ)/4 ≤ d j)
    (decay : ∀ j, keep j → ‖emit j‖ ≤ (C/(m*sqrt n))/sqrt (d j)) :
    ‖collectSites emit keep‖ ≤ 2*C/m := by
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have hs := sqrt_pos.mpr hn'
  have h : sqrt ((n:ℝ)/4) = sqrt n / 2 := by rw [sqrt_div hn'.le, show sqrt (4:ℝ) = 2 by rw [show (4:ℝ)=2^2 by norm_num,sqrt_sq (by norm_num)]]
  calc
    _ ≤ ∑ _j : Fin n, (C/(m*sqrt n))/(sqrt n/2) := by
      apply collectSites_norm _ _ _ (fun _ => by positivity)
      intro j hj
      apply (decay j hj).trans (div_le_div_of_nonneg_left (by positivity) (by positivity) _)
      rw [← h]
      exact sqrt_le_sqrt (far _ hj)
    _ = _ := by simp only [Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul]; field_simp; rw [sq_sqrt hn'.le]; ring

end
end OneWave.DiskGeometry
