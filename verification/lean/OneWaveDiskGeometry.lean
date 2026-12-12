import OneWaveSingleRing
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Algebra.BigOperators.Intervals

/-! # Geometry and summable interactions of the radially adjusted circular array -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter
open scoped Topology BigOperators
noncomputable section

def polar (R θ : ℝ) : ℂ := ⟨R*cos θ, R*sin θ⟩

theorem norm_polar {R θ : ℝ} (h : 0 ≤ R) : ‖polar R θ‖ = R := by
  have sq : ‖polar R θ‖^2 = R^2 := by
    rw [Complex.sq_norm,Complex.normSq_apply]
    dsimp [polar]
    nlinarith only [congrArg (R^2 * ·) (sin_sq_add_cos_sq θ)]
  nlinarith only [sq,norm_nonneg (polar R θ),h]

theorem chord_sq (R S θ φ : ℝ) :
    dist (polar R θ) (polar S φ)^2 = (R-S)^2 + 2*R*S*(1-cos (θ-φ)) := by
  rw [dist_eq_norm,Complex.sq_norm,Complex.normSq_apply,cos_sub]
  simp only [Complex.sub_re,Complex.sub_im,polar]
  nlinarith only [congrArg (R^2*·) (sin_sq_add_cos_sq θ),congrArg (S^2*·) (sin_sq_add_cos_sq φ)]

def gap (n k : ℕ) := min k (n-k)

private theorem sine_gap {n k : ℕ} (hn : 0 < n) (hk : k ≤ n) :
    2*(gap n k:ℝ)/(n:ℝ) ≤ sin (π*k/n) := by
  have hn' : 0 < (n:ℝ) := by exact_mod_cast hn
  have hk' : (k:ℝ) ≤ n := by exact_mod_cast hk
  have hsub : ((n-k:ℕ):ℝ) = (n:ℝ)-k := Nat.cast_sub hk
  have hsmall (j : ℕ) (hj : 2*j ≤ n) : 2*(j:ℝ)/n ≤ sin (π*j/n) := by
    have hj' : 2*(j:ℝ) ≤ n := by exact_mod_cast hj
    have harg : π * (j:ℝ)/n ≤ π/2 := (div_le_iff₀ hn').mpr (by nlinarith only [mul_le_mul_of_nonneg_left hj' pi_pos.le])
    convert mul_le_sin (by positivity : 0 ≤ π*(j:ℝ)/n) harg using 1
    field_simp
  by_cases h : k ≤ n-k
  · rw [gap,min_eq_left h]; exact hsmall _ (by omega)
  · rw [gap,min_eq_right (le_of_not_ge h)]
    have e : π*((n-k:ℕ):ℝ)/n = π-π*k/n := by rw [hsub]; field_simp
    simpa only [e,sin_pi_sub] using hsmall (n-k) (by omega)

def θ (a : ℝ) (n : ℕ) (j : Fin n) := SingleRing.angle a (a+2*π) n j.val

theorem center_separation (a : ℝ) {n : ℕ} (i j : Fin n) {R S : ℝ}
    (hR : (n:ℝ) ≤ R) (hS : (n:ℝ) ≤ S) :
    4*(gap n (j-i).val:ℝ) ≤ dist (polar R (θ a n j)) (polar S (θ a n i)) := by
  have hn := i.pos
  have hn' : 0 < (n:ℝ) := by exact_mod_cast hn
  let k := (j-i).val
  have hcast := Fin.intCast_val_sub_eq_sub_add_ite j i
  have key : cos (θ a n j - θ a n i) = cos (2*(π*k/n)) := by
    by_cases h : i ≤ j
    · simp [h] at hcast
      have hv : (k:ℝ) = (j.val:ℝ)-i.val := by exact_mod_cast hcast
      congr 1; dsimp [θ,SingleRing.angle]; rw [hv]; ring
    · simp only [if_neg h] at hcast
      have hv : (k:ℝ) = (j.val:ℝ)-i.val+n := by exact_mod_cast hcast
      have e : 2*(π*k/n) = (θ a n j - θ a n i) + 2*π := by
        dsimp [θ,SingleRing.angle]; rw [hv]; field_simp; ring
      rw [e,cos_add_two_pi]
  have hsin := sine_gap hn (j-i).isLt.le
  change 2*(gap n k:ℝ)/n ≤ sin (π*k/n) at hsin
  have h₀ : 0 ≤ sin (π*k/n) := le_trans (by positivity) hsin
  have h₁ := (div_le_iff₀ hn').1 hsin
  have h₂ := pow_le_pow_left₀ (by positivity : 0 ≤ 2*(gap n k:ℝ)) h₁ 2
  have hRS : (n:ℝ)*(n:ℝ) ≤ R*S := mul_le_mul hR hS hn'.le (hn'.le.trans hR)
  have he := chord_sq R S (θ a n j) (θ a n i)
  rw [key] at he
  have htr := sin_sq_eq_half_sub (π*k/n)
  have h₃ := congrArg (fun y => 4*R*S*y) htr
  have hm := mul_le_mul_of_nonneg_right hRS (sq_nonneg (sin (π*k/n)))
  have d := dist_nonneg (x:=polar R (θ a n j)) (y:=polar S (θ a n i))
  change 4*(gap n k:ℝ) ≤ _
  nlinarith only [d,h₂,h₃,hm,he,sq_nonneg (R-S)]

def invRoot (j : ℕ) := (sqrt (j:ℝ))⁻¹

theorem invRoot_nonneg (j : ℕ) : 0 ≤ invRoot j := inv_nonneg.mpr (sqrt_nonneg _)

private theorem sum_invRoot_succ (n : ℕ) :
    ∑ k ∈ Finset.range n, invRoot (k+1) ≤ 2*sqrt n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ]
    have hp : 0 < sqrt ((n:ℝ)+1) := sqrt_pos.mpr (by positivity)
    have hm := sqrt_le_sqrt (show (n:ℝ) ≤ n+1 by linarith)
    have ha := sq_sqrt (by positivity : 0 ≤ (n:ℝ)+1)
    have hb := sq_sqrt (by positivity : 0 ≤ (n:ℝ))
    have hd := mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr hm)
    have hstep : (sqrt ((n:ℝ)+1))⁻¹ ≤ 2*(sqrt ((n:ℝ)+1)-sqrt n) := by
      rw [inv_eq_one_div,div_le_iff₀ hp]
      nlinarith only [hd,ha,hb]
    simp only [invRoot, Nat.cast_add, Nat.cast_one] at ih ⊢
    linarith only [ih,hstep]

/-- Summing the inverse-square-root distance weights around either side of a
receiving site costs at most four times the square root of the site count. -/
theorem sum_gap (n : ℕ) [NeZero n] (i : Fin n) :
    (∑ j : Fin n, invRoot (gap n (j-i).val)) ≤ 4*sqrt n := by
  have shift : (∑ j : Fin n, invRoot (gap n (j-i).val)) = ∑ j : Fin n, invRoot (gap n j.val) :=
    (Equiv.subRight i).sum_comp (fun j : Fin n => invRoot (gap n j.val))
  rw [shift,Fin.sum_univ_eq_sum_range (fun k => invRoot (gap n k)) n]
  have split (k : ℕ) : invRoot (gap n k) ≤ invRoot k + invRoot (n-k) := by
    by_cases h : k ≤ n-k
    · rw [gap,min_eq_left h]; linarith only [invRoot_nonneg (n-k)]
    · rw [gap,min_eq_right (le_of_not_ge h)]; linarith only [invRoot_nonneg k]
  have h := Finset.sum_le_sum (s:=Finset.range n) (fun k _ => split k)
  rw [Finset.sum_add_distrib] at h
  have lo : (∑ k ∈ Finset.range n, invRoot k) ≤ 2*sqrt n := by
    calc
      _ ≤ ∑ k ∈ Finset.range (n+1), invRoot k := Finset.sum_le_sum_of_subset_of_nonneg
        (Finset.range_mono (Nat.le_succ n)) (fun k _ _ => invRoot_nonneg _)
      _ ≤ _ := by rw [Finset.sum_range_succ']; simpa [invRoot] using sum_invRoot_succ n
  have hi : (∑ k ∈ Finset.range n, invRoot (n-k)) ≤ 2*sqrt n := by
    calc
      _ = ∑ k ∈ Finset.range n, invRoot (n-1-k+1) := Finset.sum_congr rfl (fun k hk => by
        congr 1; have := Finset.mem_range.mp hk; omega)
      _ = ∑ k ∈ Finset.range n, invRoot (k+1) := Finset.sum_range_reflect (fun k => invRoot (k+1)) n
      _ ≤ _ := sum_invRoot_succ n
  linarith only [h,lo,hi]

structure Disk where
  center : ℂ
  radius : ℝ
  deriving DecidableEq

/-- All radial adjustments for one smooth angular density. The same
adjustments work for every ring count; the physical disk radii depend on m. -/
structure Layout (a : ℝ) (g : ℝ → ℂ) (κ : ℂ) where
  bound : ℝ
  bound_nonneg : 0 ≤ bound
  shift : ∀ n, Fin n → ℝ
  shift_nonneg : ∀ n j, 0 ≤ shift n j
  shift_le : ∀ n j, shift n j ≤ bound
  tuned : ∀ n j, g (θ a n j) ≠ 0 →
    (-Complex.I * κ * (‖g (θ a n j)‖ / ‖κ‖ : ℝ)) *
      Complex.exp ((((n:ℝ) + shift n j) * (1 - cos (θ a n j - a)) : ℝ) * Complex.I) = g (θ a n j)

theorem exists_layout {a : ℝ} {g : ℝ → ℂ} {κ : ℂ}
    (hg : Density.SupportedInside a (a+2*π) g) (hκ : κ ≠ 0) : Nonempty (Layout a g κ) := by
  classical
  obtain ⟨C,hs⟩ := SingleRing.supported_phase_tuning hg hκ
  have h (n : ℕ) (j : Fin n) : ∃ s : ℝ, 0 ≤ s ∧ s ≤ max C 0 ∧
      (g (θ a n j) ≠ 0 → (-Complex.I * κ * (‖g (θ a n j)‖ / ‖κ‖ : ℝ)) *
        Complex.exp ((((n:ℝ)+s)*(1-cos (θ a n j - a)) : ℝ)*Complex.I) = g (θ a n j)) := by
    by_cases he : g (θ a n j) = 0
    · exact ⟨0,le_rfl,le_max_right ..,fun hn => (hn he).elim⟩
    · obtain ⟨s,h₀,hC,he'⟩ := hs n _ he
      exact ⟨s,h₀,hC.trans (le_max_left ..),fun _ => he'⟩
  choose s hs₀ hsC ht using h
  exact ⟨⟨max C 0,le_max_right ..,s,hs₀,hsC,ht⟩⟩

variable {a : ℝ} {g : ℝ → ℂ} {κ : ℂ} (v : Layout a g κ)

def Layout.center (n : ℕ) (j : Fin n) := polar ((n:ℝ)+v.shift n j) (θ a n j)

def Layout.site (m n : ℕ) (j : Fin n) : Disk :=
  ⟨v.center n j, exp (-(π*m*sqrt n/(2*(‖g (θ a n j)‖/‖κ‖))))⟩

theorem Layout.norm_center (n : ℕ) (j : Fin n) : ‖v.center n j‖ = n + v.shift n j :=
  norm_polar (add_nonneg (Nat.cast_nonneg _) (v.shift_nonneg ..))

theorem Layout.separation {n : ℕ} (i j : Fin n) :
    4*(gap n (j-i).val:ℝ) ≤ dist (v.center n j) (v.center n i) :=
  center_separation a i j (le_add_of_nonneg_right (v.shift_nonneg ..)) (le_add_of_nonneg_right (v.shift_nonneg ..))

theorem gap_pos {n : ℕ} (i j : Fin n) (hji : j ≠ i) : 0 < gap n (j-i).val := by
  haveI : NeZero n := ⟨i.pos.ne'⟩
  have h₁ : (j-i).val ≠ 0 := by
    intro hz
    have : j-i = 0 := Fin.ext (by simpa using hz)
    exact hji (sub_eq_zero.mp this)
  exact lt_min (Nat.pos_of_ne_zero h₁) (Nat.sub_pos_of_lt (j-i).isLt)

theorem Layout.distinct_unit_disks {n : ℕ} (i j : Fin n) (h : j ≠ i) :
    Disjoint (closedBall (v.center n j) 1) (closedBall (v.center n i) 1) := by
  rw [Set.disjoint_left]
  intro x hx hy
  have hgap : (1 : ℝ) ≤ gap n (j-i).val := by exact_mod_cast gap_pos i j h
  have hx' := mem_closedBall.mp hx
  have hy' := mem_closedBall.mp hy
  linarith only [dist_triangle (v.center n j) x (v.center n i),v.separation i j,dist_comm x (v.center n j),hx',hy',hgap]

theorem Layout.radii {m n : ℕ} (hm : 0 < m) (j : Fin n)
    (hκ : κ ≠ 0) (active : g (θ a n j) ≠ 0) :
    let α := ‖g (θ a n j)‖/‖κ‖
    let t := (v.site m n j).radius
    0 < t ∧ t < 1 ∧ π/(2*log (1/t)) = α/(m*sqrt n) ∧ t^2 ≤ (2*α/(π*m))^2/n :=
  SingleRing.disk_radius_scaling (div_pos (norm_pos_iff.mpr active) (norm_pos_iff.mpr hκ))
    (by exact_mod_cast hm) (by exact_mod_cast j.pos)

theorem Layout.beyond (R : ℝ) : ∀ᶠ n : ℕ in atTop, ∀ j : Fin n, ∀ x ∈ closedBall (v.center n j) 1,
    R < ‖x‖ := by
  filter_upwards [tendsto_natCast_atTop_atTop.eventually_gt_atTop (R+1)] with n hn j x hx
  have h := norm_sub_norm_le (v.center n j) x
  have h' := mem_closedBall.mp hx
  rw [dist_eq_norm,norm_sub_rev] at h'
  rw [v.norm_center] at h
  linarith only [h,h',v.shift_nonneg n j,hn]

theorem Layout.inside_half (s : ℕ) : ∀ᶠ n : ℕ in atTop, ∀ i : Fin s, ∀ x ∈ closedBall (v.center s i) 1,
    ‖x‖ ≤ n/2 := by
  filter_upwards [tendsto_natCast_atTop_atTop.eventually_ge_atTop (2*((s:ℝ)+v.bound+1))] with n hn i x hx
  have h := norm_sub_norm_le x (v.center s i)
  have h' := mem_closedBall.mp hx
  rw [dist_eq_norm] at h'
  rw [v.norm_center] at h
  linarith only [h,h',v.shift_le s i,hn]

/-- The actual finite set of occupied disks, with zero-density sites omitted. -/
noncomputable def Layout.disks (m : ℕ) (n : Fin m → ℕ) : Finset Disk := by
  classical
  exact Finset.univ.biUnion (fun r => (Finset.univ.filter (fun j : Fin (n r) =>
    g (θ a (n r) j) ≠ 0)).image (v.site m (n r)))

end
end OneWave.DiskGeometry
