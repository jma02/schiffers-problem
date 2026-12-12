import Mathlib.Analysis.Normed.Operator.Banach
import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.Data.Fintype.Pi
import Mathlib.Tactic.Linarith
import Mathlib.Analysis.PSeries
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Tactic.Ring

/-!
# Constant-spacing rows of nonlinear scattering cells

For distinct cells the sequence index below is their lattice distance minus
one. Both the field and its change under variation of the source are bounded
by a nonnegative summable sequence. These bounds on the physical transfer
are inputs. The finite row sums, the uniform product estimates, and the
unique solution of the incident-field equations are proved here. For the
physical decay exponent 3/2, one pitch is chosen before the row length.
-/

namespace OneWave.Row

open Metric
open scoped BigOperators NNReal

noncomputable section

/-- Index zero corresponds to adjacent cells. The diagonal is omitted
from all applications. -/
def gapIndex {q : ℕ} (i j : Fin q) : ℕ :=
  (i.val - j.val) + (j.val - i.val) - 1

/-- A sequence index gives the actual separation of distinct cell centers
in units of the pitch. -/
theorem gapIndex_distance {q : ℕ} {i j : Fin q} (hne : j ≠ i) :
    (gapIndex i j : ℝ) + 1 = |(i.val : ℝ) - (j.val : ℝ)| := by
  have hne' : j.val ≠ i.val := fun h => hne (Fin.ext h)
  rcases le_total i.val j.val with hij | hji
  · have hnat : gapIndex i j + 1 + i.val = j.val := by
      unfold gapIndex
      omega
    have heq : (gapIndex i j : ℝ) + 1 + i.val = j.val := by exact_mod_cast hnat
    rw [abs_of_nonpos (sub_nonpos.mpr (by exact_mod_cast hij))]
    linarith
  · have hnat : gapIndex i j + 1 + j.val = i.val := by
      unfold gapIndex
      omega
    have heq : (gapIndex i j : ℝ) + 1 + j.val = i.val := by exact_mod_cast hnat
    rw [abs_of_nonneg (sub_nonneg.mpr (by exact_mod_cast hji))]
    linarith

/-- Each positive lattice distance occurs at most once on either side of
the receiver. The bound also covers an end cell and a single-cell row. -/
theorem row_sum_le {q : ℕ} (i : Fin q) {w : ℕ → ℝ}
    (hw : ∀ n, 0 ≤ w n) (hs : Summable w) :
    ∑ j ∈ Finset.univ.erase i, w (gapIndex i j) ≤ 2 * ∑' n, w n := by
  let sites := Finset.univ.erase i
  have side (s : Finset (Fin q)) (hinj : Set.InjOn (gapIndex i) s) :
      ∑ j ∈ s, w (gapIndex i j) ≤ ∑' n, w n := by
    rw [← Finset.sum_image hinj]
    exact hs.sum_le_tsum _ (fun n _ => hw n)
  have left := side (sites.filter (· < i)) (by
    intro a ha b hb hab
    have h₁ : a.val < i.val := (Finset.mem_filter.mp ha).2
    have h₂ : b.val < i.val := (Finset.mem_filter.mp hb).2
    apply Fin.ext
    unfold gapIndex at hab
    omega)
  have right := side (sites.filter (fun j => ¬ j < i)) (by
    intro a ha b hb hab
    have h₁ : ¬ a.val < i.val := (Finset.mem_filter.mp ha).2
    have h₂ : ¬ b.val < i.val := (Finset.mem_filter.mp hb).2
    have h₃ : a.val ≠ i.val := fun h =>
      (Finset.mem_erase.mp (Finset.mem_filter.mp ha).1).1 (Fin.ext h)
    have h₄ : b.val ≠ i.val := fun h =>
      (Finset.mem_erase.mp (Finset.mem_filter.mp hb).1).1 (Fin.ext h)
    apply Fin.ext
    unfold gapIndex at hab
    omega)
  rw [← Finset.sum_filter_add_sum_filter_not sites (· < i)]
  linarith only [left, right]

section Equations

variable {q : ℕ} {E : Fin q → Type*} [∀ i, NormedAddCommGroup (E i)]
variable (p : ∀ i, E i) (r : ℝ)

/-- Restrict a product input to the local domain of a cell response. -/
def localInput (x : closedBall p r) (i : Fin q) : closedBall (p i) r :=
  ⟨x.val i, (dist_le_pi_dist x.val p i).trans x.property⟩

/-- The right side of the row equations, with background input
`p` and transfer from source `j` to receiver `i`. -/
def incidentMap (T : ∀ i j, closedBall (p j) r → E i) (x : closedBall p r) :
    ∀ i, E i :=
  fun i => p i + ∑ j ∈ Finset.univ.erase i, T i j (localInput p r x j)

/-- Uniform bounds in the maximum norm of the product. A single majorant
for the magnitude and the Lipschitz constant suffices. -/
theorem incident_bounds (T : ∀ i j, closedBall (p j) r → E i)
    {w : ℕ → ℝ} (hw : ∀ n, 0 ≤ w n) (hs : Summable w)
    (size : ∀ i j, j ≠ i → ∀ u, ‖T i j u‖ ≤ w (gapIndex i j))
    (variation : ∀ i j, j ≠ i → ∀ u v,
      dist (T i j u) (T i j v) ≤ w (gapIndex i j) * dist u v) :
    (∀ x, dist (incidentMap p r T x) p ≤ 2 * ∑' n, w n) ∧
    (∀ x y, dist (incidentMap p r T x) (incidentMap p r T y) ≤
      (2 * ∑' n, w n) * dist x y) := by
  have hsum : 0 ≤ 2 * ∑' n, w n := mul_nonneg (by norm_num) (tsum_nonneg hw)
  constructor
  · intro x
    apply (dist_pi_le_iff hsum).2
    intro i
    simp only [incidentMap, add_comm (p i), dist_add_self_left]
    exact (norm_sum_le_of_le _ (fun j hj => size i j (Finset.mem_erase.mp hj).1 _)).trans
      (row_sum_le i hw hs)
  · intro x y
    apply (dist_pi_le_iff (mul_nonneg hsum dist_nonneg)).2
    intro i
    simp only [incidentMap, dist_add_left]
    calc
      _ ≤ ∑ j ∈ Finset.univ.erase i, w (gapIndex i j) * dist x y := by
        apply dist_sum_sum_le_of_le
        intro j hj
        apply (variation i j (Finset.mem_erase.mp hj).1 _ _).trans
        exact mul_le_mul_of_nonneg_left (dist_le_pi_dist x.val y.val j) (hw _)
      _ = (∑ j ∈ Finset.univ.erase i, w (gapIndex i j)) * dist x y :=
        (Finset.sum_mul ..).symm
      _ ≤ _ := mul_le_mul_of_nonneg_right (row_sum_le i hw hs) dist_nonneg

/-- For every finite row, the equations have a unique solution in the
closed product ball, and this solution lies in its interior. The bounds
on `w` that ensure this are independent of the number of cells. -/
theorem row_fixed_point [∀ i, CompleteSpace (E i)]
    (T : ∀ i j, closedBall (p j) r → E i) {w : ℕ → ℝ}
    (hw : ∀ n, 0 ≤ w n) (hs : Summable w)
    (size : ∀ i j, j ≠ i → ∀ u, ‖T i j u‖ ≤ w (gapIndex i j))
    (variation : ∀ i j, j ≠ i → ∀ u v,
      dist (T i j u) (T i j v) ≤ w (gapIndex i j) * dist u v)
    (small : 2 * ∑' n, w n < r) (contract : 2 * ∑' n, w n < 1) :
    ∃ x : closedBall p r, x.val ∈ ball p r ∧ incidentMap p r T x = x.val ∧
      ∀ y : closedBall p r, incidentMap p r T y = y.val → y = x := by
  have hpos : 0 ≤ 2 * ∑' n, w n := mul_nonneg (by norm_num) (tsum_nonneg hw)
  obtain ⟨bound, lip⟩ := incident_bounds p r T hw hs size variation
  let F : closedBall p r → closedBall p r :=
    fun x => ⟨incidentMap p r T x, (bound x).trans small.le⟩
  let K : ℝ≥0 := ⟨_, hpos⟩
  have hc : ContractingWith K F :=
    ⟨by exact_mod_cast contract, LipschitzWith.of_dist_le_mul (fun x y => lip x y)⟩
  letI : Nonempty (closedBall p r) := ⟨⟨p, mem_closedBall_self (hpos.trans small.le)⟩⟩
  letI : IsClosed (closedBall p r) := isClosed_closedBall
  let x := hc.fixedPoint F
  have hx : incidentMap p r T x = x.val := congrArg Subtype.val hc.fixedPoint_isFixedPt
  refine ⟨x, ?_, hx, fun y hy => hc.fixedPoint_unique (Subtype.ext hy)⟩
  rw [← hx]
  exact (bound x).trans_lt small

end Equations

open Filter
open scoped Topology

/-- Transfer bound from the source at separation D*(n+1). The nearest cells
have index n=0, and C bounds both the field and its input sensitivity. -/
noncomputable def transferWeight (C D : ℝ) (n : ℕ) : ℝ :=
  C * (D * ((n : ℝ) + 1)) ^ (-(3 / 2 : ℝ))

/-- The pitch can exceed any geometric separation threshold. Its choice uses
only the cell coefficient and a target for the two-sided sum. -/
theorem exists_spacing (S : ℝ) {C ε : ℝ} (hC : 0 ≤ C) (hε : 0 < ε) :
    ∃ D, S < D ∧ (∀ n, 0 ≤ transferWeight C D n) ∧
      Summable (transferWeight C D) ∧ 2 * ∑' n, transferWeight C D n < ε := by
  let p : ℝ := 3 / 2
  let w (n : ℕ) : ℝ := ((n : ℝ) + 1) ^ (-p)
  have hw : Summable w := by
    have h := (Real.summable_nat_rpow (p := -p)).2 (by norm_num [p])
    simpa [w] using (summable_nat_add_iff 1).2 h
  have hlim : Tendsto (fun D : ℝ => (2 * C * ∑' n, w n) * D ^ (-p)) atTop (𝓝 0) := by
    simpa using (tendsto_rpow_neg_atTop (show 0 < p by norm_num [p])).const_mul (2 * C * ∑' n, w n)
  obtain ⟨D, hDS, hD, hsmall⟩ :=
    ((eventually_gt_atTop S).and ((eventually_gt_atTop (0 : ℝ)).and
      (hlim.eventually_lt_const hε))).exists
  have hfactor : transferWeight C D = fun n => (C * D ^ (-p)) * w n := by
    funext n
    rw [transferWeight, Real.mul_rpow hD.le (by positivity)]
    exact (mul_assoc ..).symm
  refine ⟨D, hDS, ?_, ?_, ?_⟩
  · intro n
    unfold transferWeight
    positivity
  · rw [hfactor]
    exact hw.mul_left _
  · rw [hfactor, tsum_mul_left]
    convert hsmall using 1
    ring

/-- After fixing a cell radius, its decay constant, and a minimum
separation, a single positive pitch works for all row lengths and local
spaces. The two transfer inequalities are precisely the analytic input
at physical separation `D * |i - j|`. -/
theorem fixed_spacing_rows (S : ℝ) {C r : ℝ} (hC : 0 ≤ C) (hr : 0 < r) :
    ∃ D : ℝ, S < D ∧ 0 < D ∧
      ∀ (q : ℕ) (E : Fin q → Type*) [∀ i, NormedAddCommGroup (E i)]
        [∀ i, CompleteSpace (E i)] (p : ∀ i, E i)
        (T : ∀ i j, closedBall (p j) r → E i),
        (∀ i j, j ≠ i → ∀ u, ‖T i j u‖ ≤ C * (D * |(i.val : ℝ) - (j.val : ℝ)|) ^ (-(3 / 2 : ℝ))) →
        (∀ i j, j ≠ i → ∀ u v, dist (T i j u) (T i j v) ≤
          (C * (D * |(i.val : ℝ) - (j.val : ℝ)|) ^ (-(3 / 2 : ℝ))) * dist u v) →
        ∃ x : closedBall p r, x.val ∈ ball p r ∧ incidentMap p r T x = x.val ∧
          ∀ y : closedBall p r, incidentMap p r T y = y.val → y = x := by
  have heps : 0 < min r 1 / 2 := half_pos (lt_min hr zero_lt_one)
  obtain ⟨D, hD, hw, hs, hsmall⟩ := exists_spacing (max S 0) hC heps
  refine ⟨D, (le_max_left S 0).trans_lt hD, (le_max_right S 0).trans_lt hD, ?_⟩
  intro q E instNorm instComplete p T size variation
  have h : 2 * ∑' n, transferWeight C D n < min r 1 :=
    hsmall.trans_le (half_le_self (lt_min hr zero_lt_one).le)
  apply row_fixed_point p r T hw hs _ _ (h.trans_le (min_le_left ..)) (h.trans_le (min_le_right ..))
  · intro i j hne u
    simpa only [transferWeight, gapIndex_distance hne] using size i j hne u
  · intro i j hne u v
    simpa only [transferWeight, gapIndex_distance hne] using variation i j hne u v

end

end OneWave.Row
