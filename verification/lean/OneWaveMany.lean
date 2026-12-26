import OneWaveCounterexample
import OneWaveManyArray
import OneWaveManyTarget
import OneWaveManyDirect
import OneWaveManyFeedback
import OneWaveManyInstall

/-!
# One physical experiment with arbitrarily many independent choices

The coefficients at site i determine its two zero walls. They also send
waves directly to the other sites and indirectly through the same distant
array. The two returns are kept separate until the simultaneous solve.
-/

open Set Metric Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave.Many
open DiskGeometry Observation Derivative

open Real

variable {q : ℕ} {B L h θ : ℝ}

private theorem small_background (s : Fin q → ℂ)
    (read : Regular B →L[ℝ] (Fin q → Regular L)) (hr : ‖read‖ ≤ 1)
    (rd : ∀ v i z, z ∈ closedBall (0:ℂ) L →
      Regular.value (read v i) z = Regular.value v (s i + z))
    {δ : ℝ} (pos : 0 < δ) {b H : Regular B} {p : Regular L}
    (hb : ‖b-H‖ < δ/2)
    (approx : ∀ i z, z ∈ closedBall (0:ℂ) L →
      ‖Regular.value H (s i+z) - Regular.value p z‖ ≤ δ/2) :
    ‖read b - (fun _ => p)‖ < δ := by
  have close : ‖read H - (fun _ => p)‖ ≤ δ/2 := by
    apply (pi_norm_le_iff_of_nonneg (half_pos pos).le).2
    intro i
    apply sup_bound (half_pos pos).le
    intro z hz
    change ‖Regular.eval L z (read H i - p)‖ ≤ _
    rw [map_sub]
    change ‖Regular.value (read H i) z - Regular.value p z‖ ≤ _
    rw [rd H i z hz]
    exact approx i z hz
  have err : ‖read b - read H‖ < δ/2 := by
    rw [← map_sub]
    exact ((read.le_opNorm _).trans (mul_le_of_le_one_left (norm_nonneg _) hr)).trans_lt hb
  exact (norm_sub_le_norm_sub_add_norm_sub _ (read H) _).trans_lt (by linarith only [err,close])

private theorem small_feedback
    (read : Regular B →L[ℝ] (Fin q → Regular L)) (hr : ‖read‖ ≤ 1)
    (T : Inputs q →L[ℝ] Regular B) (direct : Inputs q →L[ℝ] (Fin q → Regular L))
    {δ : ℝ} (ht : ‖T‖ < δ/2) (hd : ‖direct‖ < δ/2) :
    ‖read.comp T + direct‖ < δ := by
  have ha : ‖read.comp T‖ < δ/2 :=
    ((read.opNorm_comp_le T).trans (mul_le_of_le_one_left (norm_nonneg _) hr)).trans_lt ht
  apply (norm_add_le (read.comp T) direct).trans_lt
  linarith only [ha,hd]

/-- At each physical point the direct return omits exactly the site's own
wave. Adding it back gives the same global field on every reporting disk. -/
private theorem combine_fields (s : Fin q → ℂ) (inside : ∀ i, ‖s i‖ + L < B)
    (read : Regular B →L[ℝ] (Fin q → Regular L))
    (direct : Inputs q →L[ℝ] (Fin q → Regular L))
    (rd : ∀ v i z, z ∈ closedBall (0:ℂ) L →
      Regular.value (read v i) z = Regular.value v (s i + z))
    (dr : ∀ C i z, z ∈ closedBall (0:ℂ) L →
      Regular.value (direct C i) z = ∑ j ∈ Finset.univ.erase i, control h (C j) (s i + z - s j))
    (b : Regular B) (T : Inputs q →L[ℝ] Regular B) (C : Inputs q) (u : ℂ → ℂ)
    (central : ∀ z, z ∈ closedBall (0:ℂ) B →
      Regular.value (b+T C) z = incidentPhase θ z + u z) :
    ∀ i z, z ∈ closedBall (0:ℂ) L →
      total h L (C i,read b i + (read.comp T + direct) C i) z =
        incidentPhase θ (s i+z) + ((∑ j, fun x => control h (C j) (x-s j)) (s i+z) + u (s i+z)) := by
  intro i z hz
  have mem : s i + z ∈ closedBall (0:ℂ) B := by
    rw [mem_closedBall_zero_iff]
    exact (norm_add_le _ _).trans ((add_le_add_left (mem_closedBall_zero_iff.mp hz) ‖s i‖).trans
      (inside i).le)
  have hv : read b i + (read.comp T + direct) C i = read (b+T C) i + direct C i := by
    rw [map_add]
    exact (add_assoc ..).symm
  rw [hv]
  change Regular.eval L z (read (b+T C) i + direct C i) + control h (C i) z = _
  rw [map_add]
  change Regular.value (read (b+T C) i) z + Regular.value (direct C i) z + _ = _
  rw [rd _ i z hz,central _ mem,dr C i z hz,Finset.sum_apply]
  rw [← Finset.sum_erase_add Finset.univ (fun j => control h (C j) (s i + z - s j))
    (Finset.mem_univ i),add_sub_cancel_left]
  abel

set_option maxHeartbeats 1200000 in
/-- All sites use one incident wave and one array of auxiliary disks. The
partial derivative and the size of its permitted perturbation are fixed
before the separation, the target density or the disks are chosen. -/
theorem coupled_order (q : ℕ) (hq : 0 < q) (θ k : ℝ) (hk : 0 < k) :
    ∃ (F : ℂ → ℂ) (U : Set (Fin q) ↪o Set ℂ),
      ∀ t, U t ∈ (Scale.wave (experiment θ F) k hk).openList := by
  obtain ⟨M,m⟩ := single_of_series all_series_radiate
  obtain ⟨L,h,β,c,F,dF,hL,hh,hsmall,hf,hz,hs,localZero⟩ :=
    site_equations all_series_radiate.central θ
  obtain ⟨δ,pos,solve⟩ := many_feedback q hf hz hs
    (show {v | F v = 0 → ZeroPair h L v} ∈ 𝓝 (c,Reference.target (plane L 0) β θ) from localZero)
  let E := all_series_radiate.central h hh hsmall
  obtain ⟨sep,sepL,build⟩ := many_direct q hL hh hsmall E (half_pos pos)
  obtain ⟨s,B,density,hB,inside,gap,cont,approx⟩ := many_target q θ β hL sep (half_pos pos)
  obtain ⟨read,direct,hr,hd,rd,dr⟩ := build s B inside gap
  have centers (i : Fin q) : ‖s i‖ < B := (lt_add_of_pos_right _ hL).trans (inside i)
  obtain ⟨S,b,T,u,hb,ht,scatter,central,aux⟩ :=
    many_array m θ hB.le hh hsmall E s centers density cont (half_pos pos)
  obtain ⟨C,hC⟩ := solve (read b) (read.comp T + direct)
    (small_background s read hr rd pos hb approx) (small_feedback read hr T direct ht hd)
  let v (i : Fin q) := read b i + (read.comp T + direct) C i
  have pairs (i : Fin q) : ZeroPair h L (C i,v i) := (hC i).1 (hC i).2
  exact many_install_order hq θ hh hsmall all_series_radiate s inside
    (fun i j hij => sepL.trans (gap i j hij)) S C v pairs (u C) (scatter C)
    (combine_fields s inside read direct rd dr b T C (u C) (central C)) (aux C) k hk

end OneWave.Many
