import OneWaveSharedWall
import WaveScatteredAgreement
import OneWaveCrossExterior
import OneWaveCompactList
import WaveTwoQuadraturesWall

/-!
# Inferring the direction and complex scale of another illumination

An exposed common wall is a reference for the incident plane. Agreement of
weighted scattered fields propagates to that wall, where each scattered field
cancels its incident plane. The second wavenumber is prescribed but need not
equal the first one.
-/

open Set Metric
noncomputable section
namespace Schiffer.Wave

/-- Compare two explanations of an extra observation. The first experiment
is fixed. Each possible second source multiplies a unit-amplitude pattern
by an unknown constant. -/
def DeterminesSource (p : Wave ℂ) : Prop :=
  ∀ ⦃r s : Wave ℂ⦄ ⦃J K : Set ℂ⦄, J ∈ p.compactList ∩ r.compactList →
    K ∈ p.compactList ∩ s.compactList → s.k = r.k → ∀ a b : ℂ, a ≠ 0 →
      (∀ x ∈ sphere (0:ℂ) 1, a * r.F x = b * s.F x) →
      s.d = r.d ∧ a = b ∧ EqOn r.F s.F (sphere (0:ℂ) 1)

variable {p r s : Wave ℂ} {D J K : Set ℂ} {u v w f g : ℂ → ℂ}

theorem ClassicalField.scattered_cross (hu : p.ClassicalField (closure D) u)
    (hd : OpenObstacle D) (empty : boundedChambers (closure D) u = ∅)
    (hj : IsCompact J) (hk : IsCompact K) (hv : p.Solves J v) (hw : p.Solves K w)
    (hf : r.Solves J f) (hg : s.Solves K g) (freq : s.k = r.k) (a b : ℂ)
    (equal : ∀ x ∈ sphere (0:ℂ) 1, a * r.F x = b * s.F x) :
    EqOn (fun x => a * r.scattered f x) (fun x => b * s.scattered g x)
      (closure (closure D)ᶜ) := by
  refine hu.common_germ hd empty hj hk hv hw ?_ ?_ ?_ ?_
    (scattered_weighted_agreement hj hk hf hg freq a b equal)
  · exact continuous_const.mul (hf.continuous.sub
      (continuous_iff_continuousAt.mpr fun x => (r.plane_analytic x).continuousAt))
  · exact continuous_const.mul (hg.continuous.sub
      (continuous_iff_continuousAt.mpr fun x => (s.plane_analytic x).continuousAt))
  · exact fun x hx => analyticAt_const.mul (hf.analytic_scattered hx)
  · exact fun x hx => analyticAt_const.mul (hg.analytic_scattered hx)

private theorem weighted_wall (compact : IsCompact D) (mat : (interior D).Nonempty)
    (freq : s.k = r.k) (a b : ℂ) (ha : a ≠ 0)
    (wall : ∀ x ∈ frontier D, a * r.plane x = b * s.plane x) : s.d = r.d ∧ a = b := by
  have dir : s.d = r.d := by
    by_contra diff
    apply ha
    refine (two_planes_wall_zero compact mat freq diff a (-b) ?_).1
    intro x hx
    rw [neg_mul,wall x hx,add_neg_cancel]
  obtain ⟨x,hx⟩ := nonempty_frontier_iff.mpr ⟨mat.mono interior_subset,compact.ne_univ⟩
  have same : s.plane x = r.plane x := by simp only [plane,dir,freq]
  exact ⟨dir,mul_right_cancel₀ (show r.plane x ≠ 0 from Complex.exp_ne_zero _)
    ((wall x hx).trans (congrArg (b * ·) same))⟩

theorem ClassifiesCompact.source {q : ℕ} {U : Set (Fin q) ↪o Set ℂ}
    (classify : p.ClassifiesCompact U u) (obs : OpenObstacle (U univ))
    (top : p.ClassicalField (closure (U univ)) u)
    (empty : boundedChambers (closure (U univ)) u = ∅)
    (shared : OneWave.Many.SharedWall U) : DeterminesSource p := by
  intro r s J K j k freq a b ha equal
  obtain ⟨D,compact,mat,fixed,exposed⟩ := shared
  obtain ⟨⟨hj,cj,v,hv⟩,_,_,f,hf⟩ := j
  obtain ⟨⟨hk,ck,w,hw⟩,_,_,g,hg⟩ := k
  have dim : 2 ≤ Module.finrank ℝ ℂ := by simp
  have base {A : Set ℂ} {z : ℂ → ℂ} (hA : IsCompact A) (ca : IsPreconnected Aᶜ)
      (sol : p.Solves A z) : frontier D ⊆ A := by
    obtain ⟨t,eq,_⟩ := classify A z hA ca sol
    exact fixed.trans (closure_minimal ((U.monotone (empty_subset t)).trans
      (eq ▸ interior_subset)) hA.isClosed)
  have pJ := (hv.extend dim hj).1
  have pK := (hw.extend dim hk).1
  have rJ := (hf.extend dim hj).1
  have sK := (hg.extend dim hk).1
  have ext := top.scattered_cross obs empty hj hk pJ pK rJ sK freq a b equal
  have wall (x : ℂ) (hx : x ∈ frontier D) : a * r.plane x = b * s.plane x := by
    simpa only [scattered,rJ.zero x (base hj cj pJ hx),sK.zero x (base hk ck pK hx),
      zero_sub,mul_neg,neg_inj] using ext (exposed hx)
  obtain ⟨hd,ab⟩ := weighted_wall compact mat freq a b ha wall
  refine ⟨hd,ab,fun x hx => mul_left_cancel₀ ha ?_⟩
  rw [equal x hx,ab]

end Schiffer.Wave
