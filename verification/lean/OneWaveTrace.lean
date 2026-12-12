import OneWaveEmitted
import OneWaveFluxRadial
import OneWaveProjection

/-!
# From the projected quadratures to both physical zero traces

The real level fixes the position of a wall. A Laurent series represents
the remaining imaginary coordinate on that wall. Only its negative orders
and one real constant enter the reduced system. The missing outer constant
is eliminated by a volume identity in the region between the walls.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric Schiffer Complex
open scoped Classical RealInnerProductSpace ComplexConjugate NNReal
noncomputable section

namespace OneWave.DiskGeometry
open Projection Flux

variable {L : ℝ} {K W : Set ℂ} {u : ℂ → ℂ} {A B : ℤ → ℂ} {h R : ℝ≥0}

/-- K and W denote closed material. Each wall lies strictly inside the
analyticity annulus, with the core enclosed by K. -/
structure Nested (L : ℝ) (K W : Set ℂ) : Prop where
  inner : Piece K
  outer : Piece W
  origin : 0 ∈ interior K
  inside : K ⊆ interior W
  bound : W ⊆ closedBall 0 L

theorem Nested.strict (h : Nested L K W) : K ⊂ W := by
  refine ⟨h.inside.trans interior_subset,?_⟩
  intro hs
  have he := h.outer.compact.isClosed
  have ho : IsOpen W := isOpen_iff_mem_nhds.mpr fun x hx =>
    mem_interior_iff_mem_nhds.mp (h.inside (hs hx))
  exact h.outer.compact.ne_univ ((show IsClopen W from ⟨he,ho⟩).eq_univ
    (h.outer.inside.mono interior_subset))

/-- The physical equation is separated into a real level and an
imaginary coordinate. The latter is a genuine Laurent value. -/
structure Trace (R : ℝ≥0) (u : ℂ → ℂ) (K : Set ℂ) (A : ℤ → ℂ) : Prop where
  piece : Piece K
  origin : 0 ∈ interior K
  bound : K ⊆ ball 0 (R:ℝ)
  summable : Summable fun n : ℕ => ‖A n‖ * (R:ℝ)^n
  level : ∀ z ∈ frontier K, (u z / z).re = 0
  read : ∀ z ∈ frontier K, laurentValue A z = ((u z / z).im : ℂ)

def NegativeZero (h : ℝ≥0) (A : ℤ → ℂ) : Prop :=
  ∀ n : ℕ, (h:ℂ)^(Int.negSucc n) * A (Int.negSucc n) = 0

theorem Trace.constant (ha : Trace R u K A) (hh : 0 < h) (hp : NegativeZero h A) :
    ∀ z ∈ frontier K, u z = I * ((A 0).re:ℂ) * z := by
  have he : frontier (interior K) = frontier K := by
    rw [frontier,ha.piece.regular,interior_interior,frontier,ha.piece.compact.isClosed.closure_eq]
  have hn (n : ℕ) : A (Int.negSucc n) = 0 :=
    (mul_eq_zero.mp (hp n)).resolve_left (zpow_ne_zero _ (by exact_mod_cast hh.ne'))
  have hc := ha.piece.convex.convex.interior.isConnected ha.piece.inside
  have hs : closure (interior K) ⊆ ball 0 (R:ℝ) := by rw [ha.piece.regular]; exact ha.bound
  obtain ⟨_,hv⟩ := projected_laurent_eq_constant_coefficient isOpen_interior hc
    (subset_closure ha.origin) hs hn ha.summable (by
      rw [he]
      intro z hz
      rw [ha.read z hz,ofReal_im])
  intro z hz
  have hne : z ≠ 0 := fun e => hz.2 (e.symm ▸ ha.origin)
  have hzK : z ∈ closure (interior K) := by
    rw [ha.piece.regular]
    exact ha.piece.compact.isClosed.frontier_subset hz
  have eq := congrArg Complex.re ((ha.read z hz).symm.trans (hv z hzK))
  apply (div_eq_iff hne).mp
  apply Complex.ext
  · simp [mul_re,ha.level z hz]
  · simpa [mul_im] using eq

/-- The region on which the Green identity is tested. -/
def wallGap (K W : Set ℂ) : Set ℂ := interior W \ K

theorem Nested.gap_away (h : Nested L K W) : (0:ℂ) ∉ closure (wallGap K W) := by
  have hsub : wallGap K W ⊆ (interior K)ᶜ := fun x hx hi => hx.2 (interior_subset hi)
  exact fun he => closure_minimal hsub isOpen_interior.isClosed_compl he h.origin

theorem wallGap_frontier {z : ℂ} (hz : z ∈ frontier (wallGap K W)) :
    z ∈ frontier K ∨ z ∈ frontier W := by
  rcases frontier_inter_subset (interior W) Kᶜ hz with hu | hd
  · exact Or.inr (frontier_interior_subset hu.1)
  · exact Or.inl (by simpa only [frontier_compl] using hd.2)

/-- This factor is nonzero by continuity from the two simple radial roots. -/
def Factor (u : ℂ → ℂ) (K W : Set ℂ) (χ : ℝ → ℝ) :=
  ∫ z in wallGap K W, (conj (u z) * (laplacian (radialMode χ) z + (1:ℝ)^2 • radialMode χ z)).re

theorem both_zero (nest : Nested L K W) (inner : Trace R u K A) (outer : Trace R u W B)
    (hh : 0 < h) (hp : NegativeZero h A) (hq : NegativeZero h B) (hc : (A 0).re = 0)
    (hu : ∀ z ∈ closure (wallGap K W), ContDiffAt ℝ 2 u z)
    (hpde : ∀ z ∈ wallGap K W, laplacian u z = -u z)
    {χ : ℝ → ℝ} (reg : ContDiff ℝ 2 χ) (ha : ∀ z ∈ frontier K, χ ‖z‖ = 0)
    (hb : ∀ z ∈ frontier W, χ ‖z‖ = 1) (hne : Factor u K W χ ≠ 0) :
    (∀ z ∈ frontier K, u z = 0) ∧ ∀ z ∈ frontier W, u z = 0 := by
  have h₁ (z : ℂ) (hz : z ∈ frontier K) : u z = 0 := by
    simp [inner.constant hh hp z hz,hc]
  have h₂ := outer.constant hh hq
  have htrace (z : ℂ) (hz : z ∈ frontier (wallGap K W)) :
      u z = I * ((B 0).re:ℂ) * radialMode χ z := by
    rcases wallGap_frontier hz with hk|hw
    · simp [h₁ z hk,radialMode,ha z hk]
    · simp [h₂ z hw,radialMode,hb z hw]
  have hg : IsOpen (wallGap K W) := isOpen_interior.sdiff nest.inner.compact.isClosed
  have hbnd := nest.outer.compact.isBounded.subset
    (show wallGap K W ⊆ W from fun _ hz => interior_subset hz.1)
  have heq := volume_identity volume hg hbnd hu
    (fun z hz => radialMode_regular reg (fun he => nest.gap_away (he ▸ hz)))
    (k := 1) (by simpa only [one_pow,neg_smul,one_smul] using hpde)
    htrace (fun z _ => radial_phase reg 1 z)
  have hzB : (B 0).re = 0 := (mul_eq_zero.mp heq).resolve_right hne
  refine ⟨h₁,?_⟩
  intro z hz
  simp [h₂ z hz,hzB]

end OneWave.DiskGeometry
