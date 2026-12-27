import WaveExteriorRadiation

/-! # Rellich agreement for scattered fields from different incident directions -/

open Set Filter Topology Metric MeasureTheory InnerProductSpace
noncomputable section

namespace Schiffer.Wave

/-- Equal weighted far patterns at a common frequency give equal weighted
scattered fields outside a compact set, for arbitrary incident directions
and arbitrary complex weights. -/
theorem scattered_weighted_agreement {p r : Wave ℂ} {D J : Set ℂ} {u v : ℂ → ℂ}
    (hd : IsCompact D) (hj : IsCompact J) (hu : p.Solves D u) (hv : r.Solves J v)
    (hk : r.k = p.k) (a b : ℂ) (hF : ∀ x ∈ sphere (0:ℂ) 1, a * p.F x = b * r.F x) :
    (fun x => a * p.scattered u x) =ᶠ[cocompact ℂ] (fun x => b * r.scattered v x) := by
  have hr : Radiates p.k J (r.scattered v) r.F := hk ▸ hv.radiates
  exact hu.radiates.compare hr p.positive hd hj a b hF

/-- At a common frequency, equality of the far patterns on the observation
circle forces the scattered fields to agree outside a compact set. -/
theorem scattered_agreement {p r : Wave ℂ} {D J : Set ℂ} {u v : ℂ → ℂ}
    (hd : IsCompact D) (hj : IsCompact J) (hu : p.Solves D u) (hv : r.Solves J v)
    (hk : r.k = p.k) (hF : EqOn p.F r.F (sphere (0:ℂ) 1)) :
    p.scattered u =ᶠ[cocompact ℂ] r.scattered v := by
  simpa only [one_mul] using scattered_weighted_agreement hd hj hu hv hk 1 1
    (fun x hx => by simpa only [one_mul] using hF hx)

end Schiffer.Wave
