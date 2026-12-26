import OneWaveSite

/-! # The one-site case of the physical disk construction -/

open Set Metric Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave.Observation
open DiskGeometry

open Angular Derivative Hankel Reference Real

theorem pair_of_sources {M : Single} (m : Isolated M) (emit : ∀ h, 0 < h → h ≤ 1 → Emitter h)
    (θ : ℝ) : ∃ L, Pair L θ := by
  obtain ⟨L,h,β,c,F,dF,hL,hh,hsmall,hf,hz,hs,localZero⟩ := site_equations emit θ
  let E := emit h hh hsmall
  have family := (charts m hL.le hh hsmall E θ).responseFamily M
    (central_reads m hL.le hh hsmall E θ) (local_reads m hL.le hh hsmall E θ) κ_ne
    amplitude_expansion zero_outgoing continuous_H (center_value m hL.le hh hsmall E θ)
    (fields m hL.le hh hsmall E θ) (fun _ hz => central_plane θ hz) rfl
    (mode_continuous β) (target:=target (plane L 0) β θ) rfl
  obtain ⟨i,x,good,eq⟩ := Realization.exact_finite_configuration family hf hz hs
    (show {v | F v = 0 → ZeroPair h L v} ∈ 𝓝 (c,target (plane L 0) β θ) from localZero)
  obtain ⟨K,W,nest,core,hK,hW,_,_⟩ := good eq
  exact ⟨L,i.configuration,K,W,nest,i.matching (sources m hL.le hh hsmall E θ) x nest core hK hW⟩

end OneWave.Observation
