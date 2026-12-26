import OneWaveExteriorTest
import WaveRellichConclusion

/-! # Continuing the exterior field past possible thin additions

On the nonzero component reaching infinity, a compact rival cannot interfere
with continuation. Density gives field equality at the remaining zeros. The
rival may actually contain some of those zeros.
-/

open Set Filter Topology
open scoped Classical
noncomputable section

namespace Schiffer.Wave

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {p : Wave E} {D J : Set E} {u v : E → ℂ}

/-- A reference field without bounded nonzero chambers determines the
zero-extended field of any compact rival on the full reference exterior.
No regularity or connectedness hypothesis on the rival enters this step. -/
theorem ClassicalField.exterior_agreement_compact (hu : p.ClassicalField (closure D) u)
    (hn : 2 ≤ Module.finrank ℝ E) (hd : OpenObstacle D)
    (empty : boundedChambers (closure D) u = ∅) (hj : IsCompact J) (hv : p.Solves J v) :
    EqOn v u (closure D)ᶜ := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  let f := (closure D)ᶜ.indicator u
  have hf : p.Solves (closure D) f := (hu.extend hn hd.solid.compact).1
  let N := {x | f x ≠ 0}
  have defN : exteriorNonzero D u = N := by
    ext x
    by_cases hx : x ∈ closure D <;> simp [exteriorNonzero,N,f,hx]
  have hc : IsPreconnected N :=
    defN ▸ (hu.exterior_preconnected_iff_no_boundedChambers hn hd).mpr empty
  have op : IsOpen N := isOpen_ne_fun hf.continuous continuous_const
  obtain ⟨K,hK,he⟩ := mem_cocompact.mp (p.rellich_compact hn hd.solid.compact hj hf hv)
  obtain ⟨a,ha,haj,hak⟩ := (hf.far.nonzero.and
    (Eventually.and hj.compl_mem_cocompact hK.compl_mem_cocompact)).exists
  have germ : f =ᶠ[𝓝 a] v := by
    filter_upwards [hK.isClosed.isOpen_compl.mem_nhds hak] with y hy using he hy
  have eq : EqOn f v N := (hf.extend_agreement hv hj.isClosed op hc
    (fun x hx hin => hx (hf.zero x hin)) (fun _ hx => hx) ha haj germ).2
  intro x hx
  have dense := hu.exteriorNonzero_dense hn hd hx
  rw [defN] at dense
  exact (eq.closure hf.continuous hv.continuous dense).symm.trans (indicator_of_mem hx u)

end Schiffer.Wave
