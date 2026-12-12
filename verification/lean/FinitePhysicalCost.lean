import FiniteList
import FiniteQuadratures
import Scattering

/-!
# Chamber packing for one physical incident wave

The far-field decay along the prescribed incident direction gives both phase
limits on the connected exterior. Each nonempty candidate has positive-volume
material, so the available chamber volume gives a strict ceiling bound.
-/

open Set Filter MeasureTheory InnerProductSpace
open scoped Topology RealInnerProductSpace
noncomputable section
namespace Schiffer

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

theorem Wave.Solves.ray_phases {p : Wave E} {D : Set E} {u : E → ℂ}
    (h : p.Solves D u) (hD : IsCompact D) :
    (1:ℂ) ∈ closure (u '' Dᶜ) ∧ Complex.I ∈ closure (u '' Dᶜ) := by
  let ray := fun t : ℝ => t • p.d
  have ht : Tendsto ray atTop (cocompact E) := by
    rw [← Metric.cobounded_eq_cocompact, ← tendsto_norm_atTop_iff_cobounded]
    apply tendsto_id.congr'
    filter_upwards [eventually_ge_atTop (0:ℝ)] with t hpos
    simp [ray, norm_smul, p.unit, abs_of_nonneg hpos]
  apply Quadratures.plane_ray_phases p.positive (ht.eventually hD.compl_mem_cocompact)
  simpa [Function.comp_def, ray, Wave.scattered, Wave.plane, real_inner_smul_left, real_inner_self_eq_norm_sq, p.unit]
    using h.far.decay.comp ht

namespace FiniteList
open ChamberCost Quadratures

variable [MeasurableSpace E] [BorelSpace E] (μ : Measure E) [μ.IsAddHaarMeasure]

/-- Uniform nonsharp capacity, with both sign sets and positive material. -/
def physicalCapacity (H : Set E) (k : ℝ) : ℕ := ⌈μ.real H / (2 * rayleighVolume μ k)⌉₊ - 1

private theorem pack_physical_list {p : Wave E} {r : Data E} (hr : Regular r)
    (hn : 2 ≤ Module.finrank ℝ E) (hc : IsCompact r.region)
    (hfar : ∀ x ∉ r.region, r.profile x ≠ 0)
    (h : ∀ D ∈ r.fiber, D.Nonempty ∧ Solid D ∧ p.Solves D (r.field D))
    {v : ℝ} (hv : 0 < v)
    (charge : ∀ D ∈ r.fiber, ∀ B ∈ chambers (r.field D), v ≤ μ.real B) :
    ListResult r.fiber r.field (⌈μ.real r.region / v⌉₊ - 1) := by
  haveI : Nontrivial E := Module.nontrivial_of_finrank_pos (by omega : 0 < Module.finrank ℝ E)
  apply comparison_theorem hr hc
  intro D hd
  obtain ⟨hdn, hs, hu⟩ := h D hd
  have hm := Data.field_spec hd
  have hi : (interior D).Nonempty := by
    by_contra bad
    have hclosed : closure (interior D) = ∅ := by simp [not_nonempty_iff_eq_empty.mp bad]
    exact (hdn.mono hs.regular).ne_empty hclosed
  have hpos : 0 < μ.real D := ENNReal.toReal_pos (Measure.measure_pos_of_nonempty_interior μ hi).ne'
    hs.compact.measure_lt_top.ne
  have hcap (s : Finset (Set E)) (hsub : ∀ B ∈ s, B ∈ chambers (r.field D)) :
      s.card ≤ ⌈μ.real r.region / v⌉₊ - 1 :=
    card_le_ceiling_sub_one μ hu.continuous hc.measure_lt_top.ne hm.confined hs.compact.isClosed.measurableSet
      hpos hu.zero s (fun B hB => ⟨(hsub B hB).1,compact_chamber_confined hc hfar hd (hsub B hB)⟩)
      hv (fun B hB => charge D hd B (hsub B hB))
  have hf : (chambers (r.field D)).Finite := by
    by_contra hinf
    obtain ⟨s,hsub,hcard⟩ := Set.Infinite.exists_subset_card_eq hinf ((⌈μ.real r.region / v⌉₊ - 1) + 1)
    have hle := hcap s (fun _ hB => hsub hB)
    omega
  refine ⟨hf, ?_⟩
  rw [Set.ncard_eq_toFinset_card _ hf]
  exact hcap _ (fun _ hB => hf.mem_toFinset.mp hB)

omit [MeasurableSpace E] [BorelSpace E] in
private theorem physical_chamber_inputs {p : Wave E} {D B : Set E} {u : E → ℂ}
    (h : p.Solves D u) (hb : IsChamber u B) :
    B ⊆ Dᶜ ∧ ContDiffOn ℝ 2 u {x | u x ≠ 0} ∧
      ∀ x, u x ≠ 0 → laplacian u x = -(p.k^2) • u x := by
  have hs : {x | u x ≠ 0} ⊆ Dᶜ := fun x hx hd => hx (h.zero x hd)
  obtain ⟨x,_,rfl⟩ := hb
  exact ⟨(connectedComponentIn_subset _ _).trans hs,
    fun y hy => (h.analytic y (hs hy)).contDiffAt.contDiffWithinAt, fun y hy => h.pde y (hs hy)⟩

theorem physical_finite_list {p : Wave E} {r : Data E} (hr : Regular r)
    (hn : 2 ≤ Module.finrank ℝ E) (hc : IsCompact r.region)
    (hfar : ∀ x ∉ r.region, r.profile x ≠ 0)
    (h : ∀ D ∈ r.fiber, D.Nonempty ∧ Solid D ∧ p.Solves D (r.field D)) :
    ListResult r.fiber r.field (physicalCapacity μ r.region p.k) := by
  apply pack_physical_list μ hr hn hc hfar h (mul_pos (by norm_num) (rayleighVolume_pos μ p.positive))
  intro D hd B hb
  obtain ⟨_,hs,hu⟩ := h D hd
  obtain ⟨hsub,hreg,hpde⟩ := physical_chamber_inputs hu hb.1
  exact two_sign_at_frequency μ hu.continuous hreg p.positive hpde hn hu.analytic hs.exterior hsub
    hb.1 hb.2 (hu.ray_phases hs.compact)

/-- The manuscript's volume capacity conditional on its sharp variational
comparison, with the unit-frequency volume constant c. -/
theorem physical_finite_list_of_FaberKrahn {p : Wave E} {r : Data E} (hr : Regular r)
    (hn : 2 ≤ Module.finrank ℝ E) (hc : IsCompact r.region)
    (hfar : ∀ x ∉ r.region, r.profile x ≠ 0)
    (h : ∀ D ∈ r.fiber, D.Nonempty ∧ Solid D ∧ p.Solves D (r.field D))
    {c : ℝ} (hpos : 0 < c) (hFK : DirichletVolumeComparison μ c) :
    ListResult r.fiber r.field (⌈μ.real r.region / (2 * (c / p.k ^ Module.finrank ℝ E))⌉₊ - 1) := by
  apply pack_physical_list μ hr hn hc hfar h (mul_pos (by norm_num) (div_pos hpos (pow_pos p.positive _)))
  intro D hd B hb
  obtain ⟨_,hs,hu⟩ := h D hd
  obtain ⟨hsub,hreg,hpde⟩ := physical_chamber_inputs hu hb.1
  exact two_sign_volume_of_FaberKrahn μ hu.continuous hreg p.positive hpde hu.analytic hs.exterior hsub
    hb.1 hb.2 (hu.ray_phases hs.compact) hFK

end FiniteList
end Schiffer
end
