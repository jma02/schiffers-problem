import OneWaveCrossingClear
import Mathlib.Data.Finite.Sigma

/-!
# One source clearing a finite family of analytic paths

At each original zero a full real span of the source variations makes
the determinant with the leading coefficient a nontrivial real analytic
function of the source. Its nonzero set is open and dense in the source
region. There are finitely many constraints, indexed by a segment and a
zero on that segment. Fix a source satisfying them before choosing the
common positive perturbation threshold.
-/

namespace OneWave.CrossingFamily

open Filter Set Topology
open OneWave.Hard OneWave.CrossingClear
open scoped ComplexConjugate

/-- Sources transverse to one nonzero direction form an open dense subset
when the analytic variation values span the real plane. -/
theorem open_dense_transverse {Y : Set ℂ} (ho : IsOpen Y) (hc : IsPreconnected Y)
    {W : ℂ → ℂ} (hW : AnalyticOnNhd ℝ W Y) (hspan : Submodule.span ℝ (W '' Y) = ⊤)
    {a : ℂ} (ha : a ≠ 0) :
    IsOpen {y : Y | area a (W y) ≠ 0} ∧ Dense {y : Y | area a (W y) ≠ 0} := by
  let L := Complex.imCLM.comp (ContinuousLinearMap.mul ℝ ℂ (conj a))
  have hA : AnalyticOnNhd ℝ (fun y ↦ L (W y)) Y := L.comp_analyticOnNhd hW
  have hnontrivial : ¬ EqOn (fun y ↦ L (W y)) 0 Y := by
    intro hz
    have hker : Submodule.span ℝ (W '' Y) ≤ LinearMap.ker L.toLinearMap :=
      Submodule.span_le.mpr (by rintro _ ⟨y, hy, rfl⟩; exact hz hy)
    rw [hspan] at hker
    have hI := hker (show a * Complex.I ∈ (⊤ : Submodule ℝ ℂ) from trivial)
    change (conj a * (a * Complex.I)).im = 0 at hI
    rw [← mul_assoc, ← Complex.normSq_eq_conj_mul_self] at hI
    exact ha (Complex.normSq_eq_zero.mp (by simpa using hI))
  refine ⟨isOpen_ne_fun hA.continuousOn.restrict continuous_const, dense_iff_inter_open.mpr ?_⟩
  rintro U hU ⟨b, hb⟩
  by_contra hmiss
  apply hnontrivial
  apply hA.eqOn_zero_of_preconnected_of_eventuallyEq_zero hc b.2
  filter_upwards [(ho.isOpenMap_subtype_val U hU).mem_nhds (mem_image_of_mem _ hb)] with z hz
  obtain ⟨w, hw, rfl⟩ := hz
  by_contra h
  exact hmiss ⟨w, hw, h⟩

private theorem dense_finite_intersection {X J : Type*} [TopologicalSpace X] [Finite J]
    (U : J → Set X) (ho : ∀ j, IsOpen (U j)) (hd : ∀ j, Dense (U j)) :
    Dense (⋂ j, U j) := by
  classical
  letI := Fintype.ofFinite J
  have aux (s : Finset J) : Dense (⋂ j ∈ (s : Set J), U j) := by
    induction s using Finset.induction_on with
    | empty => simp
    | insert j s _ ih =>
      rw [Finset.coe_insert, biInter_insert]
      exact (hd j).inter_of_isOpen_left ih (ho j)
  simpa using aux Finset.univ

/-- A nonempty open dense set of sources clears every closed segment at
once for all sufficiently small positive parameters. The first-variation
limit is uniform on the segment for each fixed source and segment. Its
threshold may depend on the source. -/
theorem open_dense_clearing_sources {ι : Type*} [Finite ι] {Y : Set ℂ}
    (ho : IsOpen Y) (hc : IsConnected Y)
    {f : ι → ℝ → ℂ} {V : ℂ → ι → ℝ → ℂ} {F : ℂ → ι → ℝ → ℝ → ℂ}
    (hf : ∀ i, AnalyticOnNhd ℝ (f i) (Icc 0 1))
    (h₀ : ∀ i, f i 0 ≠ 0) (h₁ : ∀ i, f i 1 ≠ 0)
    (hV : ∀ y ∈ Y, ∀ i, ContinuousOn (V y i) (Icc 0 1))
    (hfirst : ∀ y ∈ Y, ∀ i, TendstoUniformlyOn
      (fun s t ↦ s⁻¹ • (F y i s t - f i t)) (V y i) (𝓝[>] 0) (Icc 0 1))
    (hsource : ∀ i t, t ∈ Icc 0 1 → f i t = 0 → AnalyticOnNhd ℝ (fun y ↦ V y i t) Y)
    (hspan : ∀ i t, t ∈ Icc 0 1 → f i t = 0 →
      Submodule.span ℝ ((fun y ↦ V y i t) '' Y) = ⊤) :
    ∃ G : Set Y, IsOpen G ∧ Dense G ∧ G.Nonempty ∧
      ∀ y ∈ G, ∀ᶠ s in 𝓝[>] 0, ∀ i t, t ∈ Icc 0 1 → F y i s t ≠ 0 := by
  classical
  let Z (i : ι) := {t ∈ Icc 0 1 | f i t = 0}
  letI (i : ι) : Finite (Z i) :=
    (finite_zeros isCompact_Icc isPreconnected_Icc (hf i) (left_mem_Icc.mpr zero_le_one)
      (h₀ i)).to_subtype
  let J := (i : ι) × (Z i)
  let a (j : J) := leadingCoefficient (hf j.1 j.2.1 j.2.2.1)
  let U (j : J) := {y : Y | area (a j) (V y j.1 j.2.1) ≠ 0}
  have each (j : J) : IsOpen (U j) ∧ Dense (U j) := by
    obtain ⟨_, g, _, he, hne, _⟩ := exists_analytic_factor isPreconnected_Icc (hf j.1)
      (left_mem_Icc.mpr zero_le_one) (h₀ j.1) j.2.2.1
    exact open_dense_transverse ho hc.2 (hsource _ _ j.2.2.1 j.2.2.2)
      (hspan _ _ j.2.2.1 j.2.2.2) (by simpa only [a, ← he] using hne)
  have hd := dense_finite_intersection U (fun j ↦ (each j).1) (fun j ↦ (each j).2)
  refine ⟨⋂ j, U j, isOpen_iInter_of_finite (fun j ↦ (each j).1), hd,
    hd.nonempty_iff.mpr hc.1.to_subtype, ?_⟩
  intro y hy
  apply eventually_all.mpr
  intro i
  apply eventually_nonzero_on_segment (hf i) (h₀ i) (h₁ i) (hV y y.2 i) (hfirst y y.2 i)
  intro t ht hzero
  exact mem_iInter.mp hy (⟨i, t, Ioo_subset_Icc_self ht, hzero⟩ : J)

end OneWave.CrossingFamily
