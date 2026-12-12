import Mathlib.Analysis.Calculus.FDeriv.CompCLM
import Mathlib.Analysis.Calculus.FDeriv.Prod
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.FDeriv
import Mathlib.Analysis.Calculus.FDeriv.Add

/-!
# The two-wall equations with a small linear return

The short planar proof prescribes a regular background p and a bounded linear map
T from the outgoing coefficients to a wave received back from the disk array.
The actual illumination is p + T C. The coefficient space is real and may
include the exceptional Fourier index. One may append its gauge to the residual.

This file verifies local solvability given a strictly differentiable residual F,
a reference zero and a surjective partial derivative in C. Applying it to the
PDE requires the hypotheses proved in the manuscript, including convergence
of the actual disk response in the operator norm.
-/

namespace OneWave.Return

open Set Filter Topology
variable {X P Y : Type*}
  [NormedAddCommGroup X] [NormedSpace ℝ X] [CompleteSpace X]
  [NormedAddCommGroup P] [NormedSpace ℝ P] [CompleteSpace P]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y] [CompleteSpace Y]

/-- One neighborhood works for all simultaneous perturbations of the
background and of the operator. The solution can be confined to any prescribed
neighborhood U of the reference coefficient and incident field. -/
theorem solve_with_return
    {F : X × P → Y} {L : X × P →L[ℝ] Y} {c : X} {p : P}
    (hf : HasStrictFDerivAt F L (c, p)) (hz : F (c, p) = 0)
    (hs : ∀ y : Y, ∃ u : X, L (u, 0) = y)
    {U : Set (X × P)} (hU : U ∈ 𝓝 (c, p)) :
    ∀ᶠ a : P × (X →L[ℝ] P) in 𝓝 (p, 0),
      ∃ x : X, (x, a.1 + a.2 x) ∈ U ∧ F (x, a.1 + a.2 x) = 0 := by
  let b : X × P × (X →L[ℝ] P) := (c, p, 0)
  let f (z : X × P × (X →L[ℝ] P)) := (z.1, z.2.1 + z.2.2 z.1)
  have hid := hasStrictFDerivAt_id (𝕜 := ℝ) b
  have harg := hid.fst.prodMk (hid.snd.fst.add (hid.snd.snd.clm_apply hid.fst))
  have he : f b = (c, p) := by simp [b, f]
  rw [← he] at hf hz hU
  have h := (hf.comp b harg).prodMk hid.snd
  let G (z : X × P × (X →L[ℝ] P)) := (F (f z), z.2)
  have hG : map G (𝓝 b) = 𝓝 (G b) := by
    apply h.map_nhds_eq_of_surj
    rw [LinearMap.range_eq_top]
    rintro ⟨y, q, R⟩
    obtain ⟨x, hx⟩ := hs (y - L (0, q + R c))
    refine ⟨(x, q, R), ?_⟩
    change (L (x, (q + ((0 : X →L[ℝ] P) x + R c))), q, R) = (y, q, R)
    simp only [ContinuousLinearMap.zero_apply, zero_add, Prod.mk.injEq, and_true]
    rw [show (x, q + R c) = (x, (0 : P)) + ((0 : X), q + R c) by simp, map_add, hx,
      sub_add_cancel]
  have hV : f ⁻¹' U ∈ 𝓝 b := harg.continuousAt hU
  have hI := image_mem_map (m := G) hV
  rw [hG, show G b = (0, p, (0 : X →L[ℝ] P)) by simp only [G, hz, b]] at hI
  have ht : Tendsto (fun a : P × (X →L[ℝ] P) => ((0 : Y), a))
      (𝓝 (p, 0)) (𝓝 (0, p, 0)) := tendsto_const_nhds.prodMk_nhds tendsto_id
  filter_upwards [ht hI] with a ha
  change ((0 : Y), a) ∈ G '' (f ⁻¹' U) at ha
  obtain ⟨⟨x, v⟩, hv, hm⟩ := ha
  have hv' : v = a := congrArg Prod.snd hm
  subst v
  exact ⟨x, hv, congrArg Prod.fst hm⟩

/-- The parameter limit need not itself be attainable. If arbitrarily good
simultaneous approximations are attained by a family of finite configurations,
one actual configuration admits an exact solution in U. -/
theorem exact_member_of_closure
    {F : X × P → Y} {L : X × P →L[ℝ] Y} {c : X} {p : P}
    (hf : HasStrictFDerivAt F L (c, p)) (hz : F (c, p) = 0)
    (hs : ∀ y : Y, ∃ u : X, L (u, 0) = y)
    {U : Set (X × P)} (hU : U ∈ 𝓝 (c, p))
    {ι : Type*} (D : ι → P) (T : ι → X →L[ℝ] P)
    (ha : (p, (0 : X →L[ℝ] P)) ∈ closure (range fun i => (D i, T i))) :
    ∃ (i : ι) (x : X), (x, D i + T i x) ∈ U ∧ F (x, D i + T i x) = 0 := by
  have hv := solve_with_return hf hz hs hU
  obtain ⟨a, hsol, i, rfl⟩ := mem_closure_iff_nhds.mp ha _ hv
  exact ⟨i, hsol⟩

end OneWave.Return
