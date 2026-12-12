import OneWavePieces
import WavePlane
import WaveExpansion

/-!
# Assembling physical solutions from disk scatterers

The frequency is normalized to one. The argument treats a radiating
source as a function analytic off a compact core, with its trace specified
on the fluid side of the wall. The functions can be added before extending
the total field by zero on the final solid.
-/

open Set Filter Topology MeasureTheory InnerProductSpace Metric Schiffer
open scoped Classical RealInnerProductSpace
noncomputable section

namespace OneWave.DiskGeometry

def experiment (a : ℝ) (F : ℂ → ℂ) : Wave ℂ where
  k := 1
  positive := zero_lt_one
  d := -polar 1 a
  unit := by rw [norm_neg,norm_polar zero_le_one]
  F := F

theorem experiment_plane (a : ℝ) (F : ℂ → ℂ) : (experiment a F).plane = incidentPhase a := by
  funext z
  simp [Wave.plane,experiment,incidentPhase,polar,mul_comm]

/-- Outgoing radiation with an unspecified complex far field. -/
def Radiation (rate : (ℂ → ℂ) → Prop) (w : ℂ → ℂ) : Prop :=
  Tendsto w (cocompact ℂ) (𝓝 0) ∧
    Tendsto (fun x : ℂ => Wave.spreading x •
      (fderiv ℝ w x (Wave.direction x) - Complex.I * w x)) (cocompact ℂ) (𝓝 0) ∧
    ∃ F : ℂ → ℂ, rate (fun x : ℂ => Wave.spreading x •
      (Complex.exp (-((‖x‖:ℝ):ℂ) * Complex.I) * w x) - F (Wave.direction x))

/-- The leading term only. The physical construction below additionally
controls its uniform inverse-radius remainder. -/
abbrev Radiates := Radiation (fun e => Tendsto e (cocompact ℂ) (𝓝 0))

/-- A unit-frequency radiating field off the indicated solid. -/
structure Emitted (D : Set ℂ) (w : ℂ → ℂ) : Prop where
  continuous : ContinuousOn w (closure Dᶜ)
  analytic : AnalyticOnNhd ℝ w Dᶜ
  pde : ∀ x ∉ D, laplacian w x = - w x
  far : Radiation InverseRadius w

variable {D J : Set ℂ} {u v : ℂ → ℂ}

/-- A radiating term may be viewed outside any larger core. -/
theorem Emitted.restrict (hu : Emitted D u) (hs : D ⊆ J) : Emitted J u :=
  ⟨hu.continuous.mono (closure_mono (compl_subset_compl.mpr hs)),
    hu.analytic.mono (compl_subset_compl.mpr hs),fun x hx => hu.pde x (mt (@hs x) hx),hu.far⟩

theorem Emitted.add (hu : Emitted D u) (hv : Emitted D v) (hc : IsCompact D) :
    Emitted D (u+v) := by
  refine ⟨hu.continuous.add hv.continuous,fun x hx => (hu.analytic x hx).add (hv.analytic x hx),?_,?_⟩
  · intro x hx
    rw [((hu.analytic x hx).contDiffAt (n:=2)).laplacian_add (hv.analytic x hx).contDiffAt,
      hu.pde x hx,hv.pde x hx,Pi.add_apply,neg_add]
  · obtain ⟨ud,uo,F,uf⟩ := hu.far
    obtain ⟨vd,vo,G,vf⟩ := hv.far
    refine ⟨by simpa only [add_zero] using ud.add vd,?_,F+G,?_⟩
    · have h := uo.add vo
      rw [add_zero] at h
      apply h.congr'
      filter_upwards [hc.compl_mem_cocompact] with x hx
      rw [fderiv_add (hu.analytic x hx).differentiableAt (hv.analytic x hx).differentiableAt,
        ContinuousLinearMap.add_apply,Pi.add_apply,mul_add,← smul_add]
      congr 1
      abel
    · apply (uf.add vf).congr
      filter_upwards with x
      simp only [Pi.add_apply,mul_add,smul_add]
      abel

theorem Emitted.zero (D : Set ℂ) : Emitted D 0 := by
  refine ⟨continuousOn_const,fun _ _ => analyticAt_const,?_,?_⟩
  · intro x _
    change laplacian (fun _ : ℂ => (0:ℂ)) x = -0
    simp [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,iteratedFDeriv_zero_fun]
  · refine ⟨tendsto_const_nhds,?_,0,?_⟩
    · simp
    · simpa [InverseRadius] using (InverseRadius.zero (E:=ℂ))

theorem Emitted.sum {ι : Type*} {s : Finset ι} {w : ι → ℂ → ℂ}
    (h : ∀ i ∈ s, Emitted D (w i)) (hc : IsCompact D) : Emitted D (∑ i ∈ s, w i) := by
  induction s using Finset.induction_on with
  | empty => simpa using Emitted.zero D
  | @insert i s hi ih =>
    rw [Finset.sum_insert hi]
    exact (h i (Finset.mem_insert_self ..)).add (ih (fun j hj => h _ (Finset.mem_insert_of_mem hj))) hc

/-- Radiation determines the full pattern for the common incident wave.
The normalization agrees with the definition used for the one-wave list. -/
theorem Radiation.total (a : ℝ) (hu : Radiation InverseRadius u) :
    ∃ F, (experiment a F).AtInfinity (incidentPhase a + u) ∧
      (experiment a F).FarExpansion (incidentPhase a + u) := by
  obtain ⟨hd,ho,F,hf⟩ := hu
  have hs : (experiment a F).scattered (incidentPhase a + u) = u := by
    change (incidentPhase a + u) - (experiment a F).plane = u
    rw [experiment_plane,add_sub_cancel_left]
  have he : (experiment a F).FarExpansion (incidentPhase a + u) := by
    unfold Wave.FarExpansion Wave.farError
    simp only [hs]
    simp only [experiment,one_mul]
    exact hf
  refine ⟨F,⟨?_,?_,InverseRadius.tendsto he⟩,he⟩
  · rwa [hs]
  · unfold Wave.sommerfeld
    simp only [hs]
    simp only [experiment,Complex.ofReal_one,mul_one]
    exact ho

/-- The trace condition supplies continuity of the zero extension. -/
theorem Emitted.solve (a : ℝ) (hu : Emitted D u) (hd : IsCompact D)
    (hz : ∀ x ∈ frontier D, (incidentPhase a + u) x = 0) :
    ∃ F, (experiment a F).Solves D (Dᶜ.indicator (incidentPhase a + u)) ∧
      (experiment a F).FarExpansion (Dᶜ.indicator (incidentPhase a + u)) := by
  obtain ⟨F,hf,he⟩ := hu.far.total a
  let p := experiment a F
  let w := incidentPhase a + u
  have ee {x : ℂ} (hx : x ∈ Dᶜ) : Dᶜ.indicator w =ᶠ[𝓝 x] w := by
    filter_upwards [hd.isClosed.isOpen_compl.mem_nhds hx] with y hy
    exact indicator_of_mem hy w
  have ha (x : ℂ) : AnalyticAt ℝ (incidentPhase a) x := by
    rw [← experiment_plane a F]
    exact p.plane_analytic x
  have eq : w =ᶠ[cocompact ℂ] Dᶜ.indicator w :=
    mem_of_superset hd.compl_mem_cocompact (fun _ hx => (indicator_of_mem hx w).symm)
  refine ⟨F,⟨?_,?_,?_,?_,hf.congr eq⟩,he.congr eq⟩
  · apply continuous_indicator _ ((continuous_iff_continuousAt.mpr
      fun x => (ha x).continuousAt).continuousOn.add hu.continuous)
    rwa [frontier_compl]
  · exact fun x hx => indicator_of_notMem (notMem_compl_iff.mpr hx) _
  · exact fun x hx => ((ha x).add (hu.analytic x hx)).congr (ee hx).symm
  · intro x hx
    have he := ee hx
    have hw : laplacian (Dᶜ.indicator w) x = laplacian w x := by
      simp only [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,
        (he.iteratedFDeriv ℝ 2).self_of_nhds]
    have hp : laplacian (incidentPhase a) x = -(incidentPhase a x) := by
      simpa only [experiment_plane,show p.k = 1 from rfl,one_pow,neg_smul,one_smul,p] using p.plane_pde x
    change laplacian (Dᶜ.indicator w) x = -((1:ℝ)^2) • Dᶜ.indicator w x
    rw [hw,he.self_of_nhds]
    dsimp only [w]
    rw [((ha x).contDiffAt (n := 2)).laplacian_add (hu.analytic x hx).contDiffAt,
      hp,hu.pde x hx,Pi.add_apply,one_pow,neg_smul,one_smul,neg_add]

/-- Equality of the two experiments on the whole larger exterior. -/
def Matching (a : ℝ) (D J : Set ℂ) : Prop :=
  D ⊂ J ∧ ∃ (F u v : ℂ → ℂ), (experiment a F).Solves D u ∧ (experiment a F).Solves J v ∧
    EqOn u v Jᶜ ∧ (experiment a F).FarExpansion u ∧ (experiment a F).FarExpansion v

theorem Emitted.matching (a : ℝ) (hu : Emitted D u) (hd : IsCompact D)
    (hj : IsCompact J) (sub : D ⊂ J)
    (hz : ∀ x ∈ frontier D, (incidentPhase a + u) x = 0)
    (hw : ∀ x ∈ frontier J, (incidentPhase a + u) x = 0) : Matching a D J := by
  obtain ⟨F,hs,hr⟩ := hu.solve a hd hz
  let t := Dᶜ.indicator (incidentPhase a + u)
  have ht : ∀ x ∈ frontier J, t x = 0 := by
    intro x hx
    simp only [t,indicator,hw x hx,ite_self]
  have eq : EqOn t (Jᶜ.indicator t) Jᶜ := fun _ hx => (indicator_of_mem hx t).symm
  exact ⟨sub,F,t,Jᶜ.indicator t,hs,hs.fill hj sub.1 ht,eq,hr,
    hr.congr (mem_of_superset hj.compl_mem_cocompact fun _ hx => eq hx)⟩

theorem Matching.ambiguity {a : ℝ} (h : Matching a D J) (hd : Solid D) (hj : Solid J)
    (hne : D.Nonempty) : ∃ F, D ∈ (experiment a F).candidates ∧ J ∈ (experiment a F).candidates ∧ D ≠ J := by
  obtain ⟨hsub,F,u,v,hu,hv,_⟩ := h
  exact ⟨F,⟨hne,hd,u,hu⟩,⟨hne.mono hsub.1,hj,v,hv⟩,hsub.ne⟩

theorem Emitted.smul (c : ℝ) (hu : Emitted D u) (hc : IsCompact D) :
    Emitted D (c • u) := by
  refine ⟨hu.continuous.const_smul c,fun x hx =>
    (show AnalyticAt ℝ (fun _ : ℂ => c) x from analyticAt_const).smul (hu.analytic x hx),?_,?_⟩
  · intro x hx
    rw [laplacian_smul c (hu.analytic x hx).contDiffAt,hu.pde x hx,Pi.smul_apply,smul_neg]
  · obtain ⟨hd,ho,F,hf⟩ := hu.far
    refine ⟨by simpa only [smul_zero] using hd.const_smul c,?_,c • F,?_⟩
    · have h := ho.const_smul c
      rw [smul_zero] at h
      apply h.congr'
      filter_upwards [hc.compl_mem_cocompact] with x hx
      rw [fderiv_const_smul (hu.analytic x hx).differentiableAt,ContinuousLinearMap.smul_apply,
        Pi.smul_apply,mul_smul_comm,← smul_sub,smul_comm c]
    · apply (hf.smul c).congr
      filter_upwards with x
      simp only [Pi.smul_apply,mul_smul_comm,smul_sub,smul_comm c]

/-- Real span closure permits independently chosen linear combinations
of outgoing single-disk corrections. -/
def emittedSpace (D : Set ℂ) (hc : IsCompact D) : Submodule ℝ (ℂ → ℂ) where
  carrier := {u | Emitted D u}
  zero_mem' := Emitted.zero D
  add_mem' := fun hu hv => Emitted.add hu hv hc
  smul_mem' := fun c _ hu => Emitted.smul c hu hc

theorem emitted_of_span (hc : IsCompact D) {A : Set (ℂ → ℂ)}
    (ha : ∀ u ∈ A, Emitted D u) (h : u ∈ Submodule.span ℝ A) : Emitted D u := by
  have sub : A ⊆ (emittedSpace D hc : Set (ℂ → ℂ)) := fun x hx => ha x hx
  exact (Submodule.span_le.mpr sub) h

end OneWave.DiskGeometry
