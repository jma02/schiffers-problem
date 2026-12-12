import Mathlib.Topology.ContinuousMap.Compact
import Mathlib.Analysis.InnerProductSpace.Laplacian
import Mathlib.Analysis.SpecialFunctions.Complex.Analytic

/-! # The sup-norm closure of regular Helmholtz waves on a closed disk -/

open Set Metric Topology Filter InnerProductSpace
open scoped Classical
noncomputable section

namespace OneWave

/-- A classical unit-wave-number Helmholtz field on an open neighborhood. -/
def HelmholtzNear (S : Set ℂ) (f : ℂ → ℂ) : Prop :=
  ∃ G : Set ℂ, IsOpen G ∧ S ⊆ G ∧ AnalyticOnNhd ℝ f G ∧ ∀ z ∈ G, laplacian f z = -f z

namespace HelmholtzNear

theorem analytic {S : Set ℂ} {f : ℂ → ℂ} (h : HelmholtzNear S f) : AnalyticOnNhd ℝ f S :=
  h.choose_spec.2.2.1.mono h.choose_spec.2.1

theorem zero (S : Set ℂ) : HelmholtzNear S 0 := by
  refine ⟨univ,isOpen_univ,subset_univ _,fun _ _ ↦ analyticAt_const,fun z _ ↦ ?_⟩
  change laplacian (fun _ : ℂ ↦ (0:ℂ)) z = -0
  simp [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis]

theorem add {S : Set ℂ} {f g : ℂ → ℂ} (hf : HelmholtzNear S f) (hg : HelmholtzNear S g) :
    HelmholtzNear S (f+g) := by
  obtain ⟨F,hF,hFs,hf,he⟩ := hf
  obtain ⟨G,hG,hGs,hg,hd⟩ := hg
  refine ⟨F ∩ G,hF.inter hG,subset_inter hFs hGs,(hf.mono inter_subset_left).add (hg.mono inter_subset_right),
    fun z hz ↦ ?_⟩
  rw [((hf _ hz.1).contDiffAt (n:=2)).laplacian_add (hg _ hz.2).contDiffAt,he _ hz.1,hd _ hz.2,Pi.add_apply]
  abel

theorem smul {S : Set ℂ} {f : ℂ → ℂ} (hf : HelmholtzNear S f) (c : ℂ) : HelmholtzNear S (c • f) := by
  obtain ⟨G,hG,hGs,hf,he⟩ := hf
  let A := (ContinuousLinearMap.mul ℝ ℂ) c
  refine ⟨G,hG,hGs,fun z hz ↦ (A.analyticAt _).comp (hf z hz),fun z hz ↦ ?_⟩
  change laplacian (A ∘ f) z = -A (f z)
  rw [((hf _ hz).contDiffAt (n:=2)).laplacian_CLM_comp_left,Function.comp_apply,he _ hz,map_neg]

theorem translate {S : Set ℂ} {f : ℂ → ℂ} (hf : HelmholtzNear S f) (c : ℂ) :
    HelmholtzNear ((fun x ↦ c+x) ⁻¹' S) (fun x ↦ f (c+x)) := by
  obtain ⟨G,hG,hGs,hf,he⟩ := hf
  refine ⟨_,hG.preimage (f:=fun x ↦ c+x) (by fun_prop),preimage_mono hGs,
    fun x hx ↦ (hf _ hx).comp (analyticAt_const.add analyticAt_id),fun x hx ↦ ?_⟩
  convert he _ hx using 1
  simp [laplacian_eq_iteratedFDeriv_stdOrthonormalBasis,iteratedFDeriv_comp_add_left]

theorem mono {S T : Set ℂ} {f : ℂ → ℂ} (hf : HelmholtzNear T f) (h : S ⊆ T) : HelmholtzNear S f :=
  ⟨_,hf.choose_spec.1,h.trans hf.choose_spec.2.1,hf.choose_spec.2.2⟩

end HelmholtzNear

abbrev DiskDomain (R : ℝ) := ↥(closedBall (0:ℂ) R)

/-- All restrictions from classical fields defined on some neighborhood of
the disk. The neighborhood can depend on the field. -/
def classicalWaves (R : ℝ) : Submodule ℂ C(DiskDomain R,ℂ) where
  carrier := {F | ∃ f : ℂ → ℂ, HelmholtzNear (closedBall 0 R) f ∧ ∀ z, F z = f z}
  zero_mem' := ⟨0,HelmholtzNear.zero _,fun _ ↦ rfl⟩
  add_mem' := by
    rintro F G ⟨f,hf,he⟩ ⟨g,hg,hd⟩
    exact ⟨f+g,hf.add hg,fun x ↦ by simp [he,hd]⟩
  smul_mem' := by
    rintro c F ⟨f,hf,he⟩
    exact ⟨c • f,hf.smul c,fun x ↦ by simp [he]⟩

/-- The regular-wave Banach space inherits the sup norm of the closed disk. -/
abbrev Regular (R : ℝ) := ↥(classicalWaves R).topologicalClosure

namespace Regular

variable {R : ℝ}

instance (R : ℝ) : CompleteSpace (Regular R) :=
  (classicalWaves R).isClosed_topologicalClosure.completeSpace_coe

/-- Pointwise readout, extended by zero outside the defining disk. -/
def value (F : Regular R) (z : ℂ) := if hz : z ∈ closedBall 0 R then F.1 ⟨z,hz⟩ else 0

theorem value_on (F : Regular R) {z : ℂ} (hz : z ∈ closedBall 0 R) : value F z = F.1 ⟨z,hz⟩ :=
  dif_pos hz

theorem norm_value_le (F : Regular R) (z : ℂ) : ‖value F z‖ ≤ ‖F‖ := by
  by_cases hz : z ∈ closedBall 0 R
  · exact (value_on F hz) ▸ F.1.norm_coe_le_norm ⟨z,hz⟩
  · simp [value,hz]

def eval (R : ℝ) (z : ℂ) : Regular R →L[ℂ] ℂ :=
  LinearMap.mkContinuous
    { toFun := fun F ↦ value F z
      map_add' := fun x y ↦ by by_cases hz : z ∈ closedBall 0 R <;> simp [value,hz]
      map_smul' := fun c x ↦ by by_cases hz : z ∈ closedBall 0 R <;> simp [value,hz] }
    1 (fun F ↦ by simpa using norm_value_le F z)

theorem norm_eval_le (R : ℝ) (z : ℂ) : ‖eval R z‖ ≤ 1 :=
  (eval R z).opNorm_le_bound zero_le_one (fun F ↦ by simpa using norm_value_le F z)

theorem continuousOn_value (F : Regular R) : ContinuousOn (value F) (closedBall 0 R) := by
  rw [continuousOn_iff_continuous_restrict]
  exact F.1.continuous.congr (fun x ↦ (value_on F x.property).symm)

/-- Inclusion of a classical solution regular across the disk boundary. -/
def ofField (f : ℂ → ℂ) (hf : HelmholtzNear (closedBall 0 R) f) : Regular R :=
  ⟨⟨fun z ↦ f z,continuousOn_iff_continuous_restrict.mp hf.analytic.continuousOn⟩,
   (classicalWaves R).le_topologicalClosure ⟨f,hf,fun _ ↦ rfl⟩⟩

theorem ofField_value {f : ℂ → ℂ} (hf : HelmholtzNear (closedBall 0 R) f) {z : ℂ} (hz : z ∈ closedBall 0 R) :
    value (ofField f hf) z=f z := value_on _ hz

/-- Sup-norm limits of classical fields are included and exhaust the space. -/
theorem approximable (F : Regular R) : ∀ ε>0, ∃ f : ℂ → ℂ,
    HelmholtzNear (closedBall 0 R) f ∧ ∀ z ∈ closedBall 0 R, ‖f z-value F z‖ < ε := by
  intro ε he
  obtain ⟨g,hg,hε⟩ := Metric.mem_closure_iff.mp F.property ε he
  obtain ⟨f,hf,hfg⟩ := hg
  refine ⟨f,hf,fun z hz ↦ ?_⟩
  have hb := (g-F.1).norm_coe_le_norm ⟨z,hz⟩
  rw [value_on F hz,← hfg ⟨z,hz⟩]
  exact hb.trans_lt (by simpa only [dist_comm (F.1),dist_eq_norm] using hε)

end Regular

end OneWave
