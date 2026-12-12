import OneWaveAngularRadiation
import OneWaveFarExpansion
import OneWaveRegularLimits
import OneWaveHankelOutgoing

/-! # Physical emission by the outgoing angular expansion -/

namespace OneWave.DiskGeometry
open Set Metric Real Filter InnerProductSpace
open scoped Topology BigOperators Classical
noncomputable section

private theorem HankelOutgoing.term_near {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (t : ℝ) (c : ℤ → ℂ) (y : ℂ) (k : ℤ) :
    HelmholtzNear ({y}ᶜ : Set ℂ) (angularTerm H t c y k) := by
  have origin : HelmholtzNear ({0}ᶜ : Set ℂ) (signedCylindrical H k) :=
    ⟨_,isClosed_singleton.isOpen_compl,subset_refl _,fun _ hz => h.signed_analytic k hz,
      fun _ hz => h.signed_pde k hz⟩
  have hy := (origin.translate (-y)).mono (S:=({y}ᶜ:Set ℂ)) (fun z (hz : z ≠ y) =>
    show -y+z ≠ 0 by rw [add_comm,←sub_eq_add_neg]; exact sub_ne_zero.mpr hz)
  have result := hy.smul (c k/signedRadial H k t)
  have eq : (c k/signedRadial H k t) • (fun z : ℂ => signedCylindrical H k (-y+z)) =
      angularTerm H t c y k := by ext z; simp [angularTerm,smul_eq_mul,sub_eq_add_neg,add_comm]
  rw [←eq]
  exact result

private theorem HankelOutgoing.partial_near {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    (t : ℝ) (c : ℤ → ℂ) (y : ℂ) (s : Finset ℤ) :
    HelmholtzNear ({y}ᶜ : Set ℂ) (fun x => ∑ k ∈ s, angularTerm H t c y k x) := by
  induction s using Finset.induction_on with
  | empty => simpa using HelmholtzNear.zero ({y}ᶜ : Set ℂ)
  | @insert j s hj ih =>
    simpa only [Finset.sum_insert hj,Pi.add_def] using (h.term_near t c y j).add ih

/-- Each compact annulus includes its physical boundary. -/
theorem HankelOutgoing.field_continuous {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    {t : ℝ} (ht : 0 < t) {c : ℤ → ℂ} (hc : Summable c) (y : ℂ) :
    ContinuousOn (angularField H t c y) (closure (closedBall y t)ᶜ) := by
  let S := {z : ℂ | t ≤ dist z y}
  have hsub : closure (closedBall y t)ᶜ ⊆ S := by
    apply closure_minimal _ (isClosed_le continuous_const (continuous_id.dist continuous_const))
    intro x hx
    exact (lt_of_not_ge (show ¬ dist x y ≤ t from hx)).le
  apply ContinuousOn.mono _ hsub
  intro x hx
  let T := dist x y + 1
  have hT : dist x y < T := by dsimp [T]; linarith
  have cont := (h.field_uniform (T:=T) ht hc y).continuousOn (Eventually.of_forall (fun s =>
    (h.partial_near t c y s).analytic.continuousOn.mono (fun z hz =>
      show z ≠ y from dist_pos.mp (ht.trans_le hz.1))))
  apply (cont (x:=x) ⟨hx,hT.le⟩).mono_of_mem_nhdsWithin
  have near : ∀ᶠ z in 𝓝[S] x, dist z y < T :=
    (gt_mem_nhds hT |> (continuous_id.dist continuous_const).continuousAt.tendsto.eventually).filter_mono nhdsWithin_le_nhds
  filter_upwards [self_mem_nhdsWithin,near] with z hz hz'
  exact ⟨hz,hz'.le⟩

/-- Both the central outgoing correction and every translated outgoing disk
field are classical Helmholtz solutions on their physical exterior. The
positive gap to the wall allows passage to the limit on a neighborhood. -/
theorem HankelOutgoing.field_equation {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    {t : ℝ} (ht : 0 < t) {c : ℤ → ℂ} (hc : Summable c) (y : ℂ)
    {x : ℂ} (hx : x ∉ closedBall y t) :
    AnalyticAt ℝ (angularField H t c y) x ∧ laplacian (angularField H t c y) x = -angularField H t c y x := by
  let r := (dist x y-t)/2
  have gap : t < dist x y := lt_of_not_ge hx
  have hr : 0 < r := by dsimp [r]; linarith
  let T := dist x y + r
  have sub : closedBall x r ⊆ {z | dist z y ∈ Icc t T} := by
    intro z hz
    have cdist := mem_closedBall.mp hz
    constructor
    · dsimp only [r] at cdist
      linarith only [cdist,gap,dist_triangle_left x y z]
    · dsimp [T]; linarith only [cdist,dist_triangle z x y]
  apply OneWave.Regular.closedBall_limit (l:=(atTop : Filter (Finset ℤ))) hr (u:=fun s : Finset ℤ => fun z => ∑ k ∈ s, angularTerm H t c y k z)
    (Eventually.of_forall fun s => (h.partial_near t c y s).mono (fun z hz =>
      show z ≠ y from dist_pos.mp (ht.trans_le (sub hz).1)))
  exact (h.field_uniform (T:=T) ht hc y).mono sub

/-- The separated series is a physical radiating source for the closed disk,
including continuity of its open-fluid trace on the boundary. -/
theorem HankelOutgoing.angularField_emitted {H : ℕ → ℂ → ℂ} {κ : ℂ} (h : HankelOutgoing H κ)
    {t : ℝ} (ht : 0 < t) (ht' : t ≤ 1) {δ : ℝ} (hδ : 0 < δ)
    (low : ∀ n : ℕ, δ*(n.factorial:ℝ)/t^(n+1) ≤ ‖H (n+1) t‖)
    {c : ℤ → ℂ} (hc : Summable c) (y : ℂ)
    (rate : ∃ F : ℂ → ℂ, Schiffer.InverseRadius (fun x : ℂ => Schiffer.Wave.spreading x •
      (Complex.exp (-((‖x‖:ℝ):ℂ) * Complex.I) * angularField H t c y x) -
        F (Schiffer.Wave.direction x))) :
    Emitted (closedBall y t) (angularField H t c y) := by
  obtain ⟨decay,sommerfeld,_⟩ := h.angularField_radiates ht ht' hδ low hc y
  exact ⟨h.field_continuous ht hc y,fun _ hx => (h.field_equation ht hc y hx).1,
    fun _ hx => (h.field_equation ht hc y hx).2,decay,sommerfeld,rate⟩

/-- The explicitly constructed one-variable Hankel waves give a physical
emission for every summable set of angular coefficients. -/
theorem angularField_emitted {t : ℝ} (ht : 0 < t) (ht' : t ≤ 1)
    {c : ℤ → ℂ} (hc : Summable c) (y : ℂ) :
    Emitted (closedBall y t) (angularField OneWave.Hankel.H t c y) := by
  obtain ⟨δ,hδ,h⟩ := OneWave.Hankel.lower t ht
  exact OneWave.Hankel.outgoing.angularField_emitted ht ht' hδ h hc y (angularField_farExpansion ht ht' hc y)

end
end OneWave.DiskGeometry
