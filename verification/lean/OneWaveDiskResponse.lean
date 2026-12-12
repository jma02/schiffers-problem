import OneWaveAngularDecay

/-! # Explicit finite scattered fields attached to the same array as the return equation -/

namespace OneWave.DiskGeometry
open Set Metric MeasureTheory Real
open scoped Topology
noncomputable section

variable {X P U : Type} [NormedAddCommGroup X] [NormedSpace ℝ X]
  [NormedAddCommGroup P] [NormedSpace ℝ P] [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P]
  [NormedAddCommGroup U] [NormedSpace ℝ U] [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U]
  {a : ℝ} {κ : ℂ} {plane : P} {D : DiskSystem X P U}

/-- A response index remembers a single finite geometry and its full
scattered correction for each launched input. The restrictions on the
central disk and on every solid disk wall concern this same field. -/
structure Response (fields : DiskFields D a) (plane : P) where
  configuration : Configuration D.L
  background : P
  returned : X → P
  correction : X → ℂ → ℂ
  central : ∀ c z, z ∈ closedBall (0:ℂ) D.L →
    fields.centralValue (background + returned c) z = incidentPhase a z + correction c z
  wall : ∀ c d, d ∈ configuration.val → ∀ z, dist z d.center = d.radius →
    correction c z = -(incidentPhase a z + fields.outgoingInput c z)
  span : ∀ c, correction c ∈ fieldSpan fields.scatter configuration.val

/-- The response certificate is built by summing isolated solutions to the
solved local plane and outgoing problems. Global exterior uniqueness is
unnecessary for this construction. -/
theorem DiskFields.responseFamily (fields : DiskFields D a) (hκ : κ ≠ 0) {amp : ℝ → ℂ}
    (planeValue : ∀ z ∈ closedBall (0:ℂ) D.L, fields.centralValue plane z = incidentPhase a z)
    (hplane : plane = D.central.kernel a) {mode : ℝ → ℂ} (hmode : Continuous mode)
    {target : P} (targetMode : target = ⨍ t in Icc a (a+2*π), mode t • D.central.kernel t)
    (scalar : ScalarExpansion amp) (centralExp : D.central.Expansion a κ D.incident amp)
    (localExp : ∀ z, (D.localAt z).Expansion a κ D.incident amp)
    (densityDecay : ∀ g, Density.SupportedInside a (a+2*π) g → ∀ ε > 0, ∃ R : ℝ, ∀ z : ℂ,
      R < ‖z‖ → ‖⨍ t in Icc a (a+2*π), g t • (D.localAt z).kernel t‖ < ε) :
    Realization.ArrayFamily plane target (Response.background (fields:=fields) (plane:=plane)) Response.returned := by
  apply D.buildFamily hκ hplane hmode targetMode scalar centralExp localExp densityDecay
  intro g v m hm n mono good pair inverse
  obtain ⟨R,solve⟩ := inverse
  let planeIn := fun s => D.planeInput v (n s)
  let outIn := fun (c : X) s => D.launchMap v (n s) c
  let collect (f : ∀ s, Fin (n s) → U) := ∑ s, D.centerMap v m (n s) (f s)
  let S : Configuration D.L := ⟨v.disks m n,v.valid hm hκ n good pair⟩
  have planeId := fields.sum_identity v D hm hκ n mono good pair _ planeIn (R planeIn)
    (fun s j q hq => fields.plane_local (v.center (n s) j) q hq) ((solve _ _).mpr rfl)
  have outId (c : X) := fields.sum_identity v D hm hκ n mono good pair _ (outIn c) (R (outIn c))
    (fun s j q hq => fields.launch_local c (v.center (n s) j)
        (by rw [v.norm_center]; exact (good s).trans (le_add_of_nonneg_right (v.shift_nonneg ..))) q hq) ((solve _ _).mpr rfl)
  let w (c : X) := summed v fields.scatter n (R planeIn) + summed v fields.scatter n (R (outIn c))
  let i : Response fields plane := {
    configuration := S
    background := plane + collect (R planeIn)
    returned := fun c => collect (R (outIn c))
    correction := w
    central := fun c z hz => by
      simp only [map_add,Pi.add_apply,planeValue z hz]
      have p := planeId.2 z hz
      have o := (outId c).2 z hz
      change _ + fields.centralValue (collect (R planeIn)) z + fields.centralValue (collect (R (outIn c))) z =
        _ + (summed v fields.scatter n (R planeIn) z + summed v fields.scatter n (R (outIn c)) z)
      rw [p,o]; abel
    wall := fun c d hd z hz => by
      change summed v fields.scatter n (R planeIn) z + summed v fields.scatter n (R (outIn c)) z = _
      rw [planeId.1 d hd z hz,(outId c).1 d hd z hz]; abel
    span := fun c => Submodule.add_mem _ (summed_mem v fields.scatter n (R planeIn))
      (summed_mem v fields.scatter n (R (outIn c)))
  }
  refine ⟨i,?_,?_⟩
  · intro u hu
    change plane + collect (R planeIn) = plane + collect u
    rw [(solve _ _).mp hu]
  · intro c u hu
    change collect (R (outIn c)) = collect u
    rw [(solve _ _).mp hu]

/-- End-to-end array construction from the radial kernel, one isolated-disk
multipole remainder and the local field readouts. Smooth-density angular decay is proved by integration by parts.
The resulting correction is a finite linear combination of scattered fields
with sources on the selected configuration. -/
theorem Charts.responseFamily (C : Charts X P U) {amp H : ℝ → ℂ} (M : Monopole U amp H)
    (central : Reads C.central C.centralWindow M) (loc : ∀ z, Reads (C.localAt z) (C.localWindow z) M)
    (hκ : κ ≠ 0) (scalar : ScalarExpansion amp) (radial : RadialAsymptotic H κ) (hc : ContinuousOn H (Ici 2))
    (inc_val : ∀ y, M.zeroValue (C.incident y) = incidentPhase a y)
    (fields : DiskFields (C.system M central loc scalar radial hc) a)
    (planeValue : ∀ z ∈ closedBall (0:ℂ) C.centralWindow.radius, fields.centralValue plane z = incidentPhase a z)
    (hplane : plane = C.central.kernel a) {mode : ℝ → ℂ} (hmode : Continuous mode)
    {target : P} (targetMode : target = ⨍ t in Icc a (a+2*π), mode t • C.central.kernel t)
    :
    Realization.ArrayFamily plane target (Response.background (fields:=fields) (plane:=plane)) Response.returned := by
  apply fields.responseFamily hκ planeValue hplane hmode targetMode scalar _ _ (C.density_decay loc)
  · exact central.expansion _ _ _ radial C.incident_norm inc_val
  · exact fun z => (loc z).expansion _ _ _ radial C.incident_norm inc_val

end
end OneWave.DiskGeometry
