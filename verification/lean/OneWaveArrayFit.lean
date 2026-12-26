import OneWaveFullArray
import OneWaveMany

/-!
# Changing the illumination of a fitted array

A setup retains the central sites, the old remote disks and the two
physical readout maps. An external input specifies a regular field on
each of these windows. The disk at a new location will supply that input.
-/

open Set Metric Filter Topology MeasureTheory
open scoped Classical
noncomputable section

set_option synthInstance.maxHeartbeats 150000
set_option maxHeartbeats 1200000

namespace OneWave.Many
open DiskGeometry Observation Derivative Real
open private small_background small_feedback from OneWaveMany

abbrev LocalInputs (q : ℕ) (L : ℝ) := Fin q → Regular L
abbrev Feedback (q : ℕ) (L : ℝ) := Inputs q →L[ℝ] LocalInputs q L

/-- The physical geometry is independent of all future external inputs. -/
structure ArraySetup (q : ℕ) (h L a : ℝ) where
  B : ℝ
  hB : 0 < B
  hh : 0 < h
  small : h ≤ 1
  hL : 0 < L
  s : Fin q → ℂ
  inside : ∀ i, ‖s i‖ + L < B
  sep : ∀ i j, i ≠ j → 2*L < dist (s i) (s j)
  A : FullArray B
  read : Regular B →L[ℝ] LocalInputs q L
  direct : Feedback q L
  rd : ∀ v i z, z ∈ closedBall (0:ℂ) L →
    Regular.value (read v i) z = Regular.value v (s i + z)
  dr : ∀ C i z, z ∈ closedBall (0:ℂ) L →
    Regular.value (direct C i) z = ∑ j ∈ Finset.univ.erase i, control h (C j) (s i + z - s j)

variable {q : ℕ} {h L a : ℝ}

namespace ArraySetup
variable (D : ArraySetup q h L a)

abbrev Data := LocalInputs q L × Reports D.A.centers
abbrev State := Inputs q × Reports D.A.centers

def base := D.read (D.A.background a)
def launchAll := D.A.launchData D.hh D.small (all_series_radiate.central h D.hh D.small) D.s
def T : Feedback q L := D.read.comp (D.A.receive.comp D.launchAll) + D.direct

def added : D.Data →L[ℝ] LocalInputs q L :=
  ContinuousLinearMap.fst ℝ _ _ +
    (D.read.comp D.A.receive).comp (ContinuousLinearMap.snd ℝ _ _)

def background (z : D.Data) := D.base + D.added z

def state (C : Inputs q) (z : D.Data) : D.State :=
  (C,D.A.planeData a + D.launchAll C + z.2)

def localInput (C : Inputs q) (z : D.Data) : LocalInputs q L := D.background z + D.T C

def controls (C : Inputs q) := ∑ j, fun x => control h (C j) (x-D.s j)

def scatter (v : D.State) := D.controls v.1 + D.A.wave v.2

def field (v : D.State) := incidentPhase a + D.scatter v

def solids : Set ℂ := (⋃ i, closedBall (D.s i) h) ∪ disksOf D.A.config

theorem compact_solids : IsCompact D.solids :=
  (isCompact_iUnion fun _ => isCompact_closedBall ..).union
    (D.A.config.val.isCompact_biUnion fun _ _ => isCompact_closedBall ..)

theorem emitted (v : D.State) : Emitted D.solids (D.scatter v) := by
  refine Emitted.add (Emitted.sum ?_ D.compact_solids)
    ((D.A.scattered v.2).restrict subset_union_right) D.compact_solids
  intro i _
  exact (emitted_control_shift D.hh D.small all_series_radiate (v.1 i) (D.s i)).restrict
    ((subset_iUnion (fun j => closedBall (D.s j) h) i).trans subset_union_left)

theorem linear : LinearAt D.solidsᶜ D.scatter := by
  have H : LinearAt D.solidsᶜ D.controls := by
    unfold controls
    apply LinearAt.sum
    intro i _ x hx
    have hn : h ≤ ‖x - D.s i‖ := by
      rw [←dist_eq_norm]
      exact le_of_not_gt fun e => hx (Or.inl (mem_iUnion.mpr ⟨i,mem_closedBall.mpr e.le⟩))
    obtain ⟨l,hl⟩ := control_linear D.hh _ hn
    exact ⟨l.comp (.proj i),fun C => hl (C i)⟩
  intro x hx
  obtain ⟨l,hl⟩ := H x hx
  obtain ⟨m,hm⟩ := D.A.linear x (fun h => hx (Or.inr h))
  refine ⟨l.comp (.fst ℝ _ _) + m.comp (.snd ℝ _ _),fun v => ?_⟩
  exact congrArg₂ (· + ·) (hl v.1) (hm v.2)

theorem remote_launch (C : Inputs q) (w : ↥D.A.centers) (z : ℂ)
    (hz : z ∈ closedBall (0:ℂ) 1) :
    Regular.value (D.launchAll C w) z = D.controls C (w.val+z) := by
  let E := all_series_radiate.central h D.hh D.small
  change Regular.eval 1 z (sumLaunch D.hh D.small E D.s w.val C) = _
  rw [sumLaunch,ContinuousLinearMap.sum_apply,map_sum,controls,Finset.sum_apply]
  apply Finset.sum_congr rfl
  intro i _
  have far : 3 ≤ ‖w.val-D.s i‖ := by
    linarith only [D.A.remote w.val w.property,D.inside i,D.hL,D.hB,norm_sub_norm_le w.val (D.s i)]
  change Regular.value (launch D.hh D.small E (w.val-D.s i) (C i)) z = _
  rw [launch_value D.hh D.small E far _ (mem_closedBall_zero_iff.mp hz),
    show w.val-D.s i+z = w.val+z-D.s i by abel]

/-- An arbitrary external input is cancelled on the old disk walls. -/
theorem wall (C : Inputs q) (z : D.Data) (d : Disk) (hd : d ∈ D.A.config.val)
    (x : ℂ) (hx : dist x d.center = d.radius) :
    D.field (D.state C z) x + Regular.value (z.2 ⟨d.center,D.A.included d hd⟩)
      (x-d.center) = 0 := by
  let w : ↥D.A.centers := ⟨d.center,D.A.included d hd⟩
  have hr : x-d.center ∈ closedBall (0:ℂ) 1 :=
    relative_mem (mem_closedBall.mpr (hx.trans_le (D.A.config.property.1 _ hd).2.1.le))
  change incidentPhase a x + (D.controls C x + D.A.wave (D.A.planeData a +
    D.launchAll C + z.2) x) + _ = 0
  rw [D.A.wall _ d hd x hx]
  change _ + (_ + -Regular.eval 1 (x-d.center)
    (plane 1 d.center a + D.launchAll C w + z.2 w)) + _ = 0
  rw [map_add,map_add]
  change _ + (_ + -(Regular.value (plane 1 d.center a) (x-d.center) +
    Regular.value (D.launchAll C w) (x-d.center) + Regular.value (z.2 w) (x-d.center))) + _ = 0
  rw [plane_value a hr,D.remote_launch C w _ hr,show w.val = d.center from rfl,add_sub_cancel]
  abel

theorem site (C : Inputs q) (z : D.Data) (i : Fin q)
    (x : ℂ) (hx : x ∈ closedBall (0:ℂ) L) :
    total h L (C i,D.localInput C z i) x =
      D.field (D.state C z) (D.s i+x) + Regular.value (z.1 i) x := by
  have mem : D.s i+x ∈ closedBall (0:ℂ) D.B :=
    mem_closedBall_zero_iff.mpr ((norm_add_le ..).trans
      ((add_le_add_left (mem_closedBall_zero_iff.mp hx) _).trans (D.inside i).le))
  have hv : D.localInput C z = D.read (plane D.B 0 a + D.A.receive (D.state C z).2) +
      D.direct C + z.1 := by
    change D.read (plane D.B 0 a + D.A.receive (D.A.planeData a)) +
      (z.1 + D.read (D.A.receive z.2)) + (D.read (D.A.receive (D.launchAll C)) + D.direct C) =
      D.read (plane D.B 0 a + D.A.receive (D.A.planeData a + D.launchAll C + z.2)) + D.direct C + z.1
    simp only [map_add]
    abel
  rw [hv]
  change Regular.eval L x ((D.read _ i + D.direct C i) + z.1 i) + control h (C i) x = _
  rw [map_add,map_add]
  change Regular.value (D.read (plane D.B 0 a + D.A.receive (D.state C z).2) i) x +
    Regular.value (D.direct C i) x + Regular.value (z.1 i) x + _ = _
  rw [D.rd _ i x hx,D.dr _ i x hx]
  change Regular.eval D.B (D.s i+x) (_ + _) + _ + _ + _ = _
  rw [map_add]
  change Regular.value (plane D.B 0 a) (D.s i+x) +
    Regular.value (D.A.receive (D.state C z).2) (D.s i+x) + _ + _ + _ =
    incidentPhase a (D.s i+x) + (D.controls C (D.s i+x) + D.A.wave (D.state C z).2 (D.s i+x)) + _
  rw [central_plane a mem,D.A.central _ _ mem,controls,Finset.sum_apply]
  rw [← Finset.sum_erase_add Finset.univ (fun j => control h (C j) (D.s i+x-D.s j))
    (Finset.mem_univ i),add_sub_cancel_left]
  abel

/-- Dependence of both the active control strengths and the remote inputs
on the external illumination. -/
theorem state_smooth {x : D.Data → Inputs q} (hx : ContDiffAt ℝ 1 x 0) :
    ContDiffAt ℝ 1 (fun z => D.state (x z) z) 0 :=
  hx.prodMk ((contDiffAt_const.add (D.launchAll.contDiff.contDiffAt.comp 0 hx)).add contDiffAt_snd)

theorem background_smooth : ContDiff ℝ 1 D.background := by
  unfold background
  exact contDiff_const.add D.added.contDiff

theorem localInput_smooth {x : D.Data → Inputs q} (hx : ContDiffAt ℝ 1 x 0) :
    ContDiffAt ℝ 1 (fun z => D.localInput (x z) z) 0 :=
  D.background_smooth.contDiffAt.add (D.T.contDiff.contDiffAt.comp 0 hx)

/-- Approximation of a common local target by a single angular density. -/
def Replicable (q : ℕ) (a : ℝ) (p : Regular L) : Prop :=
  ∀ sep : ℝ, ∀ ε > 0, ∃ (s : Fin q → ℂ) (B : ℝ) (density : ℝ → ℂ),
    0 < B ∧ (∀ i, ‖s i‖ + L < B) ∧ (∀ i j, i ≠ j → sep < dist (s i) (s j)) ∧
    Continuous density ∧ ∀ i z, z ∈ closedBall (0:ℂ) L →
      ‖Regular.value (⨍ t in Icc a (a+2*π), density t • plane B 0 t) (s i + z) -
        Regular.value p z‖ ≤ ε

theorem setup_exists (hh : 0 < h) (hsmall : h ≤ 1) (hL : 0 < L) {p : Regular L}
    (rep : Replicable q a p) {δ : ℝ} (pos : 0 < δ) :
    ∃ D : ArraySetup q h L a, ‖D.base - (fun _ => p)‖ < δ ∧ ‖D.T‖ < δ := by
  obtain ⟨M,m⟩ := single_of_series all_series_radiate
  let E := all_series_radiate.central h hh hsmall
  obtain ⟨sep,sepL,build⟩ := many_direct q hL hh hsmall E (half_pos pos)
  obtain ⟨s,B,density,hB,inside,gap,cont,approx⟩ := rep sep _ (half_pos pos)
  obtain ⟨read,direct,hr,hd,rd,dr⟩ := build s B inside gap
  have centers (i : Fin q) : ‖s i‖ < B := (lt_add_of_pos_right _ hL).trans (inside i)
  obtain ⟨A,hb,ht⟩ := many_full_array m a hB.le hh hsmall E s centers density cont (half_pos pos)
  let D : ArraySetup q h L a := ⟨B,hB,hh,hsmall,hL,s,inside,
    fun i j ne => sepL.trans (gap i j ne),A,read,direct,rd,dr⟩
  exact ⟨D,small_background s read hr rd pos hb approx,
    small_feedback read hr (A.returned hh hsmall E s) direct ht hd⟩

/-- A local solution as a function of the incident field can be used
independently at each site before closing all feedback equations. -/
private theorem fitted_map {p : Regular L} {f : Regular L → Coefficients}
    (hf : ContDiffAt ℝ 1 f p) {P : Coefficients → Regular L → Prop}
    (hp : ∀ᶠ v in 𝓝 p, P (f v) v) (q : ℕ) :
    ∃ x : LocalInputs q L × Feedback q L → Inputs q,
      ∃ δ > 0, ∀ (b : LocalInputs q L) (T : Feedback q L),
        ‖b - (fun _ => p)‖ < δ → ‖T‖ < δ → ContDiffAt ℝ 1 x (b,T) ∧
          ∀ i, P (x (b,T) i) (b i + T (x (b,T)) i) := by
  let F (z : Coefficients × Regular L) := z.1 - f z.2
  let A := ContinuousLinearMap.fst ℝ Coefficients (Regular L) -
    (fderiv ℝ f p).comp (ContinuousLinearMap.snd ℝ Coefficients (Regular L))
  have hd : HasStrictFDerivAt F A (f p,p) :=
    (hasStrictFDerivAt_id (𝕜:=ℝ) (f p,p)).fst.sub
      ((hf.hasStrictFDerivAt (by decide)).comp (f p,p)
        (hasStrictFDerivAt_id (𝕜:=ℝ) (f p,p)).snd)
  have hc : ContDiffAt ℝ 1 F (f p,p) :=
    contDiffAt_fst.sub (hf.comp (f p,p) contDiffAt_snd)
  have bij : Function.Bijective (fun c => A (c,0)) := by
    simpa [A] using (Function.bijective_id (α:=Coefficients))
  have U : {z : Coefficients × Regular L | P (f z.2) z.2} ∈ 𝓝 (f p,p) :=
    (show ContinuousAt (Prod.snd : Coefficients × Regular L → Regular L) (f p,p) from
      continuous_snd.continuousAt).eventually hp
  obtain ⟨x,_,δ,hδ,solve⟩ := many_feedback_contDiffAt q hd (sub_self _) hc bij U
  refine ⟨x,δ,hδ,fun b T hb hT => ?_⟩
  obtain ⟨dx,H⟩ := solve b T hb hT
  refine ⟨dx,fun i => ?_⟩
  have e : x (b,T) i = f (b i + T (x (b,T)) i) := sub_eq_zero.mp (H i).2
  exact (congrArg (fun c => P c (b i + T (x (b,T)) i)) e).mpr (H i).1

/-- The external illumination may vary in a full neighborhood of zero.
The same array works throughout. Every site retains the local property
specified by P, such as the wall bounds and a finite set of open passages. -/
theorem fitted_setup (hh : 0 < h) (hsmall : h ≤ 1) (hL : 0 < L)
    {p : Regular L} (rep : Replicable q a p) {f : Regular L → Coefficients}
    (hf : ContDiffAt ℝ 1 f p) {P : Coefficients → Regular L → Prop}
    (hp : ∀ᶠ v in 𝓝 p, P (f v) v) :
    ∃ (D : ArraySetup q h L a) (C : D.Data → Inputs q),
      ContDiffAt ℝ 1 C 0 ∧ ∀ᶠ z in 𝓝 0, ∀ i, P (C z i) (D.localInput (C z) z i) := by
  obtain ⟨x,δ,hδ,solve⟩ := fitted_map hf hp q
  obtain ⟨D,hb,hT⟩ := setup_exists hh hsmall hL rep hδ
  let arg (z : D.Data) := (D.background z,D.T)
  have smooth : ContDiff ℝ 1 arg := D.background_smooth.prodMk contDiff_const
  have zero : D.background 0 = D.base := by simp [background]
  have start : ContDiffAt ℝ 1 x (arg 0) := by
    change ContDiffAt ℝ 1 x (D.background 0,D.T)
    rw [zero]
    exact (solve D.base D.T hb hT).1
  refine ⟨D,x ∘ arg,start.comp 0 smooth.contDiffAt,?_⟩
  have near : ∀ᶠ z in 𝓝 0, ‖D.background z - (fun _ => p)‖ < δ :=
    (D.background_smooth.continuous.continuousAt.sub continuousAt_const).norm.eventually
      (eventually_lt_nhds (by simpa only [zero] using hb))
  filter_upwards [near] with z hz
  exact (solve (D.background z) D.T hz hT).2

end ArraySetup
end OneWave.Many
