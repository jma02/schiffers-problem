import OneWaveCharts
import OneWaveReference
import OneWaveContinuationRegular
import OneWaveHankelSeparation
import OneWaveRegularInterior
import OneWaveConsecutive
import OneWaveShellStable
import OneWaveMovingSmooth
import OneWaveDerivativeInvertible
import OneWaveManyRefit

/-! # The two moving walls before choosing the remote array

The central input is an arbitrary regular solution on the reporting
disk. This formulation lets several sites use different regular
inputs from one common array.
-/

open Set Metric Filter Topology MeasureTheory InnerProductSpace
open scoped Classical NNReal
noncomputable section

namespace OneWave.Observation
open DiskGeometry Angular Derivative Hankel Reference Real OneWaveLevel

/-- The physical zero-wall properties for a specified pair of filled sets. -/
def ZeroPairAt (h L : ℝ) (v : Coefficients × Regular L) (K W : Set ℂ) : Prop :=
  Nested L K W ∧ closedBall 0 h ⊆ interior K ∧
    (∀ z ∈ frontier K, total h L v z = 0) ∧
    (∀ z ∈ frontier W, total h L v z = 0) ∧ K ⊆ closedBall 0 1 ∧
    (∀ z ∈ wallGap K W, total h L v z ≠ 0)

/-- A zero of the local equations supplies genuine zero traces on both
walls, before the incoming wave has been identified with a physical array. -/
def ZeroPair (h L : ℝ) (v : Coefficients × Regular L) : Prop :=
  ∃ K W : Set ℂ, ZeroPairAt h L v K W

theorem zeroPair_of_levels {L h : ℝ} (E : Emitter h)
    {t R : ℝ≥0} (ht : 0 < t) (hL : (R:ℝ) ≤ L)
    {v : Coefficients × Regular L} {K W : Set ℂ}
    (lev : LocalLevelsAt L h t R (total h L v) 0 K W) :
    Nested L K W ∧ closedBall 0 h ⊆ interior K ∧
    (∀ z ∈ frontier K, total h L v z = 0) ∧ (∀ z ∈ frontier W, total h L v z = 0) := by
  obtain ⟨A,B,χ,nest,core,ta,tb,read,reg,h₁,h₂,hne⟩ := lev
  have pde (z : ℂ) (hz : z ∈ closure (wallGap K W)) :
      ContDiffAt ℝ 2 (total h L v) z ∧ laplacian (total h L v) z = -total h L v z := by
    have hzW := closure_minimal (show wallGap K W ⊆ W from fun _ h => interior_subset h.1)
      nest.outer.compact.isClosed hz
    have hzK := closure_minimal (show wallGap K W ⊆ (interior K)ᶜ from
      fun _ h hi => h.2 (interior_subset hi)) isOpen_interior.isClosed_compl hz
    have out : z ∉ closedBall 0 h := fun hc => hzK (core hc)
    obtain ⟨ha,he⟩ := Regular.interior_equation v.2 ((tb.bound.trans (ball_subset_ball hL)) hzW)
    have hb := (E v.1).analytic _ out
    change ContDiffAt ℝ 2 (Regular.value v.2 + control h v.1) z ∧
      laplacian (Regular.value v.2 + control h v.1) z = -_
    refine ⟨ha.contDiffAt.add hb.contDiffAt,?_⟩
    rw [(ha.contDiffAt (n:=2)).laplacian_add hb.contDiffAt,he,(E v.1).pde _ out,total]
    abel
  have ha : NegativeZero t A := fun n => (read.inner n).symm
  have hb : NegativeZero t B := fun n => (read.outer n).symm
  exact ⟨nest,core,both_zero nest ta tb ht ha hb read.mean.symm
    (fun z hz => (pde z hz).1) (fun z hz => (pde z (subset_closure hz)).2) reg h₁ h₂ hne⟩

theorem total_analytic {L h : ℝ} (E : Emitter h) (v : Coefficients × Regular L) :
    AnalyticOnNhd ℝ (total h L v) ((closedBall 0 h)ᶜ ∩ ball 0 L) := by
  intro z hz
  exact (Regular.interior_equation v.2 hz.2).1.add ((E v.1).analytic _ hz.1)

theorem central_identity {L h : ℝ} (hh : 0 < h) (β θ : ℝ) :
    EqOn (total h L (firstOutgoing H h β,target (plane L 0) β θ))
      (Flux.radialMode (Flux.firstMode (profile (realH 1) β))) ((closedBall 0 h)ᶜ ∩ ball 0 L) := by
  intro z hz
  rw [total_eq]
  have hp := show h < ‖z‖ by simpa only [mem_compl_iff,mem_closedBall,dist_zero_right,not_le] using hz.1
  exact reference_total (nonzero 1 hh) (fun _ ht => regular 1 ht)
    (plane_continuous L 0) (fun t _ h => central_plane t h) β θ (ball_subset_closedBall hz.2)
    (hh.trans hp)

/-- The incoming and emitted coefficients of the reference radial field. -/
abbrev radialBase (h L β θ : ℝ) : Coefficients × Regular L :=
  (firstOutgoing H h β,target (plane L 0) β θ)

/-- The two moving walls and their common residual at fixed reference radii. -/
structure SiteEquationData (a b h L β θ : ℝ) where
  F : Coefficients × Regular L → Residual
  dF : Coefficients × Regular L →L[ℝ] Residual
  K : Coefficients × Regular L → Set ℂ
  W : Coefficients × Regular L → Set ℂ
  strictDeriv : HasStrictFDerivAt F dF (radialBase h L β θ)
  smooth : ContDiffAt ℝ 1 F (radialBase h L β θ)
  zero : F (radialBase h L β θ) = 0
  bijective : Function.Bijective (fun u => dF (u,0))
  trace : TraceFormula dF realH h a b
  innerSandwich : Sandwich (𝓝 (radialBase h L β θ)) a K
  outerSandwich : Sandwich (𝓝 (radialBase h L β θ)) b W
  walls : ∀ᶠ v in 𝓝 (radialBase h L β θ), F v = 0 → ZeroPairAt h L v (K v) (W v)

/-- Build the moving walls for two prescribed consecutive, mode-separated roots.
The regular input disk may be enlarged beyond the auxiliary readout radius. -/
theorem site_equations_for_roots (emit : ∀ h, 0 < h → h ≤ 1 → Emitter h) (θ : ℝ)
    {a b L β : ℝ} (ha : 0 < a) (ha₁ : a < 1/2) (hab : a < b) (hb : 2 ≤ b)
    (large : diskRadius ha hab ≤ L)
    (hZa : profile (realH 1) β a = 0) (hda : deriv (profile (realH 1) β) a ≠ 0)
    (hZb : profile (realH 1) β b = 0) (hdb : deriv (profile (realH 1) β) b ≠ 0)
    (hpos : ∀ t ∈ Ioo a b, 0 < profile (realH 1) β t)
    (sep : ∀ n : ℕ, ‖realH (n+2) a‖/‖realH n a‖ ≠ ‖realH (n+2) b‖/‖realH n b‖) :
    let h := (annulus ha hab).inner
    0 < h ∧ h < a ∧ h ≤ 1 ∧ b < L ∧ Nonempty (SiteEquationData a b h L β θ) := by
  let Z := profile (realH 1) β
  let r := annulus ha hab
  have hp := ha.trans hab
  have hh : 0 < r.inner := r.positive
  have hsmall : r.inner < a/2 := by
    change a^2/(4*b) < a/2
    rw [div_lt_iff₀ (by positivity)]
    nlinarith [mul_pos ha (sub_pos.mpr hab)]
  have hh' := (show r.inner ≤ 1 by linarith only [hsmall,ha₁])
  have E := emit r.inner hh hh'
  obtain ⟨hi,hb',hR₀,s,hs,sr,hJ,hj⟩ := choose_radii ha hab
  have hR : r.outer < L := hR₀.trans_le large
  have hs' : s ∈ Ioo 0 L := ⟨(hp.trans hb').trans sr, hs.2.trans_le large⟩
  have hZ (t : ℝ) (ht : 0 < t) : AnalyticAt ℝ Z t := profile_analytic (real_analytic 1 ht) β
  have hode (t : ℝ) (ht : t ∈ Ioo a b) :
      t^2*deriv (deriv Z) t + t*deriv Z t + (t^2-1)*Z t = 0 :=
    profile_equation (fun _ hy => real_analytic 1 hy) (ha.trans ht.1)
      (order_one_equation t (ha.trans ht.1)) β
  have hg : Flux.band a b ⊆ (closedBall 0 r.inner)ᶜ ∩ ball (0:ℂ) L := by
    intro z hz
    have ho : 2*b < L := hR
    have hm : b+1 < L := by linarith only [hb,ho]
    exact ⟨by rw [mem_compl_iff,mem_closedBall,dist_zero_right,not_le]; exact hsmall.trans_le hz.2,
      mem_ball.mpr ((mem_closedBall.mp hz.1).trans_lt hm)⟩
  let data (j : ℝ) (hp : 0 < j) (hin : j ∈ ({a,b}:Set ℝ)) (hz : Z j = 0) (hd : deriv Z j ≠ 0) :=
    regular_radialData r hp hs' sr (hj j hin).1 (hj j hin).2 hJ outgoing.toHankelAnalytic
      (fun _ ht => regular 1 ht) (plane_continuous L 0) (fun t _ h => central_plane t h) β θ
      hd hz (hZ j hp).differentiableAt.hasDerivAt (total r.inner L) (fun v z _ => total_eq v z)
  let v₀ := (firstOutgoing H r.inner β,target (plane L 0) β θ)
  let G := (closedBall 0 r.inner)ᶜ ∩ ball (0:ℂ) L
  have hG : IsOpen G := isClosed_closedBall.isOpen_compl.inter isOpen_ball
  have lin : LinearAt G (total r.inner L) := by
    intro z hz
    have hz' : r.inner < ‖z‖ := by
      simpa only [mem_compl_iff,mem_closedBall,dist_zero_right,not_le] using hz.1
    exact total_linear hh L z hz'.le
  have hS : IsCompact (Flux.band a b) := (isCompact_closedBall (0:ℂ) (b+1)).inter_right
    (isClosed_le continuous_const continuous_norm)
  have hc₂ := c2ZeroOn_of_local_parameter (tendsto_id : Tendsto id (𝓝 v₀) (𝓝 v₀))
    hG (total_analytic E) lin hS hg
  have hconv : C2ZeroOn (𝓝 v₀) (Flux.band a b)
      (fun v z => total r.inner L v z - Flux.radialMode (Flux.firstMode Z) z) := by
    intro ε he
    filter_upwards [hc₂ ε he] with v hv z hz i hi
    have hEq : (fun x => total r.inner L v x - total r.inner L v₀ x) =ᶠ[𝓝 z]
        (fun x => total r.inner L v x - Flux.radialMode (Flux.firstMode Z) x) :=
      mem_of_superset (hG.mem_nhds (hg hz)) (fun x hx => by
        change _ - total r.inner L v₀ x = _
        exact congrArg (total r.inner L v x - ·) (central_identity hh β θ hx))
    rw [← (hEq.iteratedFDeriv ℝ i).self_of_nhds]
    exact hv z hz i hi
  have analytic (v) := (total_analytic E v).mono hg
  have walls := nested_flux hh hi hab hb' hR.le hZ hode hZa hZb hda hdb analytic hconv
  obtain ⟨F,dF,hf,hfc,hz,form,K,W,hK,hW,levels⟩ := Graph.local_equation_contDiffAt
    (data a ha (by simp) hZa hda).continuation (data b hp (by simp) hZb hdb).continuation
    hi hab hb' walls
  have clear := eventually_nonzero_wallGap (L := L) ha hab hZ hpos hda hdb analytic hconv hK hW
  have bij := partial_bijective_of_mode_inputs (form.partialFormula hh ha hp)
    hh ha hab (fun n _ ht => nonzero n ht) sep
    (normalized_limit hh ha) (normalized_limit hh hp) (β:=β) hZa
  refine ⟨hh,hi,hh',hb'.trans hR,⟨⟨F,dF,K,W,hf,hfc,hz,bij,form,hK,hW,?_⟩⟩⟩
  filter_upwards [levels,clear,hK (1/2) (by norm_num)] with v hv hzv hk he
  rw [he] at hv
  obtain ⟨nest,core,zk,zw⟩ := zeroPair_of_levels E (t:=Graph.lo r) r.positive (R:=Graph.hi r)
    hR.le hv
  exact ⟨nest,core,zk,zw,hk.2.trans
    ((ball_subset_ball (show a+1/2 ≤ 1 by linarith only [ha₁])).trans ball_subset_closedBall),
    hzv nest zk zw⟩

/-- The moving-wall residual is C¹ at the reference site. Its coefficient
derivative is bijective, and nearby zeros give physical wall pairs. -/
theorem site_equations_contDiffAt (emit : ∀ h, 0 < h → h ≤ 1 → Emitter h) (θ : ℝ) :
    ∃ (L h β : ℝ) (c : Coefficients) (F : Coefficients × Regular L → Residual)
      (dF : Coefficients × Regular L →L[ℝ] Residual),
      0 < L ∧ 0 < h ∧ h ≤ 1 ∧
      HasStrictFDerivAt F dF (c,target (plane L 0) β θ) ∧
      ContDiffAt ℝ 1 F (c,target (plane L 0) β θ) ∧ F (c,target (plane L 0) β θ) = 0 ∧
      Function.Bijective (fun u => dF (u,0)) ∧
      ∀ᶠ v in 𝓝 (c,target (plane L 0) β θ), F v = 0 → ZeroPair h L v := by
  have tiny : ∀ᶠ a : ℝ in 𝓝[>] 0, a < 1/2 :=
    (eventually_lt_nhds (by norm_num : (0:ℝ) < 1/2)).filter_mono nhdsWithin_le_nhds
  obtain ⟨a,⟨ha,_,_,_,hZa,hda,_,b,hb,_,hab,hZb,hdb,hpos,sep⟩,ha₁⟩ :=
    (roots_consecutive_separated.and tiny).exists
  obtain ⟨hh,_,hh',hbL,⟨D⟩⟩ := site_equations_for_roots emit θ ha ha₁ hab hb.1
    le_rfl hZa hda hZb hdb hpos sep
  exact ⟨_,_,_,_,D.F,D.dF,(ha.trans hab).trans hbL,hh,hh',D.strictDeriv,D.smooth,
    D.zero,D.bijective,D.walls.mono (fun v hv he => ⟨D.K v,D.W v,hv he⟩)⟩

/-- One reference local equation works at each of finitely many sites. -/
theorem site_equations (emit : ∀ h, 0 < h → h ≤ 1 → Emitter h) (θ : ℝ) :
    ∃ (L h β : ℝ) (c : Coefficients) (F : Coefficients × Regular L → Residual)
      (dF : Coefficients × Regular L →L[ℝ] Residual),
      0 < L ∧ 0 < h ∧ h ≤ 1 ∧
      HasStrictFDerivAt F dF (c,target (plane L 0) β θ) ∧ F (c,target (plane L 0) β θ) = 0 ∧
      (∀ y, ∃ u, dF (u,0) = y) ∧
      ∀ᶠ v in 𝓝 (c,target (plane L 0) β θ), F v = 0 → ZeroPair h L v := by
  obtain ⟨L,h,β,c,F,dF,hL,hh,hh',hf,_,hz,hbij,hzero⟩ := site_equations_contDiffAt emit θ
  exact ⟨L,h,β,c,F,dF,hL,hh,hh',hf,hz,hbij.2,hzero⟩

/-- A common reference site admits a single C¹ branch of fitted coefficients
for all small simultaneous changes in background and feedback. Every fitted
site has both physical zero walls and a zero-free open shell. -/
theorem many_site_refit (emit : ∀ h, 0 < h → h ≤ 1 → Emitter h) (θ : ℝ) (q : ℕ) :
    ∃ (L h β : ℝ) (c : Coefficients)
      (x : (Fin q → Regular L) × ((Fin q → Coefficients) →L[ℝ] (Fin q → Regular L)) →
        (Fin q → Coefficients)),
      0 < L ∧ 0 < h ∧ h ≤ 1 ∧
      x ((fun _ => target (plane L 0) β θ),0) = (fun _ => c) ∧
      ∃ δ > 0, ∀ (b : Fin q → Regular L) (T : (Fin q → Coefficients) →L[ℝ] (Fin q → Regular L)),
        ‖b - (fun _ => target (plane L 0) β θ)‖ < δ → ‖T‖ < δ →
        ContDiffAt ℝ 1 x (b,T) ∧ ∀ i, ZeroPair h L (x (b,T) i,b i + T (x (b,T)) i) := by
  obtain ⟨L,h,β,c,F,dF,hL,hh,hh',hf,hfc,hz,hbij,hzero⟩ := site_equations_contDiffAt emit θ
  obtain ⟨x,hbase,δ,hδ,solve⟩ := Many.many_feedback_contDiffAt q hf hz hfc hbij
    (show {v | F v = 0 → ZeroPair h L v} ∈ 𝓝 (c,target (plane L 0) β θ) from hzero)
  refine ⟨L,h,β,c,x,hL,hh,hh',hbase,δ,hδ,?_⟩
  intro b T hb hT
  obtain ⟨hxc,hi⟩ := solve b T hb hT
  exact ⟨hxc,fun i => (hi i).1 (hi i).2⟩

end OneWave.Observation
