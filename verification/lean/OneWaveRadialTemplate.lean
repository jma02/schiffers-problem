import OneWaveSite
import OneWaveThirdTrace
import OneWaveRootFour
import OneWaveAngularEmission
import OneWaveEmission

/-! # A radial reference site with moving walls and detection of every later zero circle -/

open Set Metric Filter Topology
open scoped Classical
noncomputable section

namespace OneWave.Observation
open DiskGeometry Angular Derivative Hankel Reference

/-- All radii, equations and moving walls refer to the same radial profile. -/
structure RadialTemplate (θ : ℝ) where
  a : ℝ
  b : ℝ
  h : ℝ
  L : ℝ
  β : ℝ
  h_pos : 0 < h
  h_lt_a : h < a
  a_lt_b : a < b
  b_lt_L : b < L
  b_lt_four : b < 4
  h_le_one : h ≤ 1
  control_radius : h = (annulus (h_pos.trans h_lt_a) a_lt_b).inner
  reporting_radius : diskRadius (h_pos.trans h_lt_a) a_lt_b < L
  b_range : b ∈ Icc 2 10
  β_pos : 0 < β
  β_eq : β = -(realH 1 a).re / (realH 1 a).im
  zero_a : profile (realH 1) β a = 0
  zero_b : profile (realH 1) β b = 0
  nonzero_L : profile (realH 1) β L ≠ 0
  negative : ∀ t ∈ Ioo 0 a, profile (realH 1) β t < 0
  positive : ∀ t ∈ Ioo a b, 0 < profile (realH 1) β t
  third : ∀ h' > 0, h' ≤ a → ∀ C : Coefficients,
    (∀ φ, thirdTraceQuadrature h' a C φ = 0) →
    (∀ φ, thirdTraceQuadrature h' b C φ = 0) →
    ∀ r > b, profile (realH 1) β r = 0 → ∃ φ, thirdTraceQuadrature h' r C φ ≠ 0
  equations : SiteEquationData a b h L β θ

theorem RadialTemplate.simple {θ : ℝ} (T : RadialTemplate θ) {r : ℝ} (hr : 0 < r)
    (hz : profile (realH 1) T.β r = 0) : deriv (profile (realH 1) T.β) r ≠ 0 :=
  simple_of_wronskian (fun _ ht => real_analytic 1 ht) hr (order_one_flux_pos hr).ne' hz

/-- An analytic radial profile positive at one positive radius stays nonzero
somewhere beyond any prescribed lower bound. -/
private theorem nonzero_beyond {Z : ℝ → ℝ} (analytic : AnalyticOnNhd ℝ Z (Ioi 0))
    {m : ℝ} (hm : 0 < m) (hz : 0 < Z m) (M : ℝ) : ∃ L > M, Z L ≠ 0 := by
  by_contra! allZero
  let x := max M 0 + 1
  have hx : M < x := by dsimp [x]; linarith [le_max_left M (0:ℝ)]
  have hx' : 0 < x := by dsimp [x]; linarith [le_max_right M (0:ℝ)]
  have localZero : Z =ᶠ[𝓝 x] fun _ => 0 := (eventually_gt_nhds hx).mono allZero
  exact hz.ne' (analytic.eqOn_of_preconnected_of_eventuallyEq analyticOnNhd_const
    isPreconnected_Ioi hx' localZero hm)

/-- The first reference radius can be made arbitrarily small, and the reporting
radius arbitrarily large, while keeping the two fitted walls and the third-trace test. -/
theorem radial_template_with_bounds (emit : ∀ h, 0 < h → h ≤ 1 → Emitter h)
    (θ η M : ℝ) (hη : 0 < η) : ∃ T : RadialTemplate θ, T.a < η ∧ M < T.L := by
  have tiny : ∀ᶠ a : ℝ in 𝓝[>] 0, a < min (1/2) η :=
    (eventually_lt_nhds (lt_min (by norm_num) hη)).filter_mono nhdsWithin_le_nhds
  obtain ⟨a,⟨root,third⟩,ha₁,hfour⟩ :=
    ((roots_consecutive_separated.and eventually_all_third_traces).and (tiny.and eventually_profile_four_neg)).exists
  obtain ⟨ha,_,_,hβ,hZa,hda,hneg,b,hb,_,hab,hZb,hdb,hpos,sep⟩ := root
  have hb₄ : b < 4 := by
    rcases lt_trichotomy b 4 with lt | eq | gt
    · exact lt
    · exact False.elim (hfour.ne (eq ▸ hZb))
    · have ha₄ : a < 4 := (lt_min_iff.mp ha₁).1.trans (by norm_num)
      exact False.elim (hfour.not_gt (hpos 4 ⟨ha₄,gt⟩))
  obtain ⟨_,b',_,hab',hZb',hpos',read⟩ := third
  have same : b' = b := le_antisymm
    (le_of_not_gt fun lt => (hpos' b ⟨hab,lt⟩).ne' hZb)
    (le_of_not_gt fun lt => (hpos b' ⟨hab',lt⟩).ne' hZb')
  subst b'
  let β := -(realH 1 a).re / (realH 1 a).im
  let Z := profile (realH 1) β
  have analytic : AnalyticOnNhd ℝ Z (Ioi 0) := fun t ht => profile_analytic (real_analytic 1 ht) β
  have mid : (a+b)/2 ∈ Ioo a b := ⟨by linarith only [hab],by linarith only [hab]⟩
  obtain ⟨L,hL,hnL⟩ := nonzero_beyond analytic (ha.trans mid.1) (hpos _ mid)
    (max (diskRadius ha hab) M)
  obtain ⟨h₀,hha,h₁,hbL,⟨E⟩⟩ := site_equations_for_roots emit θ ha (lt_min_iff.mp ha₁).1
    hab hb.1 ((le_max_left _ _).trans hL.le) hZa hda hZb hdb hpos sep
  let T : RadialTemplate θ := {
    a := a
    b := b
    h := (annulus ha hab).inner
    L := L
    β := β
    h_pos := h₀
    h_lt_a := hha
    a_lt_b := hab
    b_lt_L := hbL
    b_lt_four := hb₄
    h_le_one := h₁
    control_radius := rfl
    reporting_radius := (le_max_left _ _).trans_lt hL
    b_range := hb
    β_pos := hβ
    β_eq := rfl
    zero_a := hZa
    zero_b := hZb
    nonzero_L := hnL
    negative := hneg
    positive := hpos
    third := read
    equations := E }
  exact ⟨T,(lt_min_iff.mp ha₁).2,(le_max_right _ _).trans_lt hL⟩

/-- Every incident angle admits a physical radial reference site. -/
theorem radial_template (θ : ℝ) : Nonempty (RadialTemplate θ) := by
  have radiate : SeriesRadiate := fun _ ht ht' _ hc y => angularField_emitted ht ht' hc y
  obtain ⟨T,_⟩ := radial_template_with_bounds radiate.central θ 1 0 zero_lt_one
  exact ⟨T⟩

end OneWave.Observation
