import OneWaveHankelTranslate
import OneWaveDiskPhysical

/-! # Pointwise isolated-disk expansion supplies central and translated unit-disk estimates -/

namespace OneWave.DiskGeometry
open Set Metric Real Filter
open scoped Topology
noncomputable section

variable {U Y : Type} [NormedAddCommGroup U] [NormedSpace ℝ U]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y] [NormedSpace ℂ Y] [IsScalarTower ℝ ℂ Y] [CompleteSpace Y]

/-- Uniform-norm readout on a bounded physical observation set. -/
structure Window (Y : Type) [NormedAddCommGroup Y] [NormedSpace ℂ Y] where
  points : Set ℂ
  radius : ℝ
  radius_nonneg : 0 ≤ radius
  bounded : ∀ x ∈ points, ‖x‖ ≤ radius
  eval : ℂ → Y →L[ℂ] ℂ
  sup_norm : ∀ f : Y, ∀ C ≥ 0, (∀ x ∈ points, ‖eval x f‖ ≤ C) → ‖f‖ ≤ C

/-- Pointwise isolated-disk separation in angular modes, including its
higher-mode remainder. The evaluation at the center is the only retained
incident mode. -/
structure Monopole (U : Type) [NormedAddCommGroup U] (amp H : ℝ → ℂ) where
  zeroValue : U → ℂ
  zero_norm : ∀ f, ‖zeroValue f‖ ≤ ‖f‖
  scatter : Disk → U → ℂ → ℂ
  remainder : ∃ C ≥ 0, ∃ τ > 0, ∀ d : Disk, 0 < d.radius → d.radius < τ →
    ∀ f x, 2 ≤ dist x d.center →
      ‖scatter d f x - (amp d.radius * zeroValue f) * H (dist x d.center)‖ ≤
        C * d.radius^2 / sqrt (dist x d.center) * ‖f‖

structure Reads (P : Probe U Y) (W : Window Y) {amp H : ℝ → ℂ} (M : Monopole U amp H) : Prop where
  incident : ∀ θ x, x ∈ W.points → W.eval x (P.kernel θ) = incidentPhase θ x
  hankel : ∀ y, (∀ z ∈ W.points, 2 ≤ dist z y) → ∀ x, x ∈ W.points → W.eval x (P.hankel y) = H (dist x y)
  scatter : ∀ d : Disk, 0 < d.radius → d.radius < 1 → (∀ z ∈ W.points, 2 ≤ dist z d.center) →
    ∀ f x, x ∈ W.points →
    W.eval x (P.emit d f) = M.scatter d f x

omit [IsScalarTower ℝ ℂ Y] [CompleteSpace Y] in
theorem Reads.expansion (P : Probe U Y) (W : Window Y) {amp H : ℝ → ℂ}
    (M : Monopole U amp H) (reads : Reads P W M) {a : ℝ} {κ : ℂ} (asym : RadialAsymptotic H κ)
    {inc : ℂ → U} (hi : ∀ y, ‖inc y‖ ≤ 1) (val : ∀ y, M.zeroValue (inc y) = incidentPhase a y) :
    P.Expansion a κ inc amp := by
  intro R
  obtain ⟨A,hA,τ,hτ,rem⟩ := M.remainder
  obtain ⟨B,hB,trans⟩ := translated_asymptotic asym W.radius_nonneg R
  let C := max B (2*A)
  have hC := hB.trans (le_max_left B (2*A))
  have hC' := zero_le_one.trans hC
  refine ⟨C,hC,min τ 1,lt_min hτ zero_lt_one,?_⟩
  filter_upwards [trans,tendsto_natCast_atTop_atTop.eventually_ge_atTop (2*W.radius+4)] with n ht hn s hs θ
  have hN : (0:ℝ) < n := by linarith only [hn,W.radius_nonneg]
  have hS := sqrt_pos.mpr hN
  let y := polar ((n:ℝ)+s) θ
  have distance (x : ℂ) (hx : x ∈ W.points) : (n:ℝ)/2 ≤ dist x y :=
    (translation_distance hN hs.1 (by linarith only [hn]) θ (W.bounded x hx)).1
  have far (x : ℂ) (hx : x ∈ W.points) : 2 ≤ dist x y := by
    linarith only [distance x hx,hn,W.radius_nonneg]
  constructor
  · intro t ht₀ htτ
    apply W.sup_norm _ _ (by positivity)
    intro x hx
    let d : Disk := ⟨y,t⟩
    have h₂ : 2 ≤ dist x y := by linarith only [distance x hx,hn,W.radius_nonneg]
    have he := rem d ht₀ (htτ.trans_le (min_le_left ..)) (inc y) x h₂
    change ‖M.scatter d (inc y) x-amp t*M.zeroValue (inc y)*H (dist x y)‖ ≤ _ at he
    rw [val] at he
    simp only [map_sub,map_smul,smul_eq_mul]
    change ‖W.eval x (P.emit d (inc y)) - (amp t * incidentPhase a y)*W.eval x (P.hankel y)‖ ≤ _
    rw [reads.scatter d ht₀ (htτ.trans_le (min_le_right ..)) far (inc y) x hx,reads.hankel y far x hx]
    have hm := mul_le_mul_of_nonneg_left (hi y) (show 0 ≤ A*t^2/sqrt (dist x y) by positivity)
    rw [mul_one] at hm
    have hsqrt : sqrt (n:ℝ)/2 ≤ sqrt (dist x y) := by
      have h := sqrt_le_sqrt (show (n:ℝ)/4 ≤ dist x y by linarith [distance x hx])
      rwa [sqrt_div hN.le,show sqrt (4:ℝ)=2 by rw [show (4:ℝ)=2^2 by norm_num,sqrt_sq (by norm_num)]] at h
    apply (he.trans hm).trans
    rw [div_le_div_iff₀ (sqrt_pos.mpr (by linarith only [h₂])) hS]
    have h₁ := mul_le_mul_of_nonneg_right (le_max_right B (2*A)) (mul_nonneg (sq_nonneg t) (sqrt_nonneg (dist x y)))
    have h₂ := mul_le_mul_of_nonneg_left hsqrt (mul_nonneg hA (sq_nonneg t))
    dsimp [C]
    linarith only [h₁,h₂]
  constructor
  · apply W.sup_norm _ _ (by positivity)
    intro x hx
    rw [reads.hankel _ far _ hx]
    exact ((ht s hs θ x (W.bounded x hx)).1).trans (div_le_div_of_nonneg_right (le_max_left ..) hS.le)
  · apply W.sup_norm _ _ (by positivity)
    intro x hx
    simp only [map_sub,map_smul,smul_eq_mul]
    rw [reads.hankel _ far _ hx,reads.incident _ _ hx]
    exact ((ht s hs θ x (W.bounded x hx)).2).trans (div_le_div_of_nonneg_right (le_max_left ..) (by positivity))

theorem RadialAsymptotic.decay {H : ℝ → ℂ} {κ : ℂ} (h : RadialAsymptotic H κ)
    (hc : ContinuousOn H (Ici 2)) : ∃ K ≥ 0, ∀ r ≥ 2, ‖H r‖ ≤ K / sqrt r := by
  obtain ⟨A,hA,R₀,est⟩ := h
  let R := max 2 R₀
  have cont : ContinuousOn (fun r => H r * (sqrt r:ℝ)) (Icc 2 R) :=
    (hc.mono (fun _ h => h.1)).mul (Complex.continuous_ofReal.comp continuous_sqrt).continuousOn
  obtain ⟨K,hK⟩ := isCompact_Icc.exists_bound_of_continuousOn cont
  refine ⟨max K (A+‖κ‖),le_trans (by positivity) (le_max_right ..),?_⟩
  intro r hr
  have hs := sqrt_pos.mpr (show 0 < r by linarith)
  by_cases he : r ≤ R
  · apply (le_div_iff₀ hs).mpr
    have hb := hK r ⟨hr,he⟩
    rw [norm_mul,Complex.norm_real,Real.norm_of_nonneg hs.le] at hb
    exact hb.trans (le_max_left ..)
  · have he' : R₀ ≤ r := (le_max_right ..).trans (le_of_not_ge he)
    have tri := norm_le_norm_sub_add (H r) ((κ/(sqrt r:ℝ))*cis r)
    rw [norm_mul,cis_norm,mul_one,norm_div,Complex.norm_real,Real.norm_of_nonneg hs.le] at tri
    have he₁ := (est r he').trans (div_le_div_of_nonneg_left hA hs (le_mul_of_one_le_left hs.le (by linarith)))
    exact (tri.trans (add_le_add_right he₁ _)).trans (by rw [← add_div]; gcongr; exact le_max_right ..)

theorem ScalarExpansion.coefficient_bound {amp : ℝ → ℂ} (h : ScalarExpansion amp) :
    ∃ K ≥ 0, ∃ τ > 0, ∀ t > 0, t < τ → ‖amp t‖ ≤ K*(log (1/t))⁻¹ := by
  obtain ⟨M,hM,τ,hτ,est⟩ := h
  refine ⟨M+π/2,by positivity,min τ (exp (-1)),lt_min hτ (exp_pos _),?_⟩
  intro t ht hs
  have hsmall := hs.trans_le (min_le_right ..)
  have hlog : 1 ≤ log (1/t) := by
    have i := log_lt_log ht hsmall
    rw [log_exp] at i
    rw [one_div,log_inv]
    linarith
  let v := (log (1/t))⁻¹
  have hv : 0 ≤ v := inv_nonneg.mpr (zero_le_one.trans hlog)
  have hv₁ : v ≤ 1 := inv_le_one_of_one_le₀ hlog
  have bound := est t ht (hs.trans_le (min_le_left ..))
  have tri := norm_le_norm_sub_add (amp t) (-Complex.I * (π/(2*log (1/t)):ℝ))
  simp only [norm_mul,norm_neg,Complex.norm_I,one_mul,Complex.norm_real,
    Real.norm_of_nonneg (div_nonneg pi_pos.le (by linarith : 0 ≤ 2*log (1/t)))] at tri
  rw [show π/(2*log (1/t)) = (π/2)*v by dsimp [v]; ring] at tri bound
  change _ ≤ M*v^2 at bound
  change _ ≤ _*v
  nlinarith only [tri,bound,mul_le_mul_of_nonneg_left (mul_le_of_le_one_right hv hv₁) hM]

omit [NormedSpace ℝ U] in
theorem Monopole.far_bound {amp H : ℝ → ℂ} (M : Monopole U amp H)
    (ampExp : ScalarExpansion amp) {κ : ℂ} (radial : RadialAsymptotic H κ)
    (hc : ContinuousOn H (Ici 2)) :
    ∃ K ≥ 1, ∃ τ > 0, ∀ d : Disk, 0 < d.radius → d.radius < τ →
    ∀ f x, 2 ≤ dist x d.center → ‖M.scatter d f x‖ ≤ K*strength d / sqrt (dist x d.center) * ‖f‖ := by
  obtain ⟨A,hA,τ,hτ,error⟩ := M.remainder
  obtain ⟨B,hB,t₀,ht₀,scalar⟩ := ampExp.coefficient_bound
  obtain ⟨G,hG,green⟩ := radial.decay hc
  let K := 1+A+B*G
  have hK : 1 ≤ K := by dsimp [K]; nlinarith only [hA,mul_nonneg hB hG]
  refine ⟨K,hK,min (min τ t₀) 1,lt_min (lt_min hτ ht₀) zero_lt_one,?_⟩
  intro d ht hsmall f x hr
  let l := (log (1/d.radius))⁻¹
  have hl : 0 ≤ l := inv_nonneg.mpr (log_nonneg (by rw [le_div_iff₀ ht]; simpa using (hsmall.trans_le (min_le_right ..)).le))
  let r := dist x d.center
  have hs := sqrt_pos.mpr (show 0 < r by dsimp [r]; linarith)
  have E := error d ht (hsmall.trans_le ((min_le_left ..).trans (min_le_left ..))) f x hr
  have Q := scalar d.radius ht (hsmall.trans_le ((min_le_left ..).trans (min_le_right ..)))
  have G₀ := green (dist x d.center) hr
  have QG := mul_le_mul (mul_le_mul Q (M.zero_norm f) (norm_nonneg _) (mul_nonneg hB hl)) G₀
    (norm_nonneg _) (by positivity)
  have tri := norm_le_norm_sub_add (M.scatter d f x) ((amp d.radius * M.zeroValue f)*H r)
  rw [norm_mul,norm_mul] at tri
  apply (tri.trans (add_le_add E QG)).trans
  have p : A*d.radius^2 + B*l*G ≤ K*strength d := by
    dsimp [K,strength,l] at *
    nlinarith only [sq_nonneg d.radius,hl,mul_nonneg hA hl,mul_nonneg (mul_nonneg hB hG) (sq_nonneg d.radius)]
  calc
    _ = ((A*d.radius^2 + B*l*G)/sqrt r) * ‖f‖ := by dsimp [r,l]; ring
    _ ≤ _ := mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right p hs.le) (norm_nonneg _)

omit [IsScalarTower ℝ ℂ Y] [CompleteSpace Y] in
theorem Reads.operator_bound (P : Probe U Y) (W : Window Y) {amp H : ℝ → ℂ} (M : Monopole U amp H)
    (reads : Reads P W M) {K : ℝ} (hK : 0 ≤ K) {d : Disk} {δ : ℝ}
    (hdpos : 0 < d.radius) (hd1 : d.radius < 1) (hδ : 2 ≤ δ) (hstr : 0 ≤ strength d) (distance : ∀ x ∈ W.points, δ ≤ dist x d.center)
    (bound : ∀ f x, 2 ≤ dist x d.center →
      ‖M.scatter d f x‖ ≤ K*strength d / sqrt (dist x d.center) * ‖f‖) :
    ‖P.emit d‖ ≤ K * strength d / sqrt δ := by
  apply ContinuousLinearMap.opNorm_le_bound _ (by positivity)
  intro f
  apply W.sup_norm _ _ (by positivity)
  intro x hx
  have dist' := distance x hx
  rw [reads.scatter d hdpos hd1 (fun z hz => hδ.trans (distance z hz)) f x hx]
  apply (bound f x (hδ.trans dist')).trans
  exact mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_left (mul_nonneg hK hstr)
    (sqrt_pos.mpr (by linarith)) (sqrt_le_sqrt dist')) (norm_nonneg f)

/-- Observation spaces, incident data and the outgoing-control restriction
prior to any statement about a disk array. The local observations are bounded
by their uniform norm on the translated unit disk. -/
structure Charts (X P U : Type) [NormedAddCommGroup X] [NormedSpace ℝ X]
    [NormedAddCommGroup P] [NormedSpace ℝ P] [NormedSpace ℂ P]
    [NormedAddCommGroup U] [NormedSpace ℝ U] [NormedSpace ℂ U] where
  central : Probe U P
  centralWindow : Window P
  localAt : ℂ → Probe U U
  localWindow : ℂ → Window U
  local_points : ∀ z, (localWindow z).points ⊆ closedBall z 1
  incident : ℂ → U
  incident_norm : ∀ z, ‖incident z‖ ≤ 1
  launch : ℂ → X →L[ℝ] U
  launch_decay : ∀ ε > 0, ∃ R : ℝ, ∀ z : ℂ, R < ‖z‖ → ‖launch z‖ < ε

variable {X P : Type} [NormedAddCommGroup X] [NormedSpace ℝ X]
  [NormedAddCommGroup P] [NormedSpace ℝ P] [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P]
  [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U]

/-- Build the full isolated-disk system from one pointwise expansion.
Neither transfer bounds nor convergence on compact probes are parameters. -/
def Charts.system (C : Charts X P U) {amp H : ℝ → ℂ} (M : Monopole U amp H) {κ : ℂ}
    (central : Reads C.central C.centralWindow M) (loc : ∀ z, Reads (C.localAt z) (C.localWindow z) M)
    (scalar : ScalarExpansion amp) (radial : RadialAsymptotic H κ) (hc : ContinuousOn H (Ici 2)) :
    DiskSystem X P U where
  central := C.central
  localAt := C.localAt
  incident := C.incident
  incident_norm := C.incident_norm
  launch := C.launch
  launch_decay := C.launch_decay
  L := C.centralWindow.radius
  hL := C.centralWindow.radius_nonneg
  single_bound := by
    obtain ⟨K,hK,τ,hτ,far⟩ := M.far_bound scalar radial hc
    refine ⟨K,hK,min τ 1,lt_min hτ zero_lt_one,?_⟩
    intro d hd ht
    have hstr : 0 ≤ strength d := add_nonneg (inv_nonneg.mpr (log_nonneg (by
      rw [le_div_iff₀ hd]; simpa using (ht.trans_le (min_le_right ..)).le))) (sq_nonneg _)
    have hf := far d hd (ht.trans_le (min_le_left ..))
    constructor
    · intro hn
      apply central.operator_bound _ _ _ (zero_le_one.trans hK) hd (ht.trans_le (min_le_right ..)) (by linarith) hstr _ hf
      intro x hx
      have d' := norm_sub_norm_le d.center x
      rw [norm_sub_rev,←dist_eq_norm] at d'
      linarith only [d',C.centralWindow.bounded x hx]
    · intro z hz
      apply (loc z).operator_bound _ _ _ (zero_le_one.trans hK) hd (ht.trans_le (min_le_right ..)) (by linarith) hstr _ hf
      intro x hx
      have d' := mem_closedBall.mp (C.local_points z hx)
      linarith only [d',dist_comm x d.center,dist_triangle d.center x z]

/-- The actual-array conclusion using the one-dimensional radial
asymptotics and the pointwise isolated-disk higher-mode remainder. -/
theorem Charts.arrayFamily (C : Charts X P U) {amp H : ℝ → ℂ} (M : Monopole U amp H) {κ : ℂ}
    (central : Reads C.central C.centralWindow M) (loc : ∀ z, Reads (C.localAt z) (C.localWindow z) M)
    (hκ : κ ≠ 0) (scalar : ScalarExpansion amp) (radial : RadialAsymptotic H κ) (hc : ContinuousOn H (Ici 2))
    {a : ℝ} (inc_val : ∀ y, M.zeroValue (C.incident y) = incidentPhase a y)
    {plane target : P} (hplane : plane = C.central.kernel a) {mode : ℝ → ℂ} (hmode : Continuous mode)
    (targetMode : target = ⨍ t in Icc a (a+2*π), mode t • C.central.kernel t)
    {background : Configuration C.centralWindow.radius → P} {returned : Configuration C.centralWindow.radius → X → P}
    (physics : Physics (C.system M central loc scalar radial hc) a plane background returned)
    (densityDecay : ∀ g, Density.SupportedInside a (a+2*π) g → ∀ ε > 0, ∃ R : ℝ, ∀ z : ℂ,
      R < ‖z‖ → ‖⨍ t in Icc a (a+2*π), g t • (C.localAt z).kernel t‖ < ε) :
    Realization.ArrayFamily plane target background returned := by
  apply physics.arrayFamily _ hκ hplane hmode targetMode scalar _ _ densityDecay
  · exact central.expansion _ _ _ radial C.incident_norm inc_val
  · exact fun z => (loc z).expansion _ _ _ radial C.incident_norm inc_val

end
end OneWave.DiskGeometry
