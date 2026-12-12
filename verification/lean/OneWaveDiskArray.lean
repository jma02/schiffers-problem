import OneWaveDiskProbe

/-! # Finite array from isolated-disk transfer estimates -/

namespace OneWave.DiskGeometry
open Real Set Metric Filter MeasureTheory
open scoped Topology BigOperators
noncomputable section

variable {X P U : Type} [NormedAddCommGroup X] [NormedSpace ℝ X]
  [NormedAddCommGroup P] [NormedSpace ℝ P] [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P]
  [NormedAddCommGroup U] [NormedSpace ℝ U] [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U]

/-- Fixed central region and translated unit-disk probes for one isolated
scatterer. Estimates concern a single disk with arbitrary center and radius. -/
structure DiskSystem (X P U : Type) [NormedAddCommGroup X] [NormedSpace ℝ X]
    [NormedAddCommGroup P] [NormedSpace ℝ P] [NormedAddCommGroup U] [NormedSpace ℝ U] where
  central : Probe U P
  localAt : ℂ → Probe U U
  incident : ℂ → U
  incident_norm : ∀ z, ‖incident z‖ ≤ 1
  launch : ℂ → X →L[ℝ] U
  launch_decay : ∀ ε > 0, ∃ R : ℝ, ∀ z : ℂ, R < ‖z‖ → ‖launch z‖ < ε
  L : ℝ
  hL : 0 ≤ L
  single_bound : ∃ K ≥ 1, ∃ τ > 0, ∀ d : Disk, 0 < d.radius → d.radius < τ →
    (L+2 ≤ ‖d.center‖ → ‖central.emit d‖ ≤ K*strength d/sqrt (‖d.center‖-L)) ∧
    ∀ z : ℂ, 3 ≤ dist d.center z → ‖(localAt z).emit d‖ ≤ K*strength d/sqrt (dist d.center z-1)

variable (D : DiskSystem X P U) {a : ℝ} {g : ℝ → ℂ} {κ : ℂ} (v : Layout a g κ) (m : ℕ)

def DiskSystem.centerMap (n : ℕ) : (Fin n → U) →L[ℝ] P :=
  collectSites (fun j => D.central.emit (v.site m n j)) (fun j => g (θ a n j) ≠ 0)

def DiskSystem.row (s n : ℕ) (i : Fin s) : (Fin n → U) →L[ℝ] U :=
  collectSites (fun j => (D.localAt (v.center s i)).emit (v.site m n j))
    (fun j => g (θ a n j) ≠ 0 ∧ (s ≠ n ∨ i.val ≠ j.val))

def DiskSystem.block (s n : ℕ) : (Fin n → U) →L[ℝ] (Fin s → U) :=
  .pi (D.row v m s n)

def DiskSystem.planeInput (n : ℕ) (j : Fin n) := D.incident (v.center n j)

def DiskSystem.densityInput (n : ℕ) (j : Fin n) :=
  ⨍ t in Icc a (a+2*π), g t • (D.localAt (v.center n j)).kernel t

def DiskSystem.launchMap (n : ℕ) : X →L[ℝ] (Fin n → U) :=
  .pi fun j => D.launch (v.center n j)

def Layout.admissible (n : ℕ) (L : ℝ) := 2*L+3 ≤ n

def Layout.compatible (s n : ℕ) := (s:ℝ)+v.bound+3 ≤ (n:ℝ)/2

private theorem compatible_eventually (s : ℕ) : ∀ᶠ n : ℕ in atTop, v.compatible s n := by
  filter_upwards [tendsto_natCast_atTop_atTop.eventually_ge_atTop (2*((s:ℝ)+v.bound+3))] with n hn
  dsimp [Layout.compatible]; linarith only [hn]

theorem Layout.compatible_dist {s n : ℕ} (h : v.compatible s n) (i : Fin s) (j : Fin n) :
    (n:ℝ)/2+3 ≤ dist (v.center n j) (v.center s i) := by
  have d := norm_sub_norm_le (v.center n j) (v.center s i)
  rw [← dist_eq_norm,v.norm_center,v.norm_center] at d
  dsimp [Layout.compatible] at h
  linarith only [h,d,v.shift_nonneg n j,v.shift_le s i]

omit [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P] [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U] in
theorem DiskSystem.input_norm (n : ℕ) : ‖D.planeInput v n‖ ≤ 1 :=
  (pi_norm_le_iff_of_nonneg zero_le_one).mpr fun j => D.incident_norm (v.center n j)

private theorem on_rings_decay {f : ℂ → ℝ} (hf : ∀ ε > 0, ∃ R : ℝ, ∀ z : ℂ, R < ‖z‖ → f z < ε)
    {b : ℕ → ℝ} (hb : ∀ n, 0 ≤ b n)
    (control : ∀ n ε, 0 ≤ ε → (∀ j : Fin n, f (v.center n j) ≤ ε) → b n ≤ ε) :
    Tendsto b atTop (𝓝 0) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  obtain ⟨R,hR⟩ := hf (ε/2) (half_pos hε)
  filter_upwards [tendsto_natCast_atTop_atTop.eventually_gt_atTop R] with n hn
  have h := control n (ε/2) (half_pos hε).le (fun j => (hR _ (by
    rw [v.norm_center]; linarith only [hn,v.shift_nonneg n j])).le)
  simpa only [Real.dist_eq,sub_zero,abs_of_nonneg (hb _)] using h.trans_lt (half_lt_self hε)

omit [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P] [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U] in
theorem DiskSystem.launch_tendsto : Tendsto (fun n => ‖D.launchMap v n‖) atTop (𝓝 0) :=
  on_rings_decay v D.launch_decay (fun _ => norm_nonneg _) (fun _ _ h h' => ContinuousLinearMap.norm_pi_le_of_le h' h)

omit [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P] [IsScalarTower ℝ ℂ U] [CompleteSpace U] in
theorem DiskSystem.density_tendsto
    (decay : ∀ ε > 0, ∃ R : ℝ, ∀ z : ℂ, R < ‖z‖ →
      ‖⨍ t in Icc a (a+2*π), g t • (D.localAt z).kernel t‖ < ε) :
    Tendsto (fun n => ‖D.densityInput v n‖) atTop (𝓝 0) :=
  on_rings_decay v decay (fun _ => norm_nonneg _) (fun _ _ h h' => (pi_norm_le_iff_of_nonneg h).mpr h')

omit [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P] [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U] in
/-- One common transfer constant works for the self-interactions and for any
fixed earlier receiving ring. For the reverse direction each fixed emitting
ring tends to zero at infinity in operator norm. -/
theorem DiskSystem.operator_bounds (hg : Density.SupportedInside a (a+2*π) g) (hκ : κ ≠ 0) :
    ∃ A ≥ 1, ∀ m : ℕ, 0 < m →
      (∀ᶠ n : ℕ in atTop, ‖D.block v m n n‖ ≤ A/m ∧ ‖D.centerMap v m n‖ ≤ A/m) ∧
      (∀ s : ℕ, ∀ᶠ n : ℕ in atTop, v.compatible s n ∧ ‖D.block v m s n‖ ≤ A/m) := by
  obtain ⟨K,hK,τ,hτ,bound⟩ := D.single_bound
  obtain ⟨B,hB,str⟩ := v.strength_bound hg hκ
  let C := K*B
  have hK' := zero_le_one.trans hK
  have hB' := zero_le_one.trans hB
  have c : 1 ≤ C := one_le_mul_of_one_le_of_one_le hK hB
  have c' := zero_le_one.trans c
  refine ⟨4*C,by linarith,?_⟩
  intro m hm
  have hm₀ : (0:ℝ) < m := by exact_mod_cast hm
  have small := v.small_radii hm hκ (str _ hm) hτ
  have point {n : ℕ} (j : Fin n) (active : g (θ a n j) ≠ 0) :
      K*strength (v.site m n j) ≤ C / (m*sqrt n) :=
    (mul_le_mul_of_nonneg_left (str m hm n j active) hK').trans_eq (by dsimp [C]; ring)
  have near {n : ℕ} (j : Fin n) (active : g (θ a n j) ≠ 0) (tiny : (v.site m n j).radius < τ)
      (z : ℂ) (far : 3 ≤ dist (v.center n j) z) :
      ‖(D.localAt z).emit (v.site m n j)‖ ≤ C/((m:ℝ)*sqrt n)/sqrt (dist (v.center n j) z-1) :=
    ((bound _ (exp_pos _) tiny).2 z far).trans (div_le_div_of_nonneg_right (point j active) (sqrt_nonneg _))
  constructor
  · filter_upwards [small,tendsto_natCast_atTop_atTop.eventually_ge_atTop (2*D.L+4)] with n hsmall hN
    have hn : 0 < n := by have := D.hL; exact_mod_cast (show (0:ℝ)<n by linarith)
    constructor
    · apply ContinuousLinearMap.norm_pi_le_of_le _ (by positivity)
      intro i
      apply v.same_ring_norm i hm₀ c'
      · intro j hj hji; subst j; simp at hj
      · intro j hj hfar; exact near j hj.1 (hsmall j hj.1) _ hfar
    · apply le_trans (far_ring_norm hn hm₀ c' _ _ (fun j => ‖v.center n j‖-D.L) ?_ ?_) (by gcongr; linarith)
      · intro j _; dsimp only; rw [v.norm_center]; linarith only [hN,v.shift_nonneg n j,D.hL]
      · intro j hj
        apply ((bound _ (exp_pos _) (hsmall j hj)).1 _).trans (div_le_div_of_nonneg_right (point j hj) (sqrt_nonneg _))
        change D.L+2 ≤ ‖v.center n j‖
        rw [v.norm_center]; linarith only [hN,v.shift_nonneg n j,D.hL]
  · intro s
    filter_upwards [small, compatible_eventually v s, eventually_gt_atTop (0:ℕ)] with n hsmall compat hn
    refine ⟨compat,ContinuousLinearMap.norm_pi_le_of_le (fun i => ?_) (by positivity)⟩
    apply le_trans (far_ring_norm hn hm₀ c' _ _ (fun j => dist (v.center n j) (v.center s i)-1) ?_ ?_) (by gcongr; linarith)
    · intro j _; linarith only [v.compatible_dist compat i j,Nat.cast_nonneg (α:=ℝ) n]
    · intro j hj
      exact near j hj.1 (hsmall j hj.1) _ (by linarith only [v.compatible_dist compat i j,Nat.cast_nonneg (α:=ℝ) n])

omit [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P] [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U] in
/-- The finitely many active sources of an already chosen ring have a
vanishing collective field at far receiving disks. -/
theorem DiskSystem.earlier_decay {r : ℕ}
    (decay : ∀ j : Fin r, g (θ a r j) ≠ 0 → ∀ ε > 0, ∃ R : ℝ,
      ∀ z : ℂ, R < ‖z‖ → ‖(D.localAt z).emit (v.site m r j)‖ < ε) :
    Tendsto (fun n => ‖D.block v m n r‖) atTop (𝓝 0) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  let c := ε/(2*((r:ℝ)+1))
  have hc : 0 < c := by dsimp [c]; positivity
  have term (j : Fin r) : ∀ᶠ n : ℕ in atTop, ∀ i : Fin n, g (θ a r j) ≠ 0 →
      ‖(D.localAt (v.center n i)).emit (v.site m r j)‖ ≤ c := by
    by_cases hz : g (θ a r j) = 0
    · exact Eventually.of_forall fun _ _ h => (h hz).elim
    obtain ⟨R,hR⟩ := decay j hz c hc
    filter_upwards [tendsto_natCast_atTop_atTop.eventually_gt_atTop R] with n hn i _
    exact (hR _ (by rw [v.norm_center]; linarith [v.shift_nonneg n i])).le
  filter_upwards [eventually_all.mpr term] with n h
  have row (i : Fin n) : ‖D.row v m n r i‖ ≤ r*c := by
    have hrow := collectSites_norm (fun j => (D.localAt (v.center n i)).emit (v.site m r j))
      (fun j => g (θ a r j) ≠ 0 ∧ (n ≠ r ∨ i.val ≠ j.val)) (fun _ => c)
      (fun _ => hc.le) (fun j hj => h j i hj.1)
    simpa [DiskSystem.row] using hrow
  have bnd := ContinuousLinearMap.norm_pi_le_of_le row (show 0 ≤ (r:ℝ)*c by positivity)
  have hsum : (r:ℝ)*c < ε := by dsimp [c]; rw [← mul_div_assoc,div_lt_iff₀ (by positivity)]; nlinarith [mul_nonneg (Nat.cast_nonneg (α:=ℝ) r) hε.le]
  simpa only [Real.dist_eq,sub_zero,abs_of_nonneg (norm_nonneg _)] using bnd.trans_lt hsum

omit [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U] in
theorem DiskSystem.center_limit (hg : Density.SupportedInside a (a+2*π) g) (hκ : κ ≠ 0)
    {amp : ℝ → ℂ} (scalar : ScalarExpansion amp)
    (prop : D.central.Expansion a κ D.incident amp) {m : ℕ} (hm : 0 < m) :
    Tendsto (fun n => D.centerMap v m n (D.planeInput v n)) atTop
      (𝓝 ((1/(m:ℝ)) • (⨍ t in Icc a (a+2*π), g t • D.central.kernel t))) := by
  classical
  apply (D.central.born_limit hg hκ v scalar prop hm).congr
  intro n
  unfold DiskSystem.centerMap DiskSystem.planeInput
  rw [collectSites_apply,Finset.sum_filter]
  apply Finset.sum_congr rfl
  intro j _
  by_cases h : g (θ a n j) = 0 <;> simp [h]

omit [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P] in
theorem DiskSystem.local_limit (hg : Density.SupportedInside a (a+2*π) g) (hκ : κ ≠ 0)
    {amp : ℝ → ℂ} (scalar : ScalarExpansion amp)
    (prop : ∀ z, (D.localAt z).Expansion a κ D.incident amp) {m : ℕ} (hm : 0 < m) (s : ℕ) :
    Tendsto (fun n => D.block v m s n (D.planeInput v n)) atTop
      (𝓝 ((1/(m:ℝ)) • D.densityInput v s)) := by
  classical
  apply tendsto_pi_nhds.mpr
  intro i
  apply ((D.localAt (v.center s i)).born_limit hg hκ v scalar (prop _) hm).congr'
  filter_upwards [eventually_gt_atTop s] with n hsn
  change _ = D.row v m s n i (D.planeInput v n)
  unfold DiskSystem.row DiskSystem.planeInput
  rw [collectSites_apply,Finset.sum_filter]
  apply Finset.sum_congr rfl
  intro j _
  by_cases h : g (θ a n j) = 0 <;> simp [h,hsn.ne]

/-- Far observation of a fixed source costs arbitrarily little in operator norm. -/
private theorem decay_of_falloff (f : ℂ → ℝ) (d : ℂ) {C : ℝ} (hC : 0 ≤ C)
    (bound : ∀ z, 3 ≤ dist d z → f z ≤ C/sqrt (dist d z-1)) :
    ∀ ε > 0, ∃ R : ℝ, ∀ z : ℂ, R < ‖z‖ → f z < ε := by
  intro ε hε
  refine ⟨‖d‖+3+(C/ε)^2,?_⟩
  intro z hz
  have hdist : ‖z‖-‖d‖ ≤ dist d z := by simpa only [dist_eq_norm,norm_sub_rev d] using norm_sub_norm_le z d
  have h₀ : 3 ≤ dist d z := by linarith [sq_nonneg (C/ε)]
  have hs : C/ε < sqrt (dist d z-1) := by
    apply (lt_sqrt (by positivity)).mpr
    linarith only [hz,hdist]
  apply (bound z h₀).trans_lt ((div_lt_iff₀ (sqrt_pos.mpr (by linarith))).mpr ?_)
  have := (div_lt_iff₀ hε).mp hs
  linarith only [this]

/-- A bounded diagonal and later blocks, together with the small contribution
of each earlier block, give a unique solution for arbitrary local input. -/
theorem finite_inverse {m : ℕ} (hm : 0 < m) {V : Fin m → Type}
    [∀ j, NormedAddCommGroup (V j)] [∀ j, NormedSpace ℝ (V j)] [∀ j, CompleteSpace (V j)]
    (B : ∀ s r, V r →L[ℝ] V s) {A : ℝ} (hA : 1 ≤ A) (hsize : 4*A ≤ m)
    (later : ∀ s r, s ≤ r → ‖B s r‖ ≤ A/m)
    (earlier : ∀ s r, r < s → ‖B s r‖ ≤ 1/(4*exp (4*A)*m)) :
    ∃ R : (∀ j, V j) → (∀ j, V j), ∀ f u, f + OneWave.Array.interaction B u = u ↔ R f = u := by
  have hA' := zero_lt_one.trans_le hA
  have hm' : 0 < (m:ℝ) := by exact_mod_cast hm
  let ρ := exp (4*A/m)
  have hρ : 1 < ρ := Real.one_lt_exp_iff.mpr (by positivity)
  have hp : ρ^m = exp (4*A) := by rw [← exp_nat_mul]; congr 1; field_simp
  have rise : 1+4*(A/m) ≤ ρ := by convert Real.add_one_le_exp (4*A/m) using 1; ring
  have rows := OneWave.Array.geometric_row_bound (fun s r => ‖B s r‖) (fun _ _ => norm_nonneg _)
    (a:=A/m) (ρ:=ρ) (by positivity) ((div_le_iff₀ hm').mpr (by linarith)) hρ rise later ?_
  · obtain ⟨R,solve,_⟩ := OneWave.Array.weighted_resolvent B _ (one_le_pow₀ hρ.le)
      (fun j => one_le_pow₀ hρ.le) (fun j => pow_le_pow_right₀ hρ.le j.isLt.le) rows
    exact ⟨R,solve⟩
  · intro s
    let J := Finset.univ.filter (fun r : Fin m => r<s)
    have bound : (∑ r ∈ J, ‖B s r‖) ≤ ∑ _r ∈ J, 1/(4*exp (4*A)*m) :=
      Finset.sum_le_sum fun r hr => earlier s r (Finset.mem_filter.mp hr).2
    rw [Finset.sum_const,nsmul_eq_mul] at bound
    have hj : (J.card:ℝ) ≤ m := by exact_mod_cast (Finset.card_le_univ J).trans_eq (Fintype.card_fin m)
    have h := bound.trans (mul_le_mul_of_nonneg_right hj (by positivity))
    change ρ^m * (∑ r ∈ J, ‖B s r‖) ≤ 1/4
    rw [hp]
    exact (mul_le_mul_of_nonneg_left h (exp_pos _).le).trans_eq (by field_simp)

/-- Consequences of one-disk expansions, decay, and physical identification.
The output configuration is definitionally the finite set of active disks. -/
theorem DiskSystem.buildFamily {ι : Type*} {plane target : P} {background : ι → P}
    {returned : ι → X → P} {a : ℝ} {κ : ℂ} (hκ : κ ≠ 0) {amp : ℝ → ℂ}
    (hplane : plane = D.central.kernel a) {mode : ℝ → ℂ} (hmode : Continuous mode)
    (targetMode : target = ⨍ t in Icc a (a+2*π), mode t • D.central.kernel t)
    (scalar : ScalarExpansion amp) (centralExp : D.central.Expansion a κ D.incident amp)
    (localExp : ∀ z, (D.localAt z).Expansion a κ D.incident amp)
    (densityDecay : ∀ g, Density.SupportedInside a (a+2*π) g → ∀ ε > 0, ∃ R : ℝ, ∀ z : ℂ,
      R < ‖z‖ → ‖⨍ t in Icc a (a+2*π), g t • (D.localAt z).kernel t‖ < ε)
    (phys : ∀ {g} (v : Layout a g κ) (m : ℕ), 0 < m → ∀ n : Fin m → ℕ, StrictMono n →
      (∀ s, 2*D.L+3 ≤ (n s:ℝ)) → (∀ s r, s < r → v.compatible (n s) (n r)) → (∃ R : (∀ s, Fin (n s) → U) → (∀ s, Fin (n s) → U), ∀ f u,
        f + OneWave.Array.interaction (fun s r => D.block v m (n s) (n r)) u = u ↔ R f = u) →
      ∃ i : ι,
      (∀ u, (fun s => D.planeInput v (n s)) + OneWave.Array.interaction (fun s r =>
          D.block v m (n s) (n r)) u = u →
        background i = plane + ∑ s, D.centerMap v m (n s) (u s)) ∧
      ∀ x u, (fun s => D.launchMap v (n s) x) + OneWave.Array.interaction (fun s r =>
          D.block v m (n s) (n r)) u = u →
        returned i x = ∑ s, D.centerMap v m (n s) (u s)) :
    Realization.ArrayFamily plane target background returned := by
  apply Realization.arrayFamily_of_single_rings
  intro ε hε
  obtain ⟨g,hg,happrox⟩ := Density.approximate_modal_minus_plane D.central.continuous_kernel
    (show a < a+2*π by linarith [pi_pos]) hmode targetMode hε
  obtain ⟨v⟩ := exists_layout hg hκ
  obtain ⟨A,hA,est⟩ := D.operator_bounds v hg hκ
  refine ⟨_,A,hA,hplane ▸ happrox,?_⟩
  intro m hm hsize
  obtain ⟨localEst,innerEst⟩ := est m hm
  obtain ⟨K,hK,τ,hτ,kernelBound⟩ := D.single_bound
  obtain ⟨B,_,hB⟩ := v.strength_bound hg hκ
  obtain ⟨N,hN⟩ := Filter.eventually_atTop.mp (v.small_radii hm hκ (hB m hm) hτ)
  let r (j : ℕ) := j+N
  have rmono : StrictMono r := fun _ _ h => Nat.add_lt_add_right h N
  have hr : Tendsto r atTop atTop := rmono.tendsto_atTop
  have prev (j : ℕ) : Tendsto (fun s => ‖D.block v m s (r j)‖) atTop (𝓝 0) := by
    apply D.earlier_decay v m
    intro i hi
    let d := v.site m (r j) i
    have ⟨ht,ht',_⟩ := v.radii hm i hκ hi
    have hlog : 0 ≤ log (1/d.radius) := log_nonneg (by rw [le_div_iff₀ ht]; simpa using ht'.le)
    have nonneg : 0 ≤ K*strength d := mul_nonneg (zero_le_one.trans hK) (add_nonneg (inv_nonneg.mpr hlog) (sq_nonneg _))
    apply decay_of_falloff _ d.center nonneg
    exact (kernelBound d ht (hN (r j) (Nat.le_add_left N j) i hi)).2
  have hm' : 0 < (m:ℝ) := by exact_mod_cast hm
  let tiny := 1/(4*exp (4*A)*m)
  have htiny : 0 < tiny := by dsimp [tiny]; positivity
  refine ⟨{
    V := fun j => Fin (r j) → U
    block := fun j k => D.block v m (r j) (r k)
    center := fun j => D.centerMap v m (r j)
    incident := fun j => D.planeInput v (r j)
    densityWave := fun j => D.densityInput v (r j)
    restrictOutgoing := fun j => D.launchMap v (r j)
    admissible := fun j => 2*D.L+3 ≤ (r j:ℝ) ∧ ‖D.block v m (r j) (r j)‖ ≤ A/m
    compatible := fun j k => v.compatible (r j) (r k) ∧ ‖D.block v m (r j) (r k)‖ ≤ A/m ∧
      ‖D.block v m (r k) (r j)‖ ≤ tiny
    local_bounds := ?_
    inner_bound := by
      intro j
      filter_upwards [hr.eventually (innerEst (r j)),hr.eventually ((prev j).eventually_lt_const htiny)] with t h₁ h₂
      exact ⟨⟨h₁.1,h₁.2,h₂.le⟩,h₁.2⟩
    density_decay := (D.density_tendsto v (densityDecay g hg)).comp hr
    outgoing_decay := (D.launch_tendsto v).comp hr
    from_earlier := fun j => (prev j).comp hr
    to_center := (D.center_limit v hg hκ scalar centralExp hm).comp hr
    to_earlier := fun j => (D.local_limit v hg hκ scalar localExp hm (r j)).comp hr
    physical := fun n hn good pair => phys v m hm (r ∘ n) (rmono.comp hn)
      (fun s => (good s).1) (fun s t h => (pair s t h).1)
      (finite_inverse hm (fun s t => D.block v m (r (n s)) (r (n t))) hA hsize (by
        intro s t h; rcases h.eq_or_lt with rfl | h
        · exact (good s).2
        · exact (pair s t h).2.1) (fun s t h => (pair t s h).2.2))
  }⟩
  · filter_upwards [hr.eventually localEst,hr.eventually (tendsto_natCast_atTop_atTop.eventually_ge_atTop (2*D.L+3))] with j h hj
    exact ⟨⟨hj,h.1⟩,h.1,h.2,D.input_norm v (r j)⟩

end
end OneWave.DiskGeometry
