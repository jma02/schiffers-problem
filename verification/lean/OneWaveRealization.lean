import OneWaveArray
import OneWaveReturn
import Mathlib.Analysis.Complex.Exponential

/-!
# A finite array in the return neighborhood

The ring count and the accuracy of the restriction of outgoing waves are
selected *after* approximating the target illumination. The ring spaces, their
dimensions, and all maps can depend on the selected physical configuration.
-/

namespace OneWave.Realization

open Set Filter Topology
open scoped BigOperators

universe u v

variable {X : Type u} {P : Type v}
  [NormedAddCommGroup X] [NormedSpace ℝ X] [NormedAddCommGroup P] [NormedSpace ℝ P]

/-- A single array for the target correction H. Its background and return
must be the physical fields of the same configuration. The last two fields
express their identification with the sum of the isolated disk responses by
boundary cancellation and exterior uniqueness. -/
structure RingWitness (plane background : P) (returned : X → P) (H : P)
    (A : ℝ) (m : ℕ) (δ : ℝ) where
  V : Fin m → Type (max u v)
  [group : ∀ s, NormedAddCommGroup (V s)]
  [space : ∀ s, NormedSpace ℝ (V s)]
  [complete : ∀ s, CompleteSpace (V s)]
  blocks : ∀ s r, V r →L[ℝ] V s
  collect : (∀ s, V s) →L[ℝ] P
  incident : ∀ s, V s
  densityWave : ∀ s, V s
  central : Fin m → P
  launch : X →ₗ[ℝ] (∀ s, V s)
  later : ∀ s r, s ≤ r → ‖blocks s r‖ ≤ A / m
  earlier : ∀ s, (∑ r ∈ Finset.univ.filter (· < s), ‖blocks s r‖) ≤
    (1 / (m : ℝ)) / (4 * Real.exp (4 * A))
  plane_bound : ∀ r, ‖incident r‖ ≤ 1
  density_bound : ∀ s, ‖densityWave s‖ ≤ 1 / (m : ℝ)
  born : ∀ s r, s < r →
    ‖blocks s r (incident r) - (1 / (m : ℝ)) • densityWave s‖ ≤ (1 / (m : ℝ)) ^ 2
  collect_bound : ‖collect‖ ≤ A
  collect_plane : collect incident = ∑ r, central r
  center : ∀ r, ‖central r - (1 / (m : ℝ)) • H‖ ≤ (1 / (m : ℝ)) ^ 2
  launch_bound : ∀ x, ‖launch x‖ ≤ δ * ‖x‖
  physical_plane : ∀ u, incident + OneWave.Array.interaction blocks u = u →
    background = plane + collect u
  physical_return : ∀ x u, launch x + OneWave.Array.interaction blocks u = u →
    returned x = collect u

/-- The physical construction needed by the argument. A depends on the chosen
density and its accuracy. The launch tolerance is imposed when the first ring
is chosen. All the estimates must hold on one finite array. -/
def ArrayFamily {ι : Type*} (plane p : P) (background : ι → P) (returned : ι → X → P) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ (H : P) (A : ℝ), 1 ≤ A ∧ ‖plane + H - p‖ < ε ∧
    ∀ m : ℕ, 0 < m → 4 * A ≤ m → ∀ δ : ℝ, 0 < δ →
      ∃ i : ι, Nonempty (RingWitness plane (background i) (returned i) H A m δ)

/-- Candidate rings of increasing integer radius, for one fixed density and
ring count. The compatibility predicates express geometric conditions such as
disjointness of the new disks from the central disk and earlier rings. All
limits involving an earlier ring fix it before taking the new radius to
infinity. -/
structure RingCandidates {ι : Type*} (plane : P) (background : ι → P)
    (returned : ι → X → P) (H : P) (A : ℝ) (m : ℕ) where
  V : ℕ → Type (max u v)
  [group : ∀ s, NormedAddCommGroup (V s)]
  [space : ∀ s, NormedSpace ℝ (V s)]
  [complete : ∀ s, CompleteSpace (V s)]
  block : ∀ s r, V r →L[ℝ] V s
  center : ∀ r, V r →L[ℝ] P
  incident : ∀ r, V r
  densityWave : ∀ r, V r
  restrictOutgoing : ∀ r, X →L[ℝ] V r
  admissible : ℕ → Prop
  compatible : ℕ → ℕ → Prop
  local_bounds : ∀ᶠ r in atTop, admissible r ∧ ‖block r r‖ ≤ A / m ∧
    ‖center r‖ ≤ A / m ∧ ‖incident r‖ ≤ 1
  inner_bound : ∀ s, ∀ᶠ r in atTop, compatible s r ∧ ‖block s r‖ ≤ A / m
  density_decay : Tendsto (fun r => ‖densityWave r‖) atTop (𝓝 0)
  outgoing_decay : Tendsto (fun r => ‖restrictOutgoing r‖) atTop (𝓝 0)
  from_earlier : ∀ r, Tendsto (fun s => ‖block s r‖) atTop (𝓝 0)
  to_center : Tendsto (fun r => center r (incident r)) atTop (𝓝 ((1 / (m : ℝ)) • H))
  to_earlier : ∀ s, Tendsto (fun r => block s r (incident r)) atTop
    (𝓝 ((1 / (m : ℝ)) • densityWave s))
  physical : ∀ n : Fin m → ℕ, StrictMono n → (∀ s, admissible (n s)) →
    (∀ s r, s < r → compatible (n s) (n r)) → ∃ i : ι,
      (∀ u, (fun s => incident (n s)) +
        OneWave.Array.interaction (fun s r => block (n s) (n r)) u = u →
        background i = plane + ∑ s, center (n s) (u s)) ∧
      ∀ x u, (fun s => restrictOutgoing (n s) x) +
        OneWave.Array.interaction (fun s r => block (n s) (n r)) u = u →
        returned i x = ∑ s, center (n s) (u s)

/-- Choose increasing ring radii so each new ring satisfies the local
requirements and the interaction requirements of every earlier ring. -/
private theorem select_radii {good : ℕ → Prop} {pair : ℕ → ℕ → Prop}
    (local_good : ∀ᶠ r in atTop, good r) (later : ∀ s, ∀ᶠ r in atTop, pair s r)
    (m : ℕ) : ∃ n : Fin m → ℕ, StrictMono n ∧
      (∀ s, good (n s)) ∧ ∀ s r, s < r → pair (n s) (n r) := by
  have choose (S : Set ℕ) (hs : S.Finite) :
      ∃ r, good r ∧ ∀ s ∈ S, s < r ∧ pair s r :=
    (local_good.and (hs.eventually_all.2 fun s _ => (eventually_gt_atTop s).and (later s))).exists
  obtain ⟨n, hn⟩ := Set.seq_of_forall_finite_exists choose
  have prev {s r : ℕ} (hlt : s < r) := (hn r).2 (n s) ⟨s, hlt, rfl⟩
  exact ⟨fun s => n s.val, fun _ _ h => (prev h).1, fun s => (hn s.val).1,
    fun _ _ h => (prev h).2⟩

/-- Assemble a finite array from individual large-radius limits. The central
collection and the outgoing restrictions are built from their respective
single-ring maps. In particular, decay of each fixed earlier ring suffices
for the entire earlier-ring norm sum. -/
theorem RingCandidates.select {ι : Type*} {plane H : P} {background : ι → P}
    {returned : ι → X → P} {A δ : ℝ} {m : ℕ}
    (d : RingCandidates plane background returned H A m) (hm : 0 < m)
    (hA : 0 ≤ A) (hδ : 0 < δ) :
    ∃ i : ι, Nonempty (RingWitness plane (background i) (returned i) H A m δ) := by
  letI := d.group
  letI := d.space
  letI := d.complete
  have hm' : 0 < (m : ℝ) := by exact_mod_cast hm
  let η : ℝ := 1 / m
  have hη : 0 < η := one_div_pos.mpr hm'
  let b := η / (4 * Real.exp (4 * A))
  have hb : 0 < b := div_pos hη (by positivity)
  have good := d.local_bounds.and ((d.density_decay.eventually_lt_const hη).and
    ((d.outgoing_decay.eventually_lt_const hδ).and
      (Metric.tendsto_nhds.mp d.to_center (η ^ 2) (sq_pos_of_pos hη))))
  have pair (s : ℕ) := (d.inner_bound s).and
    (((d.from_earlier s).eventually_lt_const (div_pos hb hm')).and
      (Metric.tendsto_nhds.mp (d.to_earlier s) (η ^ 2) (sq_pos_of_pos hη)))
  obtain ⟨n, hn, hg, hp⟩ := select_radii good pair m
  obtain ⟨i, hbg, hret⟩ := d.physical n hn (fun s => (hg s).1.1)
    (fun s r h => (hp s r h).1.1)
  let L : (∀ s, d.V (n s)) →L[ℝ] P := ∑ s, (d.center (n s)).comp (.proj s)
  have eval (v : ∀ s, d.V (n s)) : L v = ∑ s, d.center (n s) (v s) := by
    simp [L, ContinuousLinearMap.sum_apply]
  refine ⟨i, ⟨{
    V := fun s => d.V (n s)
    blocks := fun s r => d.block (n s) (n r)
    collect := L
    incident := fun s => d.incident (n s)
    densityWave := fun s => d.densityWave (n s)
    central := fun s => d.center (n s) (d.incident (n s))
    launch := LinearMap.pi fun s => (d.restrictOutgoing (n s)).toLinearMap
    later := ?_
    earlier := ?_
    plane_bound := fun s => (hg s).1.2.2.2
    density_bound := fun s => (hg s).2.1.le
    born := fun s r h => by simpa only [dist_eq_norm] using (hp s r h).2.2.le
    collect_bound := ?_
    collect_plane := eval _
    center := fun s => by simpa only [dist_eq_norm] using (hg s).2.2.2.le
    launch_bound := ?_
    physical_plane := fun u hu => (hbg u hu).trans (congrArg (plane + ·) (eval u).symm)
    physical_return := fun x u hu => (hret x u hu).trans (eval u).symm
  }⟩⟩
  · intro s r h
    rcases h.eq_or_lt with rfl | h
    · exact (hg s).1.2.1
    · exact (hp s r h).1.2
  · intro s
    let prior := Finset.univ.filter (· < s)
    calc
      _ ≤ ∑ _r ∈ prior, b / (m : ℝ) :=
        Finset.sum_le_sum fun r hr => (hp r s (Finset.mem_filter.mp hr).2).2.1.le
      _ = (prior.card : ℝ) * (b / m) := by rw [Finset.sum_const, nsmul_eq_mul]
      _ ≤ (m : ℝ) * (b / m) := by
        gcongr
        exact_mod_cast (Finset.card_le_univ prior).trans_eq (Fintype.card_fin m)
      _ = b := by field_simp
  · apply L.opNorm_le_bound hA
    intro v
    rw [eval]
    calc
      _ ≤ ∑ s : Fin m, (A / m) * ‖v‖ := norm_sum_le_of_le _ fun s _ =>
        ((d.center (n s)).le_of_opNorm_le (hg s).1.2.2.1 _).trans
          (mul_le_mul_of_nonneg_left (norm_le_pi_norm v s) (div_nonneg hA hm'.le))
      _ = A * ‖v‖ := by
        rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
        field_simp
  · intro x
    apply (pi_norm_le_iff_of_nonneg (mul_nonneg hδ.le (norm_nonneg x))).2
    exact fun s => (d.restrictOutgoing (n s)).le_of_opNorm_le (hg s).2.2.1.le x

/-- It suffices to approximate the prescribed central illumination by a
density and establish the single-ring limits at that density, with a constant
independent of the eventual ring count. -/
theorem arrayFamily_of_single_rings {ι : Type*} {plane p : P} {background : ι → P}
    {returned : ι → X → P}
    (h : ∀ ε : ℝ, 0 < ε → ∃ (H : P) (A : ℝ), 1 ≤ A ∧ ‖plane + H - p‖ < ε ∧
      ∀ m : ℕ, 0 < m → 4 * A ≤ m →
        Nonempty (RingCandidates plane background returned H A m)) :
    ArrayFamily plane p background returned := by
  intro ε hε
  obtain ⟨H, A, hA, he, rings⟩ := h ε hε
  refine ⟨H, A, hA, he, ?_⟩
  intro m hm hmA δ hδ
  obtain ⟨d⟩ := rings m hm hmA
  exact d.select hm (zero_le_one.trans hA) hδ

/-- The sum of the solved local fields is a bounded linear map. Uniqueness of
the ring solution gives superposition; only the bound on its *collected* field
is required. -/
theorem bounded_collected_response {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
    (M : V →L[ℝ] V) (L : V →L[ℝ] P) (R : V → V)
    (solve : ∀ f u, f + M u = u ↔ R f = u)
    {K : ℝ} (hK : 0 ≤ K) (bound : ∀ f, ‖L (R f)‖ ≤ K * ‖f‖) :
    ∃ S : V →L[ℝ] P, (∀ f, S f = L (R f)) ∧ ‖S‖ ≤ K := by
  have fixed (f : V) := (solve f (R f)).2 rfl
  let Q : V →ₗ[ℝ] V :=
    { toFun := R
      map_add' := fun f g => (solve _ _).1 (by
        rw [map_add, add_add_add_comm, fixed, fixed])
      map_smul' := fun a f => (solve _ _).1 (by
        change a • f + M (a • R f) = a • R f
        rw [map_smul, ← smul_add, fixed]) }
  let S := (L.toLinearMap.comp Q).mkContinuous K bound
  exact ⟨S, fun _ => rfl, S.opNorm_le_bound hK bound⟩

/-- Both quantitative conclusions for the very same finite configuration,
including an operator-norm bound on the physical return. -/
theorem RingWitness.estimates {plane background H : P} {returned : X → P} {A δ : ℝ}
    {m : ℕ} (d : RingWitness plane background returned H A m δ)
    (hA : 1 ≤ A) (hm : 0 < m) (hmA : 4 * A ≤ m) (hδ : 0 ≤ δ) :
    ∃ T : X →L[ℝ] P, (∀ x, T x = returned x) ∧
      ‖background - (plane + H)‖ ≤ (1 + 4 * A * Real.exp (4 * A) * (A + 3)) / m ∧
      ‖T‖ ≤ (4 * A * Real.exp (4 * A)) * δ := by
  letI := d.group
  letI := d.space
  letI := d.complete
  have hm' : 0 < (m : ℝ) := by exact_mod_cast hm
  have hA' : 0 < A := zero_lt_one.trans_le hA
  let ρ := Real.exp (4 * A / m)
  have hρ : 1 < ρ := Real.one_lt_exp_iff.mpr (by positivity)
  have hpow : ρ ^ m = Real.exp (4 * A) := by
    rw [← Real.exp_nat_mul]
    congr 1
    field_simp
  have hrise : 1 + 4 * (A / m) ≤ ρ := by
    convert Real.add_one_le_exp (4 * A / m) using 1
    ring
  obtain ⟨R, solve, hplane, hreturn⟩ := OneWave.Array.finite_ring_estimates hm
    d.blocks d.collect d.incident d.densityWave H d.central hA'.le hρ
    ((div_le_iff₀ hm').2 (by linarith)) hrise d.later (by simpa [hpow] using d.earlier)
    d.plane_bound d.density_bound d.born d.collect_bound d.collect_plane d.center
  rw [hpow] at hplane hreturn
  obtain ⟨S, hS, hSnorm⟩ := bounded_collected_response _ d.collect R solve
    (by positivity) hreturn
  let J := d.launch.mkContinuous δ d.launch_bound
  let T := S.comp J
  refine ⟨T, ?_, ?_, ?_⟩
  · intro x
    exact (hS (d.launch x)).trans ((d.physical_return x _ ((solve _ _).2 rfl)).symm)
  · rw [d.physical_plane _ ((solve _ _).2 rfl), add_sub_add_left_eq_sub]
    exact hplane
  · exact (S.opNorm_comp_le J).trans (mul_le_mul hSnorm
      (J.opNorm_le_bound hδ d.launch_bound) (norm_nonneg _) (by positivity))

/-- Choose the density first, then enough rings for its constant, then a launch
tolerance for its return bound. The output operator agrees everywhere with the
return of the index witnessing the background approximation. -/
theorem simultaneous_approximation {ι : Type*} {plane p : P} {background : ι → P}
    {returned : ι → X → P} (arrays : ArrayFamily plane p background returned)
    {ε : ℝ} (hε : 0 < ε) :
    ∃ (i : ι) (T : X →L[ℝ] P), (∀ x, T x = returned i x) ∧
      ‖background i - p‖ < ε ∧ ‖T‖ < ε := by
  obtain ⟨H, A, hA, hH, chooseArray⟩ := arrays (ε / 2) (half_pos hε)
  let K := 4 * A * Real.exp (4 * A)
  have hA' : 0 < A := zero_lt_one.trans_le hA
  have hK : 0 < K := by dsimp [K]; positivity
  let Q := 1 + K * (A + 3)
  obtain ⟨m, hm⟩ := exists_nat_gt (max (4 * A) (Q / (ε / 2)))
  have hmA : 4 * A < (m : ℝ) := (le_max_left ..).trans_lt hm
  have hmpos : 0 < (m : ℝ) := (by positivity : 0 < 4 * A).trans hmA
  have hmQ : Q / (m : ℝ) < ε / 2 := (div_lt_iff₀ hmpos).2 (by
    have h := (div_lt_iff₀ (half_pos hε)).1 ((le_max_right ..).trans_lt hm)
    linarith only [h])
  obtain ⟨i, ⟨d⟩⟩ := chooseArray m (by exact_mod_cast hmpos) hmA.le
    ((ε / 2) / K) (div_pos (half_pos hε) hK)
  obtain ⟨T, hT, hb, ht⟩ := d.estimates hA (by exact_mod_cast hmpos) hmA.le
    (div_nonneg (half_pos hε).le hK.le)
  refine ⟨i, T, hT, ?_, ?_⟩
  · have tri := dist_triangle (background i) (plane + H) p
    simp only [dist_eq_norm] at tri
    change ‖background i - (plane + H)‖ ≤ Q / m at hb
    linarith only [tri, hb, hmQ, hH]
  · change ‖T‖ ≤ K * ((ε / 2) / K) at ht
    rw [show K * ((ε / 2) / K) = ε / 2 by field_simp] at ht
    exact ht.trans_lt (half_lt_self hε)

/-- A finite configuration whose own background and return satisfy the exact
equation inside U. Restricting to operators that actually represent a physical
return prevents a change of configuration in passing to the closure. -/
theorem exact_finite_configuration {ι Y : Type*} [CompleteSpace X] [CompleteSpace P]
    [NormedAddCommGroup Y] [NormedSpace ℝ Y] [CompleteSpace Y]
    {plane p : P} {c : X} {background : ι → P} {returned : ι → X → P}
    {F : X × P → Y} {L : X × P →L[ℝ] Y} {U : Set (X × P)}
    (arrays : ArrayFamily plane p background returned)
    (hf : HasStrictFDerivAt F L (c, p)) (hz : F (c, p) = 0)
    (hs : ∀ y : Y, ∃ u : X, L (u, 0) = y) (hU : U ∈ 𝓝 (c, p)) :
    ∃ (i : ι) (x : X), (x, background i + returned i x) ∈ U ∧
      F (x, background i + returned i x) = 0 := by
  let I := {a : ι × (X →L[ℝ] P) // ∀ x, a.2 x = returned a.1 x}
  let D (a : I) := background a.val.1
  let T (a : I) := a.val.2
  have hclosure : (p, (0 : X →L[ℝ] P)) ∈ closure (range fun a : I => (D a, T a)) := by
    apply Metric.mem_closure_iff.2
    intro ε hε
    obtain ⟨i, S, hS, hb, ht⟩ := simultaneous_approximation arrays hε
    let a : I := ⟨(i, S), hS⟩
    refine ⟨(D a, T a), ⟨a, rfl⟩, ?_⟩
    change max (dist p (background i)) (dist 0 S) < ε
    rw [dist_comm p, dist_eq_norm, dist_comm (0 : X →L[ℝ] P), dist_zero_right]
    exact max_lt hb ht
  obtain ⟨a, x, hx⟩ := OneWave.Return.exact_member_of_closure hf hz hs hU D T hclosure
  refine ⟨a.val.1, x, ?_⟩
  simpa only [D, T, a.property] using hx

end OneWave.Realization
