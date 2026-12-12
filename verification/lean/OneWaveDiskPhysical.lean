import OneWaveDiskArray

/-! # Boundary cancellation identifies the response of the selected finite disks -/

namespace OneWave.DiskGeometry
open Set Metric Filter MeasureTheory Real
open scoped Topology BigOperators
noncomputable section

def Valid (L : ℝ) (S : Finset Disk) : Prop :=
  (∀ d ∈ S, 0 < d.radius ∧ d.radius < 1 ∧ 2*L+3 ≤ ‖d.center‖) ∧
  ∀ d ∈ S, ∀ e ∈ S, d ≠ e → 3 ≤ dist d.center e.center

abbrev Configuration (L : ℝ) := {S : Finset Disk // Valid L S}

variable {a : ℝ} {κ : ℂ} {g : ℝ → ℂ} (v : Layout a g κ)

theorem Layout.mem_disks {m : ℕ} (n : Fin m → ℕ) (d : Disk) :
    d ∈ v.disks m n ↔ ∃ (r : Fin m) (j : Fin (n r)), g (θ a (n r) j) ≠ 0 ∧ v.site m (n r) j = d := by
  classical
  simp [Layout.disks]

theorem Layout.separated_sites {m : ℕ} (n : Fin m → ℕ)
    (pair : ∀ s r, s < r → v.compatible (n s) (n r)) (s r : Fin m)
    (i : Fin (n s)) (j : Fin (n r)) (distinct : s ≠ r ∨ i.val ≠ j.val) :
    3 ≤ dist (v.center (n r) j) (v.center (n s) i) := by
  rcases lt_trichotomy s r with h | rfl | h
  · linarith only [v.compatible_dist (pair s r h) i j,Nat.cast_nonneg (α:=ℝ) (n r)]
  · have he : j ≠ i := fun h => distinct.elim (fun h => h rfl) (fun hn => hn (congrArg Fin.val h.symm))
    have pos : 1 ≤ (gap (n s) (j-i).val:ℝ) := by exact_mod_cast gap_pos i j he
    linarith only [v.separation i j,pos]
  · rw [dist_comm]
    linarith only [v.compatible_dist (pair r s h) j i,Nat.cast_nonneg (α:=ℝ) (n s)]

theorem Layout.valid {m : ℕ} (hm : 0 < m) (hκ : κ ≠ 0) (n : Fin m → ℕ) {L : ℝ}
    (good : ∀ s, 2*L+3 ≤ (n s:ℝ)) (pair : ∀ s r, s < r → v.compatible (n s) (n r)) :
    Valid L (v.disks m n) := by
  constructor
  · intro d hd
    obtain ⟨r,j,act,rfl⟩ := (v.mem_disks n d).mp hd
    obtain ⟨hr,hr',_⟩ := v.radii hm j hκ act
    refine ⟨hr,hr',?_⟩
    change _ ≤ ‖v.center (n r) j‖
    rw [v.norm_center]; linarith only [good r,v.shift_nonneg (n r) j]
  · intro d hd e he hne
    obtain ⟨r,j,_,rfl⟩ := (v.mem_disks n d).mp hd
    obtain ⟨s,i,_,rfl⟩ := (v.mem_disks n e).mp he
    apply v.separated_sites n pair s r i j
    by_cases h : s=r
    · subst r
      exact Or.inr (fun hj => hne (congrArg (v.site m (n s)) (Fin.ext hj.symm)))
    · exact Or.inl h

/-- Geometric validity entails disjoint actual closed material disks. -/
theorem Valid.disjoint {S : Finset Disk} {L : ℝ} (h : Valid L S) {d e : Disk}
    (hd : d ∈ S) (he : e ∈ S) (hne : d ≠ e) :
    Disjoint (closedBall d.center d.radius) (closedBall e.center e.radius) := by
  rw [Set.disjoint_left]
  intro z hzd hze
  linarith only [h.2 d hd e he hne,(h.1 d hd).2.1,(h.1 e he).2.1,
    mem_closedBall.mp hzd,mem_closedBall.mp hze,dist_comm z d.center,dist_triangle d.center z e.center]

variable {X P U : Type} [NormedAddCommGroup X] [NormedSpace ℝ X]
  [NormedAddCommGroup P] [NormedSpace ℝ P] [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P]
  [NormedAddCommGroup U] [NormedSpace ℝ U] [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U]
  (D : DiskSystem X P U)

/-- Restrictions and boundary traces of the isolated-disk scattering fields. -/
structure DiskFields (D : DiskSystem X P U) (a : ℝ) where
  localValue : U →ₗ[ℝ] (ℂ → ℂ)
  centralValue : P →ₗ[ℝ] (ℂ → ℂ)
  central_ext : ∀ f g, (∀ x ∈ closedBall (0:ℂ) D.L, centralValue f x = centralValue g x) → f=g
  outgoingInput : X → ℂ → ℂ
  plane_local : ∀ y q, ‖q‖ ≤ 1 → localValue (D.incident y) q = incidentPhase a (y+q)
  launch_local : ∀ c y, 2*D.L+3 ≤ ‖y‖ → ∀ q, ‖q‖ ≤ 1 → localValue (D.launch y c) q = outgoingInput c (y+q)
  scatter : Disk → U → ℂ → ℂ
  own_wall : ∀ d : Disk, 0 < d.radius → d.radius < 1 → ∀ f x, dist x d.center = d.radius →
    scatter d f x = -localValue f (x-d.center)
  transfer : ∀ d : Disk, 0 < d.radius → d.radius < 1 → ∀ y, 3 ≤ dist d.center y →
    ∀ f q, ‖q‖ ≤ 1 → localValue ((D.localAt y).emit d f) q = scatter d f (y+q)
  central : ∀ d : Disk, 0 < d.radius → d.radius < 1 → 2*D.L+3 ≤ ‖d.center‖ →
    ∀ f x, x ∈ closedBall (0:ℂ) D.L → centralValue (D.central.emit d f) x = scatter d f x

/-- Optional identification with a previously specified solution of the
global obstacle problem, via exterior uniqueness. -/
structure Physics (D : DiskSystem X P U) (a : ℝ) (plane : P)
    (background : Configuration D.L → P) (returned : Configuration D.L → X → P) extends DiskFields D a where
  exterior : Configuration D.L → Submodule ℝ (ℂ → ℂ)
  single_exterior : ∀ S, ∀ d ∈ S.val, ∀ f, scatter d f ∈ exterior S
  correction : Configuration D.L → (ℂ → ℂ) → ℂ → ℂ
  unique : ∀ S inc field, field ∈ exterior S →
    (∀ d ∈ S.val, ∀ x, dist x d.center = d.radius → field x = -inc x) →
    ∀ x ∈ closedBall (0:ℂ) D.L, correction S inc x = field x
  background_trace : ∀ S x, x ∈ closedBall (0:ℂ) D.L →
    centralValue (background S) x = centralValue plane x + correction S (incidentPhase a) x
  returned_trace : ∀ S c x, x ∈ closedBall (0:ℂ) D.L →
    centralValue (returned S c) x = correction S (outgoingInput c) x

variable {plane : P} {background : Configuration D.L → P} {returned : Configuration D.L → X → P}
  (phys : Physics D a plane background returned)


def summed {m : ℕ} (scatter : Disk → U → ℂ → ℂ) (n : Fin m → ℕ) (u : ∀ s, Fin (n s) → U) : ℂ → ℂ := by
  classical
  exact ∑ s, ∑ j ∈ Finset.univ.filter (fun j : Fin (n s) => g (θ a (n s) j) ≠ 0),
    scatter (v.site m (n s) j) (u s j)

def fieldSpan (scatter : Disk → U → ℂ → ℂ) (S : Finset Disk) :=
  Submodule.span ℝ {w | ∃ d ∈ S, ∃ f, scatter d f = w}

omit [NormedAddCommGroup U] [NormedSpace ℝ U] [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U] in
theorem summed_mem {m : ℕ} (scatter : Disk → U → ℂ → ℂ) (n : Fin m → ℕ) (u : ∀ s, Fin (n s) → U) :
    summed v scatter n u ∈ fieldSpan scatter (v.disks m n) := by
  classical
  apply Submodule.sum_mem
  intro s _
  apply Submodule.sum_mem
  intro j hj
  exact Submodule.subset_span ⟨_,(v.mem_disks n _).mpr ⟨s,j,(Finset.mem_filter.mp hj).2,rfl⟩,_,rfl⟩

omit [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P]
  [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U] in
theorem DiskFields.sum_identity (phys : DiskFields D a) {m : ℕ} (hm : 0 < m) (hκ : κ ≠ 0) (n : Fin m → ℕ) (mono : StrictMono n)
    (good : ∀ s, 2*D.L+3 ≤ (n s:ℝ)) (pair : ∀ s r, s < r → v.compatible (n s) (n r))
    (inc : ℂ → ℂ) (f u : ∀ s, Fin (n s) → U)
    (data : ∀ s j q, ‖q‖ ≤ 1 → phys.localValue (f s j) q = inc (v.center (n s) j + q))
    (sol : f + OneWave.Array.interaction (fun s r => D.block v m (n s) (n r)) u = u) :
    (∀ d ∈ v.disks m n, ∀ x, dist x d.center = d.radius → summed v phys.scatter n u x = -inc x) ∧
    ∀ x ∈ closedBall (0:ℂ) D.L, summed v phys.scatter n u x =
      phys.centralValue (∑ s, D.centerMap v m (n s) (u s)) x := by
  classical
  let S : Configuration D.L := ⟨v.disks m n,v.valid hm hκ n good pair⟩
  let disk (s : Fin m) (j : Fin (n s)) := v.site m (n s) j
  let active (s : Fin m) (j : Fin (n s)) := g (θ a (n s) j) ≠ 0
  let wave (s : Fin m) (j : Fin (n s)) := phys.scatter (disk s j) (u s j)
  let total := ∑ s, ∑ j ∈ Finset.univ.filter (active s), wave s j
  have member (s : Fin m) (j : Fin (n s)) (hj : active s j) : disk s j ∈ S.val :=
    (v.mem_disks n _).mpr ⟨s,j,hj,rfl⟩
  have wall (d : Disk) (hd : d ∈ S.val) (x : ℂ) (hx : dist x d.center = d.radius) : total x = -inc x := by
    obtain ⟨b,i,hi,rfl⟩ := (v.mem_disks n _).mp hd
    let y := v.center (n b) i
    let q := x-y
    have hq : ‖q‖ ≤ 1 := by
      change ‖x-(disk b i).center‖ ≤ 1
      rw [← dist_eq_norm,hx]; exact (S.property.1 _ hd).2.1.le
    have yq : y+q=x := by dsimp [q]; abel
    let keep (r : Fin m) (j : Fin (n r)) := active r j ∧ (n b ≠ n r ∨ i.val ≠ j.val)
    let val (r : Fin m) (j : Fin (n r)) :=
      phys.localValue ((D.localAt y).emit (disk r j) (u r j)) q
    have single (r : Fin m) (j : Fin (n r)) :
        (if active r j then wave r j x else 0) = (if keep r j then val r j else 0) +
          (if b = r ∧ i.val = j.val then -phys.localValue (u b i) q else 0) := by
      by_cases h : b=r ∧ i.val=j.val
      · obtain ⟨rfl,hij⟩ := h
        have e : i=j := Fin.ext hij
        subst j
        have ha : active b i := hi
        simp only [ha,if_true,keep,ne_eq,true_and,not_true_eq_false,or_self,if_false,
          and_self,zero_add]
        exact phys.own_wall _ (S.property.1 _ hd).1 (S.property.1 _ hd).2.1 _ _ hx
      · rw [if_neg h,add_zero]
        have ne : n b ≠ n r ∨ i.val ≠ j.val := by
          by_cases e : n b = n r
          · exact Or.inr fun e' => h ⟨mono.injective e,e'⟩
          · exact Or.inl e
        by_cases ha : active r j
        · rw [if_pos ha,if_pos ⟨ha,ne⟩]
          have valid := S.property.1 _ (member r j ha)
          have sep := v.separated_sites n pair b r i j (by simpa only [not_and_or] using h)
          have tr := phys.transfer (disk r j) valid.1 valid.2.1 y sep (u r j) q hq
          rw [yq] at tr
          exact tr.symm
        · simp [keep,ha]
    have all := Finset.sum_congr (s₁:=Finset.univ) rfl fun r _ => Finset.sum_congr (s₁:=Finset.univ) rfl fun j _ => single r j
    have diag : (∑ r, ∑ j : Fin (n r), if b = r ∧ i.val = j.val then -phys.localValue (u b i) q else 0) =
        -phys.localValue (u b i) q := by
      simp_rw [ite_and]
      simp [← Fin.ext_iff,Finset.sum_ite_irrel]
    simp_rw [Finset.sum_add_distrib] at all
    rw [diag] at all
    have result := congrArg (fun t : ∀ r, Fin (n r) → U => phys.localValue (t b i) q) sol
    change phys.localValue (f b i + OneWave.Array.interaction (fun s r => D.block v m (n s) (n r)) u b i) q = _ at result
    simp only [map_add,Pi.add_apply,OneWave.Array.interaction_apply,Finset.sum_apply,DiskSystem.block,
      ContinuousLinearMap.pi_apply,DiskSystem.row,collectSites_apply,map_sum,Finset.sum_filter,
      apply_ite phys.localValue,ite_apply,map_zero,Pi.zero_apply] at result
    rw [data b i q hq,yq] at result
    change inc x + ∑ r, ∑ j : Fin (n r), (if keep r j then val r j else 0) = _ at result
    change (∑ s, ∑ j ∈ Finset.univ.filter (active s), wave s j) x = _
    simp only [Finset.sum_apply,Finset.sum_filter,ite_apply,Pi.zero_apply]
    rw [all]
    linear_combination result
  refine ⟨wall,?_⟩
  intro x hx
  change total x = _
  simp only [total,Finset.sum_apply,map_sum,DiskSystem.centerMap,collectSites_apply]
  apply Finset.sum_congr rfl
  intro s _
  apply Finset.sum_congr rfl
  intro j hj
  have hd := S.property.1 _ (member s j (Finset.mem_filter.mp hj).2)
  exact (phys.central _ hd.1 hd.2.1 hd.2.2 _ _ hx).symm

omit [NormedSpace ℂ P] [IsScalarTower ℝ ℂ P] [CompleteSpace P]
  [NormedSpace ℂ U] [IsScalarTower ℝ ℂ U] [CompleteSpace U] in
theorem Physics.reconstruction {m : ℕ} (hm : 0 < m) (hκ : κ ≠ 0) (n : Fin m → ℕ) (mono : StrictMono n)
    (good : ∀ s, 2*D.L+3 ≤ (n s:ℝ)) (pair : ∀ s r, s < r → v.compatible (n s) (n r))
    (inc : ℂ → ℂ) (f u : ∀ s, Fin (n s) → U)
    (data : ∀ s j q, ‖q‖ ≤ 1 → phys.localValue (f s j) q = inc (v.center (n s) j + q))
    (sol : f + OneWave.Array.interaction (fun s r => D.block v m (n s) (n r)) u = u) :
    let S : Configuration D.L := ⟨v.disks m n,v.valid hm hκ n good pair⟩
    ∀ x ∈ closedBall (0:ℂ) D.L, phys.correction S inc x =
      phys.centralValue (∑ s, D.centerMap v m (n s) (u s)) x := by
  classical
  let S : Configuration D.L := ⟨v.disks m n,v.valid hm hκ n good pair⟩
  obtain ⟨wall,central⟩ := phys.toDiskFields.sum_identity v D hm hκ n mono good pair inc f u data sol
  have ext : summed v phys.scatter n u ∈ phys.exterior S := by
    apply (show fieldSpan phys.scatter S.val ≤ phys.exterior S from ?_) (summed_mem v phys.scatter n u)
    apply Submodule.span_le.mpr
    rintro _ ⟨d,hd,w,rfl⟩
    exact phys.single_exterior S d hd w
  change ∀ x ∈ closedBall (0:ℂ) D.L, phys.correction S inc x = _
  intro x hx
  exact (phys.unique S inc _ ext wall x hx).trans (central x hx)

include phys in
/-- The target can be approximated by actual plane backgrounds with
simultaneously small return norm, using finite sets of geometrically valid
disjoint disks. The remaining physical inputs concern individual disks and
uniqueness for their common exterior. -/
theorem Physics.arrayFamily (hκ : κ ≠ 0) {amp : ℝ → ℂ}
    (hplane : plane = D.central.kernel a) {mode : ℝ → ℂ} (hmode : Continuous mode)
    {target : P} (targetMode : target = ⨍ t in Icc a (a+2*π), mode t • D.central.kernel t)
    (scalar : ScalarExpansion amp) (centralExp : D.central.Expansion a κ D.incident amp)
    (localExp : ∀ z, (D.localAt z).Expansion a κ D.incident amp)
    (densityDecay : ∀ g, Density.SupportedInside a (a+2*π) g → ∀ ε > 0, ∃ R : ℝ, ∀ z : ℂ,
      R < ‖z‖ → ‖⨍ t in Icc a (a+2*π), g t • (D.localAt z).kernel t‖ < ε) :
    Realization.ArrayFamily plane target background returned := by
  apply D.buildFamily hκ hplane hmode targetMode scalar centralExp localExp densityDecay
  intro g v m hm n mono good pair _
  let S : Configuration D.L := ⟨v.disks m n,v.valid hm hκ n good pair⟩
  refine ⟨S,?_,?_⟩
  · intro u sol
    have eq := phys.reconstruction v D hm hκ n mono good pair _ _ u
      (fun s j q hq => phys.plane_local (v.center (n s) j) q hq) sol
    apply phys.central_ext
    intro x hx
    rw [phys.background_trace S x hx,map_add,Pi.add_apply,eq x hx]
  · intro c u sol
    have eq := phys.reconstruction v D hm hκ n mono good pair _ _ u
      (fun s j q hq => phys.launch_local c (v.center (n s) j)
        (by rw [v.norm_center]; exact (good s).trans (le_add_of_nonneg_right (v.shift_nonneg ..))) q hq) sol
    apply phys.central_ext
    intro x hx
    rw [phys.returned_trace S c x hx,eq x hx]

end
end OneWave.DiskGeometry
