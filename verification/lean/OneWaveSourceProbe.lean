import OneWaveProbe
import Mathlib.Analysis.Analytic.OfScalars
import Mathlib.Analysis.Analytic.IteratedFDeriv
import Mathlib.Analysis.Normed.Group.Quotient
import Mathlib.Analysis.Complex.CauchyIntegral

/-!
# Analytic dependence of the monopole on its source position

On a disk separated from the source, the squared source distance is a
polynomial in the source coordinates with values in the sup-norm algebra.
Scaling its range into the unit disk allows the scalar Hankel Taylor series
to be evaluated in that algebra.
-/

open Set Filter Metric Topology
open scoped NNReal ENNReal
noncomputable section

namespace OneWave.Observation
open DiskGeometry

/-- A translated source outside the closed observation disk is a classical
Helmholtz field on a neighborhood of that entire disk. -/
theorem source_near (L : ℝ) (c y : ℂ) (hy : L < ‖y-c‖) :
    HelmholtzNear (closedBall 0 L) (fun w => Hankel.realH 0 ‖y-(c+w)‖) := by
  have hi : HelmholtzNear ({(0:ℂ)}ᶜ) (signedCylindrical Hankel.H 0) :=
    ⟨_,isClosed_singleton.isOpen_compl,Subset.rfl,fun _ hz => Hankel.outgoing.signed_analytic 0 hz,
      fun _ hz => Hankel.outgoing.signed_pde 0 hz⟩
  have he : (fun w => Hankel.realH 0 ‖y-(c+w)‖) =
      (fun w => signedCylindrical Hankel.H 0 ((c-y)+w)) := by
    funext w
    change _ = cylindrical Hankel.H 0 ((c-y)+w)
    rw [show (c-y)+w = -(y-(c+w)) by ring]
    simp [Hankel.realH,cylindrical,norm_sub_rev]
  rw [he]
  apply (hi.translate (c-y)).mono
  intro w hw
  change (c-y)+w ≠ 0
  intro h
  have he : y-c = w := by linear_combination -h
  exact hy.not_ge (he ▸ mem_closedBall_zero_iff.mp hw)

/-- Regular field of a point source on the open region of separated sources. -/
def sourceField (L : ℝ) (c y : ℂ) : Regular L :=
  if h : L < ‖y-c‖ then Regular.ofField _ (source_near L c y h) else 0

theorem sourceField_apply {L : ℝ} {c y : ℂ} (hy : L < ‖y-c‖) (w : DiskDomain L) :
    (sourceField L c y).1 w = Hankel.realH 0 ‖y-(c+w)‖ := by
  simp [sourceField,dif_pos hy,Regular.ofField]

/-- A scalar function holomorphic in the open unit disk can be applied
analytically to continuous functions in its open sup-norm unit ball. -/
private theorem lift_scalar {K : Type*} [TopologicalSpace K] [CompactSpace K] [Nonempty K]
    {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g (ball 0 1)) (s : C(K,ℂ)) (hs : ‖s‖ < 1) :
    ∃ G : C(K,ℂ) → C(K,ℂ), AnalyticAt ℂ G s ∧
      ∀ᶠ t in 𝓝 s, ∀ w, G t w = g (t w) := by
  obtain ⟨r,hsr,hr⟩ := exists_between hs
  have hr₀ := (norm_nonneg s).trans_lt hsr
  let R : ℝ≥0 := ⟨r,hr₀.le⟩
  have hdr : DifferentiableOn ℂ g (closedBall 0 (R:ℝ)) :=
    hg.mono (closedBall_subset_ball hr)
  let p := cauchyPowerSeries g 0 r
  have hp : HasFPowerSeriesOnBall g p 0 R := hdr.hasFPowerSeriesOnBall hr₀
  let q := FormalMultilinearSeries.ofScalars C(K,ℂ) p.coeff
  have hrad : (R:ℝ≥0∞) ≤ q.radius := hp.r_le.trans <|
    FormalMultilinearSeries.radius_le_of_le (fun n => by simp [q])
  have hmem (t : C(K,ℂ)) (ht : ‖t‖ < r) : t ∈ EMetric.ball 0 q.radius :=
    lt_of_lt_of_le (show edist t 0 < (R:ℝ≥0∞) by
      simpa only [edist_zero_right,enorm_eq_nnnorm,ENNReal.coe_lt_coe] using ht) hrad
  have hq := q.hasFPowerSeriesOnBall (lt_of_lt_of_le (by exact_mod_cast hr₀ : 0 < (R:ℝ≥0∞)) hrad)
  refine ⟨q.sum,hq.analyticAt_of_mem (hmem _ hsr),?_⟩
  filter_upwards [continuous_norm.continuousAt.eventually_lt continuousAt_const hsr] with t ht
  intro w
  have he := (ContinuousMap.evalCLM ℂ w).hasSum (q.hasSum (hmem t ht))
  have hw : t w ∈ EMetric.ball 0 R := by
    rw [Metric.emetric_ball_nnreal,mem_ball_zero_iff]
    exact (t.norm_coe_le_norm w).trans_lt ht
  have hpw := hp.hasSum hw
  rw [zero_add] at hpw
  apply he.unique
  convert hpw using 1
  funext n
  simp [q,FormalMultilinearSeries.ofScalars_apply_eq,
    mul_comm]

private def distanceChart {L : ℝ} (c : ℂ) (j : ℝ) (y : ℂ) : C(DiskDomain L,ℂ) :=
  ⟨fun w => ((‖y-(c+w)‖^2 / j^2 - 1 : ℝ) : ℂ), by fun_prop⟩

private theorem distanceChart_analytic (L : ℝ) (c : ℂ) (j : ℝ) (y : ℂ) :
    AnalyticAt ℝ (distanceChart (L:=L) c j) y := by
  let K := DiskDomain L
  let d : C(K,ℂ) := ⟨fun w => c+w,by fun_prop⟩
  let constL : ℂ →L[ℝ] C(K,ℂ) := ContinuousLinearMap.const ℝ K
  let cc : C(K,ℂ) →L[ℝ] C(K,ℂ) := Complex.conjCLE.toContinuousLinearMap.compLeftContinuous ℝ K
  let D := fun z => constL z - d
  have hd : AnalyticAt ℝ D y := (constL.analyticAt y).sub analyticAt_const
  have h := ((hd.mul ((cc.analyticAt _).comp hd)).mul
    (analyticAt_const (v:=ContinuousMap.const K (((j:ℂ)^2)⁻¹)))).sub (analyticAt_const (v:=(1:C(K,ℂ))))
  convert h using 1
  funext z
  ext w
  change ((‖z-(c+w)‖^2/j^2 - 1 : ℝ):ℂ) = (z-(c+w)) * (starRingEnd ℂ (z-(c+w))) * _ - 1
  push_cast
  rw [Complex.mul_conj,Complex.normSq_eq_norm_sq]
  simp [div_eq_mul_inv]

/-- Real analyticity of the separated point-source field in the continuous-map
sup norm on the closed disk. -/
theorem sourceField_analytic_sup {L : ℝ} {c y : ℂ} (hy : L < ‖y-c‖) :
    AnalyticAt ℝ (fun z => (sourceField L c z).1) y := by
  by_cases hL : 0 ≤ L
  · letI : Nonempty (DiskDomain L) := ⟨⟨0,mem_closedBall_self hL⟩⟩
    let j := ‖y-c‖ + L + 1
    have hj : 0 < j := by dsimp [j]; positivity
    let g := fun s : ℂ => Hankel.H 0 ((j:ℂ)*(1+s)^(2⁻¹:ℂ))
    have hg : DifferentiableOn ℂ g (ball 0 1) := by
      intro s hs
      have hs' := mem_ball_zero_iff.mp hs
      have hp : 0 < (1+s).re := by
        simp only [Complex.add_re,Complex.one_re]
        linarith [(abs_le.mp (Complex.abs_re_le_norm s)).1]
      have hq : 0 < ((j:ℂ)*(1+s)^(2⁻¹:ℂ)).re := by
        rw [Complex.re_ofReal_mul,Complex.cpow_inv_two_re]
        exact mul_pos hj (Real.sqrt_pos.2 (by linarith [norm_nonneg (1+s)]))
      exact ((Hankel.analytic 0 _ hq).differentiableAt.comp s
        (((differentiableAt_const (1:ℂ)).add differentiableAt_id).cpow_const
          (Complex.mem_slitPlane_iff.mpr (.inl hp)) |>.const_mul (j:ℂ))).differentiableWithinAt
    let S := distanceChart (L:=L) c j
    have hS : ‖S y‖ < 1 := by
      apply (ContinuousMap.norm_lt_iff _ zero_lt_one).mpr
      intro w
      have hw := mem_closedBall_zero_iff.mp w.property
      have hne : y-(c+w) ≠ 0 := by
        intro h
        have he : y-c = w := by linear_combination h
        exact hy.not_ge (he ▸ hw)
      have hupper : ‖y-(c+w)‖ < j := calc
        _ = ‖(y-c)-(w:ℂ)‖ := by congr 1; ring
        _ ≤ _ := norm_sub_le _ _
        _ < j := by dsimp only [j]; linarith
      change ‖((‖y-(c+w)‖^2/j^2-1 : ℝ):ℂ)‖ < 1
      rw [Complex.norm_real,Real.norm_eq_abs,abs_lt]
      constructor
      · linarith [div_pos (sq_pos_of_pos (norm_pos_iff.mpr hne)) (sq_pos_of_pos hj)]
      · have h := (div_lt_one (sq_pos_of_pos hj)).mpr
            (sq_lt_sq' (by linarith [norm_nonneg (y-(c+w))]) hupper)
        linarith
    obtain ⟨G,hG,he⟩ := lift_scalar hg _ hS
    have hs := distanceChart_analytic L c j y
    apply ((hG.restrictScalars (𝕜:=ℝ)).comp hs).congr
    have hsep := (continuous_const (y:=L)).continuousAt.eventually_lt
      ((continuous_id.sub (continuous_const (y:=c))).norm.continuousAt) hy
    filter_upwards [hsep,hs.continuousAt.eventually he] with z hz h
    ext w
    change L < ‖z-c‖ at hz
    rw [sourceField_apply hz]
    symm
    change _ = G (S z) w
    rw [h w]
    apply congrArg (Hankel.H 0)
    change (‖z-(c+w)‖:ℂ) = (j:ℂ)*(1+((‖z-(c+w)‖^2/j^2-1:ℝ):ℂ))^(2⁻¹:ℂ)
    push_cast
    rw [add_sub_cancel,← div_pow]
    rw [Complex.sq_cpow_two_inv]
    · field_simp [Complex.ofReal_ne_zero.mpr hj.ne']
    · rw [← Complex.ofReal_div,Complex.ofReal_re]
      exact div_pos (norm_pos_iff.mpr (fun heq => hz.not_ge
        (show ‖z-c‖ ≤ L by
          rw [show z-c=(w:ℂ) by linear_combination heq]
          exact mem_closedBall_zero_iff.mp w.property))) hj
  · haveI : IsEmpty (DiskDomain L) := ⟨fun w => hL ((norm_nonneg (w:ℂ)).trans (mem_closedBall_zero_iff.mp w.property))⟩
    exact (analyticAt_const (v:=(0:C(DiskDomain L,ℂ)))).congr
      (Eventually.of_forall fun _ => Subsingleton.elim _ _)


/-- A map into a closed real subspace inherits ambient analyticity. The
normalized iterated derivatives give Taylor coefficients in the subspace
and have the same diagonal values as the ambient Taylor series. -/
private theorem analyticAt_closed_subspace {E B : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [NormedAddCommGroup B] [NormedSpace ℝ B] [CompleteSpace B]
    (S : Submodule ℝ B) [IsClosed (S : Set B)] (f : E → S) (x : E)
    (hf : AnalyticAt ℝ (fun y => (f y : B)) x) : AnalyticAt ℝ f x := by
  classical
  let g := fun y => (f y : B)
  let Q : B →L[ℝ] B ⧸ S := S.mkQ.mkContinuous 1 fun v => by
    simpa using Submodule.Quotient.norm_mk_le S v
  have hQ : Q ∘ g = fun _ => 0 := funext fun y => (Submodule.Quotient.mk_eq_zero S).mpr (f y).property
  let D (n : ℕ) := iteratedFDeriv ℝ n g x
  have hD (n : ℕ) (v : Fin n → E) : D n v ∈ S := by
    apply (Submodule.Quotient.mk_eq_zero S).mp
    change Q (D n v) = 0
    have h := Q.iteratedFDeriv_comp_left (i:=n) (hf.contDiffAt (n:=n)) le_rfl
    rw [hQ,iteratedFDeriv_zero_fun] at h
    exact (DFunLike.congr_fun h v).symm
  obtain ⟨p,r,hp⟩ := hf
  let q : FormalMultilinearSeries ℝ E S :=
    fun n => (n.factorial : ℝ)⁻¹ • (D n).codRestrict S (hD n)
  have hv (n : ℕ) (v : Fin n → E) :
      (q n v : B) = (n.factorial : ℝ)⁻¹ •
        ∑ σ : Equiv.Perm (Fin n), p n (fun i => v (σ i)) := by
    change (n.factorial : ℝ)⁻¹ • (D n v) = _
    rw [show D n v = _ from hp.iteratedFDeriv_eq_sum_of_completeSpace v]
  have hbound (n : ℕ) : ‖q n‖ ≤ ‖p n‖ := by
    apply ContinuousMultilinearMap.opNorm_le_bound (norm_nonneg _)
    intro v
    change ‖(q n v : B)‖ ≤ _
    rw [hv,norm_smul,Real.norm_of_nonneg (by positivity)]
    apply (inv_mul_le_iff₀ (by positivity : (0:ℝ) < n.factorial)).mpr
    calc
      _ ≤ ∑ σ : Equiv.Perm (Fin n), ‖p n (fun i => v (σ i))‖ := norm_sum_le _ _
      _ ≤ ∑ _ : Equiv.Perm (Fin n), ‖p n‖ * ∏ i, ‖v i‖ := by
        apply Finset.sum_le_sum
        intro σ _
        exact ((p n).le_opNorm _).trans_eq (by rw [Equiv.prod_comp σ (fun i => ‖v i‖)])
      _ = _ := by simp [Fintype.card_perm]
  have hdiag (n : ℕ) (v : E) : (q n (fun _ => v) : B) = p n (fun _ => v) := by
    rw [hv]
    simp [← Nat.cast_smul_eq_nsmul ℝ,smul_smul,Fintype.card_perm,Nat.factorial_ne_zero]
  refine ⟨q,r,⟨hp.r_le.trans (FormalMultilinearSeries.radius_le_of_le hbound),hp.r_pos,?_⟩⟩
  intro v hv
  apply tendsto_subtype_rng.mpr
  simpa only [Function.comp_def,Submodule.coe_sum,hdiag] using hp.hasSum hv

/-- Real analyticity of the source family with values in the regular-wave
Banach space itself. In particular bounded responses on regular incident
fields preserve analyticity in the source position. -/
theorem sourceField_analytic {L : ℝ} {c y : ℂ} (hy : L < ‖y-c‖) :
    AnalyticAt ℝ (sourceField L c) y := by
  let S := (classicalWaves L).topologicalClosure.restrictScalars ℝ
  letI : IsClosed (S : Set C(DiskDomain L,ℂ)) := (classicalWaves L).isClosed_topologicalClosure
  exact analyticAt_closed_subspace S (sourceField L c) y (sourceField_analytic_sup hy)

/-- On the region used by the disk probe the extended source field is the
existing point-source readout. -/
theorem point_eq_sourceField {L : ℝ} {c y : ℂ} (hy : L < ‖y-c‖) (hfar : Far L c y) :
    point L c y = sourceField L c y := by
  apply Observation.ext
  intro w hw
  rw [point,dif_pos hfar,sample_value _ hw,Regular.value_on _ hw,sourceField_apply hy]
  simp [dist_eq_norm,norm_sub_rev]

/-- The existing point-source readout is analytic wherever its separation
inequality holds with a positive margin. -/
theorem point_analytic {L : ℝ} {c y : ℂ} (hy : L + 2 < ‖y-c‖) :
    AnalyticAt ℝ (point L c) y := by
  apply (sourceField_analytic (by linarith : L < ‖y-c‖)).congr
  filter_upwards [continuousAt_const.eventually_lt
    ((continuous_id.sub (continuous_const (y:=c))).norm.continuousAt) hy] with z hz
  change L + 2 < ‖z-c‖ at hz
  symm
  apply point_eq_sourceField (by linarith)
  intro w hw
  have h := dist_triangle z w c
  rw [dist_eq_norm z c,dist_comm z w] at h
  linarith [mem_closedBall.mp hw]

end OneWave.Observation
