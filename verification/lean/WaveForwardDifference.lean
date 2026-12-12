import WaveForwardScaled
import WavePlane

/-! # Far-pattern and radiation residuals for a common incident wave -/

open Set Filter Topology Metric MeasureTheory InnerProductSpace
open scoped ComplexConjugate
noncomputable section

namespace Schiffer.Forward

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

def phase (k : ℝ) (x : E) := Complex.exp (-((k*‖x‖:ℝ):ℂ)*Complex.I)

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] in
theorem phase_norm (k : ℝ) (x : E) : ‖phase k x‖=1 := by
  simpa only [phase,Complex.ofReal_neg] using Complex.norm_exp_ofReal_mul_I (-(k*‖x‖))

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] in
theorem phase_continuous (k : ℝ) : Continuous (phase (E:=E) k) := by unfold phase; fun_prop

omit [FiniteDimensional ℝ E] in
theorem compact_shell {P : E → Prop} (hp : ∀ᶠ x in cocompact E, P x) :
    ∀ᶠ r : ℝ in atTop, ∀ x ∈ shell E, P (r • x) := by
  obtain ⟨K,hK,h⟩ := mem_cocompact.mp hp
  obtain ⟨M,hM⟩ := hK.isBounded.exists_norm_le
  filter_upwards [eventually_gt_atTop (max M 0)] with r hr x hx
  apply h
  intro hk
  have hh : r≤‖r • x‖ := by
    rw [norm_smul,Real.norm_of_nonneg ((le_max_right M 0).trans hr.le)]
    exact le_mul_of_one_le_right ((le_max_right M 0).trans hr.le) hx.1
  exact ((le_max_left M 0).trans_lt hr).not_ge (hh.trans (hM _ hk))

open Wave
variable {p q : Wave E} {D : Set E} {u v : E → ℂ}

omit [FiniteDimensional ℝ E] in
private theorem planes (hk : p.k=q.k) (hd : p.d=q.d) : p.plane=q.plane := by
  ext x : 1
  simp [Wave.plane,hk,hd]

omit [FiniteDimensional ℝ E] in
theorem observed (hk : p.k=q.k) (hd : p.d=q.d) (hu : p.AtInfinity u) (hv : q.AtInfinity v) :
    TendstoUniformlyOn (fun r x ↦ phase p.k (r • x)*amplitude (u-v) r x)
      (fun x ↦ p.F (direction x)-q.F (direction x)) atTop (shell E) := by
  apply Metric.tendstoUniformlyOn_iff.mpr
  intro ε he
  have H := hu.pattern.sub hv.pattern
  rw [sub_zero] at H
  filter_upwards [compact_shell (H (ball_mem_nhds 0 he)),eventually_gt_atTop (0:ℝ)] with r h hr x hx
  have hh := h x hx
  rw [dist_comm,dist_eq_norm]
  change dist (p.farError u (r • x)-q.farError v (r • x)) 0<ε at hh
  rw [dist_zero_right] at hh
  convert hh using 2
  simp only [farError,phase,amplitude,scattered,planes hk hd,←hk,Pi.sub_apply,Complex.real_smul,
    direction_scale hr]
  ring

theorem radiated (hk : p.k=q.k) (hd : p.d=q.d) (hD : IsCompact D) (hu : p.Solves D u) (hv : q.Solves D v) :
    TendstoUniformlyOn (fun r x ↦ phase p.k (r • x)*(velocity (u-v) r x-Complex.I*p.k*amplitude (u-v) r x))
      (fun _ ↦ 0) atTop (shell E) := by
  have hf : u-v = p.scattered u-q.scattered v := by ext x : 1; simp [scattered,planes hk hd]
  apply Metric.tendstoUniformlyOn_iff.mpr
  intro ε he
  have H := hu.far.outgoing.sub hv.far.outgoing
  rw [sub_zero] at H
  filter_upwards [compact_shell (H (ball_mem_nhds 0 he)),compact_shell hD.compl_mem_cocompact] with r h hD' x hx
  have hh := h x hx
  have ext := hD' x hx
  have pu := (hu.analytic_scattered ext).differentiableAt
  have qv := (hv.analytic_scattered ext).differentiableAt
  change dist (p.sommerfeld u (r • x)-q.sommerfeld v (r • x)) 0<ε at hh
  rw [dist_zero_right] at hh
  rw [dist_zero_left,norm_mul,phase_norm,one_mul]
  convert hh using 2
  simp only [velocity,amplitude,hf,sommerfeld,Pi.sub_apply,fderiv_sub pu qv,ContinuousLinearMap.sub_apply,←hk,Complex.real_smul]
  simp only [scattered,planes hk hd]
  ring

theorem projected (hk : p.k=q.k) (hD : Solid D) (hu : p.Solves D u) (hv : q.Solves D v) (L : ℂ →L[ℝ] ℝ) :
    WeakEnergy.Field p.k Dᶜ (fun x ↦ L ((u-v) x)) := by
  have an := hu.analytic.sub hv.analytic
  refine ⟨hD.compact.isClosed.isOpen_compl,L.continuous.comp (hu.continuous.sub hv.continuous),
    fun x hx ↦ ((L.analyticAt _).comp (an x hx)).contDiffAt.contDiffWithinAt,?_,?_⟩
  · intro x hx
    change laplacian (L ∘ (u-v)) x=_
    rw [((an x hx).contDiffAt (n:=2)).laplacian_CLM_comp_left]
    have pu := (hu.analytic x hx).contDiffAt (n:=2)
    have qv := (hv.analytic x hx).contDiffAt (n:=2)
    have ne : laplacian (-v) x= -laplacian v x := by simpa using laplacian_smul (-1) qv
    have qn : ContDiffAt ℝ 2 (-v) x := qv.neg
    change L (laplacian (u-v) x)=_
    rw [sub_eq_add_neg,pu.laplacian_add qn,ne,hu.pde x hx,hv.pde x hx,←hk]
    simp only [map_add,map_neg,map_smul,smul_eq_mul,Pi.add_apply,Pi.neg_apply]
    ring
  · intro x hx
    have h : x ∈ D := not_not.mp hx
    simp [hu.zero x h,hv.zero x h]

end Schiffer.Forward
