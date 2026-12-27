import WaveTurnWall

/-! # A fixed obstacle separates incident directions and angular responses up to scale -/

open Set Metric Filter Topology InnerProductSpace
open scoped RealInnerProductSpace
noncomputable section

namespace Schiffer.Wave
open private weighted_wall from OneWaveSources

private theorem proportional_on_wall {k : ℝ} {J : Set ℂ} {u v A B : ℂ → ℂ}
    (pos : 0 < k) (compact : IsCompact J) (conn : IsPreconnected Jᶜ)
    (hu : Radiates k J u A) (hv : Radiates k J v B) (c : ℂ)
    (pat : ∀ x ∈ sphere (0:ℂ) 1, A x = c * B x) :
    ∀ x ∈ frontier J, u x = c * v x := by
  let g (x : ℂ) := c * v x
  have near : u =ᶠ[cocompact ℂ] g := by
    simpa only [one_mul] using hu.compare hv pos compact compact 1 c
      (fun x hx => by simpa only [one_mul] using pat x hx)
  obtain ⟨K,hK,equal⟩ := mem_cocompact.mp near
  obtain ⟨y,hy⟩ := nonempty_compl.mpr (hK.union compact).ne_univ
  have localEq : u =ᶠ[𝓝 y] g := by
    filter_upwards [(hK.union compact).isClosed.isOpen_compl.mem_nhds hy] with x hx
    exact equal (fun h => hx (Or.inl h))
  have all := hu.analytic.eqOn_of_preconnected_of_eventuallyEq
    (g:=g) (fun x hx => analyticAt_const.mul (hv.analytic x hx))
    conn (show y ∈ Jᶜ from fun h => hy (Or.inr h)) localEq
  intro x hx
  exact all.closure hu.continuous (continuous_const.mul hv.continuous)
    ((frontier_eq_closure_inter_closure (s:=J) ▸ hx).2)

/-- On a fixed obstacle with interior, a proportional far pattern at the
same frequency determines both the incident direction and the scale. -/
theorem Solves.projective_direction {p r : Wave ℂ} {J : Set ℂ} {u v : ℂ → ℂ}
    (sol : p.Solves J u) (other : r.Solves J v)
    (compact : IsCompact J) (material : (interior J).Nonempty) (conn : IsPreconnected Jᶜ)
    (hk : r.k = p.k) (c : ℂ) (pat : ∀ x ∈ sphere (0:ℂ) 1, p.F x = c * r.F x) :
    r.d = p.d ∧ c = 1 := by
  have hr : Radiates p.k J (r.scattered v) r.F := hk ▸ other.radiates
  have wall := proportional_on_wall p.positive compact conn sol.radiates hr c pat
  obtain ⟨dir,scale⟩ := weighted_wall (r:=p) (s:=r) compact material hk 1 c one_ne_zero (by
    intro x hx
    have mem := compact.isClosed.frontier_subset hx
    simpa only [scattered,sol.zero x mem,other.zero x mem,zero_sub,mul_neg,neg_inj,one_mul]
      using wall x hx)
  exact ⟨dir,scale.symm⟩

/-- The angular far response of this obstacle is independent of its original
far pattern up to every complex scale, including zero. -/
theorem Solves.turn_not_proportional {p : Wave ℂ} {J : Set ℂ} {u A : ℂ → ℂ}
    (sol : p.Solves J u) (tr : p.TurnTrace J A) (compact : IsCompact J)
    (material : (interior J).Nonempty) (conn : IsPreconnected Jᶜ) (c : ℂ) :
    ¬ (∀ x ∈ sphere (0:ℂ) 1, A x = c * p.F x) := by
  intro pat
  obtain ⟨f,hf,rad⟩ := tr
  have wall := proportional_on_wall p.positive compact conn rad sol.radiates c pat
  let z := Complex.I * p.d
  have unit : ‖z‖ = 1 := by simp [z,p.unit]
  have nz : z ≠ 0 := norm_ne_zero_iff.mp (unit.trans_ne one_ne_zero)
  have ik : Complex.I * (p.k:ℂ) ≠ 0 := mul_ne_zero Complex.I_ne_zero
    (Complex.ofReal_ne_zero.mpr p.positive.ne')
  have coord (x : ℂ) (hx : x ∈ frontier J) : Complex.I * (p.k:ℂ) * (⟪x,z⟫_ℝ:ℂ) = c := by
    apply mul_right_cancel₀ (show p.plane x ≠ 0 from Complex.exp_ne_zero _)
    have mem := compact.isClosed.frontier_subset hx
    simpa only [Pi.sub_apply,scattered,hf.zero x mem,sol.zero x mem,zero_sub,mul_neg,neg_inj,
      turnPlane,z] using wall x hx
  obtain ⟨y,hy⟩ := nonempty_frontier_iff.mpr ⟨material.mono interior_subset,compact.ne_univ⟩
  let r : Wave ℂ := ⟨p.k,p.positive,z,unit,p.F⟩
  let s : Wave ℂ := ⟨p.k,p.positive,-z,by rw [norm_neg,unit],p.F⟩
  have diff : s.d ≠ r.d := by
    change -z ≠ z
    intro eq
    have hit : (2:ℂ) * z = 0 := by linear_combination -eq
    exact mul_ne_zero two_ne_zero nz hit
  have vanishes := two_planes_wall_zero (p:=r) (r:=s) compact material rfl diff
    (s.plane y) (-r.plane y) (by
      intro x hx
      have same : ⟪x,z⟫_ℝ = ⟪y,z⟫_ℝ :=
        Complex.ofReal_injective (mul_left_cancel₀ ik ((coord x hx).trans (coord y hy).symm))
      simp only [Wave.plane,r,s,inner_neg_right,same]
      ring)
  exact Complex.exp_ne_zero _ vanishes.1

end Schiffer.Wave
