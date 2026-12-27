import ProjectiveLocalization
import WaveOpenObstacle

/-! # Recovering inclusion from energy comparisons with finite losses

Volume norms and far-field forms are compared up to a positive constant
on kernels of finite-dimensional linear maps. Such comparisons compose.
-/

open Set Metric
noncomputable section
namespace Schiffer.Projective
variable {H Y : Type*} [NormedAddCommGroup H] [NormedSpace ℂ H]
    [NormedAddCommGroup Y] [NormedSpace ℂ Y]

def Below (P Q : H → ℝ) : Prop :=
  ∃ (m : ℕ) (L : H →ₗ[ℂ] (Fin m → ℂ)) (c : ℝ), 0 < c ∧
    ∀ g, L g = 0 → P g ≤ c * Q g

variable {P Q W : H → ℝ}

theorem Below.of_all {c : ℝ} (hc : 0 < c) (h : ∀ g, P g ≤ c * Q g) : Below P Q :=
  ⟨0,0,c,hc,fun g _ => h g⟩

theorem Below.trans (a : Below P Q) (b : Below Q W) : Below P W := by
  obtain ⟨m,L,c,hc,h⟩ := a
  obtain ⟨n,M,d,hd,k⟩ := b
  let e := (Module.finBasis ℂ ((Fin m → ℂ) × (Fin n → ℂ))).equivFun
  refine ⟨_,e.toLinearMap.comp (L.prod M),c*d,mul_pos hc hd,?_⟩
  intro g zero
  have both : (L g,M g) = (0,0) := e.map_eq_zero_iff.mp zero
  rw [mul_assoc]
  exact (h g (congrArg Prod.fst both)).trans
    (mul_le_mul_of_nonneg_left (k g (congrArg Prod.snd both)) hc.le)

variable {R : Set ℂ → H →L[ℂ] Y} {D E : Set ℂ}

/-- For Herglotz waves this is the squared H¹ norm in D. Use one
ambient target space for the restrictions of the value and gradient. -/
def volumeForm (R : Set ℂ → H →L[ℂ] Y) (D : Set ℂ) (g : H) : ℝ := ‖R D g‖^2

/-- Approximation for a ball outside one fixed obstacle. No assumption
relates the far-field operators of different obstacles. -/
structure VolumeData (R : Set ℂ → H →L[ℂ] Y) (D : Set ℂ) : Prop where
  restrict : ∀ V ⊆ D, ∀ g, ‖R V g‖ ≤ ‖R D g‖
  approximate : ∀ (x : ℂ) (r : ℝ), 0 < r → closedBall x r ⊆ (closure D)ᶜ →
    ∃ Z : Submodule ℂ Y, ¬ FiniteDimensional ℂ Z ∧
      ∀ z ∈ Z, (z,(0:Y)) ∈ closure (range fun g => (R (ball x r) g,R D g))

theorem VolumeData.below (d : VolumeData R D) (sub : E ⊆ D) :
    Below (volumeForm R E) (volumeForm R D) := by
  refine Below.of_all one_pos fun g => ?_
  rw [one_mul]
  exact pow_le_pow_left₀ (norm_nonneg _) (d.restrict _ sub g) 2

theorem volume_inclusion (d : OpenObstacle D) (e : OpenObstacle E)
    (hD : VolumeData R D) (hE : VolumeData R E) (h : Below (volumeForm R D) (volumeForm R E)) :
    D ⊆ E := by
  by_contra bad
  have outside : ¬ D ⊆ closure E := fun sub =>
    bad (e.regular ▸ d.isOpen.subset_interior_iff.mpr sub)
  obtain ⟨x,hx,nx⟩ := not_subset.mp outside
  have op := d.isOpen.inter (isClosed_closure (s:=E)).isOpen_compl
  obtain ⟨r,hr,fit⟩ := nhds_basis_closedBall.mem_iff.mp (op.mem_nhds
    (show x ∈ D ∩ (closure E)ᶜ from ⟨hx,nx⟩))
  obtain ⟨Z,dim,approx⟩ := hE.approximate x r hr (fun _ hx => (fit hx).2)
  have small : ball x r ⊆ D := fun _ hy => (fit (ball_subset_closedBall hy)).1
  obtain ⟨_,L,c,hc,le⟩ := (hD.below small).trans h
  obtain ⟨g,hg,gt⟩ := finite_constraint_localization (R (ball x r)) (R E) L Z dim approx
    (Real.sqrt c)
  have sq := pow_lt_pow_left₀ gt (mul_nonneg (Real.sqrt_nonneg _) (norm_nonneg _))
    (by decide : (2:ℕ) ≠ 0)
  rw [mul_pow,Real.sq_sqrt hc.le] at sq
  exact (le g hg).not_gt sq

/-- Any forms that control and are controlled by the respective volume
norms modulo finitely many constraints detect geometric inclusion. -/
theorem inclusion_iff (d : OpenObstacle D) (e : OpenObstacle E)
    (hD : VolumeData R D) (hE : VolumeData R E)
    (dlo : Below (volumeForm R D) P) (dup : Below P (volumeForm R D))
    (elo : Below (volumeForm R E) Q) (eup : Below Q (volumeForm R E)) :
    D ⊆ E ↔ Below P Q :=
  ⟨fun sub => (dup.trans (hE.below sub)).trans elo,
   fun h => volume_inclusion d e hD hE ((dlo.trans h).trans eup)⟩

end Schiffer.Projective
