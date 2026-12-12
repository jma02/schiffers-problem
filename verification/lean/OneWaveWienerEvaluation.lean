import OneWaveWienerCoefficients

/-! # Contractive point evaluations on the closed annulus -/

noncomputable section
open UniformSpace
open scoped BigOperators Topology

namespace OneWave.Wiener
variable (r : Radii) (z : ℂ)

theorem radius_zpow_le {t : ℝ} (ht : r.inner ≤ t ∧ t ≤ r.outer) (m : ℤ) :
    t^m ≤ weight r m := by
  cases m with
  | ofNat n =>
    apply le_max_of_le_right
    simpa using pow_le_pow_left₀ (r.positive.le.trans ht.1) ht.2 n
  | negSucc n =>
    apply le_max_of_le_left
    rw [zpow_negSucc,zpow_negSucc]
    exact (inv_le_inv₀ (pow_pos (r.positive.trans_le ht.1) _) (pow_pos r.positive _)).mpr
      (pow_le_pow_left₀ r.positive.le ht.1 _)

private def char (hn : z ≠ 0) : Multiplicative ℤ →* ℂ where
  toFun m := z ^ m.toAdd
  map_one' := zpow_zero _
  map_mul' m n := zpow_add₀ hn m.toAdd n.toAdd

variable (hz : r.inner ≤ ‖z‖ ∧ ‖z‖ ≤ r.outer)

private def evalPoly : Poly r →ₐ[ℂ] ℂ :=
  AddMonoidAlgebra.lift ℂ ℤ ℂ (char z (norm_pos_iff.mp (r.positive.trans_le hz.1)))

private theorem evalPoly_norm (p : Poly r) : ‖evalPoly r z hz p‖ ≤ ‖p‖ := by
  change ‖(terms r p).sum (fun m c => c * z ^ m)‖ ≤ _
  rw [poly_norm,Finsupp.sum,Finsupp.sum]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun m _ => ?_)
  rw [norm_mul,norm_zpow]
  exact mul_le_mul_of_nonneg_left (radius_zpow_le r hz m) (norm_nonneg _)

private def evalPolyL : Poly r →L[ℂ] ℂ :=
  (evalPoly r z hz).toLinearMap.mkContinuous 1 fun p => by
    simpa using evalPoly_norm r z hz p

/-- Evaluation is an algebra character at every point of the closed annulus. -/
def eval : A r →ₐ[ℂ] ℂ where
  __ := Completion.extensionHom (evalPoly r z hz).toRingHom (evalPolyL r z hz).continuous
  commutes' c := by
    change Completion.extensionHom (evalPoly r z hz).toRingHom (evalPolyL r z hz).continuous ((algebraMap ℂ (Poly r) c : Poly r) : A r) = _
    rw [Completion.extensionHom_coe]
    exact (evalPoly r z hz).commutes c

theorem eval_continuous : Continuous (eval r z hz) := Completion.continuous_extension

/-- The same character bundled with its continuity, for graph substitution. -/
def character : A r →A[ℂ] ℂ where
  __ := eval r z hz
  cont := eval_continuous r z hz

@[simp] theorem character_apply (f : A r) : character r z hz f = eval r z hz f := rfl

@[simp] theorem eval_monomial (m : ℤ) (c : ℂ) : eval r z hz (monomial r m c) = c * z^m := by
  change Completion.extensionHom (evalPoly r z hz).toRingHom (evalPolyL r z hz).continuous ((mono r m c : Poly r) : A r) = _
  rw [Completion.extensionHom_coe]
  exact AddMonoidAlgebra.lift_single _ _ _

theorem eval_norm_le (f : A r) : ‖eval r z hz f‖ ≤ ‖f‖ :=
  Completion.induction_on f (isClosed_le (eval_continuous r z hz).norm continuous_norm)
    fun p => by
      change ‖Completion.extensionHom (evalPoly r z hz).toRingHom (evalPolyL r z hz).continuous (p : A r)‖ ≤ ‖(p : A r)‖
      rw [Completion.extensionHom_coe,Completion.norm_coe]
      exact evalPoly_norm r z hz p

def evalL : A r →L[ℂ] ℂ :=
  (eval r z hz).toLinearMap.mkContinuous 1 fun f => by simpa using eval_norm_le r z hz f

theorem norm_evalL_le : ‖evalL r z hz‖ ≤ 1 :=
  (evalL r z hz).opNorm_le_bound zero_le_one fun f => by simpa using eval_norm_le r z hz f

theorem hasSum_eval (f : A r) :
    HasSum (fun m => coeff r f m * z ^ m) (eval r z hz f) := by
  have h := (evalL r z hz).hasSum (hasSum_monomial r f)
  exact h.congr_fun fun m => (eval_monomial r z hz m _).symm

theorem eval_eq_laurentValue (f : A r) :
    eval r z hz f = OneWave.Projection.laurentValue (coeff r f) z :=
  (hasSum_eval r z hz f).tsum_eq.symm

end OneWave.Wiener
