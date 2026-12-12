import OneWaveWiener

/-! # Coefficients and absolute convergence of annular Laurent series -/

noncomputable section
open Finsupp UniformSpace
open scoped BigOperators Topology

namespace OneWave.Wiener
variable (r : Radii)

abbrev Sequences := lp (fun _ : ℤ => ℂ) 1

private theorem poly_weighted_sum (p : Poly r) :
    HasSum (fun n => ‖(weight r n : ℂ) * terms r p n‖) ‖p‖ := by
  have h := hasSum_sum_of_ne_finset_zero (L := .unconditional _) (s := (terms r p).support)
    (f := fun n => ‖(weight r n : ℂ) * terms r p n‖)
    (fun n hn => by simp [Finsupp.notMem_support_iff.mp hn])
  convert h using 1
  exact Finset.sum_congr rfl fun n _ => by
    simp [abs_of_pos (weight_pos r n), mul_comm]

private def encodePoly (p : Poly r) : Sequences :=
  ⟨fun n => (weight r n : ℂ) * terms r p n, memℓp_gen (by simpa using (poly_weighted_sum r p).summable)⟩

private def encodePolyLI : Poly r →ₗᵢ[ℂ] Sequences where
  toFun := encodePoly r
  map_add' p q := by
    apply Subtype.ext
    funext n
    change (_ : ℂ) * (terms r p n + terms r q n) = _ * _ + _ * _
    ring
  map_smul' a p := by
    apply Subtype.ext
    funext n
    change (_ : ℂ) * (a * terms r p n) = a * (_ * _)
    ring
  norm_map' p := by
    have h : HasSum (fun n => ‖(weight r n : ℂ) * terms r p n‖) ‖encodePoly r p‖ := by
      simpa only [ENNReal.toReal_one, Real.rpow_one] using (lp.hasSum_norm (by norm_num : 0 < (1 : ENNReal).toReal) (encodePoly r p))
    exact h.unique (poly_weighted_sum r p)

/-- Weighted Fourier coordinates of an element of the completion. -/
def encode : A r →L[ℂ] Sequences :=
  (encodePolyLI r).toContinuousLinearMap.extend Completion.toComplL
    Completion.denseRange_coe (Completion.isUniformInducing_coe _)

private theorem encode_coe (p : Poly r) : encode r (p : A r) = encodePoly r p :=
  (encodePolyLI r).toContinuousLinearMap.extend_eq Completion.toComplL
    Completion.denseRange_coe (Completion.isUniformInducing_coe _) p

@[simp] theorem norm_encode (f : A r) : ‖encode r f‖ = ‖f‖ :=
  Completion.induction_on f (isClosed_eq (encode r).continuous.norm continuous_norm)
    fun p => by rw [encode_coe,Completion.norm_coe]; exact (encodePolyLI r).norm_map p

theorem encode_injective : Function.Injective (encode r) := by
  intro f g h
  exact sub_eq_zero.mp (norm_eq_zero.mp (by rw [← norm_encode r, map_sub, h, sub_self, norm_zero]))

/-- Unweighted Laurent coefficient. -/
def coeff (f : A r) (m : ℤ) : ℂ := encode r f m / (weight r m : ℂ)

@[simp] theorem weight_mul_coeff (f : A r) (m : ℤ) :
    (weight r m : ℂ) * coeff r f m = encode r f m := by
  simp [coeff, mul_div_cancel₀, (Complex.ofReal_ne_zero.mpr (weight_pos r m).ne')]

theorem coeff_coe (p : Poly r) (m : ℤ) : coeff r (p : A r) m = terms r p m := by
  simp only [coeff,encode_coe,encodePoly]
  exact mul_div_cancel_left₀ _ (Complex.ofReal_ne_zero.mpr (weight_pos r m).ne')

theorem hasSum_norm_coeff (f : A r) : HasSum (fun m => ‖coeff r f m‖ * weight r m) ‖f‖ := by
  have h : HasSum (fun m => ‖encode r f m‖) ‖f‖ := by
    simpa using lp.hasSum_norm (by norm_num : 0 < (1:ENNReal).toReal) (encode r f)
  refine h.congr_fun fun m => ?_
  rw [← weight_mul_coeff, norm_mul, Complex.norm_real,Real.norm_of_nonneg (weight_pos r m).le,mul_comm]

theorem coeff_monomial (m n : ℤ) (c : ℂ) :
    coeff r (monomial r m c) n = if m = n then c else 0 := by
  rw [monomial,coeff_coe]
  exact Finsupp.single_apply

private theorem encode_monomial (m : ℤ) (c : ℂ) :
    encode r (monomial r m c) = lp.single 1 m ((weight r m : ℂ)*c) := by
  apply Subtype.ext
  funext n
  rw [← weight_mul_coeff,coeff_monomial,lp.single_apply,Pi.single_apply]
  split_ifs <;> simp_all

/-- The Laurent expansion converges absolutely in the algebra norm. -/
theorem hasSum_monomial (f : A r) :
    HasSum (fun m => monomial r m (coeff r f m)) f := by
  have hs : Summable (fun m => monomial r m (coeff r f m)) :=
    Summable.of_norm (by simpa using (hasSum_norm_coeff r f).summable)
  have he := (encode r).hasSum hs.hasSum
  have hi := lp.hasSum_single (by norm_num : (1:ENNReal) ≠ ⊤) (encode r f)
  have hh : ∑' m, monomial r m (coeff r f m) = f := by
    apply encode_injective r
    exact he.unique (hi.congr_fun fun m => (encode_monomial r m (coeff r f m) |>.trans (by rw [weight_mul_coeff])))
  simpa only [hh] using hs.hasSum

/-- Every absolutely summable weighted sequence occurs. -/
theorem encode_surjective : Function.Surjective (encode r) := by
  intro g
  let c := fun m => g m / (weight r m : ℂ)
  have hc (m : ℤ) : (weight r m : ℂ)*c m = g m := by
    exact mul_div_cancel₀ _ (Complex.ofReal_ne_zero.mpr (weight_pos r m).ne')
  have hs : Summable (fun m => monomial r m (c m)) := by
    apply Summable.of_norm
    convert (lp.hasSum_norm (by norm_num : 0 < (1:ENNReal).toReal) g).summable using 1
    funext m
    rw [norm_monomial, ← hc m, norm_mul,Complex.norm_real,Real.norm_of_nonneg (weight_pos r m).le]
    simp [mul_comm]
  refine ⟨_,((encode r).hasSum hs.hasSum).unique ?_⟩
  exact (lp.hasSum_single (by norm_num : (1:ENNReal) ≠ ⊤) g).congr_fun fun m =>
    encode_monomial r m _ |>.trans (by rw [hc])

end OneWave.Wiener
