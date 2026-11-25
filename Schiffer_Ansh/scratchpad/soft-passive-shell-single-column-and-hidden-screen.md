# A single absorbing layer reading, its two endpoint limits, and a physical limit on virtual coating

Let \(K\Subset D\) be lossless sound-soft obstacles, with known test wall \(\Gamma=\partial D\), and fix one traveling plane incident wave at one real \(k>0\). Put a passive surface interaction \(-isq\,\delta_\Gamma\), \(s>0,\ q>0\) real smooth, into the exterior of \(K\). Let \(F_s\) be the resulting one-illumination far field. Define the absorbed flux by
\[
   P(s)=-\Im\int_{\partial B}\overline{U_s}\,\partial_r U_s\,dS ,
\]
on any sphere containing the configuration, computed from the outgoing column and incident plane. In three dimensions with the usual \(e^{ikr}F/r\) convention this equals \(4\pi\Im F_s(d)-k\|F_s\|_{L^2(S^2)}^2\). In the plane the enclosing-circle flux or its Fourier expansion supplies the corresponding native normalization.

At every finite \(s>0\), **\(P(s)>0\) if and only if the ordinary uncoated columns of the inner and outer Dirichlet obstacles differ**. A single physically coated column supplies this test; neither the uncoated inner column nor the inner conormal is required. The sheet is a controlled change of the physical configuration. The magnitude \(P(s)\) is not among the original unmodified observations of Problem 1. Section 3 shows why a native column and passivity alone do not specify its value.

## 1. Exact monotonicity between two endpoint quantities

Use the inner-background outgoing single-layer trace \(M\), its far-field map \(B\), \(A=q^{1/2}M q^{1/2}\), and input \(h=q^{1/2}U_K|_\Gamma\). Let \(R_s=(I-isA)^{-1}\). Outgoing energy gives \(\Im A\ge0\) and \(\ker A=\ker A^*=\ker(Bq^{1/2})\); the physical \(h\) is orthogonal to this kernel. Coercivity of \(I-isA\) gives \(\|R_s\|\le1\), with no conditioning assumption on the real resonant shell. The transmission equation and the weak energy identity give
\[
      q^{1/2}U_s|_\Gamma=R_s h,\qquad P(s)=s\|R_s h\|^2 .
\]
Thus \(P(s)=0\) iff \(h=0\), which by exterior Dirichlet uniqueness is exactly native inner/outer equal-data. More generally for two distinct constant strengths \(t_1,t_2\), real or complex in the passive half-plane, equality of their full coated columns is equivalent to \(h=0\). Indeed their exterior traces then agree on \(\Gamma\); the difference in the inner shell is a bounded Dirichlet eigenfunction there, whose outer conormal equals \((t_1-t_2)q U_{t_1}\) up to the fixed jump convention. Green's identity makes this conormal orthogonal to the common trace, so the trace must vanish. If the bounded room is nonresonant the same reasoning simply gives zero jump. [Boundary layer zero equivalence](soft-nested-distorted-born-and-single-wave-stopping.md)

For \(h\ne0\), \(P(s)/s\) decreases strictly, while \(sP(s)\) increases strictly. For \(0<a<b\),
\[
 R_bR_a^{-1}=(a/b)I+(1-a/b)R_b,\qquad
 (a/b)R_aR_b^{-1}=I-(1-a/b)R_a .
\]
The first is a convex combination of contractions. Equality of the two norms on the native reducing subspace would force \(R_b v=v\), hence \(Av=0\), impossible for nonzero \(v\) in that subspace. For the second use \(\Re\langle R_av,v\rangle\ge\|R_av\|^2\); thus \(I-\delta R_a\) decreases norms strictly for \(0<\delta<1\) because \(R_a\) is injective. No self-adjoint diagonalization of the complex outgoing operator is used.

There is a concrete strong-loss limit even at a true shell eigenfrequency. With the exterior unit normal on \(D\), the charge \(q_D=\partial_{\nu_D}U_D\) satisfies **\(M q_D=U_K|_\Gamma\)**. Glue \(U_K\) in \(D\setminus\bar K\) to \(U_K-U_D\) outside \(D\); its interior normal derivative minus its exterior normal derivative is \(q_D\). It is the unique outgoing layer in the background \(K\) with that jump. Set \(\psi=\operatorname{proj}_{(\ker A)^\perp}(q^{-1/2}q_D)\), so \(A\psi=h\). On the reducing complement \(R_s\to0\) strongly as \(s\to\infty\): for vectors \(Ay\) this follows from \(isR_sAy=R_sy-y\), and such vectors are dense there because \(\ker A^*=\ker A\). Contractivity extends the convergence. Consequently
\[
 \lim_{s\downarrow0}\frac{P(s)}s=\|q^{1/2}U_K|_\Gamma\|^2,\qquad
 \lim_{s\to\infty}sP(s)=\|\psi\|^2.
\]
Every finite reading gives \(P(s)\le\min(s\|h\|^2,s^{-1}\|\psi\|^2)\); in the second term one may replace \(\|\psi\|\) by the computable outer-wall \(\|q^{-1/2}q_D\|\). In the absence of a buried Dirichlet resonance this replacement is exact in the limit. A resonance subtracts the corresponding projection, which can be the whole outer conormal precisely at a native equal-data collision.

For completeness there are positive remainders at both ends. In the three-dimensional normalization, writing \(f_K,f_D,F_s\) for the respective fixed columns,
\[
\begin{split}
 s\|h\|^2-P(s)&=s\|h-R_s h\|^2+2k\|F_s-f_K\|^2,\\
 s^{-1}\|\psi\|^2-P(s)&=s^{-1}\|R_s\psi\|^2+2k\|F_s-f_D\|^2.
\end{split}
\]
To check, for any input \(x\),
\(\|x\|^2-\|R_s x\|^2-\|x-R_s x\|^2=2sk\|Bq^{1/2}R_s x\|^2\).
Use \(F_s-f_K=isBq^{1/2}R_s h\), \(F_s-f_D=Bq^{1/2}R_s\psi\) and \(sP(s)=\|\psi-R_s\psi\|^2\). The equality of \(F_s-f_D\) uses that the omitted kernel projection has zero radiation.

## 2. What the original native measurement does certify

If the outer model \(D\) is known, its single lossless column is a calibration that needs no inner conormal, geometry, or forward solve in the unknown interior. For an ordinary lossless unknown column \(f\) the relative optical identity gives
\[
 \|f-f_D\|^2=(4\pi/k)\Im (f-f_D)(d)
                -2\Re\int(f-f_D)\overline{f_D}
\]
in three dimensions. This is an exactly computable native one-real-functional test. The reference truncation bound in the preceding note gives a finite stopping rule with a forward reading and finitely many Gaussian/prolate modes whenever the full columns differ. Since all material is assumed inside the test wall, the original native column also determines its exterior trace \(g\) by Rellich and continuation up to that wall. These statements determine whether \(P(s)=0\) but do not directly give an unknown interior's finite-strength response or the resonant projection at the strong-loss endpoint.

### A quantitative lower bound for virtual absorption from the original column

In three dimensions the unmodified column gives more than the zero test. The following lower bound involves an additional *model solve on the known outer wall* and no additional physical experiment. Write \(\Delta=f_K-f_D\), \(g=U_K|_\Gamma\), and use the entire incident field
\[
 I^\sharp(x)=e^{-ikd\cdot x}
 -\frac{ik}{2\pi}\int_{S^2}\overline{f_K(-\omega)}e^{ik\omega\cdot x}\,d\omega .
\]
The total field for \(K\) under this illumination is \(\overline{U_K}\). In fact stationary phase gives a Herglotz integral of density \(a\) incoming coefficient \(-2\pi a(-\hat x)/(ik)\) in front of \(e^{-ikr}/r\); the chosen density cancels the incoming term of \(\overline{U_K}-I^\sharp\), leaving an outgoing scattered field with the prescribed Dirichlet condition. The remainder and its first radial derivative satisfy the outgoing condition by the smooth far-field expansion. Compute \(q_D^\sharp=\partial_{\nu_D} U_D[I^\sharp]\) on the model \(D\).

Applying the gluing identity of section 1 to \(I^\sharp\) gives \(M q_D^\sharp=\bar g\). Reciprocity makes \(M\) symmetric in the bilinear surface pairing, even at a bounded-shell eigenfrequency. Hence for \(\phi=\overline{q^{-1/2}q_D^\sharp}\) one has \(A^*\phi=h\). In the Hermitian inner product linear in its first argument,
\[
 \langle R_s h,\phi+is h\rangle=\langle h,\phi\rangle
    =\int_\Gamma gq_D^\sharp\,dS
    = C,\qquad
 C=4\pi\Delta(d)-2ik\int_{S^2}\overline{f_K}\,\Delta\,d\hat x .
\]
For the last identity, exterior Dirichlet reciprocity with \(U_D[-\omega]\) gives \(4\pi\Delta(\omega)=\int_\Gamma g\,\partial_{\nu_D}U_D[-\omega]\), where \([-\omega]\) denotes plane-wave incidence in direction \(-\omega\). Integrate against the density in \(I^\sharp\). The ordinary lossless optical identities for \(D,K\) give \(\Im C=-k\|\Delta\|^2\).

Whenever \(\Delta\ne0\), Cauchy–Schwarz yields the strictly positive computable bounds
\[
 P(s)\ \ge\
 \frac{s\,|C|^2}{\|q^{-1/2}q_D^\sharp-isq^{1/2}\bar g\|_{L^2(\Gamma)}^2}
 \ \ge\
 \frac{s\,k^2\|\Delta\|_{L^2(S^2)}^4}
 {\big(\|q^{-1/2}q_D^\sharp\|_{L^2(\Gamma)}+s\|q^{1/2}g\|_{L^2(\Gamma)}\big)^2}.
\]
The first denominator cannot vanish since \(C\ne0\). At \(\Delta=0\) the original zero criterion gives \(P(s)=0\). All inputs come from the single unmodified measurement and the known model wall. Recovering \(g\) up to \(\Gamma\) by continuation uses exact data; an independently certified upper bound on its norm suffices for the second inequality. The screen example below leaves room between these lower bounds and the true power.

The original incidence also gives a second independent constraint whenever the two test vectors are linearly independent. Conjugate \(M q_D=g\) to find \(A^*(q^{-1/2}\bar q_D)=\bar h\). Thus write
\[
 v_1=\phi+is h,\quad C_1=C,\qquad
 v_2=q^{-1/2}\bar q_D+is\bar h,\quad C_2=4\pi\Delta(-d).
\]
Then \(\langle R_sh,v_i\rangle=C_i\) for both \(i\), where the second identity follows from reciprocity with the original outer conormal \(q_D\). Put \(\alpha=\langle v_2,v_1\rangle/\|v_1\|^2\). Gram–Schmidt gives the sharper bound
\[
 P(s)\ge s\left(
 \frac{|C_1|^2}{\|v_1\|^2}
 +\frac{|C_2-\bar\alpha C_1|^2}{\|v_2-\alpha v_1\|^2}\right),
\]
omitting the second summand when its denominator vanishes. This bound is the exact minimum compatible with these two measured linear constraints on the coated trace. It combines the relative forward extinction/correlation with the backscatter of the original plane wave. The radial check below includes examples with a strict contribution from the second term.

Conversely a physically coated measurement itself controls the distance to the outer Dirichlet calibration. Write \(T_D\) for the known outgoing exterior Dirichlet-data-to-far-field map. The radiating difference with the outer model has boundary value \(U_s|_\Gamma\), hence
\[
 \|F_s-f_D\|_{L^2(S^2)}
 \le \|T_Dq^{-1/2}\|\,\sqrt{P(s)/s}.
\]
The operator on the right is bounded on \(L^2(\Gamma)\) by the smooth reciprocity kernel. For a round three-dimensional guard of radius \(R\) and \(q=1\) its norm is exactly \(1\). The \(l\)-th singular value is \(1/(kR|h_l^{(1)}(kR)|)\); the squared spherical Hankel modulus is \(1/(kR)^2\) times a polynomial in \(1/(kR)^2\) with nonnegative coefficients and constant term \(1\). Equality holds at \(l=0\). The estimate and its measured power also apply to a one-sided passive Robin realization on the known model when that boundary law has absorbed flux \(s\int_\Gamma q|U_s|^2\).

**Radial computation.** [Independent spherical mode formulas](soft_passive_shell_check.py) compare the two native moments against the actual finite sheet solution for concentric balls, \(q=1\). For \(k=1\), \(a=0.4\), \(R=1\), \(s=0.6\), the forward/time-reversal lower bound is \(3.0174678\), adding the backscatter gives \(3.1354351\), the direct sheet loss is \(3.2339677\), and the endpoint upper bound is \(4.2499804\). Both moment identities and the sign of \(\Im C\) agree to relative tolerance \(10^{-10}\) for all three parameter choices in the code. This calculation is a floating-point cross-check of the analytic identities.

## 3. An exact planar screen example with the same native wave and different absorbed power

To test whether one can compute the latter quantities by passivity alone, consider an ordinary local acoustic extension of the model which admits a finite sound-hard slit. The slit has zero thickness, so this example is **not** a pair of the smooth solid obstacles in Problem 1.

Take the centered sound-soft disk \(B_a\), test circle \(\Gamma=\partial B_R\), \(0<a<R\), and incident plane \(e^{ikx}\). Compare this background with the same disk and a closed straight sound-hard slit \(S_\ell\) strictly along the positive \(x\)-axis between the two circles. Keep the inner slit endpoint fixed and vary its positive length \(\ell\) through an interval still separated from both circles. For *every* \(k>0\) the original physical disk field is even in \(y\), so has zero normal derivative on both sides of the added slit. Uniqueness of the exterior energy solution gives **identical uncoated full columns and even identical native exterior traces on \(\Gamma\)**.

Choose \(k\) as follows. In the odd reflection sector the bounded shell Dirichlet eigenproblem with the slit is the upper half-annulus, with Dirichlet conditions on both semicircles and its intact straight-axis parts, and Neumann on \(S_\ell\). The first eigenvalue is simple and strictly decreases as the slit length increases: when a new open Dirichlet part is freed, equality in Rayleigh monotonicity would make the earlier positive ground state satisfy zero Neumann data there, contrary to its nonzero normal derivative by Hopf. The resulting uncountable set of energies contains one outside the countable Dirichlet spectrum of the original annulus. Use its positive square root \(k\). The even sector is unchanged by the slit and is part of that original spectrum, so the slit shell at the chosen energy has just one eigenfunction up to scale, extending the odd-sector ground state. Write \(e\) for its real outer conormal. It is odd, nonzero on every upper semicircular open subarc by Hopf. The ordinary annulus at this same \(k\) has no resonance.

The outer physical disk conormal \(q_D\) is even in \(y\), analytic, and not identically zero on any boundary arc by Cauchy uniqueness. Choose \(q>0\) smooth with \(\int_\Gamma q^{-1}q_D e\ne0\). For example take \(q^{-1}=1+\eta b\), with a real nonnegative bump \(b\) supported on a small upper semicircular arc where a suitable fixed real phase of \(q_D e\) has strict sign. Its unweighted integral is zero by oddness. For this common absorbing coating the strong-loss slopes in the two backgrounds differ by
\[
  \frac{\left|\int_\Gamma q^{-1}q_D e\,dS\right|^2}
           {\int_\Gamma q^{-1}|e|^2\,dS}>0 .
\]
Indeed the no-slit kernel is zero; the slit case subtracts the projection onto \(q^{-1/2}e\). The derivation in section 1 still holds for a separated Neumann slit: use the weak form on the crack domain, which has zero screen flux, and ordinary smooth layer and trace estimates in the separated outer collar. In this example reflection equivalently gives standard mixed problems on the half-annulus, including the Dirichlet/Neumann junctions. Thus the two finite coated absorption readings differ for every sufficiently large \(s\), although all unmodified data for the prescribed traveling wave agree. The magnitude of a controlled absorption reading consequently uses interior response to a changed illumination field beyond the native trace provided by that wave. The equality-or-nonzero distinction in section 1 is consistent for both models.

**What worked.** A physically passive finite shell converts the obstructing trace into a nonnegative loss observable on a single column. Firm resolvent contraction yields two monotone normalizations and the precise resonance subtraction at the strong-loss endpoint. Time reversal turns the original one-wave measurement and an outer-model computation into a positive two-moment lower bound for every hypothetical coating strength. The reflection-slit example tests the limits of predicting its magnitude using a local Helmholtz boundary problem.

**Limit.** Physical coating is extra experimental control. Neither its measured power nor the spectrum of its bounded interior is added to the original fixed-configuration one-wave input. The example tests an enlarged screen class; it does not establish any nonuniqueness among the original admissible soft solids.
