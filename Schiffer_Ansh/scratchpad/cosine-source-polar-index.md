# The free cosine kernel's exact index and finite polar tests of one scattering column

In three dimensions normalize the outgoing kernel by \(S_k(x)=e^{ik|x|}/(4\pi|x|)\), and let \(A=\Re S_k\). For a nested soft pair \(K\subset D\), let \(\delta=\sigma_D-\sigma_K=\delta_1+i\delta_2\) be its complex conormal source difference, and let \(\Delta=F_D-F_K\) in the corresponding \(e^{ikr}/r\) convention. The real \(2\)-by-\(2\) Gram matrix \(G_{ij}=\langle\delta_i,A\delta_j\rangle\) is fixed by the same incident column:
\[
 T=\Re[-4\pi\Delta(d)+2ik\!\int \Delta\overline{F_D}],\qquad
 Z=-4\pi\Delta(-d)-ik\!\int \Delta(\omega)\Delta(-\omega)\,d\omega,\qquad
 G=\tfrac12\begin{pmatrix}T+\Re Z&\Im Z\\\Im Z&T-\Re Z\end{pmatrix}.
\]
The bracket uses the full-sphere integral. Its real part is unchanged with the inner endpoint as the calibrating column. For the second identity, bilinear symmetry and the zero trace on the inner wall give \(\langle\delta,S_k\delta\rangle_{\rm bil}=\langle\delta,I\rangle=-4\pi\Delta(-d)\). The sine kernel has the spherical Fourier factorization, yielding the integral with opposite directions. [One-column relative optical identity](calibrated-capacity-pressure-difference.md)

## 1. Remove nonradiating sources exactly

Let \(E\) be a known bounded smooth open set, with connected complement and possibly several components, containing the support of the real sources in its closure. Use the space \((H^1(E))^*\) of real volume and trace distributions; a source there acts on whole-space test functions by restriction. Assume \(k^2\) avoids the Dirichlet spectrum of \(E\). For each real \(f\) there is a unique splitting
\[
 f=(-\Delta-k^2)\widetilde\phi+\eta,\quad
 \phi\in H^1_0(E),\qquad \eta\in H^{-1/2}(\partial E),
\]
where \(\widetilde\phi\) is the full-space zero extension. Indeed solve the interior Dirichlet equation against \(H^1_0(E)\); the remainder annihilates that subspace, hence is a boundary trace functional. The outgoing convolution of the first term equals \(\widetilde\phi\), by radiation uniqueness, and the same identity holds for \(A\). The two terms are orthogonal for the cosine form because \(\phi\) has zero trace. Consequently
\[
 \langle f,Af\rangle
 =\int_E(|\nabla\phi|^2-k^2|\phi|^2)
           +\langle\eta,A_{\partial E}\eta\rangle,\qquad
 n_-(A|_{\bar E})=N_<(E;k^2)+n_-(A_{\partial E}).
\]
Here \(A_{\partial E}\) is the real boundary single-layer trace. It is a compact perturbation of the static positive single layer in the energy trace pairing, hence has finite negative index. The interior difference in the displayed decomposition has identically zero far field, so the equivalent boundary source \(\eta\) has the given source's exact angular radiation. Conversely the equivalent density is unique from that angular radiation: zero radiation implies zero exterior, zero trace, zero interior by nonresonance, and zero layer by its normal jump.

## 2. Explicit centered-ball inertia at every frequency

For \(E=B_R(b)\), let \(x=kR\), and choose real spherical harmonics \(Y_{\ell m}\) orthonormal on the unit sphere. In this paragraph first avoid zeros of \(j_\ell(x)\). For the two source quadratures, define entirely from the data
\[
 c_{\ell m}=-i^\ell\!\int_{S^2}e^{ik\omega\cdot b}
                       \Delta(\omega)Y_{\ell m}(\omega)\,d\omega,
 \qquad v_{\ell m}=(\Re c_{\ell m},\Im c_{\ell m})^T .
\]
The spherical plane-wave expansion shows \(c_{\ell m}=\langle\delta,j_\ell(k|y-b|)Y_{\ell m}(\widehat{y-b})\rangle\). The equivalent density, written as a measure per *unit-sphere* solid angle, has harmonic coefficients \(c_{\ell m}/j_\ell(x)\). The addition formula for the real outgoing kernel has coefficient \(-k j_\ell(kr_<) y_\ell(kr_>)\). Its boundary contribution to the real Gram is therefore
\[
 C=-k\sum_{\ell,m}\frac{y_\ell(x)}{j_\ell(x)}v_{\ell m}v_{\ell m}^T .
\]
The series converges in the boundary energy pairing for sources with the stated support. It can be unstable to infer its arbitrarily high coefficients from noisy far data; the finite lower tests below avoid such inversion.

The precise number of negative squares of \(A\) on all volume and boundary sources supported in \(\bar B_R\) is
\[
 n_-(A|_{\bar B_R})=
 \sum_{\ell\ge0}(2\ell+1)
           \#\{s\in(0,x):y_\ell(s)=0\}.
\]
For nonresonant \(x\), the preceding decomposition counts the interior Dirichlet zeros of \(j_\ell\) and one additional square per angular channel whenever \(j_\ell(x)y_\ell(x)>0\). At small positive argument \(j_\ell>0,\ y_\ell<0\); their simple positive zeros interlace, the first belonging to \(y_\ell\). This follows from the constant-sign Wronskian and the end behavior of the two radial solutions. The expression above follows at ordinary values. At an exceptional radius the negative index equals its left limit: smooth sources supported strictly inside the ball are dense in its \(H^{-1}\) source space for the full-space norm, by inward dilation and mollification, so a finite negative space persists in a slightly smaller ball. At a zero of \(y_\ell(x)\), the corresponding boundary harmonic lies in the radical. Conversely any radical source has zero potential throughout the ball, so its interior distribution vanishes and only a boundary harmonic in one of these orders can remain. Thus the multiplicity of the radical is the sum of \(2\ell+1\) at the vanishing \(y_\ell(x)\). In particular the raw cosine form is positive before its first zero \(kR=\pi/2\), with a one-dimensional radical at equality. The next negative jump, of multiplicity three, occurs at the first zero of \(y_1\).

For the measured Gram, \(G-C\) is the Dirichlet energy Gram of the two compact potentials \(\phi_i\). Let \(C_L\) retain all orders through \(L\), including **every** negative-weight order; all sufficiently high weights \(-y_\ell/j_\ell\) are positive. The necessary finite conditions are
\[
 n_-(G-C_L)\le N_<(B_R;k^2)\qquad\text{for every such }L .
\]
Indeed \(C-C_L\succeq0\) and adding it to the compact-potential Gram cannot increase negative inertia. If \(kR<\pi\), these are positive-semidefinite tests throughout the range, including \(\pi/2<kR<\pi\) where the raw form already has negative directions. Between \(\pi\) and the first positive zero of \(j_1\), negative definiteness is forbidden. At an interior Dirichlet pole use a slightly enlarged nonresonant guard when forming this particular matrix. One can test the entire boundary equivalent Gram as the limit through the finite orders.

One may append known real tests \(p_a\in H^1_0(B_R)\) vanishing on a proposed upper inner support \(P\supset K\). Their measured cross entries with the compact potentials are \(\langle\delta_i,p_a\rangle=\int_{\partial D}(\sigma_D)_i p_a\); the test Gram is the ordinary shifted Dirichlet energy of the \(p_a\). The same negative-index bound holds for this enlarged matrix. At arbitrary \(k\) a sufficiently large known negative test space can matter even when a \(2\)-by-\(2\) inertia bound alone is automatic.

## 3. An arbitrary-frequency finite receiver calibration on disconnected guards

For a union \(E\) as in Section 1, suppose additionally \(A_{\partial E}\) is invertible in the real boundary trace pairing. In particular, one can use separated known components with each first Dirichlet eigenvalue above \(k^2\), regardless of the overall set's diameter. There is no observation at a second illumination.

For each chosen real entire Helmholtz probe
\[
 h(x)=\sum_{r=1}^m \alpha_r\cos(k\omega_r\cdot x)
                      +\beta_r\sin(k\omega_r\cdot x)
\]
compute the known real density \(\zeta=A_{\partial E}^{-1}(h|_{\partial E})\). Then \(A\zeta=h\) on all of \(\bar E\) by interior Dirichlet uniqueness. It follows that \(Z_{ij}=\langle\delta_i,A\zeta_j\rangle=\langle\delta_i,h_j\rangle\) is exactly a finite real linear combination of values of the measured difference at the selected receiver directions and their antipodes. For example the real-source Fourier values of \(\delta_1,\delta_2\) are \(-2\pi(\Delta(\omega)+\overline{\Delta(-\omega)})\) and \(2\pi i(\Delta(\omega)-\overline{\Delta(-\omega)})\), respectively. Set \(B_{ij}=\langle\zeta_i,h_j\rangle\), which uses only the known guard.

Write \(p=n_-(A_{\partial E})\). Finitely many such probes can be chosen with \(B\) negative definite of size exactly \(p\). To verify density, if a real boundary functional annihilates the traces of all cosine and sine plane waves, its outgoing single layer has zero far field. Exterior Rellich, continuity, nonresonant interior uniqueness, and the jump formula make this functional zero. Thus their real span is dense in \(H^{1/2}(\partial E)\); applying the bounded inverse gives dense test densities. Approximate a basis for any strictly negative finite eigenspace until its Gram remains negative definite. This is deterministic and can be arranged from the reference before measuring.

Eliminating that measured negative sector yields the finite necessary condition
\[
 n_-(G-ZB^{-1}Z^T)\le N_<(E;k^2).
\]
When every component is individually subcritical, its right side is zero. The resulting positive-semidefinite correction can therefore be applied at arbitrary frequency and overall diameter. The calibrated terms need only finitely many ordinary point receivers of the original wave, beyond the forward, backward, and angular pairings already contained in \(G\). Additional positive boundary probes can be orthogonalized against this negative sector; each finite positive tested block subtracts its own nonnegative Schur term from the corrected Gram and strengthens the condition.

These are tests of the actual optical source-difference matrix built from the far field. The [existing interior DtN block guards](buried-soft-operator-guards.md) and [one-column interior spectral probes](one-column-probe-index.md) instead start from measured boundary Cauchy pairs. In a single high-index connected support without geometric reference there need be no nontrivial two-dimensional constraint after all measured surface terms are removed. Every real symmetric \(2\)-by-\(2\) matrix with at most \(N_<(E;k^2)\) negative squares is a compact-potential Gram for some two real sources of identically zero radiation, by choosing Dirichlet spectral vectors of prescribed positive or negative signs. These model sources are not asserted to be physical nested obstacles.

**What worked.** The two independent real far-field quadratures fix precisely an *entire equivalent boundary source*, leaving the radiation-free Dirichlet energy as the only undetermined sector. Its index can be estimated component by component; the ball gives an explicit spherical-Neumann root count and a monotone family of finite polar inequalities. **What failed.** A blanket finite bound on the magnitude of the negative energy cannot follow from the column alone in this abstract source space: an interior Dirichlet negative mode multiplied by an arbitrary scalar radiates zero. Physical support restrictions or reference tests are needed to improve this sector.

## 4. Complete receiver tests and exceptional guards

Fix the far field of any two real source distributions supported in the guard, still at a non-Dirichlet frequency. Let their equivalent surface sources give the matrix \(C\). A real symmetric proposed optical matrix \(M\) can be realized by sources with precisely these two far fields if and only if
\[
                n_-(M-C)\le N_<(E;k^2).
\]
For sufficiency diagonalize \(M-C\) over the reals. Assign one independent normalized negative or positive Dirichlet mode to each of its strictly signed eigenvalues, scaling to its magnitude, and zero to any null eigenvalue. Rotate these compact potentials back to the two original coordinates. Their source distributions, added to the two already fixed equivalent boundary charges, have the proposed matrix and unchanged radiation. This characterizes the relaxation over supported sources. The conormal and wall constraints of a physical pair can supply additional restrictions.

In Section 3 the componentwise Dirichlet gap and the invertibility of the boundary cosine operator are distinct conditions. In fact **the latter can be dropped**. Identify the boundary energy space with its real Hilbert dual by the static layer. The selfadjoint operator \(A_{\partial E}\) has a finite-dimensional radical \(H\) and closed range \(H^\perp\) in that identification, because it is an invertible positive operator plus a compact perturbation. The span of plane-wave traces intersected with that range is dense in the range. Indeed its projection to the finite-dimensional cokernel is onto by density, so retain finitely many plane probes that supply a bounded linear right inverse to this projection. Subtract this finite correction from any approximating sequence to enforce the constraints exactly. Solve for the real test density in \(H^\perp\). Different representatives modulo \(H\) have identical potentials in the entire guard by Dirichlet uniqueness. The argument for density also works when the plane directions come from any specified open cap, since the restriction of the Fourier transform of a compactly supported density to the sphere is real analytic. Taking real and imaginary source quadratures uses the corresponding antipodal receiver directions.

In the boundary quotient, select a maximal negative test subspace from this dense family. Its indefinite-form orthogonal complement is positive and uniformly coercive. To see coercivity, a finite-dimensional change of coordinates aligning the chosen negative space with the spectral negative space gives an invertible congruence; equivalently the compression to its form-orthogonal complement is Fredholm with zero kernel and nonnegative spectrum. Choose a dense sequence of additional probes and orthogonalize against the finite negative space. Their successive positive orthogonal projections converge in boundary energy, so the finite probe Schur matrices decrease to \(G-C\). A strict violation of the optimal supported-source criterion is already detected by finitely many ordinary receiver directions together with the two original angular pairings. In the extra volume-probe option of Section 2, vanishing on a smooth hypothesized inner wall means zero Sobolev trace there; vanishing quasi-everywhere on the proposed filled upper support suffices.

At a Dirichlet-resonant **ball** one can test at the exact radius. Let \(P\subset\mathbb R^2\) be the common orthogonal complement of the measured vectors \(v_{\ell m}\) for all resonant orders \(j_\ell(kR)=0\). For any quadrature combination in \(P\), the corresponding real source annihilates every resonant Dirichlet eigenfunction, since the latter are the regular spherical harmonics already used to form \(v_{\ell m}\). Solve its interior equation on the complement of those eigenfunctions and subtract the compact potential as before. An equivalent surface charge exists. Although its coefficients in the resonant orders are undetermined, all such orders have zero boundary cosine form. Thus the same inertia test holds **on \(P\)** with the resonant orders omitted and with strictly lower Dirichlet eigenvalues counted. At \(kR=\pi\) there is only one resonant angular mode, hence at least one real quadrature is always tested with nonnegative corrected energy. This uses the given radius even when the first eigenvalue of a larger guard would cost one negative direction.

### A strict condition for the physical pair

Suppose \(D\) lies strictly inside the guard and \(K\subsetneq D\). The compact potentials \(\phi_1,\phi_2\) belonging to the two real source quadratures are linearly independent. If a nontrivial real combination vanishes, the corresponding source combination equals a boundary equivalent source. Their supports are disjoint, so both vanish. There is a relatively open patch of \(\partial D\) disjoint from \(K\). Otherwise \(\partial D\subset K\), and any point of \(D\setminus K\) could not reach infinity through the connected exterior of \(K\). On this patch the same quadrature of the exterior conormal \(q_D\) would vanish. Its real total field also has value zero there. Boundary Cauchy uniqueness and continuation force that real quadrature of the physical total field to vanish throughout the exterior. This contradicts its nonzero real plane-wave quadrature on sequences escaping to infinity, since the scattered part decays. The same proof works whenever one exposed genuine source-wall patch lies strictly inside the guard and away from the other wall.

The negative spectral projection in \(H^1_0(E)\) is injective on every nonpositive subspace of the nonresonant energy. Thus physical strict nesting gives the stronger test, including equality cases,
\[
        n_{\le0}(G-C_L)\le N_<(E;k^2).
\]
Indeed independence identifies any nonpositive coefficient subspace with a subspace of the same dimension in compact potentials; the omitted boundary tails are positive semidefinite. This holds as well for the complete surface matrix and the finite receiver Schur calibrations. In particular subcritical guards give a **positive definite** corrected Gram, and a guard with one negative Dirichlet mode requires a strictly positive eigenvalue. Taking guards strictly larger than the true solid avoids ambiguity where the wall exactly equals the guard surface.

For a prescribed smooth inner support \(P\supset K\) and arbitrary \(k\), use \(s=N_<(E\setminus\bar P;k^2)\) smooth compactly supported volume tests in \(E\setminus\bar P\) with negative definite energy Gram \(B\). They exist by min–max and density even if the punctured guard itself has an eigenvalue at \(k^2\). Their cross entries are \(Z_{ia}=\int_{\partial D}(\sigma_D)_i p_a\). The two physical compact potentials are jointly independent modulo the span of these tests. A combination equal to such a smooth test would make the true quadrature's distribution equal to a smooth compact volume source near an exposed true wall patch. There it is a surface distribution with nonzero density on some subpatch, a contradiction. Sylvester's inertia law therefore gives the strictly sharpened, reference-computable bound
\[
 n_{\le0}\bigl(G-C_L-ZB^{-1}Z^T\bigr)
       \le N_<(E;k^2)-N_<(E\setminus\bar P;k^2).
\]
The ordinary spectral count in a large guard may be high while this **difference** stays below two. For instance, at any nonresonant fixed \(k\), a sufficiently small excluded prior ball about a fixed interior point leaves every strictly lower eigenvalue below \(k^2\). For a direct proof approximate the finitely many lower modes in \(H^1\) by smooth functions and multiply by cutoffs vanishing on progressively smaller balls; the cutoff energy tends to zero in three dimensions. The strict negative basis persists throughout. Thus the strict \(2\)-by-\(2\) test remains available at every frequency for sufficiently localized buried priors, even when the known outer solid is electrically large.

## 5. A physical negative square below the first Dirichlet eigenfrequency

At \(k=1\) take \(D=B_3(0)\), \(K=B_{3/2}((5/4)d)\). Their wall gap is \(1/4\). The uncorrected one-wave matrix has eigenvalues
\[
              -4.250024 < \lambda_1 < -4.250023,\qquad
              52.545834 < \lambda_2 < 52.545835 .
\]
The equivalent-boundary corrected matrix is positive semidefinite since \(3<\pi\). This is a physical test that distinguishes the corrected and uncorrected conclusions inside the subcritical interval. A second physical test at radii \(3.5,1.3\) with a common center gives raw eigenvalues in \((-1.709,-1.708)\) and \((69.315,69.316)\). An initial small search over concentric balls alone missed the first effect below \(\pi\). Translating the inner sphere in the incident direction revealed it. [Eccentric sphere sweep](cosine_polar_offset_sweep.py) · [Concentric exploratory controls](cosine_polar_sphere_experiment.py)

At \(kR=3\) the only negative-weight angular orders are \(0,1\), by the elementary first three spherical Bessel formulas and monotonicity of the first positive \(Y_\nu\) root in \(\nu\). Subtracting just \(C_1\) changes the eccentric example's two measured eigenvalues to intervals \((31.64906,31.64907)\) and \((181.86890,181.86891)\). By axial symmetry only two scalar harmonic coefficients of the measured column are needed for this calibration.

For reproducibility the centered sphere's column is \(i\sum_{\ell\ge0}(2\ell+1)(j_\ell(a)/h_\ell^{(1)}(a))P_\ell(s)\), \(s=\omega\cdot d\). An axial shift by \(b\) multiplies it by \(e^{ib(1-s)}\). The interval checker evaluates the forward and antipodal readings and the two full-sphere pairings from these two physical columns. The integral representation of \(j_\ell\) gives \(|j_\ell(a)|\le a^\ell/(2\ell+1)!!\); the terminating positive series for \(|h_\ell^{(1)}|^2\) gives \(|h_\ell^{(1)}(a)|\ge (2\ell-1)!!/a^{\ell+1}\). Consequently the contribution after degrees \(0,\ldots,N-1\) to either sphere pattern has supremum at most
\[
     \frac{a^{2N+1}}{[(2N-1)!!]^2}\frac1{1-(a/(2N+1))^2}.
\]
At \(N=20\) this is below \(10^{-22}\) for the four radii above. Multiplying the Legendre polynomials and integrating each monomial against a Taylor-enclosed exponential gives the two eigenvalue intervals at 192-bit precision. Run `python cosine_polar_physical_certificate.py` with python-flint available. [Interval checker](cosine_polar_physical_certificate.py) · [NIST spherical Bessel square formulas](https://dlmf.nist.gov/10.49.iv) · [NIST cosine addition formula](https://dlmf.nist.gov/10.60.E1) · [NIST interlacing of Bessel zeros](https://dlmf.nist.gov/10.21.i)
