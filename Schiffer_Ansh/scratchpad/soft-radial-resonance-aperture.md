# One open spherical cap at every three-dimensional radial Dirichlet resonance

Fix a sound-soft sphere of radius \(a\), one incident traveling wave of wavenumber \(k\), and **any** positive integer \(m\) with \(ka=m\pi\). Make a small round open cap about \(ap\), where \(p\) is a unit vector. Except at finitely many latitudes relative to the prescribed incident direction, sufficiently thin admissible soft thickenings of the resulting punctured sphere are distinguished from every admissible sound-soft rival by this one far column. Thickness is chosen after cap size. The true solid can be connected and real analytic by the usual approximation of a smooth rounded thickening with strict thickness margins. The proof below uses thickenings which contain the screen and lie in its vanishing tubular neighborhood. The radial-projection version of [the fixed-screen Mosco proof](soft-single-aperture-resonant-jets.md) applies as well.

The [single nonresonant aperture result](nonresonant-single-aperture-uniqueness.md) uses an unrestricted interior Poisson kernel. Here both the transmission and the last spectral contradiction change because the cavity is exactly resonant. The [two-aperture audit](soft-two-aperture-audit.md) gives the other compactness details.

## Experiment 1. An exact monopole resonance and a subleading transverse phase

In dimension three the sealed eigenspace at \(ka=m\pi\) is simple, spanned by a real radial \(\varphi\), normalized to \(\partial_\nu\varphi=1\) on \(\partial B_a\). Indeed \(j_0(m\pi)=0\). At \(t=m\pi\) the higher spherical Bessel values have the form \(j_\ell(t)=\cos(t)R_\ell(1/t)\), with \(R_0=0,\ R_1(s)=-s,\ R_{\ell+1}=(2\ell+1)sR_\ell-R_{\ell-1}\). For \(\ell\ge1\) their nonzero integer leading coefficients are \(-(2\ell-1)!!\). The transcendence of \(\pi\) excludes any positive-degree resonance at the same \(k\). Simplicity also gives the standard compatibility condition \(\int_{\partial B_a} g=0\) for the interior aperture trace \(g\).

Use the two tangent coordinates \(\xi_i=(y/a)\cdot e_i\) at \(p\), with \(e_1\) along the projection of the illumination direction; \(\xi_2\) is the orthogonal direction. The closed sphere conormal has a value \(q_0=q(ap)\ne0\) and first derivative \(q_1=\partial_{\xi_1}q(ap)\) with \(\Im(q_1/q_0)\ne0\) at every nonpolar ordinary latitude except finitely many. Indeed the analytic zonal conormal \(Q(d\cdot p)\) cannot have constant phase on an open patch by Cauchy uniqueness. Its analytic current \(\Im(\overline Q Q')\) is therefore nontrivial. The conormal is even in \(\xi_2\).

Let \(P^r g\) be the interior solution using all positive spherical degrees and omitting degree zero. For mean-zero data it has the prescribed trace and is orthogonal to the radial resonance. The interior physical wave has the form \(A_\epsilon\varphi+P^rg\). The exterior physical wave is the closed sphere field plus the usual outgoing Poisson lift of \(g\). Their normal matching on the cap reads
\[
 L_k g+A_\epsilon=q,\qquad \int g=0,
\]
where \(L_k\) is the difference of the reduced interior and physical exterior Dirichlet-to-Neumann maps, with increasing radial normal for both. Extend the reduced interior map to arbitrary spherical data by the same omission of degree zero. This only changes a finite mode. The static full difference has multipliers \((2\ell+1)/a\); the difference of \(L_k\) and the static map is bounded on \(L^2\) by the large-order radial logarithmic derivative expansions.

On supported \(H^{1/2}\) cap traces let \(T\) and \(T_k\) be the compressed static and perturbed inverses. The standard two-dimensional surface estimate gives \(\|T\|,\|T_k\|\le C\epsilon,\ \|T_k-T\|\le C\epsilon^2\) on \(L^2\). The real moments \(\mu=\int T1\asymp\epsilon^3\), \(J=\int \xi_1 T\xi_1\asymp\epsilon^5\) follow by dual testing with a rescaled smooth bump and the same bump times \(\xi_1/\epsilon\). The scalar compatibility condition gives
\[
 A_\epsilon=\frac{\int T_k q}{\int T_k1}=q_0+O(\epsilon^2).
\]
In detail the denominator is \(\mu+O(\epsilon^4)\). The operators commute with both reflections in the tangent chart, so in the numerator after subtracting \(q_0\int T_k1\) only the even Taylor residual \(O(\epsilon^2)\) contributes, giving \(O(\epsilon^5)\). This shows exact solvability with bounded resonant amplitude and \(A_\epsilon\ne0\) for small caps.

Now \(g=T_k(q-A_\epsilon)\) satisfies \(\|g\|_2=O(\epsilon^3)\), \(\|g\|_1=O(\epsilon^4)\). Its first odd projection in \(\xi_1\) satisfies
\(\|g_{\rm odd}-q_1T\xi_1\|_2=O(\epsilon^4)\): the perturbed inverse error costs \(O(\epsilon^2)\|\xi_1\|_2\), and the \(O(\epsilon^2)\) Taylor residual costs \(O(\epsilon)\,O(\epsilon^3)\). Thus \(\int\xi_1g=q_1J+O(\epsilon^6)\); \(\int\xi_2g=0\) exactly. For the regular interior Poisson kernel \(P^r(x,y)\), smooth in \(y\) on interior compact \(x\)-sets, the constant term in its Taylor expansion pairs to zero by compatibility. Its quadratic remainder costs \(O(\epsilon^2)\|g\|_1=O(\epsilon^6)\), including every fixed interior derivative. Consequently
\[
 P^r g=q_1J\,\partial_{\xi_1}P^r(\cdot,ap)+O(\epsilon^6)
\]
on every interior compact. After dividing by the **actual** \(A_\epsilon\), the leading radial term has zero imaginary part exactly. The two real cavity limits are
\[
 \Re(U_\epsilon/A_\epsilon)\longrightarrow\varphi,\qquad
   J^{-1}\Im(U_\epsilon/A_\epsilon)\longrightarrow
              \Im(q_1/q_0)\,\partial_{\xi_1}P^r(\cdot,ap).
\]
The estimates also bound the physical \(H^1\) fields on the sampling ball; the regular lifts are bounded from the compatible \(H^{1/2}\) trace space and the coefficient \(A_\epsilon\) stays bounded. On exterior compacts the trace tends to zero and the limit is the closed sphere total. At fixed cap width the connected open screen is uniquely radiating even at the sealed sphere eigenfrequency. Fixed-screen Mosco convergence of sufficiently thin containing smooth solids and diagonal thickness give the same two interior limits, with errors smaller than \(J|A_\epsilon|\) on a growing exhaustion. The exterior limits and the uniform remote nonzero bound persist.

**Experiment outcome.** Exact compatibility removes the boundary monopole from the regular interior field. Normalizing by the actual resonant coefficient removes the amplified radial term from its second real quadrature. Omitting this normalization could mix an \(O(\epsilon^2)\) phase error into an \(O(\epsilon^5)\) signal.

## Experiment 2. Two independent discrepancy eigenfunctions contradict simplicity

The radial \(\varphi\) is nonzero at the center and vanishes only on the \(m-1\) interior concentric spheres of radii \(j\pi/k,\ 1\le j<m\). On each such sphere \(r=r_j\), the tangential derivative \(\partial_{\xi_1}P^r\) is a nontrivial analytic function. In fact the zonal kernel \(L(r_j,\omega\cdot p)\) of \(P^r\) has nonzero sufficiently high coefficients \(j_\ell(kr_j)/j_\ell(ka)\). It is not constant in angle. Its source derivative is \((e_1\cdot\omega)L_t\), which cannot vanish on the entire sphere. Thus the common real zero set of the two limiting profiles has dimension at most one, is locally \(H^1\)-polar, and its complement in the ball is path connected. For \(m=1\) the common zero set is empty. The exterior limiting sphere-field nonzero sea is connected and full measure by the [all-dimensional isolated-ball argument](soft-disk-angular-fibers.md).

If an equal-data rival has material strictly outside a true thickening, choose any bounded component \(\Omega_j\) of the true-side discrepancy along such a shrinking sequence. The two real native phases restrict to linearly independent \(k^2\) Dirichlet eigenfunctions there. Their signed truncations prove \(H^1_0(\Omega_j)\) membership without boundary smoothness of this difference. A fixed enclosure follows by exterior nonzero paths from infinity. Such paths eliminate almost all discrepancy volume outside the limiting ball. Inside the ball the two real profile limits put every fixed compact nonzero path entirely on one side of \(\partial\Omega_j\). By Faber–Krahn and the vanishing exterior volume, along a subsequence the discrepancies contain a fixed nonzero interior point. Consequently every compact subset of the interior polar-set complement eventually belongs to the selected \(\Omega_j\).

Choose a **real orthonormal pair** \(u_{j,1},u_{j,2}\) in the two-dimensional physical eigenspace on \(\Omega_j\) by \(L^2\) Gram–Schmidt before zero extension. Their gradient norms squared both equal \(k^2\), even if the two native amplitudes are arbitrarily badly conditioned. On the bounded enclosure Rellich compactness gives two strongly \(L^2\)-convergent orthonormal limits. Sobolev's inequality and the vanishing exterior volume place both limits in \(H^1_0(B_a)\). Testing on compact subsets of the polar-set complement and removing that locally polar set extends both Helmholtz equations across the entire ball. There would be two linearly independent eigenfunctions at a *simple* ball frequency, a contradiction. This strengthens the one-function nonresonant contradiction exactly where it was insufficient.

Any remaining rival must be contained in the true thin solid. A strict difference would put another Dirichlet eigenspace in material with volume tending to zero. Faber–Krahn rules it out. No shape, topology or distance restriction on the rival is required beyond the admissible sound-soft class.

**Experiment outcome.** All \(ka=m\pi\) are covered, including arbitrarily high radial eigenfrequencies. Higher-order angular resonances have multiplicity greater than one and the final contradiction alone does not treat them. In dimension three the known first dipole resonance has a separate aperture bridge proof.
