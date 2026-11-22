# Independent audit of the ellipsoidal spectral test

I checked the necessary and sufficient test in [the research note](ellipsoidal-data-test.md) for all dimensions \(N\ge2\), including repeated semiaxes. The input is one exact, physical sound-soft pattern. In the geometric part I use the global continuation and zero-level lemma from [the confocal ellipsoid proof](soft-confocal-ellipsoid-all-k.md).

## 1. A uniform inverse Hankel estimate

Let \(\nu=(N-2)/2\). After removal of the common outgoing factor \(e^{ikr}r^{-(N-1)/2}\), the far-normalized radial multiplier of round degree \(l\) has modulus equal to a fixed constant times \(|\sqrt{kr}\,e^{-ikr}H^{(1)}_{\nu+l}(kr)|\). Let \(|\arg r|\le\pi/3\) and \(|kr|\ge L\ge1\). The two starting orders \(\nu,\nu+1\) are bounded uniformly on that sector by the fixed-order asymptotics. The recurrence multiplies the maximum of two consecutive bounds by at most \(1+2(\nu+j)/L\) at step \(j\). Its product through \(l\) is bounded by

\[
 C_{L,N}(2/L)^l l! (1+l)^{L/2+\nu+2}
 \le C'_{L,N}(4/L)^l l!.
\]

In the second inequality the constant changes with \(L\) and the base 4 does not. The order of operations is to fix the lower radius \(L\), then take the supremum over every \(l\) and the entire sector outside it. The identities for the recurrence and the starting asymptotics are [DLMF 10.6.1](https://dlmf.nist.gov/10.6.E1) and [DLMF 10.17.5](https://dlmf.nist.gov/10.17.E5).

At a confocal point \(X_i=\sqrt{\xi^2+b_i}\omega_i\) for real unit \(\omega\), the round radius satisfies \(r^2=\xi^2+\omega^\mathsf{T}B\omega\), so \(r=\xi+O(1/\xi)\) and \(X/r=\omega+O(1/\xi^2)\) uniformly on a slightly smaller sector. For every sufficiently large lower bound on \(|\xi|\), these normalized directions lie in the same compact subset of the complex quadric. Evaluation of a complexified round block there costs \(C_0^{l+1}\) times its real \(L^2\)-norm, with \(C_0\) independent of further increases in \(L\).

Write \(P_l\) for that block and let \(\Phi_j\) have perturbed degree \(n\). For \(l=n+2u\) or \(n+2u+1\), use \(\|P_l\Phi_j\|_2\le D^{u+1}/(u!)^2\). This follows by projecting the angular equation to degrees above each successive cutoff, since the bounded quadratic potential shifts degree by at most two and the high-mode spectral denominator at the \(u\)-th cutoff exceeds \(c u^2\) for large \(u\). The finitely many initial steps can be included in \(D\). The multinomial coefficient gives

\[
 \frac{(n+2u)!}{n!(u!)^2}\le3^{n+2u}.
\]

For odd \(l-n\), the extra factor \(n+2u+1\) costs at most \((n+1)(2u+1)\). Choose one \(L\) with \(D(12C_0/L)^2<1\). The normalized inverse far field series is then summable in \(u\), uniformly on the sector, with total \(C^{n+1}n!\). The terms with \(l<n\) satisfy the same bound by \(\|P_l\Phi_j\|_2\le1\). Polynomial derivative factors cost a larger constant base, or follow from Cauchy by starting the estimates on a wider sector and with a slightly larger complex angular compact. The outgoing factor relative to \(\xi\) changes by a bounded factor since \(r-\xi=O(1/\xi)\).

The summable real-radius upper bound permits the far-pattern limit on the positive ray by dominated convergence for fixed \(n\). Orthogonality of the joint angular modes and outgoing uniqueness identify the radial response. Continuing the Cauchy data on a fixed compact path of its regular radial cover costs \(C_K^{n+1}\) by the scaled first-order ODE. Multiplication by the measured coefficients with two factorials of decay leaves one factorial for all remaining angular estimates.

**What worked.** There is one radius for every mode. A fixed-order asymptotic alone would leave a gap when \(l\) increases with \(|\xi|\). The recurrence, the denominator \((u!)^2\) from the angular equation and the multinomial bound close it.

## 2. Necessity and angular basis

The round eigenvalue gaps tend to infinity. A bounded perturbation shifts the eigenvalues by at most its uniform norm, by min–max. Consequently every high eigenspace of \(A_B\) belongs to one round degree cluster, of dimension \(O((1+n)^{N-2})\), including the two-dimensional circle case. Under a unitary change of basis, the maximum coefficient can grow by at most the square root of that dimension. This polynomial fits the unspecified base \(M^{n+1}\). Overlapping low clusters have finite total rank. The proof can therefore choose the real simultaneous separating eigenbasis while the data test can use any orthonormal eigenbasis of \(A_B\).

On a real confocal level the area factor and physical radial normal derivative give \(dS\,\partial_\nu=(h/\xi)d\omega\,\partial_\xi\), \(h=\prod_i\sqrt{\xi^2+b_i}\). A unit separated boundary mode has a polynomial-in-\(n\) normal trace coefficient by the smooth exterior Dirichlet-to-Neumann bound and the spherical eigenfunction Sobolev estimate. Its physical Green integral in any observation direction is a projection against a bounded plane-wave trace and, in the differentiated term, one linear factor in angle. The resulting decay \(C^{n+1}/n!\) is uniform in observation direction. Its angular \(L^2\)-norm also bounds the single far coefficient. Illumination gives the second factorial. Complex basis elements, if used, are harmless since conjugation preserves the angular eigenspace.

**What worked.** The surface formula preserves the unweighted \(L^2(d\omega)\) projections for the necessity argument. A direct estimate retaining the variable area element inside a projection would need additional control.

## 3. Degenerate levels and identification

When the shortest semiaxis has multiplicity at least two, the excluded real focal set has codimension at least two. For a simple shortest axis the radial level \(\xi=0\) lies in its focal hyperplane. A compact closed embedded smooth hypersurface in \(\mathbb R^N\) cannot lie entirely in a hyperplane, because invariance of domain in that hyperplane would make the hypersurface both open and compact. There is therefore an open wall patch off that hyperplane. Lifting from the physical exterior to the regular sheets and applying the meridian lemma forces a nonzero signed radial level on a wall subpatch. Angular continuation gives the whole level. The signed radial energy excludes any second full level, of either sign.

If an open patch of the remaining wall does not lie on that physical ellipsoid, the same argument yields another level or a patch entirely within the focal hyperplane. In the latter case, away from the rim the local sheets are regular, and a patch in the hyperplane forces an angular open set at \(\xi=0\); analytic continuation yields that full zero level, also excluded. The focal rim alone cannot carry an open wall patch. Thus the compact smooth wall is the entire identified ellipsoid, and its connected exterior determines the solid. The exterior field on the positive physical branch then has zero trace at its positive radius, fixing the sign retrospectively if required.

**What worked.** Compactness supplies the first positive-size ellipsoid without prescribing a true radius. Including the possibility of individual flat patches in the focal disk closes the step after detecting the first level. The decay hypothesis, physical data, and geometric zero-level lemma are all essential inputs to this audit.
