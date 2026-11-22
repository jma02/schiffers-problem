# Algebraic zero arcs of the sound-soft ball in all dimensions

Take one pure incident plane wave, a sound-soft ball centered at zero in \(\mathbb R^N\), any \(N\ge2\), and any wavenumber. Scale to \(k=1\), write \(a\) for the scaled radius, \(r=|x|\), \(s=x\cdot d\), and \(\mu=s/r\). In any meridian plane the physical total field and its continuation to real \(r>0\) have the form \(U(r,s)=e^{is}+W(r,s/r)\).

**Theorem.** If the field vanishes on a real arc whose image in \((r,s)\) lies on an algebraic curve and is nonconstant in \(r\), a contradiction follows. If \(r\) is constant on a zero arc and \(s\) varies, then \(r=a\). These statements apply to the physical outside field and its continuation inside the original ball away from zero. A planar Cartesian meridian arc algebraic in axial and transverse Cartesian coordinates has algebraic image here, since adjoining the square root \(r^2=s^2+y^2\) is a finite algebraic extension.

## 1. Uniform estimates in complex radius and complex direction

Set \(\nu=(N-2)/2\), \(h_\ell=H_{\ell+\nu}^{(1)}\), \(j_\ell=J_{\ell+\nu}\). The separated solution is
\[
 W(r,\mu)=-r^{-\nu}\sum_{\ell=0}^\infty
      i^\ell Z_\ell(\mu)\frac{j_\ell(a)}{h_\ell(a)}h_\ell(r).
\]
For \(\nu>0\), \(Z_\ell=2^\nu\Gamma(\nu)(\ell+\nu)C_\ell^\nu\), with \(C_\ell^\nu\) the Gegenbauer polynomial. For \(N=2\) use \(Z_0=1,\ Z_\ell=2T_\ell\) for \(\ell>0\), with \(T_\ell\) the Chebyshev polynomial. The same expansion with \(j_\ell(r)\) and no ratio or minus sign gives the incident plane wave. Thus these coefficients impose the correct soft wall. The real-argument denominator never vanishes by the Bessel Wronskian.

For constants depending on \(a,N\),
\[
 \left|j_\ell(a)/h_\ell(a)\right|\le C^{\ell+1}/(\ell!)^2 .
\]
This follows from the fixed-argument large-order Bessel formulas, enlarging the exponential constant to absorb powers of \(\ell\). For complex \(\mu\) the Gegenbauer generating function \((1-2\mu z+z^2)^{-\nu}\) and Cauchy's estimate on \(|z|=1/(4(1+|\mu|))\) give \(|Z_\ell(\mu)|\le C^{\ell+1}(1+|\mu|)^\ell\). The Chebyshev recurrence gives the same bound in two dimensions. [Large-order Bessel formulas](https://dlmf.nist.gov/10.19)

Fix \(\delta>0\), and use the principal radial sheet on \(|r|\ge1,\ |\arg r|\le\pi-\delta\). The fixed-order outgoing asymptotics for \(h_0,h_1\), with compactness at finite \(r\), bound them by \(C_\delta|r|^{-1/2}e^{-\Im r}\). Recursing with \(h_{\ell+1}=2(\ell+\nu)h_\ell/r-h_{\ell-1}\) gives for every \(\ell\)
\[
 |h_\ell(r)|\le C_\delta |r|^{-1/2}e^{-\Im r}B_N^{\ell+1}\ell! .
\]
Indeed a sufficiently large \(B_N\) absorbs \(2(\ell+\nu)/(\ell+1)\) and the previous-index contribution in each induction step. Multiplying and summing the three bounds proves
\[
 |W_{\rm pr}(r,\mu)|\le C_{\delta,a,N}
   |r|^{-(N-1)/2}\exp(-\Im r+C_{a,N}|\mu|). \tag{1}
\]
On any compact subset of the universal cover of \(r\in\mathbb C\setminus\{0\}\), the same recurrence applies with \(1/|r|\) bounded by a compact-dependent constant and bounded \(h_0,h_1\). Thus all the series are normally convergent on that cover times the entire \(\mu\)-plane. Derivatives and analytic continuations of the series on compacts are legitimate. [Hankel large-argument asymptotics](https://dlmf.nist.gov/10.17) and [recurrences](https://dlmf.nist.gov/10.6)

**What worked.** The outgoing factor survives an induction in angular degree because the recurrence only multiplies by \(1/r\). The second factorial in the ball's reflecting coefficients absorbs the factorial cost of that induction even when \(\mu\) grows without bound in complex directions. **Limitation.** The same factorial coefficient bound is specific to the ball and has not been derived here for other obstacles.

## 2. Eliminate the logarithmic ambiguity on the alleged curve

Suppose the arc with varying \(r\) lies on an irreducible algebraic curve. Use its compact connected normalization, with meromorphic functions \(r,s\). Delete the finite set where \(r\) is zero or infinite or \(s\) is infinite. The remaining connected surface contains a regular subarc of the alleged zeros. Its local analytic germ is zero by the one-variable identity theorem. Analytically continuing that zero identity along any path in the punctured normalization still gives zero, with the radial sheet followed along the path.

For odd \(N\), \(r^{-\nu}h_\ell(r)\) is single-valued on the punctured plane: the half-odd-integral outgoing Hankel functions equal \(r^{-1/2}e^{ir}\) times a polynomial in \(1/r\) and constants, and \(\nu+1/2\) is an integer. For even \(N\), \(\nu\) is an integer and after \(q\) full counterclockwise turns the radial Hankel factor changes by \(-4qj_\ell(r)\). This follows from the logarithmic term \((2/\pi)\log(r/2)J_{\ell+\nu}(r)\) in \(Y_{\ell+\nu}\), or its continuation formula. Let \(M(r,\mu)\) be the series defining \(W\) with every \(h_\ell(r)\) replaced by \(j_\ell(r)\). This is single-valued in punctured \(r\) and entire in \(\mu\). Thus different sheets of \(W\) differ by an integer multiple of \(4M\), with a common integer independent of \(\ell\). [Hankel continuation formulas](https://dlmf.nist.gov/10.11)

Since \(r\) is nonconstant it has a pole on the compact normalization. A small closed loop around that pole returns to the same algebraic point and winds \(r\) around zero a nonzero integer number of times. The continued zero identities before and after the loop subtract to give \(M(r,s/r)=0\) as a germ. Continuation of the single-valued \(M\) proves this everywhere on the punctured normalization. Consequently, in every dimension and on any path to the pole that avoids the principal cut near its endpoint, one has
\[
                        e^{is}=-W_{\rm pr}(r,s/r)
\]
there. In particular the use of the decaying outgoing factor in (1) is justified even if the initial path winds around zero.

**What worked.** The polynomial relation returns the *direction* and the *radius* simultaneously after a loop around the pole. The resulting second identity cancels the integer-order logarithmic term along precisely the curve under investigation. **What failed.** Dropping the initial path's sheet by fiat would allow an incoming term with growth \(e^{+\Im r}\) in even dimension.

## 3. A common growth contradiction for all Puiseux orders

At a pole of \(r\) choose a local parameter \(z=0\). The function \(r-s\) is meromorphic. If it is bounded, then \(s/r\) stays bounded and comparison of the moduli with (1) gives
\[
 e^{\Im(r-s)}\le C_\delta |r|^{-(N-1)/2}
                       \exp(C|s/r|),
\]
which fails near the pole along any ray keeping \(r\) in a closed sector off the cut. The left side remains bounded below.

If \(r-s\) has a pole, select a ray in the \(z\)-plane along which \(\Im(r-s)\ge c_0|r-s|\) for some fixed \(c_0>0\). The nonzero leading Laurent coefficient to a negative integer power gives an open interval of such directions. Excluding finitely many directions ensures the leading term of \(r\) avoids the negative real ray, so (1) applies with a fixed \(\delta\) along the approach. But
\[
                   |s/r|\le 1+|r-s|/|r|,
\]
and \(|r|\to\infty\). The right-hand side of the logarithm of the preceding comparison is therefore \(o(|r-s|)+O(1)\), even after dropping the negative logarithmic prefactor. It cannot bound \(\Im(r-s)\ge c_0|r-s|\). This contradiction rules out any arc with variable \(r\).

If the radius is a positive real constant \(b\) and \(s\) varies on the arc, the entire angular series at \(b\) vanishes identically. Gegenbauer or cosine orthogonality on real angles gives \(j_\ell(b)h_\ell(a)=j_\ell(a)h_\ell(b)\) for every \(\ell\). The fixed-argument large-order estimates show that their ratio in modulus behaves as \((b/a)^{2\ell+2\nu}(1+o(1))\), contradicting equality for \(a\ne b\).

**What worked.** Examining the single meromorphic function \(r-s\) covers constant, sublinear, linear and superlinear axial growth. The proof gives an all-frequency, all-dimension obstruction for genuine algebraic meridian arcs of the actual traveling-wave field. **Limitation.** An unrestricted analytic rival might have a transcendental meridian, and this argument does not rule it out.

## 4. A single semialgebraic patch on each competing boundary component

Suppose an equal-data rival has a connected boundary component \(\Gamma\) with a relatively open semialgebraic hypersurface patch. The ball continuation on real \(r>0\) equals the rival's field throughout the connected exterior of that rival after removing the origin, by Rellich and unique continuation. Removing one point from a connected open set in \(N\ge2\) preserves path connectedness. Consequently all points of \(\Gamma\) away from the origin give zeros of the ball continuation, including walls behind the true sphere.

Take a connected semialgebraic subpatch avoiding the origin. Its image under \(x\mapsto (|x|,x\cdot d)\) is semialgebraic by elimination. This image has empty interior since otherwise \(U\) would vanish on an open set. A planar semialgebraic set of empty interior is contained in the zero locus of some nonzero polynomial: use any finite Boolean description by polynomial signs and take the product of its nonzero polynomials, since the signs are locally constant away from their zero sets. If \(r\) varies, semialgebraic cell decomposition supplies a nonconstant-\(r\) arc of the image, contradicting the theorem. Hence \(r\) is constant by connectedness. The coordinate \(s\) must vary because any joint level of \(r,s\) has dimension at most \(N-2\), whereas the patch has dimension \(N-1\). The constant-radius part of the theorem then gives \(r=a\) on this patch. The patch is relatively open on the true sphere, by equality of local dimensions and the inverse function theorem.

The common patch propagates to the whole of \(\Gamma\). For clarity, the local Dirichlet cusp argument in the workspace applies in this setting without any requirement that a particular side is exposed. Indeed in a neighborhood of a limit point of patches of equality on the sphere, the fixed nontrivial real part of the ball continuation solves Helmholtz analytically on *both* sides, and vanishes on both the spherical and rival graphs. Their tangents agree by continuity. If the graphs separate, the cusp proof rescales at actual gaps approaching zero on one side of the fixed spherical graph. Passing to a subsequence chooses the side; the second graph's zero trace is known on that side regardless of exterior connectivity. The spherical wall supplies local Dirichlet doubling for the fixed real field on either side. The two-parallel-plane, polynomial-growth harmonic limit contradiction in that proof now gives local equality. Thus patch equality is relatively open and closed on \(\Gamma\), and the connected compact component is precisely the whole sphere.

In particular, if the competing boundary is connected, a **single** semialgebraic relatively open patch suffices for equality of the obstacles at every frequency. This also applies to disconnected rivals if every boundary component has at least one such patch, since disjoint components cannot each equal the same sphere. **Limitation.** One algebraic patch controls its own component when other components are unrestricted.

A still weaker condition on a component is that it contains one connected semialgebraic *curve* on which the pair \((r,s)\) varies. The projected semialgebraic curve has dimension at most one. The meridian argument again forces \(r=a\) and nonconstant \(s\). The spherical normal derivative \(q=\partial_r U(a,s)\), with radial derivative at fixed direction, is a real-analytic function of the axial coordinate on the interior latitudes by the normally convergent differentiated angular expansion. It is not identically zero on any interval: that would give zero Cauchy data for \(U\) on an open spherical patch, contradicting continuation to the incident asymptotic at infinity. The curve therefore contains a point at an interior latitude with \(q\ne0\). A real projection of the complex field there has nonzero normal derivative, so its unique local zero hypersurface is the true sphere by the implicit function theorem. Since the rival wall also has zero trace, this gives a relatively open patch of equality, and the same propagation proof applies. The qualification on \((r,s)\) excludes circles of latitude, which by themselves supply no interval of axial coordinates.
