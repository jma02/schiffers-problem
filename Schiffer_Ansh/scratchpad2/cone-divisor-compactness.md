# Frequency finiteness by exclusion of joint divisors on a Laurent cone

Fix a prescribed incident direction on a finite Laurent host
\[
 f(t)=a t+a_0+\sum_{j=1}^m b_j t^{-j},\qquad ab_m\ne0,\qquad m\ge2 .
\]
Use the native lift of the physical sound-soft field. A **joint divisor point** means a real point in frequency and lifted space through which the two real quadratures have a nonconstant common holomorphic factor vanishing there after local complexification. The issue here concerns the pole \(t=0\) of the lift, where the physical coordinate \(f(t)\) describes an \(m\)-sheeted cone.

**Result.** For a regular univalent exterior map of the displayed form, only finitely many frequencies in any compact positive band admit a different sound-soft rival for a prescribed incident direction. The bound on their count can be chosen independently of the direction. The rival can change arbitrarily with frequency within the usual class of bounded planar solids with one-sided \(C^2\) walls and connected exterior. The conclusion includes protruding and disconnected rivals.

The main step is that joint divisor points on any compact positive frequency band stay a positive parameter distance from \(t=0\). The argument allows nodes at which both leading angular amplitudes vanish to arbitrary finite orders, including unequal orders. Section 5 gives the passage from this compactness to the theorem.

## 1. Uniform asymptotics in a bounded radial translation

Choose the real cone coordinates
\[
              R=k|f(t)|,\qquad \theta=\arg f(t)\pmod {2\pi m}.
\]
The angular coordinate includes the inverse sheet. The finite critical values stay in a compact disk, so this is an analytic coordinate change near the end. In these coordinates each real quadrature \(u\) solves the standard equation \(u_{RR}+R^{-1}u_R+R^{-2}u_{\theta\theta}+u=0\). For real \(R_j\to\infty\), complex \(h\) in a fixed bounded disk and \(R=R_j+h\), the following expansions hold through arbitrary fixed \(J\):
\[
 \sqrt R\, u(k,R,\theta)
     =e^{iR}\sum_{\ell=0}^{J}R^{-\ell}P_\ell(\partial_\theta)a(k,\theta)
       +e^{-iR}\sum_{\ell=0}^{J}R^{-\ell}\overline{P_\ell}(\partial_\theta)
                             a^\#(k,\theta) + O(R_j^{-J-1}).             \tag{1}
\]
Here \(a^\#(k,\theta)=\overline{a(\bar k,\bar\theta)}\). The expansion is locally uniform and holomorphic on complex neighborhoods of the real angular circle and each fixed positive \(k\). The differential polynomials satisfy
\[
      P_0=1,\qquad P_{\ell+1}
           =\frac{\partial_\theta^2+(\ell+1/2)^2}{2i(\ell+1)}P_\ell .
                                                                    \tag{2}
\]
This follows by substitution of \(e^{iR}R^{-1/2}\) times the amplitude series, or by the Hankel coefficients.

Here are the modal details ensuring that the use of asymptotics does not split a divergent infinite Hankel series. Put \(X=f(t),\,Y=f^\#(v)\) in independent coordinates, both on their inner inverses at large modulus. If \(S\) is the outgoing physical scattered single layer on those large coordinates, the total \(U\) on this end has logarithmic jumps opposite to the outer sheet's after **\(m\)** positive turns of either \(X\) or \(Y\). Indeed that loop turns the corresponding parameter once negatively. The physical layer incurs \(m\) times its original jump. Hence \(U+S/m\) is single-valued on the product in \(X^{1/m},Y^{1/m}\). See the [native mixed-sheet period argument](analytic-end-exclusion.md).

On a fixed large compact \(X\)-annulus the growth as \(Y\to\infty\) on the inner sheet is bounded by \(\exp(C|Y|^\sigma)\) for some \(\sigma<1\), and conversely. One may use \(\sigma=(m+1)/(2m)\) by the [characteristic upper bound](analytic-end-exclusion.md), uniform on smaller complex \(k\)-neighborhoods. Concretely, the exterior edge on the opposite characteristic has at most exponential growth in the exterior coordinate, by the compact source layer and the incident exponential. On the reflected parameter path out to size \(T\) the exterior characteristic has variation \(O(T)\), the inner characteristic \(O(T^m)\). The triangular Volterra bound with zero diagonal costs \(\exp(C T^{(m+1)/2})\) by the iterated rectangular kernels. These bounds are locally uniform for complex \(k\) by analyticity of the exterior solution operator and the use of absolute values in the continuation estimates. The added layer has order at most \(1/2\) on either edge.

Expand \(U+S/m\) in its double Laurent series with exponents \(r,s\in m^{-1}\mathbb Z\). The coefficients satisfy
\[
       (r+1)(s+1)c_{r+1,s+1}=-(k^2/4)c_{r,s}.
\]
A nonzero descending diagonal must terminate at exponent zero in one coordinate. Otherwise iterating downwards grows faster than exponential by the two factorials, impossible by Cauchy estimates on fixed product circles. Thus each diagonal is a linear combination of regular terms \(J_\nu(R)e^{\pm i\nu\theta}\), \(\nu\in m^{-1}\mathbb Z_{\ge0}\), and for noninteger \(\nu>0\) also \(J_{-\nu}(R)e^{\pm i\nu\theta}\). The regular coefficients are bounded by \(C B^\nu/\Gamma(1+\nu)^\delta\), \(\delta=1/\sigma-1>0\), and the singular ones by \(C B^\nu/\Gamma(1+\nu)\). Indeed the coefficient at \(X^\nu Y^0\) is bounded by \(C B^\nu/\Gamma(1+\nu)^{1/\sigma}\) on taking the first radius of order \(\nu^{1/\sigma}\). Multiply by \((2/k)^\nu\Gamma(1+\nu)\). For \(X^{-\nu}Y^0\) use fixed radii and the gamma reflection identity on the nonintegral lattice. The other coordinate is identical. The argument applies to the real quadratures by adjoining the reflected conjugate series, and all coefficients are locally holomorphic in \(k\).

For \(\nu\le R_j^{1/4}\), the ordinary fixed-order Hankel expansions through \(J\) have normalized errors bounded by \(C_J B_J^\nu(1+\nu)^{2J+3}R_j^{-J-1}\). For detail start with the finite set of orders in \([0,2]\) of this lattice. Use the order recurrence \(H_{\nu+1}=2\nu H_\nu/R-H_{\nu-1}\), after removing \(\sqrt{2/(\pi R)}e^{\pm i(R-\nu\pi/2-\pi/4)}\). The truncated recurrence has a single error term of order \(R^{-J-1}\) times a polynomial of degree at most \(2J+1\) in \(\nu\), by the explicit fixed-order coefficients. Induction gives the stated bound; negative orders follow from the Hankel identities. Sum against the coefficient estimates on compact complex angular strips. For \(R_j^{1/4}<\nu\le R_j\), the same recurrence bounds the Hankel terms by \(C^{1+\nu}\), negligible against either factorial. For \(\nu>R_j\) use the Poisson integral bound
\[
 |J_\nu(R)|\le e^{|\Im R|} (|R|/2)^\nu/\Gamma(1+\nu)
\]
for the regular terms, and the recurrence bound \(C^{1+\nu}(1+\nu/R_j)^{\nu+1}\) for the singular terms. Thus both tails are smaller than every fixed inverse power. The additional compact physical layer has the ordinary uniform Hankel expansion directly under its integral. This proves (1), including its complex uniformity. See [large-argument formulas](https://dlmf.nist.gov/10.17), [order recurrences](https://dlmf.nist.gov/10.6), and [Poisson integral](https://dlmf.nist.gov/10.9.E4).

At each real \(k\) the two real phases have real-linearly independent outgoing amplitude functions \(a,b\). Otherwise a real combination with zero outgoing amplitude also has zero incoming amplitude, hence vanishes on the cone by the ordinary radial Bessel ODE in every mode. Continue back to the physical exterior, where no nonzero real quadrature of the plane plus outgoing decay vanishes identically.

## 2. The low-frequency input and the limiting hypersurface

The needed input is one positive \(k\) at which \(a,b\) have **no common real angular zero** and
\[
                        a b^\#-b a^\#\not\equiv0
                                                        \tag{3}
\]
as an angular function. Both facts follow from the [low-frequency cone estimates, §5](cone-low-frequency.md). In particular the determinant in (3) cannot vanish on an open set of \((k,\theta)\), by real analyticity on the connected cylinder.

Let \(B\subset(0,\infty)\) consist of limits \(k_*\) of real joint divisor points with \(R_j\to\infty,\ k_j\to k_*\). This set is closed in the positive axis by diagonal selection. Pass to a subsequence with \(\theta_j\to\theta_*\), \(e^{iR_j}\to\omega\). In \((k,\theta,h)\) the translated normalized phases tend to
\[
    L_a=\omega e^{ih}a +\bar\omega e^{-ih}a^\#,\qquad
    L_b=\omega e^{ih}b +\bar\omega e^{-ih}b^\# .
\]
They have a common analytic hypersurface germ through \((k_*,\theta_*,0)\). Indeed choose a complex line through that point restricting both limiting functions to nonzero germs. A small disk on it isolates their zeros. On a product with small transverse polydisk the respective Weierstrass polynomials for the translated functions exist with fixed degrees by contour power sums. The common factor at each approaching point projects to an open set under this finite projection, so the polynomial resultant vanishes identically on the base. The limiting polynomials have the same property. This proves the germ assertion since the disk contains no other limiting zeros over the original center.

By (3) the hypersurface lies over a proper plane curve in \((k,\theta)\). Each two-dimensional irreducible germ there is a component of that curve times the \(h\)-disk. Varying \(h\) gives \(a=b=a^\#=b^\#=0\) on its base. In particular \(a(k_*,\theta_*)=b(k_*,\theta_*)=0\), so the frequency in the low-frequency input is **outside** \(B\). Each base curve has nonconstant \(k\), since the amplitude functions on a fixed real \(k_*\) are nontrivial.

## 3. Moving the radial phase

We need to move from \(h=0\) to a generic real \(h\) while preserving a common angular root. Use the generic-line projection in §2. Its limiting common hypersurface contains a vertical \(h\)-segment at \((k_*,\theta_*)\). To justify persistence at points on that segment, take a subsequence of the translated common **monic gcd polynomials** in the line variable, of constant positive degree. First take the monic gcd over the field of meromorphic functions on the base, then extend the locally bounded symmetric functions of the selected roots across the exceptional analytic set by removability. Monic division gives the factor identities on every fiber. The coefficients form a normal family by the fixed root bound. The limiting monic polynomial still divides both limiting functions by monic division or convergence of the complementary factors. Its hypersurface through the center consists of products with the \(h\)-disk as above, hence contains the indicated segment. Therefore every nearby point of the segment is approached by translated common divisor points, by continuity of roots on the corresponding line.

Choose arbitrarily small real \(h_0\) on this segment where the limiting angular slices are nontrivial and satisfy the generic conditions of §4. Take an angular disk isolating their central roots. On a smaller product in \(k,h\) the translated polynomials in \(\theta\) have positive fixed degrees. Their resultant vanishes identically by finite projection since the approaching common divisor points lie in this product. Those points may be complex. Only their existence is needed.

## 4. The Hermite scale and a real branch

Change the two real phases by a fixed real invertible matrix if necessary. At \(k=k_*\) write their first angular terms at \(\theta_*\) as \(a_l(\theta-\theta_*)^l\), \(b_n(\theta-\theta_*)^n\), with positive finite \(l,n\). Arrange that \(l\ne n\) or \(a_l,b_n\) are real-linearly independent by subtracting a real multiple in the equal-order proportional case. The independence in §1 guarantees termination.

For \(h=h_0\), take \(X=\sqrt{R_j}(\theta-\theta_*)\) and \(\lambda=\omega e^{ih_0}\). Multiply the first normalized expression (1) by \(R_j^{l/2}\). On compact \(X\)-disks it converges to the polynomial
\[
               \lambda a_l H_l^+(X)+\bar\lambda\bar a_l H_l^-(X),
\qquad H_l^\pm=\exp\!\left(\pm\frac{\partial_X^2}{2i}\right)X^l .
\]
Indeed only the top derivatives in (2) survive this scaling, and any \(J>l/2\) suffices. The second limit is the corresponding expression with \(b_n,n\). Each \(H_j^\pm\) is a complex dilation of the real probabilists' Hermite polynomial, by the factors \(e^{\pm i\pi/4}\), in either order. Their nonzero roots lie on two distinct lines, and zero is a simple root precisely for odd \(j\). These facts also follow by the real Gaussian orthogonality and parity of the ordinary Hermite polynomials.

For generic real \(h_0\) these limiting polynomials have full degrees and have no common root except possibly \(X=0\), which is then simple for both. Indeed eliminate \(\lambda^2\) to obtain
\[
             a_l\bar b_n H_l^+H_n^- - \bar a_l b_n H_l^-H_n^+ .
\]
This polynomial is nonzero. Its leading coefficient suffices unless \(a_l\bar b_n\) is real, in which case the next coefficient uses \(l(l-1)\ne n(n-1)\). Each of its finitely many nonzero roots can be a common root for at most finitely many phases because \(H_l^+,H_l^-\) have no common nonzero root. Exclude also phases killing the leading terms, an even-order constant term or an odd-order linear term.

At this \(h_0\) the fixed small angular disk may be chosen so both limiting angular functions at \(k_*\) have no other root there. The translated equations each have exactly their respective \(l,n\) roots inside, counted with multiplicities. All are on the bounded \(X\) scale by the full-degree polynomial limits and Rouché on a sufficiently large fixed \(X\)-circle. Since a common root exists, there must be the central simple root in both limits. For every sufficiently large \(j\) there is therefore exactly one common angular root at \(k_*,h_0\), simple for both, and it is real by conjugation.

Take the monic gcd in the angular variable over the fixed \((k,h)\)-polydisk as in §3. It has positive degree by the resultant, and degree at most one by this central fiber. Hence its unique root is a holomorphic function of \(k,h\), real on the real polydisk by conjugation and uniqueness of the monic gcd. Each sufficiently large translated pair thus has a joint divisor through a real angular point at every nearby real \(k\) with \(h=h_0\). The neighborhood does not shrink with \(j\). This proves that \(B\) is open. Connectedness and §2 give \(B=\varnothing\).

## 5. No residual frequency divisor and a uniform bound on the exceptions

On the whole real parameter surface \(t\in\mathbb C^*\) divide the two native phases by \(|t|^2-1\). This gives real analytic functions \(u_1,u_2\), jointly analytic also in \(k>0\) and the direction in circle charts by the [joint compact-annulus construction](compact-laurent-incidence-branches.md). Both original phases solve
\[
             \Delta_t u+k^2|f'(t)|^2u=0 .
\]
Neither vanishes identically in space at any real \(k\), by the incident asymptotics in the exterior. At each zero the first nonzero homogeneous spatial term is harmonic, even if \(f'=0\). In the plane it splits into distinct real linear factors. For a zero of either divided phase on the unit circle, simply delete the tangent factor of the circle from this product. Thus at every spatial zero of a divided phase its leading polynomial still splits into distinct real lines.

Fix the direction. Let \(H\subset(0,\infty)\times\mathbb C^*\) be the real support of the common holomorphic divisor of the divided pair in frequency and space, defined locally. We give the details of the projection argument for this surface, following the [exterior frequency proof](../scratchpad/soft-frequency-divisor-audit.md).

* **Local closedness.** At a common zero prepare both functions as monic Weierstrass polynomials in a generic real spatial coordinate \(x\), leaving \(k\) and the transverse real coordinate \(y\) as base variables. After complexification an approaching common hypersurface forces their resultant to vanish on an open base set by finite projection and hence identically. The common monic factor over the meromorphic field extends holomorphically as in §3. It passes through the center since the prepared polynomials specialize to powers of \(x\). Hence the center is in \(H\). A point where either phase is nonzero has an immediate neighborhood disjoint from \(H\).
* **Open projection.** At a point of \(H\) the same positive-degree monic common factor \(g\) is real on the real locus by conjugation and uniqueness. Its spatial restriction at the center frequency is nontrivial and vanishes there. Its leading polynomial divides that of \(u_1\), so it is a product of distinct real lines of positive degree. It takes both signs in every small spatial disk about the point. A pair of opposite signs persists at nearby real frequencies. The intermediate value theorem then gives a real zero of \(g\) and hence a point of \(H\) at each such frequency.
* **Closed projection.** On a compact positive frequency band, §§1–4 keep \(H\) away from the pole at zero since the deleted factor is a unit there. The physical incident plane has modulus one while the scattered part decays uniformly at infinity on the exterior sheet by the usual fixed-contour estimate. Hence the other end is also excluded. Compactness in \(t\) and the first item give closedness of the projection in the positive axis.

At sufficiently small \(k>0\) the [low-frequency cone theorem](cone-low-frequency.md) gives only transverse common zeros inside the unit circle. A spatial common factor there would force dependent gradients, since both phases would vanish along its zero germ. At the rim the same theorem's compact estimate gives a nonzero normal derivative in a real phase, so the divided pair has no common zero there. Outside the circle the [physical low-frequency estimate](../scratchpad/soft-exterior-pointwise-low-frequency.md) gives no common zero either. Thus \(H\) has empty projection at these frequencies. By connectedness \(H=\varnothing\).

It remains to count special frequencies where a common spatial zero arc may occur without any ambient divisor. On each compact positive band \(I\), all matching solids \(K\) are in a fixed physical ball \(\overline B_R\), uniformly in direction. Indeed at a hypothetical farthest point outside that ball the exterior radial ray forces equality of the nonvanishing true field with the zero rival trace. By the [native rival graph, §1](native-laurent-rival-graph.md), every point of \(\partial K\) has at least one preimage under \(f\) on which the native field vanishes. If \(K\ne D\), some open rival wall arc misses the true wall. Otherwise \(\partial K\) is the full Jordan rim by local inclusion and compactness, forcing the same solid. Avoid the finitely many critical values on this arc and use the finitely many local inverse branches. Their closed zero sets cover a subarc, so one contains an open subarc. It gives a common spatial zero arc of the divided pair in the compact annulus containing \(f^{-1}(\overline B_R)\).

At any central \((k_0,d_0)\), cover this annulus by finitely many spatial neighborhoods with the nonvanishing test or the above Weierstrass preparations, now with the direction \(d\) as an additional real analytic parameter. In each prepared box the resultant \(P(y,k,d_0)\) is nonzero as a germ in \((y,k)\) by \(H=\varnothing\) at fixed direction \(d_0\). Choose one fixed real \(y_*\) in the box such that \(P(y_*,k,d_0)\) is nonzero as a germ in \(k\). Any common spatial arc meeting a smaller box projects onto a \(y\)-interval, since the \(x\)-fibers are finite. Therefore it forces \(P(y_*,k,d)=0\) by analyticity in \(y\). Multiply these finitely many tests. The product is nonzero as a germ in \(k\) at the central direction. Weierstrass preparation in \(k\) now bounds the number of exceptional frequencies in a smaller box by a fixed degree for all nearby directions, with zero exceptions for a unit. A finite cover of \(I\times S^1\) proves the uniform bound.

The same finiteness conclusion holds along any prescribed real analytic direction \(d(k)\) on the whole positive axis. Indeed all compact positive band arguments work after analytic substitution, and the low-frequency estimates are uniform in direction. For the latter, the small-frequency determinant in [the cone calculation](cone-low-frequency.md) can be tested at an angle where the displayed leading cosine equals one for the current direction. No limit of \(d(k)\) as \(k\downarrow0\) is needed. For a single such trajectory use the final scalar tests in \(k\) without a free direction parameter.

**Limitation.** The compactness proof needs common divisibility in frequency as well as space. It allows isolated exceptional frequencies at a fixed direction and does not exclude short analytic branches of exceptional pairs that fail to continue to low frequency.
