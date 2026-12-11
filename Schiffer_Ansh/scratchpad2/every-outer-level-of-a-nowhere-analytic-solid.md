# Every exterior conformal level of a nowhere-analytic planar solid is identifying

Let \(K_0\) be a filled planar \(C^2\) Jordan solid whose boundary contains no nonempty real analytic open subarc. Write \(E_0=\mathbb C\setminus K_0\), and let \(f\) be its normalized exterior conformal map from \(|t|>1\), with \(f(t)=ct+O(1)\) at infinity and \(c>0\). Let \(D\) be the solid bounded by \(f(e^L\mathbb S^1)\), for any \(L>0\).

**For every \(k>0\) and every prescribed single traveling plane, the full complex sound-soft far field of \(D\) distinguishes it from every other admissible planar sound-soft obstacle.** No regularity or topology restriction beyond admissibility is placed on the rival, including disconnected rivals. The true wall here is entirely analytic. The case \(L=0\) is the [nowhere-analytic theorem](nowhere-analytic-one-plane.md).

In fact the true field has a continuation throughout \(E_0\), with no real common zero arc there off its true wall. To show this, continue both quadratures independently in the two characteristics. At a putative finite endpoint on the auxiliary boundary, a known zero of the field is available at a **free** second characteristic, from the true wall. A second zero determines the continuation of \(f\) itself.

## 1. The full product above the auxiliary exterior

Use independent characteristics \(z=x_1+ix_2,w=x_1-ix_2\). Write \(A,B\) for the log parameters, \(X(A)=f(e^A)\), \(Y(B)=f^\#(e^B)\), \(f^\#(t)=\overline{f(\bar t)}\). Thus \(X,Y\) map their right half-planes to \(E_0,E_0^*\), where \(E_0^*=\{\bar z:z\in E_0\}\). They and their first derivatives extend continuously to every finite boundary point, with nonzero derivatives, by conformal boundary regularity. Let \(U=(U_1,U_2)^T\) be the vector of the two real quadratures continued on the product of log covers. Set \(p=k^2/4\).

Initially \(U\) is known for \(\Re A,\Re B>L\) from the physical single layer and its reflected conjugate. It is holomorphic there and \(C^1\) to both finite edges on bounded log ranges, by the logarithm and Cauchy integral estimates of the [finite-wall lemma, §1](finite-wall-free-characteristic.md). On that product and the physical rim it satisfies
\[
 U_{AB}=-pX'(A)Y'(B)U,\qquad U(A,2L-A)=0\quad(\Re A=L).
\]

Here is a continuation proof that only uses the given conformal map up to its auxiliary boundary. For \(0\le\Re A\le L,\ \Re B\ge L\) solve
\[
 U(A,B)=U(L,B)-U(L,2L-A)
 -p\int_L^A X'(a)\int_{2L-A}^B Y'(b)U(a,b)\,db\,da .       \tag{1}
\]
Use straight segments. In successive iterations the first variable runs on nested segments from \(L\), in order. The second remains in the convex hull of \(B,L,2L-A\). On each bounded box this gives a convergent series with bound \(C_0 C_1^j/j!\) for term \(j\), from the first variable alone. The result is continuous on closed bounded subboxes and holomorphic in the two open variables by iteration. The endpoint differentiation formulas give continuous first derivatives, since the integrals have continuous integrands on the closure and the input traces are \(C^1\). For \(\Re A=L\), the known trace satisfies the same identity by integrating the mixed equation and using the physical rim, so uniqueness of the iteration gives matching values. Interchange the variables for the opposite strip. In particular both traces \(U(A,L)\), \(U(L,B)\) are now known on their entire right half-planes, holomorphic across the old seams by Morera's theorem.

The ordinary rectangle equation with these axis traces and corner \((L,L)\) gives a joint holomorphic \(U\) on both right half-planes, \(C^1\) to finite boundary points, again by iteration. It agrees with (1) and the initial solution by rectangle uniqueness. In particular
\[
                       U(A,2L-A)=0\qquad(0<\Re A<2L).       \tag{2}
\]
The paired period \((2\pi i,-2\pi i)\) is zero by continuation. The real slice \(B=\bar A\) is consequently a single-valued real vector of Helmholtz solutions on \(E_0\), with \(C^1\) values to its wall. The two quadratures remain independent by the traveling asymptotic. Below write \(\mathcal U(z,w)\) for this same vector on specified physical characteristic lifts.

There is no shifted copy \(U(A,2L-A+2\pi i j)\equiv0\) with \(j\in\mathbb Z\setminus\{0\}\). The total \(U_1+iU_2\) changes by a nonzero constant times \(jP(z,w)\), where \(P\) is the entire regular Herglotz wave with density the measured far field \(F\), by the Hankel logarithm on the original exterior and continuation. If a shifted copy existed, (2) would make this wave vanish on the true wall. With the physical single-layer density \(\mu\) on that wall one has \(F(\omega)=c_k\int e^{-ik\omega\cdot x}\,d\mu(x)\), \(c_k\ne0\). Pairing \(\overline P\) with \(\mu\) then gives \(c_k^{-1}\int|F|^2=0\), impossible by Rellich and the nonzero incident trace.

## 2. Uniform estimates, including the auxiliary wall

The continued scattered field is outgoing and has \(C^1\) traces on \(\partial K_0\). Green representation over this auxiliary wall gives a single and a double layer. Their continuations coincide with the constructed germs by uniqueness from the physical diagonal. With \(H=\Re A,\ J=\Re B\), they satisfy the all-sheet estimate of the [single-component proof, §3](nowhere-analytic-one-plane.md)
\[
 |W|+|\widetilde W|
        \le C(1+|A|+|B|)\exp(C e^{(H+J)/2}),                      \tag{3}
\]
for the scattered field and its reflected conjugate. The same proof handles the single layer and every term of the differentiated Hankel series with a remaining logarithm. Extra polynomial factors in \(e^H,e^J\) are absorbed in the exponential. For the double layer there are also Cauchy denominators \(1/(z-y)\), \(1/(w-\bar y)\) from differentiating a logarithm in the source \(y\). Subtract the constant term of the regular multiplier \(J_0(k\sqrt{(z-y)(w-\bar y)})\) before estimating the remainder, which cancels those denominators. The constant terms give ordinary Cauchy integrals of Hölder densities, bounded up to the wall from the free side. Indeed the double-layer trace density is \(C^1\) and the unit normal is \(C^1\) here. These singular integral terms do not depend on the log sheets. This verifies (3) uniformly even when one argument lies on the auxiliary edge.

In particular for fixed finite \(z\) up to that edge the first component \(\mathcal U_1(z,\cdot)\) cannot vanish identically on a free disk. Continue on a bounded-argument lift to infinity in \(w\), where the incident cosine grows on a suitable ray like \(\exp(c|w|)\), contradicting (3). The same holds with variables interchanged. In the characteristic variables \(\mathcal U_{zw}=-p\mathcal U\), also up to the one-sided edges by the mixed equation.

## 3. A nonprimary zero branch cannot end with one free characteristic

Take an irreducible component of the joint zeros in the product of the right half-planes, carrying a complexification of a real zero arc **off** the true wall. Suppose a path on it reaches a finite pair \((A_0,B_*)\) with \(\Re A_0=0,\ \Re B_*>0\). The following argument takes place in bounded log charts. It would force an analytic arc of \(\partial K_0\).

First select a second zero graph \(B=T(A)\) up to an open interval of the imaginary axis near \(A_0\), on the same component. Here are the selection details. Isolate the zero of \(U_1(A_0,\cdot)\) at \(B_*\) by a small disk in the free half-plane, possible by §2. Its roots for nearby \(A\) are encoded by a monic polynomial using contour power sums. Its coefficients are holomorphic on the half-patch and \(C^1\) up to the edge. For the maximal distinct-root count \(d\) on that half-patch, the Hankel determinant of power sums in orders \(i+j,\ 0\le i,j<d\), is nonzero somewhere by the Vandermonde formula. Its zeros in the open half-patch are discrete, and it cannot vanish along a whole interval of the edge by one-sided uniqueness. Start on the given tail avoiding that discrete set, possible because the first projection is nonconstant and tends to the edge. Follow its selected root through the complement of the discrete set to a small edge interval where the determinant is nonzero. The isolated cluster mean gives \(T\) there, holomorphic and \(C^1\) to that edge, and \(U_2\) still vanishes there by continuation. This is the [unramified selection argument](unramified-wall-endpoint.md).

Write \(g(A)=Y(2L-A)\) and \(Z(A)=Y(T(A))\). These zeros are distinct on a smaller edge interval. Otherwise one-sided uniqueness and exterior univalence imply \(T=2L-A+2\pi i j\) on a patch. For \(j\ne0\) this was excluded in §1, and \(j=0\) contradicts the original off-wall germ by irreducibility. The second graph is nonconstant by §2.

Regard \(V(w)=\mathcal U(X(A),w)\) as a vector depending on \(A\), on a fixed bounded simply connected patch on the \(w\)-cover containing the two chosen lifts as **interior** points. The physical differential \(dw\) is used there. Define
\[
       q=V_w(g),\qquad r=V_w(Z),\qquad H_0=\int_g^Z V(w)\,dw .
\]
On a smaller edge interval both vectors \(q,r\) are nonzero, by one-sided uniqueness and Cauchy uniqueness on a nonconstant noncharacteristic graph. More explicitly an identically zero \(w\)-derivative along either graph also makes the first derivative zero there by the zero identity, which is impossible on an ordinary noncharacteristic subarc. At \(g\) the projective direction of \(q\) cannot be constant on an edge interval. A fixed complex linear dependence would propagate along the holomorphic graph (2) by one-sided uniqueness, then give a dependence of the two physical conormals on the true wall and hence of the physical quadratures.

Differentiate with respect to \(A\), writing primes for this derivative, also tangentially at the edge. The mixed equation and the two zero conditions give
\[
       V'(w)=-qg'-p X'\int_g^w V(\eta)\,d\eta,\qquad
                rZ'=qg'+p X'H_0 .                               \tag{4}
\]
We recover \(X',Z'\) as analytic functions of the unknowns and the known \(g,g'\), on some smaller interval.

* If \(r,H_0\) are independent somewhere, solve the two scalar equations in (4).
* Otherwise \(q,r\) are collinear throughout, since \(g'\ne0\). Take component labels with \(q_2 r_2\ne0\) and let \(e=q_1/q_2=r_1/r_2\). This is a nonconstant \(C^1\) function on the interval, so \(e'\ne0\) on a smaller interval. The mixed derivative at each zero vanishes. Consequently
\[
 e'=\frac{(V_{1,ww}(g)-eV_{2,ww}(g))g'}{q_2},\qquad
 Z'=\frac{e' r_2}{V_{1,ww}(Z)-eV_{2,ww}(Z)} .
\]
  Both second derivatives are interior evaluations, so no reflection of the ratio is required. If \(H_0\ne0\) somewhere, solve one component of (4) for \(X'\).
* If \(H_0=0\) throughout the last interval, differentiate it using (4). The result is
\[
         0=-(Z-g)qg'-p X'\int_g^Z (Z-w)V(w)\,dw.
\]
  Since \(Z\ne g\), one component determines \(X'\).

These are analytic ODEs for \(X,Z,V\) on a neighborhood of an edge point. One may use bounded holomorphic \(V\) with the supremum norm on a small thickening of a compact joining path in the \(w\)-cover. Primitives are bounded operators by uniform joining lengths, and all required evaluations including derivatives are strictly interior. The given edge family is \(C^1\) in this norm by joint continuity of the derivatives on a slightly larger patch. Picard iteration or analytic ODE existence gives a holomorphic solution about the edge point, agreeing on the edge by uniqueness of the tangential ODE. Thus \(X\) on an imaginary-axis interval is real analytic with nonvanishing derivative. The corresponding auxiliary wall subarc is analytic, contrary to the hypothesis. This rules out the proposed endpoint and, by exchange, the opposite endpoint.

## 4. Excluding all other real zero arcs

Apply the [disk and singular harmonic argument](nowhere-analytic-one-plane.md) to this same nonprimary component in the log product. For clarity, normalize its analytic curve and take the universal covering disk. The coordinate maps \(A,B\) to right half-planes have finite radial limits almost everywhere by Fatou and boundary uniqueness for their Cayley transforms. Both limits cannot be interior, by local properness of the normalization and the evenly covered neighborhood argument. Exactly one interior limit was excluded in §3. Thus \(\Re A,\Re B\) have zero radial limits almost everywhere. Estimate (3) and the two opposite incident exponentials give
\[
 |\Im(c\bar\delta e^A+c\delta e^B)|
 \le C\big(e^{(\Re A+\Re B)/2}+\log(2+|A|+|B|)\big),\qquad
 \delta=d_1+i d_2 .
\]
Indeed \(X(A)-ce^A\) and \(Y(B)-ce^B\) are bounded. The singular harmonic lemma yields \(\Re A=\Re B\), so \(A-B\) is an imaginary constant. On the real arc \(B=\bar A\) this gives constant angle. Vanishing propagates along that whole conformal radius in \(E_0\) to infinity, impossible for the physical total.

## 5. Arbitrary competitors, including those inside the auxiliary solid

Let \(K\) match. A point of \(K\) outside \(D\) would give an exposed real zero arc outside \(D\) by the last-exit argument in the exterior of \(D\). Thus \(K\subseteq D\), and by [same-sided contact](../scratchpad/contact-audit.md) either \(K=D\) or \(K\Subset D^\circ\). In the latter case a point of \(K\) in \(E_0\) gives, by the same last-exit argument in \(E_0\) using the continued field, a real zero arc off the true wall, again impossible. Consequently \(K\subseteq K_0\).

If \(K=K_0\), the original [nowhere-analytic theorem](nowhere-analytic-one-plane.md) excludes equality. Otherwise choose a nonempty open patch of \(\partial K_0\) free of \(K\). Such a patch exists since the exterior of \(K\) is connected and the whole enclosing Jordan wall cannot be in \(K\) under strict inclusion. The two-characteristic field of \(K\) is then holomorphic on an ordinary product chart through a point of that patch and the free second characteristic \(Y(2L-A)\), with the appropriate lift. Indeed choose the sheet by continuation from the true wall through \(E_0\times E_0^*\), where it agrees with \(U\) by the physical equality and uniqueness on the product of the covers. The first component therefore satisfies
\[
         \mathcal U_{K,1}(X(A),Y(2L-A))=0
\]
up to the edge on that patch. Its first characteristic derivative cannot vanish throughout the patch, since one-sided uniqueness would propagate this vanishing to a noncharacteristic subarc of the graph in the interior, where both derivatives would then vanish, contradicting Cauchy uniqueness. The implicit function theorem now continues \(X(A)\) across a subinterval since \(Y(2L-A)\) is already holomorphic there. This contradicts the nowhere-analytic auxiliary wall and finishes the proof.

## 6. Arbitrary auxiliary curves, including partially analytic physical walls

Here is a more general version with the **true** parameter rim now normalized to one. Let \(\Omega\) be the unbounded exterior of a \(C^2\) Jordan curve strictly inside the unit disk, enclosing zero. Suppose the true conformal map \(f\) is holomorphic and injective in \(\Omega\), has a simple pole at infinity and extends as a regular \(C^2\) embedding up to \(\partial\Omega\). Assume \(f\) has no holomorphic continuation through any point of \(\partial\Omega\). Then the filled true wall \(f(\mathbb S^1)\) is identified by each prescribed wave against every admissible rival. Neither a circular auxiliary curve nor absence of analytic subarcs of the **physical** auxiliary boundary \(f(\partial\Omega)\) is required.

Write \(E_0=f(\Omega)\) and \(K_0=\mathbb C\setminus E_0\). The no-continuation condition is a condition on the parameter function, precisely what the ODE proves at a hypothetical second endpoint. The original circular statement falls under the same argument with only \(C^1\) conformal regularity and the stipulated \(C^2\) physical wall. In that case an extension through any point would give an analytic auxiliary wall subarc because the auxiliary parameter circle is analytic.

We detail the changes to §§1–5.

1. Put \(S=\{A:e^A\in\Omega\}\), \(S_-=\{A\in S:\Re A<0\}\). Both are connected and simply connected, as the exponential covering restricted to the exterior and to the intervening ring, respectively. In each case the inclusion into \(\mathbb C^*\) induces an isomorphism on fundamental groups by winding. Use \(S\) for \(A\) and its conjugate for \(B\). In (1) take \(L=0\), \(A\in S_-\) and choose the first integration path from 0 to \(A\) within this strip, allowing the initial endpoint and any limiting edge endpoint. All \(-a\) along that path are in the closed outer half-plane. Picard iterates are holomorphic in the two open variables and independent of the first path by primitives in the simply connected strip. Indeed for fixed \(A,B\) the inner integral uses the fixed endpoints \(-A,B\) in the outer half-plane, and its dependence on \(a\) is holomorphic. On iteration one may choose successive first paths to be subpaths of the initial path. The inner paths remain in the bounded convex hull of \(B\) and the negatives of the first path. This gives the same factorial bound as in §1. Local uniformity to finite boundary patches follows by using one fixed access and bounded-length local paths in the \(C^2\) charts. The derivative, gluing and full rectangle arguments now apply unchanged, using primitives on \(S\) and its conjugate. The primary identity is \(U(A,-A)=0\), including all \(A\in S_-\).

2. The physical exterior \(E_0\) is the exterior of a \(C^2\) Jordan solid. For the estimate and the singular harmonic lemma use the **normalized exterior Riemann map of \(K_0\)**, say \(\chi\), with true physical coordinates \(z=\chi(e^a),\ w=\chi^\#(e^b)\). The covering coordinates \(a,b\) now range in right half-planes. They are related to \(A,B\) by biholomorphic changes of universal covers, chosen to respect the physical diagonal. Both changes extend locally to finite edges with nonzero derivative by conformal boundary regularity, or directly by taking local logarithms of the boundary changes in the plane. Thus (3) holds with \(a,b\) in place of \(A,B\). The angular conclusion in §4 concerns \(\chi\)-radii, along which continuation to infinity gives the same contradiction.

3. For §3 use \(A,B\) again and \(g(A)=Y(-A)\), holomorphic on an ordinary neighborhood of the auxiliary parameter edge because its reflected argument has positive real part. Parametrize that edge locally by a regular \(C^2\) function \(A=A(s)\). Primes along it mean \((A'(s))^{-1}d/ds\). All the tangential and interior identities have the same form. The ODE at a chosen edge point is holomorphic in \(A\), with all characteristic evaluations strictly interior. Its local holomorphic solution agrees on the curvilinear edge by uniqueness of the ordinary equation in \(s\) with the factor \(A'(s)\). Therefore \(X\) continues holomorphically across that edge, by gluing along a \(C^1\) arc with equal continuous boundary values. This last step uses only Morera's theorem. It contradicts the hypothesis on \(f\), regardless of the regularity of the image arc beyond \(C^2\).

4. For \(K\subsetneq K_0\), §5 again proves a continuation of \(f\) through an auxiliary edge point. It remains to address \(K=K_0\) when its physical boundary contains an analytic subarc. On such a subarc the Dirichlet solution of \(K_0\) has a real analytic extension by analytic boundary regularity. Its complexification gives a holomorphic solution in a product disk about a point \((z_0,\bar z_0)\) of the physical diagonal. This first-coordinate extension propagates to the required free second lift \(Y(-A_0)\), \(X(A_0)=z_0\). To see this, start the second coordinate at a free point in the product disk and join it to that lift along a compact path on the free cover. Take the first-coordinate side of a Goursat rectangle from a nearby fixed free \(z_1\) to the disk about \(z_0\). Along the initial second edge the solution is already given in that disk, and on \(z=z_1\) it is known throughout the joining path. The rectangle series converges on a small thickening of the path by the two ordered integrations and agrees on the free part by uniqueness. This supplies the first-coordinate extension for the selected log sheet. The implicit argument in §5 again contradicts the no-continuation hypothesis. If the physical boundary has no analytic arc the \(L=0\) theorem already applies.

The hypothesis still requires a univalent continuation domain with regular boundary and no holomorphic exit through its finite parameter edge. A single isolated singularity of an otherwise extendible chart does not meet that condition.

## 7. Approximation in an analytic collar, with every nonzero small perturbation identifying

Take any normalized regular univalent exterior map \(F\) admitting a univalent holomorphic extension across the unit circle. Fix any \(r<1\) strictly inside a collar on which \(F\) is still regular and injective on and outside \(|t|=r\), with holomorphic extension across that smaller circle. Define
\[
        h(t)=\sum_{j\ge1} e^{-\sqrt{2^j}}\,(r/t)^{2^j},
                \qquad F_\epsilon(t)=F(t)+\epsilon h(t).
\]
For **every sufficiently small nonzero** complex \(\epsilon\), the solid bounded by \(F_\epsilon(\mathbb S^1)\) is identifying for every \(k>0\) and every direction separately. The maps converge in every fixed \(C^j\) norm of their difference even on the closed exterior \(|t|\ge r\). They converge holomorphically on the same open collar, so the true walls need not acquire any loss of regularity.

Indeed the series and all derivatives converge absolutely to the smaller circle. In \(x=r/t\) the series has no continuation through a dyadic root of unity \(\omega\). After removing finitely many terms, the series at \(x=\omega y\) has positive coefficients and convergence radius one. If it were analytic near \(y=1\), its Taylor series about one would converge at \(1+b\) for some \(b>0\). Termwise derivatives at one and nonnegative summation would then imply convergence of the original series at \(1+b\), by the binomial theorem. This contradicts divergence of its individual terms. Dyadic roots are dense, so every boundary point obstructs continuation.

The unperturbed difference quotient \((F(s)-F(t))/(s-t)\) is bounded away from zero on the closed exterior. At the diagonal use regularity, and when either argument tends to infinity its limit is the nonzero leading coefficient by the exterior expansion. The quotient of \(h\) is uniformly bounded by the series and
\[
             \frac{|(r/s)^n-(r/t)^n|}{|s-t|}\le n/r
                 \qquad (|s|,|t|\ge r).
\]
Thus \(F_\epsilon\) is still regular and univalent on this closed exterior. It has no analytic continuation through any smaller-circle point. Section 6 proves the assertion. One can preserve any prescribed finite number of exterior jets at finitely many marks strictly outside \(|t|=r\), including finitely many Laurent coefficients at infinity, by multiplying \(h\) by a nonzero polynomial in \(1/t\) with the required zeros. This preserves the obstruction and the bounded difference quotient.

More generally if \(F\) is only a regular \(C^2\) embedding up to that smaller circle and holomorphic outside, there are at most **countably many** small \(\epsilon\) for which \(F_\epsilon\) has any holomorphic continuation through the smaller circle. Indeed the open sets of continuation on that circle for different \(\epsilon\) are disjoint, since their difference is a nonzero multiple of \(h\). The circle has a countable basis. Every remaining small perturbation is again identifying. Neither approximation result proves uniqueness for the unchanged analytic map when it does have further continuation.
