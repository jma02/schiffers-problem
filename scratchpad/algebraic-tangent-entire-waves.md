# Algebraic wall patches that exclude every entire Helmholtz wave

Let \(Q\) be a real polynomial on \(\mathbb R^n\), \(n\geq2\), irreducible over \(\mathbb C\). Let \(\Gamma\) be an open patch of its regular real hypersurface. For \(a\in V_{\mathbb C}(Q)\), write \(q_a\) for the first nonzero homogeneous Taylor term of \(Q(a+x)\).

**Criterion.** If a nonzero global solution of \((\Delta+k^2)v=0\) on \(\mathbb R^n\) vanishes on \(\Gamma\), every \(q_a\) divides a nonzero homogeneous harmonic polynomial with complex coefficients. This holds at every finite complex point of the hypersurface. At a real point a real harmonic polynomial can be chosen. In particular either of the following geometric conditions rules out every such wave at every frequency.

* At a real point \(a\), the polynomial \(q_a\) has a nonconstant real homogeneous factor of fixed sign.
* The real algebraic hypersurface has a solitary real point, possibly far from \(\Gamma\).

To see that a global real-space Helmholtz solution has an entire extension, the lift \(v(x)e^{kt}\) is harmonic on all of \(\mathbb R^{n+1}\). On a real ball of arbitrary radius \(R\) its Poisson integral gives a holomorphic extension to a complex ball of radius \(R/4\). Indeed for \(|z|<R/4\) and real \(|y|=R\), the quantity \((y-z)\cdot(y-z)\) stays within \(9R^2/16\) of \(R^2\). The positive branch of its inverse power therefore extends holomorphically throughout this ball. Uniqueness identifies the extensions as \(R\) increases. Set \(t=0\).

The restriction of this entire function to the regular complex locus \(V_{\mathbb C}(Q)_{\mathrm{reg}}\) vanishes near \(\Gamma\) by holomorphic uniqueness on a maximally totally real patch. The regular locus of the irreducible affine hypersurface is connected and dense. Hence \(v\) vanishes everywhere on \(V_{\mathbb C}(Q)\). At \(a\) the local equation is reduced, since a repeated analytic factor would make the polynomial and its first derivatives vanish on an open piece of a hypersurface, and hence on the irreducible algebraic hypersurface. The analytic Nullstellensatz gives \(v=Qh\) as a holomorphic germ. The first nonzero Taylor term \(H\) of \(v\) is harmonic by the equation, and \(q_a\) divides \(H\). At real \(a\) take a nonzero real or imaginary part of the original global wave before complexifying.

For a real sign-semidefinite factor \(p\), change sign so that \(p\geq0\). If \(H=pR\), orthogonality of a spherical harmonic of degree \(\deg H\) to polynomials of smaller degree gives
\[
    0=\int_{S^{n-1}}H\,\overline R
      =\int_{S^{n-1}}p|R|^2>0 .
\]
At a solitary real point \(a\), \(Q\) has constant sign on a punctured real ball because \(n\geq2\). Its initial form has that weak sign in every direction. The homogeneous divisibility argument is the Brelot–Choquet theorem in the form also used by Agranovsky and Quinto for wave-equation stationary sets. The sphere Fourier uniqueness problem for cones has a related homogeneous harmonic criterion. [Agranovsky and Quinto, Lemma 4.1](https://bpb-us-e1.wpmucdn.com/sites.tufts.edu/dist/e/6333/files/2021/01/agranov3.pdf) · [Srivastava, non-harmonic cones](https://arxiv.org/abs/1507.02624)

For fixed multiplicity \(j\geq2\) and integer \(\ell\geq0\), let \(\mathcal P_\ell\) denote the homogeneous polynomials of degree \(\ell\) in \(n\) variables. An offending tangent form \(q\in\mathcal P_j\) must satisfy
\[
    \ker\!\left(\mathcal P_\ell\longrightarrow\mathcal P_{j+\ell-2},
                     \quad R\longmapsto\Delta(qR)\right)\ne0
\]
for at least one \(\ell\). Each condition is a proper algebraic determinantal locus. The coefficient matrix depends linearly on \(q\), and \((\sum_i x_i^2)x_1^{j-2}\) gives an injective map for every \(\ell\) by the sphere integral. Thus outside a countable union of proper algebraic sets, a prescribed singular tangent form of any multiplicity excludes all entire waves. This statement concerns the jet space. In dimension two the harmonic normal form is \(A(x_1+ix_2)^m+B(x_1-ix_2)^m\).

A sound-soft obstacle containing \(\Gamma\) in its boundary scatters every nonzero global incident Helmholtz field whenever the criterion rules out the wall. A zero scattered far field would force the scattered field to vanish in the connected exterior by Rellich uniqueness, leaving zero incident trace on \(\Gamma\). Consequently the far-field operator is injective on sphere densities at all \(k>0\), including interior eigenfrequencies. The restriction to \(\Gamma\) of the Fourier extension of any distribution on the frequency sphere also determines that distribution. The same criterion makes the two measured radiation quadratures independent at every single real incident direction by the [entire quadrature criterion](entire-phase-glancing-test.md).

## A strictly convex family with trivial Euclidean symmetry

Take a positive definite quadratic form \(h\) and a real nonzero linear functional \(L\) of dual \(h\)-norm \(\lambda<1\). Set
\[
        Q(x)=(h(x)-L(x))^2-h(x).
\]
In \(h\)-polar coordinates \(x=r\theta\), \(h(\theta)=1\), its real zero set consists exactly of \(0\) and the regular analytic hypersurface \(r=1+L(\theta)\). The quadratic term \(L^2-h\) at \(0\) is negative definite. For \(\lambda\) sufficiently small, the hypersurface is strictly convex by \(C^2\) closeness to the ellipsoid.

Here is a direct irreducibility check over \(\mathbb C\). By an invertible real linear change of variables take \(h=|x|^2\) and \(L=\lambda x_1\). On any real two-plane through the \(x_1\)-axis the equation in coordinates \((X,Y)\) becomes
\[
       (X^2+Y^2-\lambda X)^2=X^2+Y^2 .
\]
Put \(s=X^2+Y^2-\lambda X\). On \(s\ne0\) this curve is parametrized by \(t\in\mathbb C^*\) with
\[
       s=1+\tfrac{\lambda}{2}(t+t^{-1}),\qquad
       X=\tfrac{s}{2}(t+t^{-1}),\qquad
       Y=\tfrac{s}{2i}(t-t^{-1}),\qquad
       t=(X+iY)/s .
\]
The omitted algebraic locus \(s=0\) consists of the origin, which lies in the closure since the displayed Laurent expression for \(s\) has roots. The curve is irreducible and the equation is reduced by regularity at a real oval point. In higher dimensions the restrictions of both factors of a putative nontrivial factorization preserve their positive total degrees for a generic real meridian. Indeed the highest homogeneous part of each factor can vanish on every such plane only if it vanishes identically, and the condition of vanishing on a chosen plane is algebraic in its transverse unit direction. The planar conclusion gives a contradiction.

Choose \(h\) with simple eigenvalues and \(L\) nonzero on every principal axis. A Euclidean symmetry preserving the wall preserves its irreducible algebraic closure and hence the unique isolated real point, the origin. Its orthogonal part \(T\) satisfies \(Q\circ T=cQ\) for some constant \(c\). Comparing quartic terms gives \(h\circ T=\sqrt c\,h\) with positive \(\sqrt c\), and determinants give \(c=1\). Cubic terms then yield \(L\circ T=L\). In the principal axis basis \(T\) is a diagonal sign matrix and the condition on \(L\) makes \(T\) the identity.

## Approximation of smooth obstacles by algebraic walls with a solitary point

Given any smooth bounded obstacle with compact embedded boundary and any \(C^r\) neighborhood of the boundary, \(r\geq2\) finite, there is a bounded obstacle in that neighborhood all of whose boundary components are regular components of one absolutely irreducible real algebraic hypersurface with a solitary real point. Thus each component, or one open patch of a component, excludes all globally extendible Dirichlet eigenfunctions at every frequency.

Choose a point \(a\) away from the boundary. Extend a smooth signed defining function from a collar to a smooth function taking a nonzero value at \(a\). Approximate it in \(C^{r+1}\) on a compact box containing the collar and \(a\) by a real polynomial \(P\). For example, first smooth a compactly supported extension by a narrow Gaussian and then truncate its entire Taylor series on the box. The polynomial \(Q_0=|x-a|^2P\) has a definite quadratic term at \(a\), and its regular collar zero set is as close to the desired boundary as prescribed. The assertions persist for all sufficiently small coefficient perturbations that fix the zero first jet at \(a\). Compactness and the implicit function theorem keep precisely one zero on each short normal segment of the collar, so the selected components form a closed embedded boundary bounding a diffeomorphic obstacle.

Take \(D\geq\max(3,\deg Q_0)\), translate \(a\) to the origin and vary over real polynomials of degree at most \(D\) with zero first jet there. Among the exact-degree-\(D\) polynomials, reducibility over \(\mathbb C\) is a closed algebraic condition by homogenization and projective multiplication of homogeneous forms. The condition is proper on this real coefficient space. The polynomial \(x_2^2-x_1^2(1+x_1^{D-2})\) has exact degree \(D\) and is irreducible even over \(\mathbb C\), as \(1+x_1^{D-2}\) has simple roots. Its homogenization is irreducible as well. Hence every neighborhood of \(Q_0\) in the stated subspace contains an absolutely irreducible polynomial of exact degree \(D\). Choose it with the required collar and quadratic properties. Additional distant real components of that polynomial play no role in selecting the obstacle.

## A segment forced by the far field of one prescribed traveling wave

Let the true obstacle be the body \(r<1+\lambda\theta_1\) in ordinary polar coordinates, \(0<\lambda<1\), and set \(b=\lambda/2\). For every real \(k>0\) and \(d\in S^{n-1}\), every compact convex carrier \(C\) of its scattered field contains
\[
                       [0,b e_1].
\]
Here a carrier means that the physical outgoing scattered field near real infinity has a single-valued Helmholtz continuation on the real complement of \(C\). In particular the convex hull of any bounded sound-soft obstacle giving the same far field for this wave contains the segment, by Rellich uniqueness. This recovers the lower inclusion of the [planar carrier theorem](even-dimensional-wall-monodromy.md) and gives it in every higher dimension.

Fix a two-dimensional real meridian \(P\) containing the \(e_1\)-axis. Use Euclidean coordinates \((X,Y)\) on \(P\) and null coordinates \(Z=X+iY,\ W=X-iY\) on its complexification. We first show that the orthogonal projection of \(C\) to \(P\) meets both the backward real axis ray from \(0\) and the forward ray from \(b e_1\). If it misses a ray, strong convex separation gives a unit vector \(e=(\cos\phi,\sin\phi)\in P\) and a positive gap such that the ray lies in the closed half-plane \(e\cdot x\geq h_*\) and \(C\) lies strictly in \(e\cdot y<h_*\). Take \(h_*=0\) for the backward ray and \(h_*=b\cos\phi\) for the forward ray. In the first case \(\cos\phi\leq0\), in the second \(\cos\phi\geq0\).

Choose a smooth compact enclosure of \(C\) in \(e\cdot y\le h_*-\delta\), \(\delta>0\). Represent the continued scattered field by its outgoing layers there. The conjugate total on the real slice has incident wave \(e^{-ikd\cdot x}\) and incoming layers on the same enclosure. Write \(y_P=y_1+iy_2\) for the projection of each source and \(y_\perp\) for the perpendicular remainder. Along the complex meridian the squared distance is
\[
            (Z-y_P)(W-\bar y_P)+|y_\perp|^2 .
\]
The product domain
\[
  \Re(e^{-i\phi}Z)>h_*-\delta/2,\qquad
  \Re(e^{i\phi}W)>h_*-\delta/2
\]
therefore gives native holomorphic layers. The two factors of the product, after opposite rotations, have strictly positive real parts. Their product misses the nonpositive real axis, as does its sum with the nonnegative term. Its principal square root agrees with positive distance at real points. The kernels and source derivatives extend in a full ambient complex neighborhood of every compact piece of a path in this product. These native determinations approach the real exterior along the corresponding real half-space.

The complex meridian of the true wall is
\[
       Z(t)=t+b(t^2+1),\qquad W(t)=t^{-1}+b(t^{-2}+1).
\]
For the backward ray start at \(t=-1\). The negative real axis from the rear wall point to infinity stays in the separating half-space and in the true exterior, so the continued total vanishes on a real boundary patch at this point. Let \(t\) run on the negative real axis to either of the two roots of \(s(t)=1+b(t+t^{-1})\). Before either root, \(s\geq0\) and \(Z=ts,\ W=s/t\) are both nonpositive real numbers, so both half-plane inequalities hold. The complex wall is regular along the open paths since \(t\) is recovered by the analytic inverse in the preceding parametrization. Holomorphic uniqueness carries the zero wall to \((Z,W)=(0,0)\).

At \(0\), the real continued total is regular in a full neighborhood since \(C\) is separated. For \(n\geq3\) the full local complex hypersurface germ is irreducible, since its initial quadratic form \(\lambda^2x_1^2-\sum x_j^2\) has rank \(n\) and is irreducible over \(\mathbb C\). One of the terminal paths thus forces vanishing on the entire local complex germ. For \(n=2\) the two distinct roots give the two local branches of the ordinary double point, with distinct limiting \(Z/W=t^2\). Both were reached. In either case the local solution is divisible by the quartic and its definite initial form contradicts the harmonic argument above. The solution is nonzero in the half-space by the incident wave and the outgoing radiation condition.

For the forward ray take \(|\phi|\leq\pi/2\) and start at the front wall point \(t=1\), accessible along the forward real axis. Follow positive real \(t\) to \(R\gg1\). Next rotate \(t=R e^{i\psi/2}\) from \(\psi=0\) to any angle in \((\phi-\pi/2,\phi+\pi/2)\). Both \(\psi\) and \(\psi/2\) stay in the closed angular range where \(\cos(\,\cdot-\phi)\ge0\). The explicit expressions for \(Z-b,W-b\) give the two half-plane inequalities throughout. All signed totals consequently vanish for these values of \(t\).

Along each such fixed ray, \(Z=b R^2 e^{i\psi}+O(R)\) and \(W=b+O(R^{-1})\). Separation of the compact sources gives \(|b-\bar y_P|\ge\delta\). The kernel distances have magnitude comparable to \(R\) and principal arguments in a closed subinterval of \((-\pi/2,\pi/2)\), uniformly over sources. The fixed-frequency Hankel kernel and its first source derivatives give an \(O(e^{C R})\) bound for both signed scattered traces. If the orthogonal projection of \(d\) to \(P\) is nonzero, the coefficient of \(Z\) in \(d\cdot x\) is nonzero. A choice of \(\psi\) in the open range then makes one of \(e^{ikd\cdot x}\) and \(e^{-ikd\cdot x}\) grow at least as \(e^{cR^2}\), a contradiction.

If \(d\perp P\), the incident factor is identically one on the complex meridian. By separation, all \(e^{i\phi}(b-\bar y_P)\) have arguments of absolute value at most some \(\beta<\pi/2\). Use \(\psi=\phi+\theta\) with \(\beta<\theta<\pi/2\). The leading squared distances then have arguments in a compact subinterval of \((0,\pi)\). The native square roots have imaginary part at least \(cR\). The outgoing scattered trace tends to zero exponentially, including the derivative terms, again contradicting zero total. This proves both projected ray intersections.

Convexity places the projected segment \([0,b e_1]\) in the projection of \(C\) to every meridian \(P\). If a point of that segment lay outside \(C\), a strict separating hyperplane would have its normal in a meridian containing \(e_1\), contradicting the projected inclusion. The full segment is therefore contained in \(C\).

The same proof gives a measurable projected segment for a quartic \(Q=(h-L)^2-h\) with trivial Euclidean symmetry. Let \(P\) be any real two-plane through the origin on which \(h(x)=\alpha |x|^2\), \(\alpha>0\), and assume \(L|_P\ne0\). In Euclidean vector notation, let \(L_P\in P\) represent this restricted functional. For every prescribed \(k,d\), the orthogonal projection of every compact convex carrier onto \(P\) contains \([0,L_P/(2\alpha)]\). Indeed a uniform dilation by \(\sqrt\alpha\) gives precisely the meridian parametrization used above. The radial access lines in \(P\) stay outside the full true body past their respective wall points. At \(0\) the full definite quadratic term is still irreducible when \(n\ge3\). For example take \(h(x)=\sum_{j=1}^3 a_j x_j^2\) with \(a_1<a_2<a_3\). The span of \(e_2\) and \(\big(\sqrt{a_3-a_2}\,e_1+\sqrt{a_2-a_1}\,e_3\big)/\sqrt{a_3-a_1}\) is such a plane with \(\alpha=a_2\). Flipping the sign of the \(e_3\) coefficient supplies a second plane. Choosing \(L\) small with nonzero coefficients on all three axes makes both projected constraints nontrivial and the strictly convex true body has trivial Euclidean symmetry.
