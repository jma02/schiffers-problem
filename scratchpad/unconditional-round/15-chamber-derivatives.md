# The boundary derivatives of two physical chamber modes have full rank

Suppose two distinct admissible \(C^2\) sound-soft obstacles match for one traveling plane in dimension \(n\ge2\). Choose a bounded discrepancy component \(C\) in one native exterior as in the [common-sphere argument](common-sphere-test.md). Write \(v=\Re U\), \(w=\Im U\) for its native physical total. The following \(2n\) **real functions on the whole chamber boundary** are linearly independent:

\[
 \partial_1 v,\ldots,\partial_n v,\ \partial_1 w,\ldots,\partial_n w
 \quad\text{restricted to }\partial C .
\]

Consequently they have an invertible evaluation matrix at some \(2n\) boundary points. On a smooth face their values are \(\nu_j\partial_\nu v,\nu_j\partial_\nu w\). In a rough comparison region the displayed statement uses the continuous native gradients, including at seams. The points can be on different faces. The assertion holds at arbitrary chamber multiplicity, for a fixed physical phase, and for crossing or nested obstacles.

## Why differentiation fails to preserve the two walls

Let \(A_C\) be the weak Dirichlet Laplacian on \(C\). For any eigenfunction \(\phi\) of eigenvalue \(k^2\), the multiplier \(x_j\phi\) belongs to \(H_0^1(C)\), and in distributions

\[
 (A_C-k^2)(x_j\phi)=-2\partial_j\phi .
\]

The right side belongs to \(L^2(C)\), so \(x_j\phi\) is in the operator domain. Testing against any member of the eigenspace proves that \(\partial_j\phi\) is orthogonal to the **entire** eigenspace. No integration over a nonsmooth boundary is required.

If some linear combination \(z=a\cdot\nabla v+b\cdot\nabla w\), \(a,b\in\mathbb R^n\), vanishes on \(\partial C\), then \(z\in H_0^1(C)\). Indeed the native solutions are locally \(H^2\) up to their own \(C^2\) walls, their gradients extend continuously there, and level truncation of the real function \(z\) supplies the zero-trace conclusion on \(C\). Interior differentiation gives \((\Delta+k^2)z=0\). Thus \(z\) belongs to the eigenspace and is orthogonal to it. It vanishes on \(C\), hence throughout the connected native fluid.

Set \(c=a-ib\). Twice this last identity reads \(c\cdot\nabla U+\bar c\cdot\nabla\bar U=0\). At large distance the gradients of the scattered terms decay. The nondecaying incident term along \(x=td\) first gives \(c\cdot d=0\) by averaging its two distinct radial frequencies. Now take \(x=r\omega\) in any direction. After multiplication by \(r^{(n-1)/2}\), the remaining identity has leading part

\[
 ik(c\cdot\omega)F(\omega)e^{ikr}
 +\overline{ik(c\cdot\omega)F(\omega)e^{ikr}} .
\]

Its remainder tends to zero by the differentiated outgoing expansion. Averaging once more gives \((c\cdot\omega)F(\omega)=0\). A nonempty physical soft obstacle has nonzero analytic far field, since otherwise the nowhere-zero plane would itself satisfy the wall condition. Its nonzero directions contain an open set, on which \(c\cdot\omega=0\) forces \(c=0\). This proves the boundary rank. The point evaluations span the dual of a finite-dimensional space of continuous functions, giving the asserted finite sample. [Derivative asymptotics and finite-jet rigidity](12-wall-constraint.md)

## A geometric test before choosing an incident direction

For a real basis of the chamber eigenspace form the \(L^2(C)\) Gram matrix of all its Cartesian first derivatives. A plane match requires a two-dimensional real eigensubspace \(P\) such that the derivative Gram restricted to \(\mathbb R^n\otimes P\) is positive definite. There the boundary traces also have full rank by the commutator proof. When the entire eigenspace is a doublet, there is just one matrix to test; a singular matrix excludes every individual plane. At higher multiplicity all two-planes must fail the test in order to exclude the pair this way. In particular a candidate rule taking a phase-sensitive linear combination of first derivatives into another common Dirichlet mode cannot produce any nonzero derivative contribution at any multiplicity. This removes the two-phase-normalization hypothesis of the finite-jet result at first order **for an actual pair**.

Two planar shell calculations locate the limitation. On a circular shell with an isolated order-one doublet its basis has the form \(v=x_1f(r), w=x_2f(r)\). Then \(\partial_2v-\partial_1w=0\), so these modes fail the physical test. An example at \(k=1\) is given in the [common-sphere calculation](common-sphere-test.md).

For an isolated order-two doublet take the annulus \(10<r<11\) at its first radial eigenvalue of angular order two. The radial operator after conjugation is \(-\partial_r^2+(m^2-1/4)/r^2\). The order-two ground eigenvalue is at most \(\pi^2+15/400\), below the second eigenvalue in every sector by the lower bound \(4\pi^2-1/400\). The ground levels are strictly increasing with angular order. Thus the eigenspace consists exactly of \(f(r)\cos 2\theta,f(r)\sin 2\theta\); both extend to global native fields. On either boundary \(f'\ne0\), and their four Cartesian derivatives span the four harmonics of orders one and three. The rank test passes. A smooth incident angular mode \(e^{2i\theta}\) produces independent quadratures on both walls. A traveling plane has a nonzero constant incoming mode, while all common fields have only angular order two. Thus there is no plane match. Dilation gives both phenomena at any prescribed positive wavenumber.

## Repeating the test at higher orders

There is a stronger necessary condition on **any open part** of the chamber. Let \(\mathcal P_L\) be the real polynomials in the Cartesian derivatives of order at most \(L\), modulo multiples of \(\Delta+k^2\) within that degree. Its dimension is \(D_L=\binom{n+L}{L}-\binom{n+L-2}{L-2}\), with the second term zero for \(L<2\). For the two physical quadratures \(v,w\), the local fields \(P(\partial)v+Q(\partial)w\), with \(P,Q\in\mathcal P_L\), span a real space of dimension **exactly \(2D_L\)** at every \(L\).

Indeed a local zero would continue to the native exterior. Put \(T=P-iQ\) with real polynomial representatives. The real part of \(T(\partial)U\) vanishes. Mean-square averaging of its incident term along \(d\) first gives \(T(ikd)=0\). The outgoing function \(T(\partial)(U-e^{ikd\cdot x})\) then has zero real part, so is also incoming and vanishes. Its far coefficient is \(T(ik\omega)F(\omega)\), and hence \(T(ik\omega)=0\) on the entire real sphere. Its polynomial symbol is divisible by \(\sum_j\xi_j^2+k^2\). To check divisibility, put \(\xi=ik\eta\) and divide in \(\eta_n\) by \(\sum_j\eta_j^2-1\). The remainder has the form \(A(\eta')+\eta_n B(\eta')\). On \(|\eta'|<1\), substituting both square roots for \(\eta_n\) makes \(A,B\) zero identically. The divisor in \(\xi\) is real, so the real and imaginary coefficient polynomials \(P,Q\) are each multiples. This proves the rank. Higher derivatives are needed only on a ball strictly inside the chamber; the first-order boundary conclusion above uses the additional Dirichlet commutator.

**How many orders can a genuine doublet pass?** For every integer \(m\ge1\) there is a planar, smooth nested pair with compatible-space dimension two that passes the full joint derivative test for every \(L<m\), and first fails at \(L=m\). Fix the prescribed \(k\). Start with the annulus \(2m<r<2m+1\) at the first radial eigenvalue of angular order \(m\). Its eigenvalue is at most \(\pi^2+1/4\) by a sine trial. Every sector's second level is at least \(4\pi^2-1/(16m^2)\); the ground levels strictly increase with angular order. The only states at this resonance are the real and imaginary parts of \(u_+=f(r)e^{im\theta}\) with \(f\) real; write \(u_-=\overline{u_+}\). Both continue as common native fields, by the Bessel expansion, and are realized by appropriate smooth angular illuminations. Dilate to the desired \(k\).

Write \(D_\pm=\partial_1\pm i\partial_2\). Their product on Helmholtz fields is \(-k^2\), so each is injective there. Modulo this relation the complex differential symbols through order \(L\) have a basis of one shift for each integer \(j=-L,\ldots,L\), using a power of \(D_+\) or \(D_-\). Applied to \(u_\pm\), these shifts give nonzero functions of angular orders \(\pm m+j\). For \(L<m\) the two lists are disjoint. All \(4L+2=2D_L\) functions are independent, even on any interior ball by continuation. Complexification of the real-quadrature space justifies the same real dimension. At order \(m\) the relation
\[
 D_-^m u_+ = D_+^m u_-
\]
holds. Both sides are obtained by successively applying \(f\mapsto f'+\ell f/r\) as \(\ell\) decreases from \(m\) to one. The relation is not a multiple of the Helmholtz equation. For \(m=2\) it is \((\partial_1^2-\partial_2^2)w-2\partial_1\partial_2v=0\), resolving the preceding first-order example.

This tests a possible route from local rank to uniqueness at the actual two-mode obstruction. Even when the two quadratures are independent and extend to both native exteriors, **no fixed finite derivative order depending only on the wavenumber and compatible-space dimension suffices** to force a rank deficit. The radii in this last construction grow with \(m\). The test detects each displayed doublet at its own finite order. It remains unknown here whether arbitrary wall-compatible two-planes have *any* extra constant-coefficient differential equation, even one of geometry-dependent order. A proof relying on that property would have to establish it from both complete walls.
