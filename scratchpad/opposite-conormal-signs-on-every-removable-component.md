# Opposite signs on the wall of every removable material component

Let \(B\subset\mathbb R^n\), \(n\ge2\), be a bounded connected \(C^2\) domain whose closed solid has connected exterior. Fix a unit plane wave \(p=e^{ikd\cdot x}\), \(k>0\). If \(V\ne0\) is any complex Dirichlet eigenfunction in \(B\) at \(k^2\), then for every real \(\beta\)
\[
                 \Re(e^{-i\beta}\bar p\,\partial_\nu V)
           \quad\hbox{takes both strict signs on }\partial B .
\]
Here \(\nu\) is outward. The claim applies to real eigenfunctions, to multiple eigenvalues at arbitrarily high index, and to walls with handles. In particular a one-sided sign on the wall can rule out **removing a whole component** of a verified obstacle at the original incident wave.

## A boundary identity from a compactly supported primitive

Absorb the constant phase in \(V\). Green's identity with the plane gives \(\int_{\partial B}\bar p\,\partial_\nu V=0\). The conormal is continuous by Dirichlet boundary regularity, so a single weak sign would force \(\Re(\bar p\,\partial_\nu V)=0\) on the entire wall. We show that this forces \(V=0\).

Rotate so \(d=e_1\). Write \(a+ib=\bar p V\) inside \(B\), extending both real functions by zero to \(\mathbb R^n\). They belong to \(H^1\) with compact support. Both traces vanish and \(\partial_\nu a=0\) on the wall. Inside \(B\) the gauged equation is \((\Delta+2ik\partial_1)(a+ib)=0\). Green's formula for the zero extensions gives on the whole space
\[
 \Delta a=2k\partial_1 b,\qquad \Delta b+2k\partial_1a=\mu,
\]
where \(\mu=-(\partial_\nu b)\,dS_{\partial B}\). In particular the first equation has no wall source. Integrating it in \(x_1\) shows that \(x'\mapsto\int_{\mathbb R}a(s,x')\,ds\) is compactly supported and harmonic in the transverse \(\mathbb R^{n-1}\), hence zero. Set
\[
                 g(x_1,x')=\int_{-\infty}^{x_1}a(s,x')\,ds.
\]
Then \(g\) is compactly supported, belongs to \(L^2\), and obeys \(\partial_1g=a,\ \Delta g=2kb\). For the second identity differentiate in \(x_1\) and use compact support to eliminate the integration constant. Global Fourier elliptic regularity now gives \(g\in H^3\). It is harmonic outside \(\overline B\) and zero near infinity. Connectedness implies \(g=0\) throughout that exterior. The traces of both \(g\) and \(\nabla g\) on \(\partial B\) are therefore zero.

The whole-space equation \(\Delta^2g+4k^2\partial_1^2g=2k\mu\) can now be tested against \(g\) and \(x\cdot\nabla g\). Both are compactly supported \(H^2\) tests with zero trace against the surface measure. Put \(A=\int|\Delta g|^2\) and \(H=4k^2\int|\partial_1g|^2\). The two tests give
\[
                A-H=0,\qquad (2-n/2)A-(1-n/2)H=0 .
\]
Indeed \(\Delta(x\cdot\nabla g)=2\Delta g+x\cdot\nabla\Delta g\) and \(\partial_1(x\cdot\nabla g)=\partial_1g+x\cdot\nabla\partial_1g\). Compact support justifies integration by parts, since \(\Delta g\in H^1\). The identities force \(A=0\), then \(g=0\), and hence \(a=b=0\). This proves the sign theorem. In a domain with enclosed cavities the primitive may be harmonic and nonzero in a cavity. The proof supplies the needed traces on the boundary of the unbounded exterior only.

## The shell between two nested planar Jordan walls

The same sign theorem holds on the **union of both walls** of any bounded planar \(C^2\) domain with one hole. Use the outward normal of the shell on both walls. The primitive still vanishes in the unbounded exterior. Inside the connected hole it is harmonic and \(\partial_1g=0\), so \(g=c x_2+b_0\) there. This follows locally from the two differential equations and globally by connectedness. Its value and gradient from the hole are the traces of the same global \(H^3\) function.

If \(c=0\), the single test \(x\cdot\nabla g\) vanishes on both walls and the two-dimensional dilation identity gives \(A=0\). If \(c\ne0\), choose \(x_0\) with second coordinate \(-b_0/c\). The single test \((x-x_0)\cdot\nabla g-g\) is zero both in the hole and in the unbounded exterior. Its trace annihilates the surface source. Its bulk integral is \(A-(A-H)=H\) in dimension two, by the same two integration-by-parts formulas. This computation only uses the **combined** test on the right-hand side. It gives \(H=0\), so \(\partial_1g=0\) globally, and compactness of the support gives \(g=0\). Both possibilities contradict \(V\ne0\). Green's identity over the shell then gives both strict signs for every projected conormal. The result requires no restriction on either wall's shape or the shell eigenvalue index.

In a proposed nested planar match the physical outer conormal is taken in the solid's usual outward direction, while the shell normal on the inner wall reverses the inner solid's usual normal. Thus the result compares the measured projection on the outer wall with the **negative** of the proposed smaller obstacle's native projection on its wall. A common weak sign on these oriented traces rejects the pair. The same reference plane can be used on both boundaries at any chosen direction at wavenumber \(k\), without changing the measured incidence. Opposite strict signs on the union are possible, so the test does not settle arbitrary nested pairs.

## A finite wall test for a specified solid

Take a real basis \(\phi_1,\ldots,\phi_m\) of the Dirichlet eigenspace in \(B\) and write \(b_j=\partial_\nu\phi_j\). Form the \(2m\)-vector of wall functions with blocks \((\Re\bar p)b_j\) and \(-(\Im\bar p)b_j\). Every nonzero real linear functional on these vectors takes both signs, by the theorem applied to the corresponding complex mode. Thus zero is in the interior of their convex hull. At most \(4m\) wall sites already have this property. Choose a basis of \(2m\) evaluation vectors. Their negative sum belongs to the cone of the full image, which is the whole space, and conic Carathéodory expresses it using at most \(2m\) further vectors with positive coefficients. The combined vectors span and admit a dependence with all coefficients strictly positive. This needs no analyticity assumption on the wall.

Let \(D\) be a verified matching solid and let \(\overline B\) be one of its material components. It has connected exterior by Alexander duality for the disjoint compact components and connectedness of the exterior of \(D\). Suppose a rival contained in \(D\) removes the entire component and leaves its interior fluid. The rival's determination there supplies a Dirichlet mode with conormal equal to that of \(D\) on the entire wall, by equality throughout the connected exterior of \(D\) and continuation across the wall. In fact for a rival strictly contained in \(D\) that has no material in \(B\), its material misses \(\overline B\). A boundary contact from inside \(D\) would otherwise require open rival material in \(B\), by regular closedness and separation from the other components.

Test any fixed nonzero real-linear recombination of the two measured quadratures into a complex field, for instance \(V=(M T)_1+i(M T)_2\), \(T=(\Re U_D,\Im U_D)^\mathsf{T}\), with a real nonzero \(2\times2\) matrix \(M\). The rival would supply a nonzero mode, since the two physical phases are independent in every open fluid set. If \(k^2\) is absent from the spectrum, there is already no such rival. Otherwise a weak single sign of \(\Re(\bar p\,\partial_\nu V)\) even at the selected \(4m\) sites excludes complete removal. This test also works at spectral indices strictly above the third.

## From the last pair to a singleton at the threshold

For \(P=(\Re p,\Im p)^\mathsf{T}\), suppose one verified \(D\) admits a real nonzero \(M\) with \(P^\mathsf{T}MT\ge0\) throughout its exterior. Then every matching rival is contained in \(D\). Indeed any material outside \(D\) would trap a bounded chamber of the physical \(U_D\). On that chamber the recombined field \(V\) is a nonzero Dirichlet eigenfunction with \(\Re(\bar p V)\ge0\) everywhere, contrary to the [interior sign theorem](opposite-phase-volume-at-unit-scattered-amplitude.md). The exterior sign also gives \(P^\mathsf{T}M\partial_\nu T\ge0\) on every component wall, by taking the outward one-sided derivative of the zero boundary values. The boundary theorem excludes complete removal of any component at every frequency.

Consequently, **if \(\lambda_3(B)\ge k^2\) for each material component, this one verified \(D\) is the entire list.** For if a contained rival \(K\) partly fills \(B\), every component \(C\) of \(B\setminus K\) is a bounded fluid region with zero-trace native eigenfunction there. The opposite wall is a zero wall by agreement outside \(D\). The two independent quadratures and the strictly lower ground state on \(C\) give a three-dimensional nonpositive trial space in \(H^1_0(B)\) at \(k^2\). Signed level truncations justify the zero extensions even at contacts. All three functions vanish on a ball of \(K^\circ\cap B\). Projection onto the *strictly* lower spectrum of the connected \(B\) is injective on that space, since a vector in its kernel would be a threshold eigenfunction on \(B\) vanishing on this ball. This forces \(\lambda_3(B)<k^2\), contradicting the hypothesis. Whole deletion has already been excluded by the measured conormal. If a rival neither partly fills nor removes a component, regular closedness gives \(K=D\). The unrestricted case still allows partial fillings of components with \(\lambda_3(B)<k^2\), and a general exterior field need not obey the specified matrix sign condition.
