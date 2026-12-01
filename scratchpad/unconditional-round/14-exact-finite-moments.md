# A one-dimensional physical return space can pass arbitrarily many plane-wave moment tests

Prescribe \(k>0\), \(d\in S^{n-1}\), \(n\ge2\), and any finite list of centers \(x_j\) and derivative orders \(L_j\). There are two strictly nested, strictly convex, real-analytic sound-soft obstacles \(K\Subset O\) and a smooth-density incident Herglotz wave \(p\) such that

\[
 j^{L_j}_{x_j}p=j^{L_j}_{x_j}e^{ikd\cdot x}\quad\text{for every }j.
\]

The obstacles produce exactly the same **nonzero scattered field** for \(p\). They are distinguished by every individual traveling plane at this \(k\). Their common space \(V\) of native wall-compatible field pairs in the enclosing-sphere construction has complex dimension exactly one. Thus a false plane direction can survive any preassigned cutoff in the incident moments, even at that fixed dimension. For fixed centers the same enclosure and arbitrarily small fixed neighborhoods of two reference spheres can be prescribed for the constructions for **all** finite orders. The pairs and the illumination may vary with the orders. The reference spheres are chosen away from the centers.

## Prescribe the incident field derivatives

Take a ball about a point \(y\) disjoint from the centers, large enough to contain small neighborhoods of the first two spherical zeros of the regular radial Helmholtz solution about \(y\). Such a ball can be chosen by translating its center. Inside the first zero sphere fix a smaller open source ball \(B_s\) about \(y\). Write \(J\) for the combined real jet map at the \(x_j\). For the outgoing fundamental solution \(\Phi^+\), there is a nonzero real dimensional constant such that

\[
 \Im\Phi^+(x,s)=c_{n,k}\int_{S^{n-1}}e^{ik\omega\cdot(x-s)}\,d\sigma(\omega).
\]

In particular this imaginary part extends smoothly through \(s\). The real span of the vectors \(J\Im\Phi^+(\cdot,s)\), \(s\in B_s\), contains the jets of both the sine and cosine of any plane wave. Indeed, if a real linear functional on the jet vectors annihilates all these translates, its evaluation on the left side vanishes identically in \(s\) by real analyticity. Fourier uniqueness on the sphere then gives its complexified evaluation on \(Je^{ik\omega\cdot x}\) equal to zero for every \(\omega\). Finite-dimensional linear algebra proves the span assertion.

Take a finite real combination \(w\) of outgoing point sources in \(B_s\) such that \(J(-\Im w)=J\sin(kd\cdot x)\). We can require \(w\ne0\). If necessary add a nonzero combination with zero prescribed jets, using more distinct source points than the dimension of the jet space. Distinct point sources with nonzero strengths cannot have zero far field, by continuation from infinity to one of their poles. Likewise choose a real smooth-density Herglotz wave \(A_0\) with \(JA_0=J\cos(kd\cdot x)\).

## Impose the two walls while preserving those derivatives

Let \(j_y\) denote the regular radial wave about \(y\), normalized to one at its center. Its first two positive radial zeros \(a<b\) are simple. There is a real smooth-density Herglotz wave \(H\) with \(JH=0\) arbitrarily close to \(j_y\) in \(C^2\) on the closed ball of radius \(b+\eta\) for small \(\eta>0\). To see this, approximate \(j_y\) on a slightly larger ball and zero on disjoint small balls around the centers. The complement of the union of these closed balls is connected. For completeness, any \(L^2\) source on their union annihilating all Herglotz waves has outgoing volume potential with zero far field. It consequently vanishes outside the union. Testing its Helmholtz equation against a cutoff of the prescribed local solutions shows the source annihilates those too. This duality proves approximation in \(L^2\), and interior estimates give convergence of all required derivatives on slightly smaller balls. Taking real parts preserves the approximation. To obtain zero jets exactly, subtract a linear right inverse applied to the residual jets. On the finite-dimensional image of \(J\) on real smooth-density Herglotz waves such an inverse is given by fixed preimages of a basis, so its correction tends to zero in \(C^2\) on the wall region. [Related Herglotz approximation theorem of Colton and Kress](https://onlinelibrary.wiley.com/doi/10.1002/mma.277)

For sufficiently large positive \(T\) put

\[
 p=A_0+TH-i\Im w,\qquad U=p+w=A_0+TH+\Re w .
\]

The field \(p\) has smooth angular density and exactly the prescribed derivatives. All sources are separated from the closed annular collar of \([a,b]\). There \(U/T\) is arbitrarily close in \(C^2\) to \(j_y\), by choosing the approximation and then \(T\). In a thin band about each simple zero its radial derivative has a fixed nonzero sign, and its values on the two sides have opposite signs. There is exactly one zero in that band on every ray from \(y\). Between the bands there are no zeros, by compactness and the strict radial sign. These two analytic zero graphs are arbitrarily close to spheres in \(C^2\), hence bound nested strictly convex bodies \(K,O\) with \(B_s\subset K^\circ\). In the native exterior of each solid the restriction of \(U\) satisfies its own Dirichlet condition with the very same incoming field \(p\) and outgoing field \(w\).

The real field \(U\) has constant strict sign in the shell between the graphs. It is a first Dirichlet eigenfunction there, with eigenvalue \(k^2\) of multiplicity one. Restriction to this shell embeds \(V\) in that eigenspace by unique continuation, and \(U\) supplies a nonzero element. For a traveling plane the real and imaginary parts of its total are independent even on any open exterior set. A relation would continue to infinity, where a nonzero real combination of the incident sine and cosine cannot decay. Thus no traveling plane can give equality for these two walls. [Enclosing-sphere criterion and quadrature count](common-sphere-test.md)

## What the enclosing sphere can discern

For an incident density \(g\), its derivatives at \(x_j\) integrate \(e^{ik\omega\cdot x_j}g(\omega)\) against monomials in \(\omega\). Taking all derivatives through degree \(L_j\) is equivalent to knowing every spherical harmonic through degree \(L_j\) of that centered incident distribution. The corresponding incident residual on a reporting sphere has the same coefficients up to the known nonzero Wronskian factor at each degree. Choose radii enclosing the common fixed geometry. All the specified finite incident tests therefore pass **exactly** for one member of \(W\). This holds simultaneously at every specified center and requires no small-denominator approximation.

An adaptive choice using the geometry or the real structure can distinguish these pairs immediately by the simple shell eigenvalue. The construction leaves open the case of a two-dimensional compatible space carrying two independent physical quadratures. It rules out a universal finite cutoff for the plain projection test based just on dimension, wavenumber and enclosing radii. It gives no counterexample to the original measurement with one plane.
