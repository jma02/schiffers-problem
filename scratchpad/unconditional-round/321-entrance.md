# An actual returning wave can match arbitrarily many derivatives at one analytic entrance

Fix a positive planar wavenumber \(k\), a prescribed traveling plane \(p_d=e^{ikd\cdot x}\), and an integer \(m\ge1\). There are two strictly nested sound-soft squares \(K\Subset H^\circ\) and an interior point of a flat face of \(H\) with the following properties.

* The prescribed plane distinguishes the two solids.
* Another entire incident field \(V\), a finite sum of real-direction plane waves with complex coefficients, returns on both solids with zero scattered field. Its incoming angular measure contains the **prescribed atom \(\delta_d\) with coefficient exactly one**.
* At the marked entrance its complex conormal agrees through tangential order \(m\) with the larger obstacle's physical traveling-plane conormal. Thus its full spatial Taylor jet through order \(m+1\) equals that of the analytic continuation of \(U_H(d)\). The conormal is nonzero there and its phase has nonzero tangential derivative.
* The inward side for \(V\) really belongs locally to a bounded complex-nonzero chamber in the fluid of \(K\), and its two real quadratures are independent there.

One may also fit any finite number of readings of the incident plane or of the physical exterior total at additional generic observation points chosen as described below. The squares are compact regular closed solids with connected exteriors. Their corners are away from the analytic entrance. The size and the dimension of the resonant eigenspace grow with the number of imposed conditions.

This differs from matching incident moments alone or matching wall jets with a field that fails the Helmholtz equation. Here both walls, the free equation, the incoming atom and the finite entrance Cauchy data hold exactly. Additional incoming atoms are essential in the example. Full analytic Cauchy data on an open patch carry more information than any fixed jet. [Finite incident moments](14-exact-finite-moments.md) · [Earlier conormal continuation control](75-conormal-continuation.md) · [Exact one-aperture jet matching through the resonant multiplicity](../../Schiffer_Ansh/scratchpad/soft-single-aperture-resonant-jets.md)

## The fixed-energy modes

Start with \(d=(2,1)/\sqrt5\); rotation gives any prescribed laboratory direction. Let \(J=2r+1\), \(N=5^J\), \(h=\pi\sqrt N/k\), and set
\[
              H=[0,3h]^2,\qquad K=[h,2h]^2 .
\]
There are at least \(J+1\) distinct ordered positive pairs \((p,q)\) with \(p^2+q^2=N\). The Gaussian integers \((2+i)^j(2-i)^{J-j}\), \(0\le j\le J\), give different classes modulo the four units by unique factorization. None is on a coordinate axis since \(N\) is nonsquare. Rotate each into the first quadrant. The first coordinates \(p\) are distinct, since they determine the positive \(q\). Include \((p_0,q_0)=5^r(2,1)\), which occurs among these classes.

The real entire Helmholtz waves
\[
             v_{pq}(x,y)=\sin(\pi p x/h)\sin(\pi q y/h)
\]
vanish on all faces of both squares, so each is its own physical total on either exterior. Their conormals on the lower face of \(H\), with its outward normal, are \(-(\pi q/h)\sin(\pi p x/h)\). Only \(v_{p_0q_0}\) among these modes contains the direction \(d\); its coefficient at \(d\) is \(-1/4\). Hence fixing its coefficient in \(V\) equal to \(-4\) calibrates the prescribed incoming atom for the rest of the construction.

Take \(J+1\ge m+3\). Among the remaining modes choose \(m+1\). Their conormals are independent analytic functions, being sines of distinct positive integer frequencies. Their Wronskian is a nonzero analytic function; for example, row-reduction of Taylor series at a point gives a basis with distinct initial orders and a nonzero leading Wronskian term. Thus their tangential jets through order \(m\) span \(\mathbb C^{m+1}\) at generic points in **any** prescribed open subinterval of the face.

The true \(U_H(d)\) continues analytically across this flat entrance by odd Dirichlet reflection. Write its conormal as \(q_H(x)\). On no open subinterval can \(q_H\) have constant complex phase: the orthogonal real quadrature would then have zero Dirichlet and Neumann data, and would vanish throughout the exterior by continuation. Its incident sine or cosine excludes that at infinity. Consequently the real-analytic function \(\Im(\overline{q_H}q_H')\) is nonzero on an open dense subset of the face. Choose the mark in this set and away from the Wronskian zeros. Solve the invertible real-matrix interpolation problem with complex right side for the \(m+1\) coefficients after subtracting the fixed base mode. The resulting \(V\) matches the specified jet of \(q_H\). The zero trace and the recursion \(\partial_y^2=-(\partial_x^2+k^2)\) give the full jet assertion. No real linear dependence of \(\Re V,\Im V\) on any open set is possible, because the conormal value and its first derivative already span the real target plane. Since \(q_H\ne0\) at the mark, division of \(V\) by \(y\) gives a nonvanishing analytic factor locally. Its inward nonzero component cannot escape the closed zero perimeter of \(H\), which it would have to cross to reach infinity.

For comparison, equality of the full physical columns of \(K,H\) under \(p_d\) would force the native \(U_K(d)\) to vanish on the open lower face. Its restriction to the entire line \(y=0\) is real analytic since the line misses \(K\); it would vanish there identically. The traveling plane has unit modulus while the scattered field decays along this line, a contradiction.

## Additional point checks on the same field

Allow \(s\) further complex constraints and choose \(J\) larger so that the base coefficient and the \(m+1\) conormal constraints leave at least \(s\) homogeneous degrees of freedom. Their entire Helmholtz fields form a complex linear space, and restriction to any open ball is injective by continuation. Given \(s\) prescribed open observation neighborhoods in the exterior of \(H\), one can pick a point from each so that the resulting evaluation map on this space has rank \(s\): after imposing each evaluation choose a nonzero remaining field and a point of the next neighborhood where it is nonzero. The full-rank tuples are open dense by real analyticity. At those points \(V\) can interpolate arbitrary values while retaining every entrance constraint and its calibrated atom. For example assign \(p_d\) on one group to test its purported incidence and \(U_H(d)\) on another to test its purported exterior total.

The incoming distribution of this exact return has other plane directions, and its own scattered column is zero. The construction therefore obstructs finite local entrance identities as universal recognition tests; it leaves intact the full outgoing condition for the residual after subtracting **only** the prescribed plane. For a fixed proposed pair with a supplied finite eigenspace, sufficiently many carefully chosen readings can still reject that pair. [Fixed-pair conormal witnesses](../one-wave-conormal-test-on-every-exposed-patch.md)
