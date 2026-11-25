# Signed confocal radius for all triaxial sound-soft ellipsoids

**Theorem.** In three dimensions, a solid triaxial ellipsoid is determined among all admissible bounded sound-soft obstacles with connected exterior by the full complex far field for one plane wave of any prescribed direction and positive frequency. The semiaxis lengths, directions, center, number of rival components, and rival topology need not be known. Together with the ball and spheroid results this covers all solid ellipsoids in three dimensions.

Choose the shortest axis first. For positive constants \(0<b_2<b_3\) and \(b_1=0\), introduce the real signed coordinate
\[
 X(r,\omega)=(r\omega_1,\sqrt{r^2+b_2}\,\omega_2,
                     \sqrt{r^2+b_3}\,\omega_3),\qquad \omega\in S^2 .
\]
The true wall is \(r=r_0>0\); the three semiaxes are \(r_0,\sqrt{r_0^2+b_2},\sqrt{r_0^2+b_3}\). This is a coordinate choice made after translation and rotation of the true body in the proof.

## Experiment 1. Derive the separated equation and check commutation

For \(s=r^2>0\), put \(D_i=s+b_i\), \(D=\mathrm{diag}(D_i)\), \(H=\sum \omega_i^2/D_i\), and \(J=(\prod_i D_i)^{1/2}\). The radial metric coefficient is \(H/4\); radial and angular coordinates are orthogonal since \(\partial_s X\cdot\partial_\omega X=\omega\cdot\partial\omega/2=0\). The tangential metric is \(D|_{TS^2}\), with determinant \(\det(D)H\) relative to the round metric. The induced volume is \(JH\,ds\,d\omega/2\). For \(L_{ij}=\omega_i\partial_{\omega_j}-\omega_j\partial_{\omega_i}\), the following identity of tangential quadratic forms holds:
\[
 H (D|_{TS^2})^{-1}
    =H D^{-1}-(D^{-1}\omega)(D^{-1}\omega)^t
    =\sum_{i<j}\frac{L_{ij}\otimes L_{ij}}{D_i D_j}.
\]
The right-hand side here uses the tangent vectors of the indicated rotational fields. They have zero round divergence. Multiplying the transformed Helmholtz equation by \(H\) therefore gives
\[
  \frac4J\partial_s(J\partial_s U)
          +\sum_{i<j}\frac{L_{ij}^2U}{D_iD_j}
          +k^2\sum_i \frac{\omega_i^2U}{D_i}=0 .
\]
The angular part is \(\sum_i A_i U/D_i\), where
\[
              A_i=k^2\omega_i^2+\sum_{j\ne i}\frac{L_{ij}^2}{b_j-b_i}.
\]
Their sum is \(k^2\), and \(\sum_i b_i A_i=-\Delta_{S^2}+k^2\sum_i b_i\omega_i^2=:A\).

For a direct verification of \([A_i,A_j]=0\), put \(T_{ij}=L_{ij}^2\), \(E=[T_{ij},T_{jh}]\) for a third index \(h\). The rotational Casimir \(T_{ij}+T_{ih}+T_{jh}\) commutes with each of the three operators. Thus \([T_{ih},T_{ij}]=E\) and \([T_{ih},T_{jh}]=-E\). Write \(\alpha=b_j-b_i,\ \beta=b_h-b_j,\ \gamma=b_h-b_i=\alpha+\beta\). The three terms in the kinetic commutator are \(E[1/(\alpha\beta)-1/(\gamma\alpha)-1/(\gamma\beta)]=0\). The kinetic–potential terms combine to \(k^2[T_{ij},\omega_i^2+\omega_j^2]/\alpha=0\). Each \(A_i\) is symmetric on smooth functions, and preserves each finite-dimensional eigenspace of the elliptic \(A\). Simultaneous diagonalization of their restrictions provides an orthonormal smooth angular basis \(\Phi_j\) with real eigenvalues \(\gamma_{ij}\) for \(A_i\), \(\lambda_j\) for \(A\). Elliptic estimates give \(|\gamma_{ij}|\le C(1+n)^2\) in the round band \(\lambda_j=n(n+1)+O(1)\).

Set \(G(r)=\sqrt{(r^2+b_2)(r^2+b_3)}\). Since \(J=rG\), replacing \(\partial_s\) by \(\partial_r/(2r)\) and multiplying by \(r^2\) gives each radial mode the equation
\[
       (G V'_j)'/G+
       \left[\gamma_{1j}+\frac{r^2\gamma_{2j}}{r^2+b_2}
                        +\frac{r^2\gamma_{3j}}{r^2+b_3}\right]V_j=0 .
\tag{1}
\]
Every coefficient extends regularly across \(r=0\). The simply connected radial domain
\[
        \Omega=\mathbb C\setminus
              \big(i[\sqrt{b_2},\infty)\cup-i[\sqrt{b_2},\infty)\big)
\]
contains the entire real axis and the physical far sector \(|\arg r|<\pi/4\). Choose there both square roots positive on the real axis. ODE continuation on \(\Omega\) is single-valued. On any compact radial subset the normalized state \((V_j,V'_j/(n+1))\) grows at most as \(C_K e^{C_K n}\) from the true wall.

**What worked.** The signed shortest-axis radius removes the apparent pole at the first endpoint of the confocal coordinate. An open slit domain accesses every real sheet and the far angular strip needed for the trace. **Limitation.** Coinciding \(b_i\) make this particular partial fraction expression singular. Spheroids and balls have their own separated formulas.

## Experiment 2. Carry the angular trace to the triaxial modes

The comparison eigenbasis in the [full complex spherical-harmonic estimate](soft-spheroid-all-k.md), Experiment 1, only uses that \(A=-\Delta_{S^2}+Q(\omega)\) for a real quadratic potential \(Q\). That remains true here. To recall the proof, \(\Pi_{\le n-2h}\Phi_j\) has norm at most \((C/n)^h/h!\) by iteration of the projected angular eigen-equation; above the band the bound on \(\Pi_{\ge n+2h}\Phi_j\) is \(C^h/(h!)^2\). The first follows from a gap at least \(cnh\), the second from a gap at least \(ch(n+h)\) at the \(h\)-th step. Both rely on the potential changing round degree by at most two. The true incident boundary trace is the exponential of a linear form in \(\omega\). Its round tails are factorial by Taylor expansion. The lower projection estimate then gives \(|g_j|=|\langle e^{ikd\cdot X(r_0,\cdot)},\Phi_j\rangle|\le C^{n+1}/n!\). For the angular continuations, the addition theorem gives a degree-\(l\) block the sup norm at most \(C\sqrt{2l+1}(C|\omega|)^l\) on the complex sphere \(\omega\cdot\omega=1\), for unit round \(L^2\) norm. Here \(|\omega|\) is the Hermitian norm. Summing the high projection bounds using \(\sum t^{2h}/(h!)^2\le e^{2t}\) gives
\[
             |\Phi_j(\omega)|\le C^{n+1}(1+|\omega|)^n e^{C(1+|\omega|)}
\]
and holomorphy on that quadric.

The physical outgoing solution with Dirichlet datum \(\Phi_j\) on the true wall is \(V_j(r)\Phi_j(\omega)\) with \(V_j(r_0)=1\). Indeed projection of any exterior solution onto each basis mode gives (1). The decay \(w=O(1/r),\ \nabla w=ik\widehat Xw+O(1/r^2)\) following from a compact source representation, and \(\partial_r X=\omega+O(1/r^2)\), show each separately projected state is outgoing after multiplication by its own angular mode. The tangential derivatives of that reconstructed fixed angular mode carry an additional \(O(1/r)\) metric factor. Exterior uniqueness kills every off-diagonal projection with zero Dirichlet data. The exterior fixed-wall Dirichlet-to-Neumann map bounds \(V'_j(r_0)\) polynomially, using smooth positive metric factors.

For large complex \(r\) in the far sector and real \(\omega\), the continued Euclidean kernel distance to any compact real wall source \(y\) is \(r-\omega\cdot y+O(1/r)\). The branch is the one issuing from real \(r>0\) and source derivatives through order two obey the corresponding uniform bounds. The three-dimensional outgoing Green kernel and its needed derivatives therefore give \(|r e^{-ikr}V_j(r)|\le C(1+n)^C\), by the layer representation for the unit boundary mode and projection on the real sphere. The bounded \(H^{-1/2}\) normal trace pairs with bounded \(H^{1/2}\) kernels after the same factor is removed. The incoming reflection has the opposite exponential. Consequently the sum of the scattered modes \(-\sum_j g_j V_j\Phi_j\) has finite exponential type \(C(1+|\omega|)\), uniformly after the far radial factor is removed. On fixed compact radial subsets the preceding ODE bound gives locally normal convergence without removing the far factor.

Fix a real meridian about the first axis: \(\omega=\cos\theta\,e_1+\sin\theta\,e_\phi\), where \(e_\phi=(0,\cos\phi,\sin\phi)\), and \(w=e^{i\theta}\). Let \(v=d\cdot\omega-1\). If the projection of \(d\) to this plane is nonzero, \(w\mapsto v\) is a proper quadratic map \(\mathbb C^*\to\mathbb C\) with \(|\omega|\le C_\phi(1+|v|)\). There are at most finitely many exceptional azimuths. Here
\[
  d\cdot X-r=rv+
       \sum_{i=2}^3 d_i\bigl[\sqrt{r^2+b_i}-r\bigr]\omega_i ,
\]
with correction \(O_\phi((1+|v|)/|r|)\) on the physical far sector. At \(v=0\) the finite angular preimages are fixed; the normalized outgoing total field \(e^{-ikr}U\) tends to one there. Thus the [meridional angular trace argument](soft-spheroid-angular-fibers.md), Experiment 3, applies with base \(\Omega\). For completeness it projects an actual common-zero curve of \(U,\overline{U(\bar r,1/\bar w)}\) by the finite phase map, using the symmetric product of \(e^{-ikr}U\) as an ambient entire-in-\(v\) divisor. On the far sector the reciprocal-square phase terms \((krv)^{-2}\) lie in a cone of width \(O(1/|r|)\). Their holomorphic trace is \(O(1/(|r|\log|r|))\), by the linear-type Jensen count and \(|v|\gtrsim\log|r|\) at all common points. The harmonic interior gradient estimate on the far log strip forces this trace to vanish, and strict positivity then empties the fibers there. All even reciprocal traces continue to zero throughout the complement of the discrete radial values where the divisor vanishes at \(v=0\). The meromorphic generator with negative integer residues detects every remaining fiber. Thus all common-zero curves on each nonexceptional meridian have constant \(r\).

**What worked.** Separation and the complex-sphere estimates use the same fixed quadratic angular operator at every radius. The unequal transverse semiaxes change the meridional incident phase by a far correction of order \((1+|v|)/|r|\); this preserves the quantitative phase cone.

## Experiment 3. Cross the focal disk and exclude other real levels

The real coordinate map \(X:\mathbb R\times S^2\to\mathbb R^3\) is double-sheeted except on the ellipse
\[
              E=\{x_1=0,\ x_2^2/b_2+x_3^2/b_3=1\}.
\]
Indeed if \(x_1\ne0\) the strictly decreasing function \(x_1^2/s+x_2^2/(s+b_2)+x_3^2/(s+b_3)\) takes the value one at a unique \(s>0\). The roots are \(r=\pm\sqrt s\). The same holds when \(x_1=0,\ x_2^2/b_2+x_3^2/b_3>1\). At an interior point of the focal disk \(r=0,\ \omega_i=x_i/\sqrt{b_i}\) for \(i=2,3\), and \(\omega_1=\pm\sqrt{1-\omega_2^2-\omega_3^2}\ne0\). In those two local angular charts the derivative \(\partial_r X=\omega_1 e_1\) is transverse to the disk. At \(r\ne0\) the preceding positive-definite radial and tangential metric ensures regularity. Properness follows from \(|X|\ge|r|\). Thus after deleting the rim and its preimage this proper two-to-one local diffeomorphism is a covering. One may cross the disk interior on the signed continuation.

Given a rival, at a wall point away from \(E\) and the first coordinate axis, reach a collar on its exterior side by a path from the shared far region avoiding \(E\). A smooth curve of codimension two does not disconnect a connected open set in three dimensions. Lift that path in the real cover. Since it uses real \(r\), the chosen holomorphic continuation on \(\Omega\) gives the same local wave. The rival field agrees there by uniqueness of continuation, so both the signed field and its reflection vanish along the lifted real boundary patch.

Use the longitude \(\phi\) of \(\omega\), not the longitude of the anisotropically scaled physical \(X\). On regular submersion patches of this angular coordinate the wall is foliated by arcs of constant meridian azimuth. Those with nonexceptional azimuth have constant \(r\) by Experiment 2. Their full angular meridian has zero trace at that \(r\), since an arc on the complex angular line gives an identically zero meridian function. In particular \(U(r,e_1)=0\), independent of \(\phi\). This one-variable holomorphic function has a discrete zero set because at large positive real \(r\) it is \(e^{ikr d_1}+O(1/r)\). On any wall chart the submersion points of nonexceptional azimuth are dense: a relatively open set of critical points would have constant \(\phi\) locally, hence would represent open subsets of the full two-real-variable meridian field, forcing it identically zero and contradicting its far physical values, even for an exceptional azimuth. At a submersion exceptional azimuths can be avoided by continuity and the open image theorem. Thus the continuous radial value on the entire chart belongs to one fixed discrete set and is constant there. The open patch on a level implies zero on the whole angular sphere at the corresponding real \(r_*\) by analyticity.

To rule out \(r_*\ne r_0\), integrate (1) with Dirichlet endpoints against the conjugate total radial coefficient. Uniformly over any compact real interval between the two radii, including \(r=0\), its potential has the following coercivity:
\[
 -\left\langle \Phi_j,\left(A_1+\sum_{i=2}^3
                     \frac{r^2}{r^2+b_i}A_i\right)\Phi_j\right\rangle
       \ \ge\ \delta\sum_{i=2}^3\|L_{1i}\Phi_j\|_2^2-k^2,\qquad \delta>0 .
\]
Indeed the positive kinetic weights of the pairs \(1,i\) are \(1/(r^2+b_i)\), bounded below on the interval; the pair \(2,3\) has the nonnegative weight \(r^2/[(r^2+b_2)(r^2+b_3)]\). The remaining multiplication operator is bounded by \(k^2\). These expressions hold also at \(r=0\) by continuity of the coefficients.

On each round harmonic degree \(l\), \(-L_{12}^2-L_{13}^2\) has eigenvalues \(l(l+1)-m^2\ge l\), with \(m\) the azimuthal order about the first axis. Since the projection of a normalized high \(\Phi_j\) onto round degrees \(\le n/2\) has norm \(O_c(n^{-2})\) already from one projected eigen-equation, the sum of the two squared norms is at least \((n/2)(1-O(n^{-4}))\). Therefore the potential in the radial energy is strictly positive uniformly along the interval for all sufficiently high angular modes, making each of their total radial coefficients identically zero. This would put the physical total field in a fixed finite-dimensional angular span at every exterior level. Its large-real-\(r\) traces differ uniformly from \(e^{ikr d\cdot\omega}\) by \(O(1/r)\), a contradiction since these have constant \(L^2\) norm and tend weakly to zero.

Thus the only admissible signed level is \(r_0\). The rim and coordinate axis have no interior in a smooth two-dimensional wall. Closing the regular patches shows every point of every rival wall belongs to the true ellipsoid. Any nonempty connected compact smooth component contained in this full connected surface must equal it by compactness and invariance of domain. The hypotheses on the exterior and wall recover its filled interior.

**What worked.** The focal disk interior is regular on a signed cover. At its first radial value a rotational kinetic coefficient vanishes, but the remaining two rotations still cost at least \(l\) on degree \(l\). This suffices for all high modes. **Scope.** The proof uses a separated Dirichlet trace on one true confocal ellipsoid. General surfaces and sound-hard rival walls impose different conditions.
