# An exact positive semidefinite test for a nested doublet in every dimension

Fix a real wavenumber \(k>0\) in \(\mathbb R^n\), \(n\ge2\), and bounded sound-soft \(C^2\) solids \(K\Subset O^\circ\) with connected exteriors. Assume \(O^\circ\) and \(C=O^\circ\setminus K\) are connected. Suppose \(k^2\) is a Dirichlet eigenvalue of the open shell \(C\) of real multiplicity two. Take a real basis \(v_1,v_2\) and write \(b_j=\partial_\nu v_j\) on \(\Gamma=\partial O\), with \(\nu\) pointing out of \(O\). With the outgoing fundamental solution of \(-\Delta-k^2\), let
\[
 z=(S^+_\Gamma b_1,S^+_\Gamma b_2)^t
\]
on an arbitrary open ball \(B\Subset O^\circ\), and fix \(x_0\in B\). The two shapes have identical far fields for some traveling plane wave at \(k\) exactly when the following *convex* system is feasible in the Hermitian matrices of order two:
\[
 Q\succeq0,\qquad \operatorname{tr}Q=1,\qquad
 z(x)^*Qz(x)=z(x_0)^*Qz(x_0)\quad(x\in B).
\]
Every feasible matrix has rank one, and there is at most one. Factor it as \(Q=cc^*\) and set \(H=c^*z\). Its incident direction is \(d=\nabla H(x_0)/(ikH(x_0))\). The constraints are finitely many linear equalities: take a real basis among \(z(x)z(x)^*-z(x_0)z(x_0)^*\) in the four-dimensional Hermitian space, or form their Gram matrix on \(B\). Infeasibility is equivalent to a strictly positive definite matrix in their real span. Indeed that span's orthogonal projection of the compact convex set of trace-one positive semidefinite matrices omits the origin precisely in the infeasible case. Strict separation then gives an element of the span positive on that entire set, equivalently on every unit rank-one projection.

## A scalar Helmholtz field of almost constant modulus

Let \(F\) solve \((\Delta+k^2)F=0\) on all real space with its derivatives through order two bounded. Suppose for some \(L>0\) that \(|F|^2-L^2\) and its first derivatives are \(O((1+|x|)^{1-n})\). Then \(F=c e^{ia\cdot x}\) for a real \(a\) with \(|a|=k\) and \(|c|=L\).

Normalize \(L=1\). Off a sufficiently large ball \(|F|\ge1/2\); write
\[
 \beta=\operatorname{Im}(\bar F\nabla F)/|F|^2.
\]
This real vector and its first derivatives are bounded. Locally it is the phase gradient, so \(\partial_i\beta_j-\partial_j\beta_i=0\) throughout the exterior, regardless of global phase winding. The equation gives \(\operatorname{div}(|F|^2\beta)=0\). Choose a smooth cutoff \(\chi\) zero near the ball and one near infinity, and extend \(B_0=\chi\beta\) and \(A=\chi(1-|F|^2)\beta\) by zero. Then \(f=\operatorname{div}(B_0-A)\) and \(c_{ij}=\partial_i B_{0,j}-\partial_j B_{0,i}\) are smooth and compactly supported. Both \(A\) and \(\nabla A\) are \(O((1+|x|)^{1-n})\).

For a Newtonian kernel with \(\Delta\Gamma_0=\delta\), put
\[
 V_j=\sum_l (\partial_j\partial_l\Gamma_0)*A_l
        +(\partial_j\Gamma_0)*f+\sum_i(\partial_i\Gamma_0)*c_{ij}.
\]
These are well defined, and \(\Delta V_j=\Delta B_{0,j}\) distributionally, using \(\Delta B_{0,j}=\partial_j\operatorname{div}B_0+\sum_i\partial_i c_{ij}\). The compact terms are \(O(r^{1-n})\) at \(r=|x|\to\infty\), also for the logarithmic kernel in dimension two. The second-derivative kernel has an order \(r^{-n}\) principal value with zero spherical mean and a possible scalar multiple of \(\delta\). For \(|x-y|<1\), subtract \(A(x)\) in the principal value and use the local derivative bound to get \(O(r^{1-n})\). For \(1<|x-y|<r/2\), the absolute integral costs \(O(r^{1-n}\log r)\). In the remainder with \(|y|\le2r\), the kernel is \(O(r^{-n})\) and the integral of \(|A|\) is \(O(r)\). For \(|y|>2r\), direct radial integration costs \(O(r^{1-n})\). In particular the integrals converge at infinity, and each \(V_j\) is bounded globally. The bounded harmonic difference \(B_0-V\) is a constant real vector \(a\). Thus \(\beta=a+O(r^{1-n}\log r)\). Since \(\nabla |F|=O(r^{1-n})\),
\[
        (\partial_j-ia_j)F=O(r^{1-n}\log r)=o(r^{-(n-1)/2}).
\]
Each of these functions is itself an entire Helmholtz field. An entire Helmholtz field with uniform decay of this order is zero. Indeed its spherical harmonic coefficient in each degree \(l\) is a constant times \(r^{-(n-2)/2}J_{l+(n-2)/2}(kr)\), by the radial equation and regularity at the origin. The fixed-order Bessel asymptotic gives a subsequence with magnitude comparable to \(r^{-(n-1)/2}\) for every nonzero coefficient. Hence all coefficients vanish. The first-order identities now give \(F=ce^{ia\cdot x}\), and its equation and limit of its modulus give the claimed constants.

## Excluding a full-rank matrix

The two entries of \(z\) are complex-linearly independent on \(B\). If a combination vanishes, analytic continuation makes its layer zero throughout \(O^\circ\). The continuous trace and outgoing uniqueness then make its exterior determination zero, and the layer jump kills its density. The corresponding shell mode has zero Cauchy data on \(\Gamma\), hence is zero by continuation through the connected shell. This also shows that the constant in any feasible intensity identity is positive.

Suppose \(Q>0\) is feasible, and scale the intensity to one. Form the real vector \(X=(\Re Q^{1/2}z,\Im Q^{1/2}z)\) on \(B\). Its entries are real Helmholtz fields and \(|X|^2=1\). Taking successive Laplacians gives, for every \(m\ge0\),
\[
 \sum_{i_1,\ldots,i_m}|\partial_{i_1}\cdots\partial_{i_m} X|^2=k^{2m}.
\]
Indeed each derivative solves the same equation, and the Laplacian of the preceding constant is zero. Taylor expansion at \(x_0\) with these derivative bounds gives an entire extension to \(\mathbb C^n\). It agrees with the original analytic field on the real ball. Every displayed real identity then holds on all of \(\mathbb R^n\) by real-analytic continuation. Since \(Q^{1/2}\) is invertible, the real and imaginary vectors \(p=\Re z\) and \(y=\Im z\) continue as bounded real Helmholtz fields with bounded derivatives of every order. These are continuations of the interior determinations. The vector \(y\) also agrees globally with the imaginary part of the native layer, since each density is real and the imaginary part of the outgoing kernel is a constant times \(\int_{S^{n-1}}e^{ik\omega\cdot x}\,d\omega\). Integrating against the compact density gives a smooth angular density. Consequently \(y,\nabla y=O(r^{-(n-1)/2})\) uniformly in direction, by the ordinary nondegenerate stationary-phase estimate on the sphere, or directly by the far-field expansion of the fundamental solution and its derivatives on a compact source.

Write \(Q=D+iE\) with \(D\) real symmetric positive definite and \(E\) real skew. Completing the square in the real and imaginary parts gives
\[
 1=|D^{1/2}p-D^{-1/2}E y|^2+y^t (D-E^t D^{-1}E)y.
\]
The second matrix is positive definite by the Schur complement of the positive real quadratic form \(z^*Qz\) on \((p,y)\). Take \(F\) to be the first component plus \(i\) times the second component of the real two-vector in the first squared norm. Then \(F\) is entire Helmholtz with bounded first two derivatives and \(1-|F|^2\), along with its gradient, is \(O(r^{1-n})\). The scalar lemma forces \(|F|\equiv1\). Positive definiteness gives \(y\equiv0\). Both real-density native outgoing layers therefore have zero imaginary part throughout the exterior. A real outgoing Helmholtz field is zero: its flux through each sufficiently large sphere is zero, so its far field is zero, and exterior Rellich uniqueness applies. Thus both layers have zero boundary trace on \(\Gamma\). Trace continuity contradicts their interior intensity one, which propagates to the whole connected \(O^\circ\). This argument never identifies the outside determinations of the real parts with their entire interior continuations.

## The rank-one case and the scope of the result

For \(Q=cc^*\) the layer \(H=c^*z\) has nonzero constant modulus on \(B\). Its local phase \(\theta\) obeys \(\Delta\theta=0\), \(|\nabla\theta|^2=k^2\). Applying the Laplacian to the latter gives \(D^2\theta=0\), so \(H\) is proportional to \(e^{ikd\cdot x}\) on \(B\) and hence throughout \(O^\circ\). Normalize the complex shell-mode combination so its density \(b\) gives \(S^+_\Gamma b=P_d\) there. Then \(P_d-S^+_\Gamma b\) is the outer obstacle's exterior total field. Its exterior normal derivative is \(b\) by the jump formula and the zero interior difference. Gluing that exterior total to the shell mode across \(\Gamma\) gives the physical inner obstacle's total and identical far fields. Conversely at a match, restrict the inner obstacle's total to the shell and use the zero extension of the outer total, \(P_d-S^+_\Gamma b\), to recover this layer identity. Two distinct feasible rank-one matrices of trace one would have positive-definite average, already excluded. Thus the direction, when it exists, is unique. These arguments also apply at filled-solid interior resonances.

This decides the doublet compatibility question for any specified strictly nested pair and gives a convex certificate excluding all incident directions on that pair when infeasible. A universal exclusion still requires proving that the rank-one case cannot arise for a shell. In higher multiplicity, applying the same two-density argument rules out feasible forms with both \(\operatorname{rank}_{\mathbb C}Q=2\) and \(\operatorname{rank}_{\mathbb R}\Re Q=2\): the real kernel of \(\Re Q\) is killed by \(Q\) by positivity, and an orthogonal change of real conormal basis reduces to a positive definite block of order two. The proof makes no claim for a higher real rank.

The earlier [interior rank-one test](finite-list-interior-layer-test.md) gives arbitrary multiplicity and the direction formula. The [planar convex test](convex-intensity-test-for-a-planar-nested-pair.md) additionally covers multiplicity three in dimension two. The div–curl argument above supplies convex exactness at multiplicity two in all spatial dimensions.
