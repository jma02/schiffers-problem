# A chamber smaller than three resonant balls has a uniform phase-energy cost

Let \(C\subset\mathbb R^n\), \(n\ge2\), be a bounded connected open set. Let \(u,v\in H^1_0(C)\) be real \(L^2(C)\)-orthonormal Dirichlet eigenfunctions at \(k^2>0\). Write \(W=u+iv\), \(\rho=|W|\), and put
\[
 T=\int_{\rho>0}\frac{|u\nabla v-v\nabla u|^2}{u^2+v^2}\,dx,\qquad
 v_k=|B_1|(j_{n/2-1,1}/k)^n.
\]
Here \(v_k\) is the volume of a ball with ground energy \(k^2\). The number \(T\) depends only on the real two-dimensional space spanned by the pair because its orthonormal bases differ by an orthogonal matrix. Set
\[
 D_n(s)=1+(1+576s/\pi^2)^{-n/2}+(1+1728s/\pi^2)^{-n/2}.
\]
Then
\[
                         |C|\ \ge\ v_k D_n(T/k^2).                 \tag{1}
\]
In particular, if \(|C|\le(3-\eta)v_k\), \(0<\eta<2\), then
\[
 \frac{T}{k^2}\ge
 \frac{\pi^2}{1728}\left[\left(\frac{2}{2-\eta}\right)^{2/n}-1\right].
                                                                    \tag{2}
\]
The threshold \(3v_k\) is sharp in the limiting sense, even for connected domains with an exact second-eigenvalue doublet and a complex eigenfunction nowhere zero in the interior. Equation (1) applies also in the presence of common interior zeros. Its application to the prescribed traveling wave uses the two independent Dirichlet quadratures on each bounded nonzero chamber of a single candidate. [Chamber restrictions and finite-list theorem](../finite-list/finite_list.tex)

## Three disjoint Dirichlet tests

Let \(\theta=\arg W\) on its phase circle. The probability measure \(\nu=\theta_*(\rho^2dx/2)\) has vanishing second Fourier coefficient since \(\int W^2=0\). In particular, for every angle \(a\),
\[
                       \int\sin^2(\theta-a)\,d\nu=\tfrac12.
\]
The phase *energy* \(\rho^2|\nabla\theta|^2dx\) has uniform pushforward \(T\,d\theta/(2\pi)\). For a real Lipschitz periodic function \(f\) which is piecewise smooth, the Dirichlet test \(w_f=\rho f(\theta)\), extended by zero at common zeros, satisfies
\[
  \int_C(|\nabla w_f|^2-k^2w_f^2)=
                  \frac{T}{2\pi}\int_0^{2\pi}(f'^2-f^2)\,d\theta.   \tag{3}
\]
Indeed \(J=u\nabla v-v\nabla u\) is divergence-free and \(J=\rho^2\nabla\theta\). Testing with a periodic function of the phase gives uniformity. The real amplitude equation \(-\Delta\rho=(k^2-|\nabla\theta|^2)\rho\), tested with \(\rho f^2\), gives (3). Both tests can be cut off at \(\rho<\epsilon\), with transition up to \(2\epsilon\). The cutoff errors are bounded by a constant times \(\int_{0<\rho<2\epsilon}|\nabla W|^2\), which tends to zero. On an arbitrary open \(C\), the compositions used for the cut-off tests are Lipschitz functions of the pair vanishing at the origin and thus preserve its zero Sobolev trace. The same holds directly for \(w_f\). Angular smoothing gives (3) for the cutoffs below. [Angular energy identity](../Schiffer_Ansh/scratchpad/chamber-directional-current.md) · [Identity allowing common zeros](magnetic-band-gap-from-a-single-wave-shell.md)

Partition the circle into 48 half-open bins of length \(h=\pi/24\). One bin \(I\), centered at \(a\), has \(\nu(I)\ge1/48\). The region \(G\) at angular distances between \(\pi/6\) and \(5\pi/6\) from \(a\) has mass at least \(1/3\). Indeed \(\sin^2(\theta-a)\le1/4\) off \(G\) and is at most one everywhere. A second bin \(I'\) has \(\nu(I'\cap G)\ge1/144\). The distance between the two bin centers is between \(7h/2\) and \(\pi-7h/2\). Enlarge each bin by \(h\) at both ends. The resulting two arcs are disjoint and lie inside a single open semicircle, since their half-widths sum to \(3h\).

For each bin use a cutoff \(f\) equal to one on the bin and tapering linearly to zero on both added pieces. Then \(\int f'^2=2/h\). The two functions \(\rho f(\theta)\) have squared norms at least \(1/24\) and \(1/72\), respectively. By (3) their Rayleigh quotients are at most \(k^2+576T/\pi^2\) and \(k^2+1728T/\pi^2\). The opposite open semicircle supports the positive part of a real quadrature. This third test is nonzero because every real quadrature at the multiple eigenvalue is orthogonal to the positive ground state. Testing its eigen-equation with the positive part gives Rayleigh quotient exactly \(k^2\), even if its norm is very small. The three tests have disjoint nonzero sets. Applying Faber–Krahn to each gives (1). One may use the zero-extended Sobolev functions directly, by symmetric decreasing rearrangement, so no regularity of their supports is needed. [Faber–Krahn inequality](https://arxiv.org/abs/1306.0392)

## A test using only the proposed chamber geometry

Suppose \(W\) has no common zero in \(C\), and put \(V=|C|/v_k<3\). Its winding subgroup is \(g\mathbb Z\) with \(g\ge1\) by the conserved-current obstruction. The primitive phase after taking a \(g\)-th root has \(2g\) disjoint nonempty sign bands, each supporting a Dirichlet test at \(k^2\). Thus \(2g\le V<3\) and \(g=1\). In particular \(\chi(\gamma)=(-1)^{\operatorname{wind}_\gamma W}\) is a nontrivial sign character of loops in \(C\). Let \(\lambda_2^\chi(C)\) denote the second Dirichlet eigenvalue on the flat real line bundle whose sections change sign by this character when continued around a loop. Then
\[
 \lambda_2^\chi(C)\ \le\ k^2\left\{1-
 \frac{3}{8(1+1/\sqrt2)}\frac{\pi^2}{1728}
 \left[\left(\frac{2}{V-1}\right)^{2/n}-1\right]\right\}.             \tag{4}
\]
For a planar annulus the sign character is uniquely specified by the geometry. For any smooth bounded chamber of finite first Betti number there are only finitely many sign characters. If all the nontrivial ones fail (4), the chamber is excluded at the measured frequency without knowing its physical quadrature values.

Indeed the two trial sections are \(\rho\cos(\theta/2)\) and \(\rho\sin(\theta/2)\). For coefficients \(a,b\), the periodic products in (3) give shifted energy \(-3T(a^2+b^2)/8\). Local sign changes preserve the energy and norm, and the same small-\(\rho\) cutoffs put both sections in the Dirichlet form domain. The largest eigenvalue of their real mass matrix is \(1+|\int e^{i\theta}\,d\nu|\le1+1/\sqrt2\). To see the last bound, rotate the phase so the integral is real positive and use \((\int\cos\theta\,d\nu)^2\le\int\cos^2\theta\,d\nu=1/2\). Min–max followed by (2) gives (4). This makes the earlier flux test quantitative in the scaled chamber volume alone. [Winding divisibility and sign bands](../Schiffer_Ansh/scratchpad/chamber-directional-current.md) · [Magnetic trial spaces and zero-trace justification](magnetic-band-gap-from-a-single-wave-shell.md)

## Sharpness for an interior eigenpair without common zeros

Place three disjoint closed unit \(n\)-balls at the vertices of an equilateral triangle in the first two coordinates, with side length eight. Let \(C_\epsilon\) be the union of the open balls and the open \(\epsilon\)-neighborhoods of the three edges. For small \(\epsilon\) this is a connected Lipschitz domain invariant under the triangle group \(D_3\), acting trivially on the last \(n-2\) coordinates. The common axis where the first two coordinates equal the triangle center misses the whole domain. Cutting along any reflection hyperplane gives two connected halves. In each half the tube pieces connect the ball at the off-plane vertex to the half-ball at the on-plane vertex, and the cut tube on the opposite edge attaches at the off-plane vertex.

Let \(\lambda_*\) be the unit-ball ground energy. The first three eigenvalues of \(C_\epsilon\) tend to \(\lambda_*\), and the fourth stays separated above it. The three zero-extended ball ground states give the upper bounds. For the converse, zero-extend the eigenfunctions to a fixed containing ball. Any bounded-energy sequence has a subsequence converging strongly in \(L^2\) and weakly in \(H^1\). The limit vanishes almost everywhere outside the three closed balls, since the remaining edge segments have zero volume. The ordinary ball trace theorem gives a direct sum of three zero-trace restrictions. The Rayleigh principle on the balls yields the first lower bound. Four orthonormal limits at energy at most \(\lambda_*\) are impossible. For each of the first three modes the limit attains the ground energy, so the gradients converge strongly in \(L^2\) as well.

The orthogonal projection of the three-mode space onto the span of the ball ground states is an isomorphism for small \(\epsilon\). A sequence of vectors of unit norm in its kernel would contradict the same compactness argument. This projection commutes with \(D_3\), so the three-mode space carries the permutation representation on the vertices. Its invariant line is the simple ground state and its remaining real plane is irreducible. Therefore \(\lambda_2(C_\epsilon)=\lambda_3(C_\epsilon)\) exactly. The plane contains an odd eigenfunction for each reflection. The odd subspace for a fixed reflection has bottom eigenvalue \(\lambda_2\), by orthogonality to the ground state and existence of this mode. Odd extension identifies its minimization with the ground-state problem on a connected half-domain with zero trace on the cutting plane. The odd mode thus vanishes inside \(C_\epsilon\) exactly on that plane. Odd modes for two different reflections have no common zero because their planes meet only on the excluded axis. Any real orthonormal basis of their common eigenspace retains this property.

For any such orthonormal bases the phase energies tend to zero. Along a convergent subsequence of the bases, the two limiting modes on any one ball are constant multiples of its positive ground state, so their current vanishes. Their coefficient pair on each ball is nonzero: the limiting plane is the sum-zero plane in the vertex representation, since the invariant ground states converge to the equal positive combination. Off the balls the limiting gradients vanish almost everywhere. Strong \(H^1\) convergence therefore gives almost-everywhere convergence of the phase-energy densities to zero along a further subsequence, with uniform integrability from the gradient squares. This proves the claim along the full family. With \(k_\epsilon^2=\lambda_2(C_\epsilon)\), one has \(|C_\epsilon|/v_{k_\epsilon}\to3\) and \(T_\epsilon/k_\epsilon^2\to0\). Dilation gives the same ratios at any one fixed \(k\). Whether the exterior Cauchy data of a prescribed traveling plane wave can produce even one such chamber remains open.

## A list bound using the measured continuation

Write \(H_F\) for the compact complement of the common unbounded nonzero chamber. Suppose that for every bounded native chamber of every candidate one has an upper certificate \(T/k^2\le s\) for its orthonormalized physical quadratures. Each candidate with \(b\) such chambers then satisfies \(b v_k D_n(s)<|H_F|\), because its nonempty material also has positive volume in \(H_F\). The [finite-list theorem](../finite-list/finite_list.tex) therefore gives
\[
 m=\left\lceil\frac{|H_F|}{v_k D_n(s)}\right\rceil-1,\qquad
                     L\le2^m,\qquad L_c\le1+m.                     \tag{5}
\]
The ordinary volume and spectral bounds can be taken in conjunction with (5). For example, at \(n=2,\ s=10^{-3}\), \(D_2(s)>2.79\). Subject to that energy certificate, \(2v_k<|H_F|\le2.79v_k\) gives a singleton even though the two-sign volume count allows two candidates. These numerical inequalities specify sufficient data conditions.

One way to certify a common budget uses the measured current and a finite collection of continuation patches. Suppose every possible bounded native chamber contains at least one certified ball on which its physical field equals a specified measured determination. More generally, several possible determinations on a ball may be allowed. For each usable ball and determination form the \(2\times2\) real Gram matrix of the two measured quadratures there. Let \(m_0>0\) be a common lower bound for their least eigenvalues. For a finite family of independent germs such a bound follows directly from the Gram integrals. A certificate that the patches hit every possible chamber is part of the input. The existing finite continuation search also gives a superset of native chambers and their germs, from which one may select interior balls. [Exhaustiveness and multiple sheets](separating-continuation-sheets-by-material-volume.md#a-positive-volume-reserve-without-a-finite-sheet-hypothesis)

Let \(h(x)\) bound \(|\operatorname{Im}(\bar U\nabla U)|^2/|U|^2\) on every possible native determination in \(H_F\) at its nonzeros, and let \(B=\int_{H_F}h(x)\,dx/(k^2m_0)\) be finite. For an actual chamber let \(G_C\) be its full real Gram matrix. Applying \(G_C^{-1/2}\) to the physical pair multiplies the current by \(1/\sqrt{\det G_C}\); the squared amplitude of the transformed pair is at least \(|U|^2/\lambda_{\max}(G_C)\). Its normalized phase-energy density is therefore at most the raw density divided by \(\lambda_{\min}(G_C)\ge m_0\). Distinct native chambers of the same candidate are spatially disjoint. Consequently \(\sum_{i=1}^b T_i/k^2\le B\). By convexity and monotonic decrease of \(D_n\), every candidate with \(b\ge1\) obeys
\[
                         b v_k D_n(B/b)<|H_F|.                       \tag{6}
\]
The largest integer \(b\ge1\) satisfying (6), or zero when none qualifies, can replace \(m\) in (5). Native sheets can differ in overlapping fluid pockets of different candidates. Both the current bound and the ball coverage must hold on all the relevant determinations. A common exterior measurement fixes the germ at infinity; an upper bound obtained on just one arbitrarily continued sheet need not certify the list.
