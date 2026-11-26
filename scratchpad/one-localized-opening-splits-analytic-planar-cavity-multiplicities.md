# One localized opening splits analytic planar cavity eigenvalues of arbitrary multiplicity

Let \(P\) be a fixed bounded connected planar domain with smooth boundary, real analytic on an open arc containing \(p\). Let \(L\) be a bounded connected open set containing \(P\). Suppose \(\varnothing\ne L\cap\partial P\) lies in the arclength interval \(|t|<\epsilon\) centered at \(p\). Write \(O=L\setminus\overline P\). Assume, for fixed \(0<K<\mu\),
\[
 \int_O|\nabla v|^2\ge\mu\int_O|v|^2
                  \quad(v\in H^1_0(L)).
 \tag{1}
\]
For a Dirichlet eigenspace \(E_\lambda(P)\) of dimension \(m\), write \(q_f=\partial_\nu f\). Call \(p\) ordinary for this eigenspace if \(f\mapsto(q_f(0),q_f'(0),\ldots,q_f^{(m-1)}(0))\) is invertible.

**Theorem.** Suppose \(p\) is ordinary for every multiple Dirichlet eigenvalue of \(P\) through \(K\). For all sufficiently small \(\epsilon\), every Dirichlet eigenvalue of \(L\) through \(K\) is simple. If \(\lambda\le K\) occupies pocket indices \(j,\ldots,j+m-1\), \(m\ge2\), write \(d_i=\lambda-\lambda_{j+i-1}(L)\) for its downward shifts. Then
\[
             0<d_{i+1}\le C\epsilon^2 d_i,\qquad 1\le i<m.
 \tag{2}
\]
The constants may depend on \(P,p,K,\mu\). The mouth \(L\cap\partial P\) can occupy any nonempty open subset of the interval, with arbitrarily many components and arbitrarily small clearance.

On a compact real-analytic boundary component there are only finitely many exceptional centers for each fixed band. Indeed the eigenmode conormals are real analytic by local analytic boundary regularity, and linearly independent on any arc by boundary Cauchy uniqueness. Their analytic Wronskian cannot vanish identically. One elementary proof chooses linear combinations with distinct finite Taylor orders at one point. The first possible term of their Wronskian has coefficient proportional to the Vandermonde determinant of those orders. On an open analytic arc the same argument gives a locally finite exceptional set.

The [circular doublet argument](one-small-opening-splits-circular-cavity-doublets.md) treats two branches by comparing a nonvanishing conormal with a conormal vanishing at the mouth center. For three or more branches, Taylor error estimates in the total mouth norm can exceed the entire shift of a deeper branch. We estimate those errors in the norm of each successive orthogonalized mouth moment. For tubes with a prescribed shrinking section or a rescaled Neumann window, Abatangelo and Ognibene obtain sharp asymptotics governed by vanishing order. [Abatangelo and Ognibene, *Sharp behavior of Dirichlet–Laplacian eigenvalues for a class of singularly perturbed problems*](https://arxiv.org/abs/2301.11729)

## Comparing all shifts with the conormal map

Use \(V=H^1_0(L)\) with inner product \(b(u,v)=\int_L(\nabla u\cdot\nabla v+uv)\) and norm \(\|\cdot\|_b\). Extend pocket modes by zero. Set
\[
  Jf(v)=\int_{|t|<\epsilon}q_f(t)v(t)\,dt,\qquad
  T=\left\|v\mapsto\int_{|t|<\epsilon}v(t)\,dt\right\|_{V'}.
\]
The pocket trace inequality gives \(T\le C\sqrt\epsilon\), and testing \(|v|\) bounds the norm of any bounded density by its supremum times \(T\). Give \(E_\lambda(P)\) its \(L^2(P)\) metric. Write \(s_1\ge\cdots\ge s_m\) for the singular values of \(J:E_\lambda(P)\to V'\). We first prove that
\[
                         c s_i^2\le d_i\le C s_i^2.
 \tag{3}
\]

The mixed pocket eigenvalues with a free arc \(|t|<\epsilon\) converge to the Dirichlet pocket eigenvalues, by weak \(H^1(P)\) compactness, strong \(L^2(P)\) compactness, and zero trace off the limit point. By (1), the smaller of the \(i\)-th mixed value and \(\mu\) bounds \(\lambda_i(L)\) from below. The zero-extended pocket tests bound it from above by \(\lambda_i(P)\). Choose a cutoff above \(K\), below both \(\mu\) and the next distinct pocket eigenvalue. These inequalities isolate the clusters through \(K\) with their original dimensions and a fixed gap from the rest.

For the left inequality of (3) let \(Gf\in V\) represent \(Jf\) under \(b\). It is \(b\)-orthogonal to \(H^1_0(P)\). Put \(Q_\lambda=b-(1+\lambda)(\,\cdot\,,\,\cdot\,)_{L^2(L)}\). Green's formula gives \(Q_\lambda(f,v)=Jf(v)\), so
\[
 Q_\lambda(f-Gf,f-Gf)\le-\|Gf\|_b^2.
\]
For each lower normalized pocket mode \(u_a\) of eigenvalue \(\lambda_a\), Green's formula gives \((1+\lambda_a)(u_a,Gf)=-Ju_a(Gf)\), where \(Ju_a\) denotes its same conormal functional. The right side is bounded by \(CT\|Gf\|_b\). Consequently adding a vector \(u\) in the lower pocket span costs at most \(CT\|u\|_2\|Gf\|_b\) in the cross term, while \(Q_\lambda(u,u)\le-c\|u\|_2^2\). Absorption gives a bound by \(-c'(\|u\|_2^2+\|Gf\|_b^2)\) for the form on \(u+f-Gf\). Restrict \(f\) to the top \(i\) right singular directions, where \(\|Gf\|_b\ge s_i\|f\|_2\). The trial map is injective by \(b\)-orthogonality of \(Gf\) to all pocket modes. The trial norm in \(L^2(L)\) is bounded by \(C(\|u\|_2+\|f\|_2)\). Min–max on this space of dimension \(j+i-1\) gives the asserted lower bound for \(d_i\).

For the right inequality let \(b(Sv,w)=(v,w)_{L^2(L)}\), \(\tau=(1+\lambda)^{-1}\), and let \(\Pi\) project onto the \(m\)-dimensional isolated cluster for \(S\) in the \(b\) metric. For each \(f\in E_\lambda(P)\),
\[
   \|(S-\tau)f\|_b=\tau\|Jf\|_{V'},\qquad b((S-\tau)f,f)=0.
\]
Write \(g>0\) for the fixed gap from \(\tau\) off the cluster. Expanding in the spectral basis bounds \(\|(I-\Pi)f\|_b\le g^{-1}\tau\|Jf\|\) and
\[
  b((S-\tau)\Pi f,\Pi f)
   =-b((S-\tau)(I-\Pi)f,(I-\Pi)f)
   \le g^{-1}\tau^2\|Jf\|^2.
\]
Thus projection of the bottom \(m-i+1\) right singular directions supplies a subspace of that dimension on which the Rayleigh quotient of \(S-\tau\) is at most \(Cs_i^2\). Here \(\|\Pi f\|_b\ge c\|f\|_2\) uniformly since \(s_1\le CT\). The cluster lies above \(\tau\) by domain inclusion. Min–max inside it and inversion of its eigenvalues prove (3).

## Multiplication by arclength on the energy dual

Choose a fixed smooth coordinate chart mapping \(\partial P\) near \(p\) to \(y=0\) with \(t\) signed arclength there. Extend \(t\) on the mouth to an ambient smooth multiplier \(\chi_\epsilon\), using the chart coordinate times a cutoff that equals one on the mouth and is supported in a coordinate square of side \(C\epsilon\). Then \(|\chi_\epsilon|\le C\epsilon\) and \(|\nabla\chi_\epsilon|\le C\). In a somewhat larger chart square \(Q_\epsilon\),
\[
             \|v\|_{L^2(Q_\epsilon)}\le C\epsilon
                             \|\nabla v\|_{L^2(Q_\epsilon)}
               \quad(v\in V)
\]
for the global zero extension. Indeed it has zero trace on the segment \(2\epsilon<t<3\epsilon,\ y=0\), by smooth compact approximation in \(L\). On the fixed rescaled square the Poincaré inequality anchored on that segment follows by compactness and continuity of trace, since the only admissible constant is zero. Chart distortions are uniformly bounded. The product rule now gives
\[
       \|\chi_\epsilon v\|_b\le C\epsilon\|v\|_b.
\]
Use \(M\) for the dual of this multiplication on \(V'\), and \(x\in V'\) for integration with unit density on the arc. Then \(\|M\|\le C\epsilon\). The functional \(M^a x\) has density \(t^a\). These vectors are independent through every finite degree, since the actual opening contains an interval and smooth ambient tests can detect any nonzero polynomial there.

Work in the complexification when evaluating analytic functions of \(M\). For each fixed real-analytic conormal \(q(t)\) on the arc, its functional is \(q(M)x\), by absolute convergence of its Taylor series in operator norm and on the arc. This identity persists for linear combinations of the fixed basis conormals.

## Successive mouth moments and analytic conormals

Let \(K_r=\operatorname{span}\{x,Mx,\ldots,M^{r-1}x\}\), let \(P_r\) be its orthogonal projection, and set \(K_0=\{0\}\). Let \(\pi_r\) be the unique monic degree-\(r\) polynomial such that \(v_r=\pi_r(M)x\) is orthogonal to \(K_r\), and put \(h_r=\|v_r\|>0\). In particular \(h_0=T\). Using the monic competitor \(t\pi_r(t)\) in the next minimization gives
\[
                        h_{r+1}\le \|M\|h_r.
 \tag{4}
\]
For \(r>0\), \(\pi_r(z)=\det(zI-P_r M|_{K_r})\). The compressed powers applied to \(x\) coincide with \(M^a x\) for \(a<r\), and give \(P_rM^r x\) at \(a=r\). Cayley–Hamilton therefore proves orthogonality of the characteristic polynomial vector, which determines the polynomial uniquely. Every root of \(\pi_r\) has modulus at most \(\|M\|\).

Take a fixed complex circle \(|z|=R\) inside a common analytic disk for all the basis conormals. Write \(a_r(q)=q^{(r)}(0)/r!\). Uniformly for \(r<m\) and those finitely many conormals,
\[
 (I-P_r)q(M)x=(I-P_r)D_{r,q}v_r,\qquad
 D_{r,q}=\frac1{2\pi i}\oint_{|z|=R}
                  \frac{q(z)(zI-M)^{-1}}{\pi_r(z)}\,dz
           =a_r(q)I+O(\epsilon)
 \tag{5}
\]
in operator norm in the last equality. To obtain the identity, subtract inside Cauchy's formula the vector obtained by applying the polynomial \((\pi_r(z)-\pi_r(t))/(z-t)\) to \(x\), multiplied by \(q(z)/\pi_r(z)\). This vector belongs to \(K_r\). On the fixed circle \(\pi_r(z)=z^r+O(\epsilon)\), by its root bound, and \((zI-M)^{-1}=z^{-1}I+O(\epsilon)\), giving the last estimate. In particular the error in the component along \(v_r/h_r\) is \(O(\epsilon h_r)\), even when \(h_r\) is arbitrarily small compared with \(T\).

Equation (5) yields \(\|(I-P_r)J\|\le C h_r\), so rank-\(r\) approximation gives \(s_{r+1}\le C h_r\). Conversely, write the projection of \(J\) onto the orthonormal vectors \(v_r/h_r,\ 0\le r<m\), using an orthonormal pocket basis \(f_b\) as its domain coordinates. Its matrix is
\[
   \operatorname{diag}(h_0,\ldots,h_{m-1})
               [a_r(q_{f_b})+O(\epsilon)]_{r,b}.
\]
At an ordinary point the right factor is uniformly invertible. Since \(h_r\) decrease for small \(\epsilon\), singular-value min–max, or multiplication on the right by that inverse, gives \(s_{r+1}\ge c h_r\). Combining these comparisons with (3) and (4) proves (2).

## Every center for a doublet, without a clearance assumption

At any analytic wall center, a fixed basis of the conormals of an \(m\)-dimensional eigenspace can be chosen with distinct finite Taylor orders \(a_1<\cdots<a_m\), by eliminating successive nonzero Taylor coefficients in their space of independent analytic germs. Denote these conormals by \(q_1,\ldots,q_m\).

For \(m=2\), the ratio \(r=q_2/q_1\) extends analytically across the center with a zero of order \(a_2-a_1\). Hence
\[
 \|q_2(M)x\|=\|r(M)q_1(M)x\|
        \le C\epsilon^{a_2-a_1}\|q_1(M)x\|.
\]
The two singular values obey the same inequality up to a fixed basis constant, and both are positive by independence on every actual open subinterval. From (3) the ratio of the two shifts is at most \(C\epsilon^{2(a_2-a_1)}\). This covers points where all conormals vanish, as well as points where one vanishing conormal has high order.

The bound \(d_2/d_1\le C\epsilon^2\) is uniform in the mouth center on a compact analytic boundary component. On a smaller neighborhood of each fixed center the same \(r\) is analytic. For a moving center with local arclength \(t_0\), take \(q_2-r(t_0)q_1\) as the second basis column. Multiplication by \(r(t)-r(t_0)\) on the mouth functionals has norm \(O(\epsilon)\), using the convergent Taylor series centered at \(t_0\) and the uniform bound on the centered coordinate multiplier. The basis change has bounded inverse there. Take a finite cover and use the cluster bracketing uniformly, which also follows by taking a convergent subsequence of centers in the mixed-space compactness argument. Thus a band of simple eigenvalues and doublets in an analytic planar pocket admits arbitrary mouth placement on that component.

For general \(m\), condition (2) still holds if \(a_i=a_1+i-1\) for \(1\le i\le m-1\), with any \(a_m>a_{m-1}\). To see this take \(q_1(M)x\) as the cyclic vector and use the analytic quotients \(q_i/q_1\) as the columns. Its polynomial multiples remain independent, by testing in a subinterval avoiding zeros of \(q_1\). The first \(m-1\) quotient columns now have a nonsingular jet matrix through derivative \(m-2\). Equation (5) and the singular-value comparison give lower bounds \(s_{r+1}\ge c h_r\) for \(0\le r<m-1\) by projecting just those columns and rows. The upper bounds \(s_{r+1}\le C h_r\) hold for every \(r<m\), including the last. These are all the comparisons needed in (2), since \(s_m>0\) by analytic independence.

## All centers when one part of the mouth has clearance comparable to its span

At any center \(p\) on the analytic arc, assume additionally that \(L\) contains an ordinary ambient disk of radius \(\eta\epsilon\) centered at a point of \(L\cap\partial P\), for fixed \(\eta>0\). The disk center can move with \(\epsilon\). At each multiple pocket eigenvalue normalize the adapted conormals above as \(q_i(t)=t^{a_i}+O(t^{a_i+1})\). Then
\[
                     d_i\asymp \epsilon^{2a_i+2}
                         \qquad(1\le i\le m).
\]
Thus all clusters split even at exceptional Wronskian points under this local clearance assumption.

Indeed, rescaling the trace inequality on \(Q_\epsilon\) and applying its anchored Poincaré estimate yields
\(\|v\|_{L^2(|t|<\epsilon)}\le C\epsilon^{1/2}\|v\|_b\), whence \(T\le C\epsilon\). The span of \(q_i,\ldots,q_m\) now gives \(s_i\le C\epsilon^{a_i+1}\). For the reverse bound put \(\beta=t_{\rm center}/\epsilon\in[-1,1]\) and use scaled wall coordinates \(z=t/\epsilon-\beta,\ w=y/\epsilon\). A fixed small square \(|z|,|w|<c_\eta\) lies in the clearance disk for all small \(\epsilon\). Pick a nonnegative smooth nonzero bump \(\psi(z)\) and a smooth bump \(\zeta(w)\) with \(\zeta(0)=1\), compactly supported in this square in their respective coordinates. Test with \(v_\ell=(\beta+z)^{a_\ell}\psi(z)\zeta(w)\). These tests have uniformly bounded \(b(\cdot,\cdot)\)-norm by planar energy scaling. The pairing matrix with the conormals, after division of column \(i\) by \(\epsilon^{a_i+1}\), is
\[
   \left[\int(\beta+z)^{a_\ell+a_i}\psi(z)\,dz\right]_{\ell,i}
               +O(\epsilon).
\]
The limiting Gram matrices are positive definite for every \(\beta\) by independence of distinct monomials on every open interval. Their least eigenvalues have a positive lower bound on \([-1,1]\). The test map from \(V'\) to \(\mathbb R^m\) has bounded norm, and the adapted pocket basis has a fixed condition number. Singular-value min–max therefore gives \(s_i\ge c\epsilon^{a_i+1}\). Apply (3).

## Implication for a matching sound-soft rival

In a collision for one traveling incident plane wave, a bounded discrepancy chamber in the exterior of one candidate carries two independent real Dirichlet modes at \(k^2\), the two quadratures of its total field. Independence follows by continuation to infinity. Hence a collision with such a chamber is excluded throughout \(0<k^2\le K\) whenever that chamber contains a pocket with the hypotheses above. The same exterior-energy and localization requirements as in the circular-pocket obstruction apply. [Discrepancy chamber construction](polynomial-wall-nodes-order-all-star-shaped-rivals.md)

The one-dimensional wall coordinate matters. In a three-dimensional ball one may enlarge the radius by a smooth nonnegative function of polar angle supported on a small north-pole cap and positive somewhere. Give this function maximum height \(h\). A radial Poincaré inequality on the added layer, with its outer endpoint fixed, gives (1) with \(\mu\ge (1+h)^{-2}\pi^2/(4h^2)\) for a unit ball. The enlargement is rotationally invariant. The Dirichlet operator in azimuthal order one has the same eigenvalues in its real cosine and sine sectors, and its first value is at most the first ball dipole by zero extension of a ball mode. Thus double eigenvalues persist in a band containing that dipole even as the cap and height shrink. Any three-dimensional simplicity theorem for an entire multiplet needs additional hypotheses on the attachment.
