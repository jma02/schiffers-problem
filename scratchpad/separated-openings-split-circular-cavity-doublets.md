# Separated openings and the splitting of disk doublets

Two small openings at an angle of \(60^\circ\) split every Dirichlet disk doublet in any fixed frequency band. The passages may join outside the disk and their clearances may differ by an arbitrarily large factor. The exterior must have an energy lower bound above the band. For other positions, a weighted sum of the doubled angular phases determines the leading splitting.

Let \(B\) be the open unit disk. Fix distinct points \(p_a=e^{i\theta_a}\), \(1\le a\le N\), and let \(\Gamma_a\) be a boundary arc of length at most \(\epsilon\) centered at \(p_a\). Let \(L\) be a bounded connected open set containing \(B\), with \(L\cap\partial B\) contained in the union of these arcs. On \(O=L\setminus\overline B\) assume
\[
 \int_O|\nabla v|^2\ge\mu\int_O v^2\qquad(v\in H^1_0(L)),
 \qquad \mu>k_+^2.
 \tag{1}
\]
The functions are real. On \(V=H^1_0(L)\) write \(b(u,v)=\int_L(\nabla u\cdot\nabla v+uv)\) and \((u,v)=\int_Luv\). The strength \(w_a\) of an opening and the total strength \(W\) are
\[
 F_a(v)=\int_{\Gamma_a}v\,ds,\qquad
 w_a=\|F_a\|_{V'}^2,\qquad W=\sum_a w_a,
\]
where the disk supplies the trace and \(b\) supplies the norm. A nonempty opening has \(w_a>0\) by testing in a small ball in \(L\) centered on that opening. An unused arc has \(w_a=0\). Assume \(W>0\).

Take a disk doublet \(\lambda\le k_+^2\) of angular order \(m\ge1\), at indices \(j,j+1\) in increasing order. In the real \(L^2(B)\)-orthonormal cosine and sine basis the conormal vector is \(c_\lambda(\cos m\theta,\sin m\theta)\). Here \(c_\lambda^2=2\lambda/\pi\) by the Rellich identity \(\int_{\partial B}(\partial_\nu f)^2\,ds=2\lambda\int_B f^2\) on the unit disk. Define
\[
 Z_m=\sum_{a=1}^N w_a e^{2im\theta_a},\qquad H=\log(1/\epsilon).
\]
For all sufficiently small \(\epsilon\), uniformly over the geometries allowed above,
\[
 \begin{split}
 \lambda-\lambda_j(L)&=\tfrac12c_\lambda^2(W+|Z_m|)+O(W/H),\\
 \lambda-\lambda_{j+1}(L)&=\tfrac12c_\lambda^2(W-|Z_m|)+O(W/H).
 \end{split} \tag{2}
\]
The constants may depend on the points, the band and \(\mu\). For two mouths at angular separation \(\Delta\),
\[
 |Z_m|^2=W^2\cos^2(m\Delta)+(w_1-w_2)^2\sin^2(m\Delta).
 \tag{3}
\]
Thus \(\cos(m\Delta)\ne0\) guarantees a gap of at least \(\tfrac12c_\lambda^2|\cos(m\Delta)|W\) for small \(\epsilon\), regardless of the strengths. At an orthogonal pair of conormals, a fixed relative strength imbalance also gives a gap. For \(N\) mouths, if the origin has distance at least \(d>0\) from the convex hull of the points \(e^{2im\theta_a}\), then \(|Z_m|\ge dW\) for every choice of strengths.

If the angle condition holds at all doublets through \(k_+^2\), the entire Dirichlet spectrum there is simple. In particular, \(\Delta=\pi/3\) works on every fixed band since \(|\cos(m\pi/3)|\ge1/2\) for every integer \(m\). A one-wave matching pair of sound-soft obstacles requires a double eigenvalue in every bounded connected discrepancy chamber, from the independent real quadratures of its physical field. It therefore cannot have a chamber of this type in the stated band. Scaling a radius \(r\) to one replaces \(k_+\) by \(rk_+\) and the exterior lower bound by \(r^2\mu\). [Discrepancy chamber argument](polynomial-wall-nodes-order-all-star-shaped-rivals.md) · [Single opening and exterior annulus estimate](one-small-opening-splits-circular-cavity-doublets.md)

## Energy localization of the trace functionals

Let \(U_a\) be the \(b\)-Riesz vector of \(F_a\). For \(w_a>0\), put \(u_a=U_a/\sqrt{w_a}\). Extend these vectors by zero to \(\mathbb R^2\) and use \(b\) for the ambient \(H^1\) inner product as well. We prove
\[
 \|u_a\|_2\le C H^{-1/2},\qquad
 |b(u_a,u_d)|\le C H^{-1}\quad(a\ne d,\ w_aw_d>0).
 \tag{4}
\]
The estimates after normalization are what allow arbitrary relative strengths.

Write \(u=u_a\). Testing against its negative part gives \(u\ge0\). For any nonnegative \(\psi\in H^1(\mathbb R^2)\) vanishing near \(\Gamma_a\), one has \(b(u,\psi)\le0\). Indeed \(h_t=\min(u/t,\psi)\) belongs to \(V\) for \(t>0\), by the order ideal property of the zero-extended \(H^1_0(L)\). To see membership directly, approximate \(u/t\) by nonnegative compactly supported \(H^1\) functions in \(L\) and take their minima with \(\psi\), using continuity of truncation in \(H^1\). Then \(b(u,h_t)=0\). Its integral on \(\{u\le t\psi\}\) is nonnegative. On \(\{u>t\psi\}\) the integrand is \(\nabla u\cdot\nabla\psi+u\psi\). Dominated convergence as \(t\downarrow0\), and \(\nabla u=0\) almost everywhere on \(\{u=0\}\), give the assertion.

Let \(\phi=(-\Delta+1)^{-1}u\) on the whole plane. The positivity of \(\phi\) follows by testing with its negative part. The Fourier multiplier and planar Sobolev embedding give \(\|\phi\|_\infty+\|\nabla\phi\|_4\le C\|\phi\|_{H^2}\le C'\|u\|_2\). Use the radial cutoff \(\zeta\) about \(p_a\) equal to one on the ball of radius \(2\epsilon\), zero beyond \(\sqrt\epsilon\), and affine in \(\log|x-p_a|\) between the two radii. It has \(\|\nabla\zeta\|_2\le C H^{-1/2}\), \(\|\zeta\|_4\le C\epsilon^{1/4}\). Applying the preceding inequality to \((1-\zeta)\phi\) yields
\[
 \|u\|_2^2=b(u,\phi)\le b(u,\zeta\phi)
 \le\|\zeta\phi\|_{H^1}\le C H^{-1/2}\|u\|_2.
\]
This proves the first bound in (4).

If \(\eta\) is a fixed smooth bounded cutoff vanishing near \(p_a\), testing with \(\eta^2u_a\) gives the exact identity \(\|\eta u_a\|_{H^1}^2=\int u_a^2|\nabla\eta|^2\) for small \(\epsilon\). Thus the \(H^1\) norm on a fixed region a positive distance from \(p_a\) is \(O(H^{-1/2})\). For distinct points choose a smooth \(\chi\) equal to one near \(p_a\) and zero near \(p_d\), whose gradient has compact support a positive distance from both. The two Riesz equations give
\[
 b(u_a,u_d)=b(u_a,\chi u_d)-b(\chi u_a,u_d)
 =\int (u_d\nabla u_a-u_a\nabla u_d)\cdot\nabla\chi .
\]
Both vectors satisfy the preceding bound on this support. Cauchy–Schwarz gives the second estimate in (4), including when the two mouths communicate through the same outer passage.

## The effective matrix

Disk inclusion and (1) bracket \(\lambda_i(L)\) between \(\min(\mu,\lambda_i^{\rm mix}(B))\) and \(\lambda_i(B)\), with Neumann data on the arcs in the mixed problem. The lower estimate follows by imposing orthogonality of the disk restriction to the first \(i-1\) mixed modes. For fixed \(i\) these mixed eigenvalues converge to \(\lambda_i(B)\). Indeed, an \(H^1\)-weak, \(L^2\)-strong limit of bounded-energy disk tests has zero trace off the finite set of limiting centers and hence has zero trace almost everywhere. Compactness for an orthonormal family through index \(i\) gives the lower limit, and disk Dirichlet tests give the upper limit. With a cutoff strictly between \(k_+^2\) and both \(\mu\) and the next higher disk eigenvalue, this isolates all clusters in the band, with their original multiplicities and fixed gaps. Radial disk levels are simple and nonradial levels are doublets by the positive-zero properties of integer-order Bessel functions. [Disk spectrum facts](https://dlmf.nist.gov/10.21.i)

For \(f\) in the chosen disk eigenspace \(E\), use its zero extension and let \(g_f\) represent the functional \(\ell_f(v)=\int_{\partial B}(\partial_\nu f)v\,ds\) in \(V\) under \(b\). A bounded density \(h\) on \(\Gamma_a\) gives a functional with norm at most \(\|h\|_\infty\sqrt{w_a}\), by testing with \(|v|\). Smoothness of the conormals gives, for \(\|f\|_{L^2(B)}\le1\),
\[
 g_f=\sum_a\partial_\nu f(p_a)U_a+R_f,\qquad
 \|R_f\|_b\le C\epsilon\sqrt W .
\]
The disk trace inequality gives \(W\le C\epsilon\). By (4), \(\|g_f\|_2\le C\sqrt{W/H}\). If \(f,h\) are in the unit ball of \(E\), then
\[
 b(g_f,g_h)
 =\sum_a w_a\,\partial_\nu f(p_a)\partial_\nu h(p_a)+O(W/H).
 \tag{5}
\]
Here each cross term has size \(O(\sqrt{w_aw_d}/H)\), and the number of mouths is fixed.

Set \(Q(u,v)=b(u,v)-(1+\lambda)(u,v)\) and \(x_f=f-g_f\). Green's formula gives \(Q(f,v)=\ell_f(v)\), so
\[
 Q(x_f,v)=(1+\lambda)(g_f,v),\qquad
 Q(x_f,x_h)=-b(g_f,g_h)-(1+\lambda)(g_f,g_h).
 \tag{6}
\]
Let \(P\) be the \(b\)-orthogonal projection onto the actual two-dimensional cluster of \(L\). The bounded self-adjoint operator on \((V,b)\) representing \(Q\) is diagonal in a Dirichlet eigenbasis with entries \((\lambda_i(L)-\lambda)/(1+\lambda_i(L))\). Off the cluster these entries are uniformly bounded away from zero. The first identity in (6) gives \(\|(I-P)x_f\|_b\le C\sqrt{W/H}\). The two spectral subspaces are orthogonal under both \(Q\) and the mass product. By (5)–(6),
\[
 Q(Px_f,Px_h)=-\sum_a w_a\,\partial_\nu f(p_a)\partial_\nu h(p_a)+O(W/H).
 \tag{7}
\]
For the mass product, \(b(f,g_h)=\ell_h(f)=0\), so Green's formula gives \((f,g_h)=-b(g_f,g_h)/(1+\lambda)\). It follows that \((Px_f,Px_h)=(f,h)+O(W)\). The map \(f\mapsto Px_f\) is therefore an isomorphism onto the cluster. In an orthonormal disk basis the mass matrix is \(I+O(W)\). Conjugating (7) by its inverse square root costs \(O(W^2)\), absorbed in \(O(W/H)\). The eigenvalue shifts of the cluster are consequently the ordered eigenvalues of
\[
 c_\lambda^2\sum_a w_a
 \begin{pmatrix}\cos m\theta_a\\\sin m\theta_a\end{pmatrix}
 \begin{pmatrix}\cos m\theta_a &\sin m\theta_a\end{pmatrix}
\]
up to \(O(W/H)\). This real matrix has eigenvalues \(c_\lambda^2(W\pm |Z_m|)/2\), which proves (2). Relative torsional energies and local eigenfunction behavior also govern splitting for thin tube families and shrinking Neumann windows. [Abatangelo and Ognibene](https://arxiv.org/abs/2301.11729)

The same argument applies to an isolated double eigenvalue of a fixed smooth planar pocket. In an orthonormal eigenspace basis \(f_1,f_2\), put \(d_a=(\partial_\nu f_1(p_a),\partial_\nu f_2(p_a))\). Equations (4)–(7) give the effective matrix \(\sum_a w_a d_ad_a^{\mathsf T}\) with error \(O(W/H)\). For two nonzero vectors write \(A_a=w_a|d_a|^2\) and let \(\alpha\) be their angle. The difference of the two matrix eigenvalues is
\[
 \sqrt{(A_1+A_2)^2\cos^2\alpha+(A_1-A_2)^2\sin^2\alpha}.
\]
In particular, \(d_1\cdot d_2\ne0\) guarantees splitting at any relative mouth strengths. Both the dot-product condition and the lower bound are invariant under a change of orthonormal eigenspace basis.

## Two orthogonal conormals can permit an exact doublet

Fix a doublet of order \(m\) and two prescribed arc centers at angles \(\pm\Delta_0/2\) with \(\cos(m\Delta_0)=0\). For every sufficiently small carrier arc length \(\epsilon\), there is a chamber with exactly one connected opening inside each prescribed arc whose corresponding cluster is exactly double. The locations of the openings may vary *within* the prescribed arcs.

Set \(t=\exp(-1/\epsilon^2)\). Adjoin to \(B\) two disks of radius \(t\) centered at \(e^{\pm i\Delta/2}\), where \(\Delta_0-\epsilon/4\le\Delta\le\Delta_0+\epsilon/4\). The actual openings have length \(O(t)\) and lie in the prescribed arcs. The radial annulus estimate below verifies (1). Reflection across the horizontal axis exchanges the openings, giving equal strengths, and makes \(f\mapsto Px_f\) equivariant. Hence the actual cluster has one even and one odd eigenvalue. Applying (7) on the parity lines yields the signed difference
\[
 \lambda_{\mathrm{odd}}(L)-\lambda_{\mathrm{even}}(L)
   =c_\lambda^2 W\cos(m\Delta)+O\!\left(W/\log(1/t)\right).
\]
Here the estimates use arcs of length \(O(t)\) centered on the actual openings. The constants are uniform as \(\Delta\) varies in a fixed small neighborhood of \(\Delta_0\). The cutoffs in (4) can be chosen with uniformly bounded gradients, and the mixed-space compactness argument applies to any convergent sequence of centers. The leading terms at the two endpoints have opposite signs and magnitude comparable to \(\epsilon W\), while the error is \(O(\epsilon^2 W)\).

The eigenvalue on each parity line varies continuously with \(\Delta\). Indeed smooth diffeomorphisms preserving \(B\) and the reflection can rotate neighborhoods of the two small added disks by opposite increments. They are obtained by adding a small smooth odd function to the angular coordinate, constant on each of these neighborhoods and cut off radially away from the origin. Pulling back the Dirichlet and mass forms gives continuity by min–max in each parity space. The two eigenvalues therefore coincide for an intermediate \(\Delta\). This shows that the nonorthogonality condition in the two-mouth result is sharp for a conclusion uniform over arbitrary openings inside the prescribed arcs.

## Three symmetric openings can preserve a doublet

Take \(p_a\) at the three cube roots of unity and \(L=B\cup\bigcup_a B(p_a,t)\), \(t\downarrow0\). The opening lengths are \(O(t)\). Extending tests by zero into the annulus \(1<|x|<1+t\) and using the one-dimensional inequality with a Dirichlet endpoint at \(1+t\) gives (1) with \(\mu=\pi^2/[4(1+t)t^2]\). The rotation by \(2\pi/3\) acts on \(L\) and commutes with its Dirichlet operator. For the first angular doublet, the map \(f\mapsto Px_f\) is equivariant, by uniqueness of the Riesz representative and invariance of the spectral projection. The disk representation has no invariant real line. A simple eigenvalue within the cluster would supply such a line. Hence the cluster remains exactly double for all sufficiently small \(t\). The example concerns the chamber spectrum. A matching pair of scattering obstacles would require additional conditions.
