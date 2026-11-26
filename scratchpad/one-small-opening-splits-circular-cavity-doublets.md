# A small opening splits every circular cavity doublet in a fixed band

Let \(B\) be the open unit disk, \(L\) a bounded connected planar open set containing \(B\), and \(\Gamma\) an arc of \(\partial B\) of length at most \(\epsilon\). Assume
\[
       \varnothing\ne L\cap\partial B\subset\Gamma .
\]
Write \(O=L\setminus\overline B\). Fix numbers \(0<k_+^2<\mu\) and assume the outside region satisfies
\[
     \int_O|\nabla v|^2\ge\mu\int_O |v|^2
                   \qquad (v\in H^1_0(L)).                              \tag{1}
\]
For all sufficiently small \(\epsilon>0\), depending only on \(k_+,\mu\), the Dirichlet spectrum of \(L\) up to \(k_+^2\) is simple. The shape beyond the opening, the number of passages within the arc, and the position of the arc can vary. Condition (1) is a lower bound on the energy with the passage left free at the cut. It is stronger than a lower bound for the all-Dirichlet eigenvalue of \(O\).

There is a quantitative splitting even for a passage with arbitrarily small clearance. Use the real space \(V=H^1_0(L)\) with \(b(u,v)=\int_L(\nabla u\cdot\nabla v+uv)\), and define the norm of integration over the opening by
\[
 T=\sup_{\|v\|_b=1}\left|\int_\Gamma v\,ds\right| .
\]
Traces are taken from \(B\). If a disk doublet \(\lambda\le k_+^2\) occupies indices \(j,j+1\), then the corresponding eigenvalues of \(L\) satisfy
\[
  \lambda_j(L)\le\lambda-cT^2,\qquad
  \lambda-C\epsilon^2T^2\le\lambda_{j+1}(L)\le\lambda .               \tag{2}
\]
Here \(c,C>0\) can be chosen uniformly on the finite list of doublets. In particular the ratio of the smaller downward shift to the larger one is \(O(\epsilon^2)\).

## Isolating the disk eigenvalues

Splitting by the order of vanishing at a shrinking opening has precedents. Abatangelo and Ognibene give sharp eigenbranch asymptotics for a prescribed family of thin tubes and for a shrinking Neumann window, including multiple limiting eigenvalues. The estimate (2) uses the trace norm of the actual attachment. It permits arbitrarily thin or fragmented communication within the arc, subject to the outside energy bound (1). [Abatangelo and Ognibene, *Sharp behavior of Dirichlet–Laplacian eigenvalues for a class of singularly perturbed problems*](https://arxiv.org/abs/2301.11729)

The zero extension of each function in \(H^1_0(B)\) belongs to \(V\). Conversely, the disk restriction of a function in \(V\) has zero trace on \(\partial B\setminus\Gamma\), by approximation with compactly supported smooth functions in \(L\). Let \(\lambda_i^N(\Gamma)\) be the mixed disk eigenvalues with Neumann condition on \(\Gamma\) and Dirichlet condition elsewhere. Min–max gives
\[
       \min(\lambda_i^N(\Gamma),\mu)\le\lambda_i(L)\le\lambda_i(B).
\]
For the lower bound impose on \(v|_B\) orthogonality to the first \(i-1\) mixed disk modes. This costs at most \(i-1\) linear conditions in \(V\). Apply the mixed estimate in \(B\) and (1) in \(O\).

As \(\epsilon\downarrow0\), \(\lambda_i^N(\Gamma)\to\lambda_i(B)\) for each fixed \(i\), uniformly in the arc. Rotate to a fixed center and enlarge to the arc of length \(\epsilon\). Mixed eigenfunctions of bounded energy are weakly compact in \(H^1(B)\) and strongly compact in \(L^2(B)\). Their limits have zero trace on every closed subarc avoiding the center and therefore belong to \(H^1_0(B)\). Taking orthonormal families through index \(i\) and applying min–max to their limits gives the lower limit inequality. Disk tests give the upper one.

Choose a cutoff strictly between \(k_+^2\) and \(\mu\) off the disk spectrum. The bracketing isolates every disk eigenvalue below this cutoff in a separate cluster of its original multiplicity, with a fixed gap from all eigenvalues outside that cluster. The first index above the cutoff stays above it for small enough \(\epsilon\). The radial disk modes are simple. Every other level is an angular cosine–sine pair, since positive Bessel zeros are simple and distinct integer orders have no common positive zeros. [NIST DLMF, §10.21(i)](https://dlmf.nist.gov/10.21.i)

## Two boundary functionals of different sizes

Write \((\, ,\, )\) for the \(L^2(L)\) inner product. For a real normalized Dirichlet disk mode \(f\) at \(\lambda_f\), use \(f\) also for its zero extension and set
\[
 \ell_f(v)=\int_{\Gamma}(\partial_\nu f)v\,ds,\qquad
 b(f,v)=(1+\lambda_f)(f,v)+\ell_f(v).
                                                                    \tag{3}
\]
This is Green's formula in the disk. The number \(T\) is positive because a ball in \(L\) meets the circle at an interior point of the opening. The disk trace inequality gives \(T\le C\sqrt\epsilon\). For any bounded boundary density \(q\), the norm of integration against \(q\) is at most \(\|q\|_\infty T\), since \(|v|\in V\) with the same norm. If \(q\ge c>0\) on the arc, that norm is at least \(cT\), by testing with absolute values.

Take a doublet \(\lambda\), put the polar origin of angle at the arc midpoint, and let \(e,o\) be its \(L^2\)-normalized cosine and sine modes. Choose the sign of \(e\) so that \(\partial_\nu e\) is positive at the midpoint. Their conormals are nonzero constants times the corresponding angular functions. Consequently, with \(s=\|\ell_e\|_{V'}\),
\[
                cT\le s\le CT,\qquad \|\ell_o\|_{V'}\le C\epsilon T.
                                                                    \tag{4}
\]
These identities use the disk modes even when \(L\) has no symmetry.

## The smaller downward shift

On \((V,b)\) let \(S\) be the compact self-adjoint operator defined by \(b(Su,v)=(u,v)\). Its positive eigenvalues are \((1+\lambda_i(L))^{-1}\). Set \(\tau=(1+\lambda)^{-1}\) and \(w=o/\|o\|_b\). Equation (3) gives
\[
       b(Sw,w)=\tau,\qquad \|(S-\tau)w\|_b\le C\epsilon T .
\]
Write \(\rho=\|(S-\tau)w\|_b\). In a \(b\)-orthonormal eigenbasis of \(S\), write the coordinates of \(w\) as \(a_i\) and the eigenvalues as \(\sigma_i\). On the cluster \(i=j,j+1\) both \(\sigma_i\ge\tau\) by disk inclusion. Outside it, \(|\sigma_i-\tau|\ge g>0\) by the bracketing. The outside squared mass is at most \(\rho^2/g^2\). The exact Rayleigh identity gives
\[
 \sum_{i=j}^{j+1}(\sigma_i-\tau)|a_i|^2
     =-\sum_{i\notin\{j,j+1\}}(\sigma_i-\tau)|a_i|^2
     \le \rho^2/g .
\]
Thus \(0\le\sigma_{j+1}-\tau\le C\rho^2\). Inverting on this fixed cluster proves the lower bound on \(\lambda_{j+1}(L)\) in (2).

## The larger downward shift

Let \(g_e\) be the \(b\)-unit Riesz vector for \(\ell_e/s\), so \(\ell_e(g_e)=s\). It is \(b\)-orthogonal to every zero-extended disk test in \(H^1_0(B)\). Write \(Q_\lambda(u,v)=b(u,v)-(1+\lambda)(u,v)\). By (3),
\[
 Q_\lambda(e,g_e)=s,\qquad Q_\lambda(g_e,g_e)\le1,\qquad
 Q_\lambda(e-sg_e,e-sg_e)\le-s^2 .
\]
For each lower normalized disk mode \(f_i\), (3) and \(b(f_i,g_e)=0\) give \(|(f_i,g_e)|=|\ell_{f_i}(g_e)|/(1+\lambda_i(B))\le CT\). Therefore the \(Q_\lambda\) cross terms between the lower modes and \(e-sg_e\) are \(O(T^2)\). On the span of lower modes \(Q_\lambda\) is negative by a fixed spectral gap. In the trial vector \(\sum_{i<j}a_i f_i+t(e-sg_e)\), absorb the cross term \(CT^2|a||t|\) into half that gap times \(|a|^2\) and \(C'T^4|t|^2\). For small \(\epsilon\) the latter costs at most \(s^2|t|^2/2\). The squared \(L^2\) norm of the trial vector is at most \(C(|a|^2+|t|^2)\). This proves linear independence and a Rayleigh quotient at most \(\lambda-cT^2\) on this \(j\)-dimensional space. Min–max completes (2). Since \(T>0\), the pair splits. The finite number of clusters gives simultaneous simplicity on the whole band.

## A smooth pocket with an isolated double eigenvalue

The argument applies to a fixed smooth bounded connected pocket \(P\) in place of \(B\). Fix \(p\in\partial P\). Require \(L\) bounded and connected, \(P\subset L\), and \(\varnothing\ne L\cap\partial P\) confined to a boundary arc of length \(\epsilon\) centered at \(p\). Impose (1) on \(O=L\setminus\overline P\) with \(\mu>k_+^2\). Suppose each Dirichlet eigenvalue of \(P\) through \(k_+^2\) has multiplicity at most two, and at each double eigenvalue the functional \(f\mapsto\partial_\nu f(p)\) on that eigenspace is nonzero. Then the simplicity conclusion and (2) hold, with constants depending also on \(P,p\). Indeed take a normalized \(o\) in the kernel of the functional and an orthogonal \(e\) with positive normal derivative at \(p\). Smooth boundary regularity gives \(C^1\) conormals along the arc, hence (4). The mixed-space compactness proof uses only the trace characterization of \(H^1_0(P)\). Take the cutoff in the proof below the next eigenvalue of \(P\) strictly above \(k_+^2\) so that only the stipulated levels enter. This covers accidental doublets of an asymmetric pocket.

## A circular pocket in a matching rival

For a one-wave sound-soft collision, every bounded connected discrepancy chamber \(L\) in the exterior of one candidate carries two independent real Dirichlet eigenfunctions at \(k^2\). They are the two quadratures of its total field, independent by continuation to the traveling wave at infinity. Thus the theorem excludes any collision with a chamber satisfying its hypotheses, uniformly for \(0<k\le k_+\). For a pocket of radius \(r\), rescale lengths by \(r\) and use \(rk_+\) as the dimensionless band endpoint. [Discrepancy chamber construction](polynomial-wall-nodes-order-all-star-shaped-rivals.md)

For example, take a connected \(C^2\) rival \(K\) strictly buried in a convex true oval \(D\). Suppose \(\overline B_r\subset D\), the open disk \(B_r\) is fluid, and the circle \(\partial B_r\) is material except for a nonempty opening confined to an arc of length \(\epsilon r\). If \(D\subset B_{r+h}\) concentrically, the chamber in \(D\setminus K\) containing \(B_r\) satisfies (1) in physical units with
\[
                       \mu=\frac r{r+h}\frac{\pi^2}{4h^2}.
\]
Extend a chamber test by zero into the whole annulus \(r<|x|<r+h\). On each radius it vanishes at \(r+h\), so the one-dimensional inequality with one free endpoint and \(r\le |x|\le r+h\) gives the claim. Whenever \(k_+^2<\mu\), this rules out such buried C-shaped rivals for all sufficiently small opening angles. The circular inside wall can round away from the circle within the stated arc. The [polynomial wall-node test](offset-and-escape-tests-for-unrestricted-planar-rivals.md) permits a nearly closed ring that meets all the forced radial segments. The spectral conclusion here requires the round fluid disk, the localization of the opening and the outside energy bound. Node hits alone supply none of those three hypotheses.
