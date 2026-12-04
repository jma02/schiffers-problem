# A chamber quasimode with a large zero set, and a local transmission inequality

Use the hypotheses of the [physical boundary loop estimate](dipole-boundary-loops.md) in a unit disk. Let \(t=j_{1,2}\), \(\mu=t^2\), and \(0<\delta=k^2-\mu\) with \(k\le t+10^{-8}\). These estimates combine the outer boundary pressure information, all eight nodal pieces, and the quantitatively live interface theorem.

## Experiment 1. Obtain a sign-changing trial whose differential equation is accurate

The loop argument actually gives a bound linear in \(\delta\),
\[
 \lambda_7(\Omega)>\mu-21500\delta .
\]
Indeed insert \(c=21500\delta\) in Experiment 3 of that argument. Both resulting error estimates increase with \(\delta\); the loop inequality is already violated at its maximum. The [128-bit checker](dipole_boundary_loops_check.py) tests the whole interval this way.

Select eight nodal pieces of the distinguished real phase, normalize each individually to unit \(L^2\) norm, and discard one of them. Among the other seven take a unit combination \(v\) perpendicular to the six lowest chamber eigenfunctions. The pieces have disjoint supports and their energy matrix is exactly \(k^2\) times their mass matrix. Thus \(Q_\Omega(v,v)=k^2\) and \(v=0\) on a nodal domain of area at least \(\pi j_{0,1}^2/k^2>0.36\). Also \(\|v\|_\infty\le4\) since the pieces are disjoint and each is an \(L^2\)-unit Dirichlet ground state on its own domain; the free heat kernel bounds each such state by \(\sqrt{50e/(4\pi)}<4\). The choice of the discarded nodal domain was arbitrary.

In the energy-dual norm of \(H^1_0(\Omega)\), its differential equation error satisfies
\[
 \|R_v\|_{H^{-1}(\Omega)}^2
 =\|(-\Delta_\Omega-\mu)v\|_{H^{-1}(\Omega)}^2\le21600\delta.
\]
To see it, expand in chamber Dirichlet eigenstates. The coefficients of \(v\) define a probability measure in energy eigenvalues \(s\ge\mu-c\), \(c=21500\delta\), with mean \(\mu+\delta\). The squared defect is the mean of \((s-\mu)^2/s=(s-\mu)+\mu^2/s-\mu\), hence is at most \(\delta+\mu c/(\mu-c)\). The explicit bound follows at the largest allowed \(\delta\). This derivation does not require a spectral gap *above* the physical pair.

Independently there exist a real unit disk dipole \(\phi\) and \(\Phi\in H^1_0(\Omega)\) with
\[
 \|\phi-\Phi\|_{H^1(B)}\le
 \epsilon_\phi=\sqrt{\delta(1+(\mu+1)/G)/(1-\delta/G)},\qquad
 G=7.58^2-\mu ,
\]
by the protected nine-trial projection. The [interface result](dipole-interface-links.md) gives a connected graph of edges on each of which some **single normalized actual chamber eigenstate** \(w\), of eigenvalue \(\lambda_w\le k^2\), has \(\|\operatorname{Tr}w\|_{L^2(e)}>7\times10^{-9}/3\). Indeed expand the trace witness from the nine-dimensional low eigenspace in its orthonormal basis and apply Cauchy–Schwarz. Choose those nine directions to be the seven lowest and the physical pair.

## Experiment 2. The deleted domain supplies an actual open ball of zeros

For the physical eight-domain phase, the fourteen alternating signs give eight domains with access to an open sign sector of the outer wall. Faber–Krahn excludes nine domains in the whole unit disk, since \(9\pi j_{0,1}^2/k^2>\pi\). Thus **every** nodal domain has an open outer-boundary access. For the deleted nodal domain \(D\), let \(F\) be the complement of the unbounded component of \(\mathbb R^2\setminus\overline D\). Every other nodal domain lies outside \(F\): a path in that domain reaches its open sign sector and then infinity through the exterior of the true wall, avoiding \(\overline D\). It follows that the quasimode \(v\) is zero throughout \(F\), because its only possible nonzero sets are the other seven nodal domains.

The component \(O\) of \({\rm int}(F)\) containing \(D\) is simply connected. Any Jordan curve in \(O\) encloses only points of \(F\), since the connected unbounded complementary open set cannot cross it. Its entire open interior consequently belongs to \(O\). Domain monotonicity gives \(\lambda_1(O)\le k^2\).

For any proper bounded simply connected planar domain \(O\) with inradius \(R\), one has \(\lambda_1(O)\ge 1/(16R^2)\). Let \(F_0:B\to O\) be a Riemann map. Koebe's quarter theorem gives \((1-|z|^2)|F_0'(z)|\le4R\). On \(B\), \(g(z)=\sqrt{1-|z|^2}\) satisfies \(-\Delta g/g=(2-|z|^2)/(1-|z|^2)^2\ge(1-|z|^2)^{-2}\). Testing the ground-state transform on compactly supported functions and transferring the Dirichlet energy conformally gives the bound. Hence \(O\) contains a ball of radius \(0.035<1/(4k)\), on which \(v\) vanishes identically.

This ball contains an open subball of radius \(0.001\) whose closure stays at distance at least \(0.001\) from the dipole diameter and both circles. Indeed take the concentric ball of radius \(R_0=0.015\). Its distance from the outer unit circle exceeds 0.019. The \(0.002\)-neighborhood of the diameter there has area at most \(4R_0(0.002)\). At every radius \(s\in[a-0.002,a+0.002]\), the length of the radius-\(s\) circle in this inner ball is at most \(\pi R_0\), by the elementary chord formula \(2s\arcsin(R_0/s)\le\pi R_0\). Integrating in \(s\) bounds the second strip by \(2\pi R_0(0.002)\). Their sum is smaller than \(\pi R_0^2\). A center outside both strips therefore yields the claimed subball, in one of the four canonical cells. It provides a fixed-scale free starting region for continuation of \(v\), irrespective of the geometry or perforations of the discarded nodal domain.

## Experiment 3. Separate the local propagation estimate from the unknown obstacle

Work on a compact collar around an open segment of a dipole interface \(e\), away from its vertices, where \(\phi\) has a simple zero. On one side suppose \(u\) is a smooth solution of \((-\Delta-\mu)u=0\) with zero trace on \(e\). Extend it by zero on the other side, obtaining \(\bar u\) in the collar. Let \(\eta\) be a real smooth test supported in the collar. The outward normal \(n\) below is that of the side occupied by \(u\). Denote by \(L=t/(2\sqrt{\pi J_0(t)^2/2})<10\) the common dipole Lipschitz bound, and by \(M_0,M_1\) bounds on the absolute value and first derivative of \(b=u\eta/\phi\) on the occupied side. This ratio extends smoothly to \(e\). For every \(0<\ell<1\) within the smooth collar radius, choose \(C_e\) with the one-sided \(\ell\)-strip meeting the support of \(b\) of area at most \(C_e\ell\). Define
\[
 D_\ell=L\sqrt{C_e\ell}[(3+\ell)M_0+\ell M_1]
       +\epsilon_\phi(M_0+M_1+2M_0/\ell).
\]
Then each actual link witness above satisfies the flux inequality
\[
\begin{split}
 \left|\int_e \eta w\,\partial_n u\,d\ell_e\right|
 &\le \sqrt{21600\delta}\,(8\|\eta\|_\infty+\|\nabla\eta\|_\infty)
       +58D_\ell\\
 &\quad+\|v-\bar u\|_{L^2({\rm supp}\,\eta)}
       \big[16\|\nabla\eta\|_\infty+\|\Delta\eta\|_\infty+
                   50\|\eta\|_\infty\big].
\end{split}
\]
The constants are uniform in the unknown chamber's curvature, the number of components, and the link eigenfunction.

**Proof.** Multiply \(b\) by a smooth normal cutoff starting from zero on \(e\) and equal to one at normal distance \(\ell\), with slope at most \(2/\ell\), then extend by zero on the opposite side. Call this test \(b_\ell\). Since \(|\phi|\le L\ell\) in the strip, direct differentiation gives \(\|\bar u\eta-\phi b_\ell\|_{H^1}\) at most the first term in \(D_\ell\). The product estimate for \((\phi-\Phi)b_\ell\) gives the second term. Thus \(\bar u\eta\) is within \(D_\ell\) in \(H^1\) of the **admissible** chamber test \(\Phi b_\ell\). For the energy residual \(R_w=Q(w,\cdot)-\lambda_w(w,\cdot)\), this implies \(|R_w(\bar u\eta)|\le58D_\ell\).

Set \(A(w,h)=\int(w\nabla h-h\nabla w)\cdot\nabla\eta\). The weak equations for \(v,w\) imply \(A(w,v)=(\mu-\lambda_w)\int vw\eta+R_v(w\eta)\), since \(v\eta\) and \(w\eta\) are admissible chamber tests. Green's identity on the occupied side gives the desired flux as \(A(w,\bar u)+(\lambda_w-\mu)\int\bar u w\eta+R_w(\bar u\eta)\). Subtract the preceding identity and integrate by parts:
\[
 A(w,\bar u-v)=-\int(\bar u-v)\,[2\nabla w\cdot\nabla\eta+w\Delta\eta].
\]
The stated estimate follows from \(\|w\|_2=1,\ \|\nabla w\|_2<8\). In particular the comparison only needs an \(L^2\) approximation of \(v\); no strong approximation of its gradient across the interface has been assumed.

**What worked.** The measured boundary signs and an arbitrary choice of discarded nodal domain produce a globally normalized trial with a macroscopic zero set and an explicitly small *differential equation* residual. The commutator converts a possible normal flux jump into weak errors controlled independently of the missing material.

**What remains.** To produce an unrestricted numerical gain from this inequality one still needs a quantitative local approximation of \(v\) by the one-sided Helmholtz function \(\bar u\), and a lower bound for a suitable weighted flux from the live trace of \(w\). The link trace and the unknown conormal can concentrate on different portions of the same edge. The 128-bit arithmetic checks the near-eigenvalue defect, while the transmission estimate is analytical. A complete numerical propagation bound has not been certified.
