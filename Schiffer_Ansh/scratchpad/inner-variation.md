# Breaking a second sound-soft wall by perturbing the first

Let \(D\) be a bounded obstacle with \(C^\infty\) boundary \(\Gamma\) and connected exterior \(E\subset\mathbb R^n\), \(n\ge2\). Fix a real \(k>0\) and one incident traveling plane wave, and write \(U\) for its sound-soft total field. The normal \(\nu\) points from \(D\) into \(E\). Put \(q=\partial_\nu U|_\Gamma\). All perturbations below are deterministic real normal graphs over \(\Gamma\).

**Local collision-breaking theorem.** Suppose \(p\in E\), \(U(p)=0\), and \(\partial_v U(p)=a\ne0\) for a real unit vector \(v\). Given any nonempty open patch of \(\Gamma\), there is a real smooth \(h\) compactly supported there and an \(\epsilon>0\) such that for every sufficiently small nonzero \(t\), the total field for \(\Gamma_{th}\) has no complex zero on the segment \(p+[-\epsilon,\epsilon]v\). The scalar obstruction below has a nonzero first or second directional derivative at zero.

This applies to a regular point of a second zero wall. Only the local zero and transverse direction are necessary for the calculation.

## Reduction to a scalar real obstruction

For a finite-dimensional real family of boundary graphs \(b\), let \(F(b,s)=U_b(p+sv)/a\). The fields depend at least twice differentiably on \(b\) on compact sets away from \(\Gamma\). One justification is to pull the problem back by smooth diffeomorphisms equal to the identity outside a collar of \(\Gamma\) and truncate on an enclosing sphere with its exact outgoing DtN condition. The fixed-space variational operator is smoothly parameter dependent and invertible at zero, so its inverse is smooth nearby. Interior estimates give smooth dependence of all spatial derivatives near \(p\).

At zero \(F_s=1\). The implicit function theorem gives a single simple real root \(s(b)\) of \(\Re F(b,s)=0\) on a small fixed segment, uniformly for small \(b\). Set \(H(b)=\Im F(b,s(b))\). If \(H(b)\ne0\), no complex zero remains on the segment.

Write \(P(x,y)=\partial_{\nu_y}G(x,y)\) for the outgoing Dirichlet Poisson kernel in \(E\), normalized so that the outgoing solution with trace \(f\) equals \(\int_\Gamma P(x,y)f(y)\,dS_y\); \(G\) solves \((\Delta+k^2)G=-\delta\). Evaluating the first shape derivative \(w_h\), whose boundary value is \(-hq\), gives

\[
 H'(0)h=-\int_\Gamma h(y)\,\Im R(y)\,dS_y,\qquad R(y)=P(p,y)q(y)/a .
\]

If \(\Im R\) is nonzero anywhere on the prescribed patch, a real bump proves the theorem. Suppose henceforth that \(R\) is real there. The regular set \(q\ne0\) is open dense on the patch by boundary Cauchy uniqueness. Restrict to a smaller patch where \(q=\rho e^{i\phi}\), with \(\rho>0\) and a smooth branch of phase. Define the real smooth function

\[
 L=R/\rho^2=P(p,\cdot)/(a\bar q).
\]

Neither \(\phi\) nor \(L\) is constant on any open subpatch. Constant phase there would give zero Dirichlet and Neumann data for \(\Im(e^{-i\phi_0}U)\). Boundary unique continuation follows by zero extension followed by interior unique continuation. A fixed-phase total field throughout \(E\) is incompatible with a traveling plane wave plus a decaying scattered field, as seen on a ray parallel to the incident direction. Constant \(L\) would give zero Cauchy data there for \(G(p,\cdot)-a L\bar U\); reciprocity identifies the pole in the second variable. Continuation through connected \(E\setminus\{p\}\) contradicts the Green singularity at \(p\). Consequently the noncritical sets of \(\phi,L\) are both open dense. Choose \(y\) in their intersection and a unit tangent \(e\) for which \(dL(e)d\phi(e)\ne0\).

## The mixed shape derivative detects the lost imaginary part

Take real boundary bumps \(h,g\) with disjoint compact supports in this regular patch. Let \(\Lambda\) be the exterior outgoing DtN with the above normal, and let \(N(y,z)\) denote its off-diagonal kernel with respect to surface measure. Reciprocity gives \(N(y,z)=N(z,y)\), also clear by differentiating the reciprocal Green function in both normal variables. If \(w_{hg}\) is the mixed Eulerian shape derivative, then

\[
 w_{hg}|_\Gamma=-h\partial_\nu w_g-g\partial_\nu w_h
                 =h\Lambda(gq)+g\Lambda(hq).
\]

Indeed the mixed derivative of the Dirichlet trace at \(y+(th+ug)\nu(y)\) is zero, and the possible term containing \(hg\,\partial_{\nu\nu}U\) vanishes. Thus the bilinear kernel of \(\Im(w_{hg}(p)/a)\) on disjoint supports is \(\Im(N(y,z)S(y,z))\), where

\[
 S(y,z)=\frac{P(p,y)q(z)+P(p,z)q(y)}{a},
 \qquad
 \Im S=\rho(y)\rho(z)(L(y)-L(z))\sin(\phi(z)-\phi(y)).
\]

The other contributions to \(H''(0)[h,g]\) have smooth kernels. In the chain rule these are \(\Im(F_{hs}s_g+F_{gs}s_h+F_{ss}s_hs_g)\); \(s_h=-\Re F_h\) and \(F_s s_{hg}\) has zero imaginary part. All their factors involve smooth kernels \(P\) or \(\partial_v P\) at \(p\). Also \(\Im N\) is smooth, so \((\Im N)\Re S\) is smooth. For example, compare the outgoing solution operator locally with that for a compact real Dirichlet collar having no pole at \(k^2\). A sufficiently thin collar has first eigenvalue above \(k^2\). The DtN difference has a smooth kernel because the interior boundary data on the remote parallel wall are produced by a kernel smooth in both boundary variables. Propagation back to \(\Gamma\) preserves smoothness. The compact collar has a real kernel; the same comparison transfers every local symbol coefficient.

In boundary geodesic coordinates \(z=\exp_y(re)\), the above choice gives

\[
 \Im S(y,z)=r^2 A(r),\qquad A(0)=-\rho(y)^2\,dL(e)d\phi(e)\ne0
\]

with \(A\) smooth. The sign of \(A\) has no bearing on the argument.

* For \(n\ge3\), the principal symbol of the exterior DtN is \(-|\xi|_g\) with our normal. Its real off-diagonal kernel on this ray is \(c(y,e)|r|^{-n}(1+o(1))\) with \(c(y,e)\ne0\), by Fourier inversion of the homogeneous principal symbol in \(n-1\) variables. Its product with \(\Im S\) is unbounded. A smooth kernel cannot cancel it.
* For \(n=2\), use a boundary coordinate from the conformal collar reduction. The first terms of the symbol, up to the overall normal sign, are \(|\xi|/\rho_0(x)-k^2\tau(x)/(2\rho_0(x)|\xi|)+S^{-2}\) with \(\rho_0,\tau>0\). Here \(\rho_0,\tau\) come from the conformal change for the Euclidean metric and constant positive potential. The symbol has no order-zero term. This local calculation is in §2.2 of [Lagacé and St-Amant, *Spectral invariants of Dirichlet-to-Neumann operators on surfaces*](https://arxiv.org/pdf/2003.02143). The compact-collar comparison above applies it also to the outgoing problem. Inverting the one-dimensional Fourier transform of the first two terms gives the off-diagonal kernel, in this coordinate with coordinate measure, in the form \(c_0(y)/r^2+c_1(y)\log|r|+O(1)\), where \(r=z-y\) and \(c_1(y)\ne0\). The order \(-2\) remainder has a bounded kernel by absolute integrability. Using surface measure introduces a smooth positive factor depending on \(z\), which can equally be included in \(A\). After subtracting a smooth term, the product with \(\Im S\) is \(c_1(y)A(0)r^2\log|r|+O(r^2)\). Such a function cannot agree with a smooth function even on a punctured interval: its putative value and first derivative at zero vanish, yet its quotient by \(r^2\) is unbounded.

In each dimension the off-diagonal kernel of \(H''(0)\) is nonzero at some distinct \(y,z\). Choose disjoint small real bumps near this pair to obtain \(H''(0)[h,g]\ne0\), by continuity off the diagonal. Polarization supplies a single real bump direction \(\ell\), supported in the prescribed patch, with \(H''(0)[\ell,\ell]\ne0\). In this case \(H'(0)\ell=0\), so \(H(t\ell)\ne0\) for every sufficiently small nonzero \(t\). This proves the theorem.

## Use against nearby rivals

For a strictly nested collision \(D\Subset D_+\), choose \(p\in\partial D_+\) with nonzero outer normal derivative for \(U\), possible by boundary Cauchy uniqueness and Rellich. Take \(v\) to be the outer normal. The endpoints \(p-\epsilon v\) and \(p+\epsilon v\) are strictly inside and outside \(D_+\). This persists for competing regular domains \(K\) close to \(D_+\) in signed distance. Such \(K\) contain the perturbed true obstacle if all perturbations are small. Equality of the far fields would force \(U_{t\ell}\) to vanish at a crossing of \(\partial K\) on the segment, which the theorem excludes.

The same argument applies at any exposed regular competitor point disjoint from \(\bar D\), even without nesting. Choose the positive endpoint in the unbounded common exterior and a compact path from it to a point outside a large enclosing ball, with positive clearance from the obstacles. The lower endpoint belongs to the rival interior. The path survives sufficiently small signed-distance perturbations of both obstacles. Following the segment from the exterior endpoint to its first intersection with the rival wall gives a zero by Rellich, unique continuation and continuity. The whole segment is chosen away from the true wall.

A finite set of such rivals can be removed at once. For each selected segment its first derivative is a nonzero real linear form, or its first derivative vanishes and its real second directional derivative is a nonzero quadratic form. Take a finite-dimensional span containing one witness per segment. Outside the zero set of the product of these nonzero polynomials every direction clears every segment for all sufficiently small nonzero amplitudes. The selection can be deterministic, for example by enumerating rational coefficients in a basis until the product is nonzero.

## What worked and what failed

The first derivative yields a practical phase test, but pointwise reality of \(Pq/a\) does not itself violate reciprocity. In a nested shell, Green's identity gives \(\int_{\partial D_+} q_+(p)P(p,y)\,dS_p=q(y)\) and the corresponding identity with both normal traces conjugated while leaving \(P\) unchanged. Assuming first-order failure at all pairs produces the real signed weight \(m_y(p)=\bar q_+(p)q(y)P(p,y)\). For regular \(y\), it satisfies \(\int m_y=|q(y)|^2\) and \(\int m_y\sin^2(\arg q_+-\arg q(y))=0\), the integrand defined as zero where \(q_+=0\). The outer phase is locally nonconstant on regular patches, by the same Cauchy argument as above. Hence \(m_y\) takes both signs. These signed moment identities give no positivity contradiction. The second derivative succeeds because the local singularity of the DtN isolates the product of variations in two nonconstant phases or amplitudes. In the plane the principal singularity alone cancels to a smooth term, and the positive-frequency logarithmic coefficient is essential.

The theorem gives deterministic nearby measurements that exclude neighborhoods of specified rival obstacles. It does not remove the rivals for the original unperturbed measurement. The argument here uses a smooth true wall and unrestricted smooth perturbations. A smaller rival contained in the true wall need not supply an exposed rival point; that case requires a separate deformation of the true exposed boundary.
