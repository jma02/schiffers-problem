# A circle of Fourier constraints on the scattered gradient in a bounded chamber

Fix the planar traveling incidence \(p=e^{ikd\cdot x}\). Let \(U=p+w\) be the native total and let \(C\) be a bounded component of its nonzero exterior field. Its real quadratures restricted to \(C\) belong to \(H^1_0(C)\) and solve the Dirichlet eigenvalue equation at \(k^2\), including for variational regular closed obstacles. Put \(Z=\bar p U\) in \(C\) and extend it by zero. Use the bilinear square \(S=\nabla Z\cdot\nabla Z\), so in \(C\) this is exactly the square of \(\nabla(\bar p w)\). For every polynomial \(h\) and every real \(\xi\) satisfying \(|\xi+kd|=k\),
\[
                 \int_C e^{-i\xi\cdot x}h(Z)S\,dx=0.                  \tag{1}
\]
The case \(h=1,\xi=0\) gives the known equal energies of the two demodulated quadratures and their zero gradient pairing. The other frequencies give jointly measured spatial tests on the same scattered field. [Quadrature energy identity](169-chamber-phase-mass.md) · [Variational chamber projection](312-rough-recovery.md)

Take the polynomial \(H\) with \(H''=h\) and \(H(0)=H'(0)=0\). Dirichlet eigenfunctions on a bounded open set are bounded by the free heat kernel estimate. In \(C\), \((\Delta+2ikd\cdot\nabla)Z=0\). In its weak equation use the test \(H'(Z)\eta\), with arbitrary compact smooth \(\eta\) and complex bilinear pairing. This test belongs to \(H^1_0(C)\) by the Sobolev chain rule, using a Lipschitz truncation of the polynomial outside the bounded range. The same rule for \(H(Z)\) proves, across the entire frontier,
\[
           (\Delta+2ikd\cdot\nabla)H(Z)=h(Z)S\quad\text{in }\mathcal D'(\mathbb R^2).
\]
Its Fourier multiplier is \(-|\xi|^2-2kd\cdot\xi\), giving (1). In a physical planar chamber \(S\) cannot vanish on an open patch. There the product \((\partial_1Z+i\partial_2Z)(\partial_1Z-i\partial_2Z)\) would vanish. Real analyticity forces one factor to vanish identically there, giving \(\Delta Z=0\). The drift equation gives \(d\cdot\nabla Z=0\), so both derivatives vanish. Continuation would give a constant multiple of the plane on the connected native exterior. Radiation fixes that multiple to one, inconsistent with the soft condition on a solid of nonempty interior.

## A test on a single measured circle

Let \(B=B_b\) be a known disk strictly enclosing the true solid, \(kb<j_{0,1}\), and write \(\Gamma=\partial B\), oriented by the outward normal \(\nu\). Choose a radius with ordinary transverse traces at the mask endpoints, or almost every reporting radius in an admissible interval. Let \(I\) be a proposed assignment of nonzero intervals on \(\Gamma\) to one bounded chamber. Write \(P=\partial_\nu U\). On \(I\) set \(z=\bar pU\), \(z_\nu=\bar p(P-ik(d\cdot\nu)U)\). For \(\psi=e^{-i\xi\cdot x}\) as in (1) form
\[
 L_I(\psi,H)=\int_I \psi\left[ H'(z)z_\nu+i(\xi+2kd)\cdot\nu\ H(z)\right]ds .       \tag{2}
\]
The distributional equation and Green's formula give \(L_I(\psi,H)=\int_{C\cap B}\psi h(Z)S\). Indeed the adjoint in the bilinear Green identity is \(\Delta-2ikd\cdot\nabla\), which annihilates \(\psi\). Both \(H(z)\) and its normal derivative vanish at any zero of \(U\) on the guard. Equivalently approximate the ball indicator by radial cutoffs and use coarea for almost every radius. No normal to the hidden chamber wall occurs.

Here is a ceiling using only the measured guard. Write \(f=\mathbf1_I U\) and \(A=\Re\int_I\bar U P\,ds\). Let \(V\) be the regular empty-disk Helmholtz lift of \(f\), \(\lambda=j_{0,1}^2/b^2\), and set
\[
 D_I=A-\int_B (|\nabla V|^2-k^2|V|^2),\qquad
 M_I^+=\left(\|V\|_{L^2(B)}+\sqrt{D_I/(\lambda-k^2)}\right)^2.
\]
A negative \(D_I\) already excludes the mask. Otherwise a genuine mask has \(\int_{C\cap B}|U|^2\le M_I^+\). In fact the shifted quadratic form of \((\mathbf1_C U)|_B-V\in H^1_0(B)\) equals \(D_I\) by the chamber Green identity and orthogonality of the lift. Expanding \(|\nabla Z|^2\) and integrating the divergence-free chamber current \(J=\mathbf1_C\Im(\bar U\nabla U)\) against \(d\cdot x\) gives
\[
 \int_{C\cap B}|\nabla Z|^2\le E_I^+
 :=A+2k^2M_I^+-2k\int_I (d\cdot x)\Im(\bar U P)\,ds .                \tag{3}
\]
[Disk coercivity and masked traces](311-chamber-traces.md) · [Related demodulated energy budgets](314-winding-energy.md)

Choose finitely many \(\xi_j\) on the shifted circle, \(\psi_j=e^{-i\xi_j\cdot x}\), and complex coefficients \(c_j\). With \(H(z)=z^2/2\), (2) and \(|S|\le|\nabla Z|^2\) give the data test
\[
       \left|\sum_j c_j L_I(\psi_j,H)\right|
           \le E_I^+\,\sup_{x\in B}\left|\sum_j c_j\psi_j(x)\right| .  \tag{4}
\]
Even one nonzero frequency gives a scalar test with supremum one. Failure excludes this assignment. If a rival is known to force a bounded chamber across the circle, failure for all compatible assignments excludes the rival. [Forced crossing through native radius 2.367](311-chamber-traces.md)

## The traveling completion forces both pressure orientations in every chamber

Let \(J_Z=\det D(\Re Z,\Im Z)\) in the native fluid, now using the native demodulated field there. In polar coordinates put \(\omega=(\cos\theta,\sin\theta)\), \(b_d(\theta)=1-d\cdot\omega\), and normalize the nonzero far field by \(w=r^{-1/2}e^{ikr}(A(\theta)+O(r^{-1}))\). On compact arcs where \(A\ne0\), the differentiable outgoing expansion gives
\[
       J_Z(r,\theta)=-\frac{k}{2r^2}\frac{d}{d\theta}
                        \big[b_d(\theta)|A(\theta)|^2\big]+O(r^{-3}).       \tag{5}
\]
Indeed \(Z-1\) has modulus \(R=r^{-1/2}(|A|+O(r^{-1}))\) and phase \(\Phi=krb_d+\arg A+O(r^{-1})\). In \(r^{-1}R(R_r\Phi_\theta-R_\theta\Phi_r)\) use the outgoing expansion one further order to differentiate the remainders. The bracket in (5) vanishes in the incident direction and is positive somewhere, since an identically zero far field would leave the nowhere-zero plane as the total on the soft wall. The periodic bracket therefore has derivatives of both signs where \(A\ne0\). In particular the real-analytic Jacobian cannot vanish on any nonempty open patch of the connected native exterior.

On a bounded chamber the positive and negative parts of \(J_Z\,dx\) push forward by \(Z\) to the **same nonzero measure** on the complex pressure plane. In fact for every smooth compactly supported target test \(g\), \(\int_C g(Z)J_Z\,dx=0\). For a smooth compactly supported planar map the integrand times the oriented area form is the pullback of the exact form \(g(s,t)\,ds\wedge dt\), and its integral vanishes by Stokes (choose a primitive vanishing at the origin). Approximate the zero extension of \(Z\in H^1_0(C)\) strongly in \(H^1\) by smooth maps compactly supported in \(C\). Their Jacobians converge in \(L^1\) by the product rule for differences, and the bounded target tests converge almost everywhere along a subsequence. The identity follows, and (5) ensures the common measure has positive mass. By the area formula on a countable exhaustion of the analytic chamber interior, almost every attained value in any locally invertible pressure patch has an oppositely oriented preimage in the same chamber. Thus an orientation missing from a known part of the chamber must be supplied elsewhere at the same relative phase **and** amplitude.

Pointwise, \(|S|^2=|\nabla Z|^4-4J_Z^2\). Whenever the chamber crosses \(\Gamma\), for any nonzero test \(T=\sum c_j\psi_j\), the inequality in (4) is strict. More quantitatively, put \(M_T=\sup_B|T|\). From the right of (4) subtract
\[
        \int_P \big(M_T|\nabla Z|^2-|T|\,|S|\big)\,dx                            \tag{6}
\]
for any verified open patch \(P\subset C\cap B\) lying in the known native exterior, for instance an inward collar on a compact subarc of \(I\) disjoint from native zeros and the true enclosure. Bound the hidden integral by \(M_T\int|\nabla Z|^2\) on its remainder. The correction is strictly positive on such a patch by (5) and analyticity, and all its factors are measured.

There is also a joint guard test requiring no tracked collar. Orient \(\Gamma\) counterclockwise, let \(z_I=\mathbf1_I\bar pU\) on it, and put \(D(z_I)=\int_{\mathbb C}|\operatorname{wind}(z_I,y)|\,dy\), assigning any value on the curve itself. The trace is piecewise smooth and the target area integral is finite. Write \(L(T)=\sum_j c_j L_I(\psi_j,z^2/2)\). Then
\[
         \frac{|L(T)|^2}{M_T^2}+4D(z_I)^2\ \le\ (E_I^+)^2 .                  \tag{7}
\]
Indeed the signed area measure of the chamber projection inside the disk is its trace's winding number times target area. This is Stokes with a target primitive as above: attach a Lipschitz annulus outside the circle carrying the loop to zero, then the interior measure is the negative of that explicit extension's measure. Equivalently compare with any Lipschitz filling of the same trace and apply the planar degree formula. Thus \(\int_{C\cap B}|J_Z|\ge D(z_I)\). Now integrate the vector \((|S|,2|J_Z|)\) using the triangle inequality for its Euclidean norm, pointwise equal to \(|\nabla Z|^2\). The new contribution in (7) is the simultaneous energy cost of directed Fourier cancellation and signed pressure area. Signed orientation and its separate energy charge on either side of an interior winding loop were already established. [Previous degree and energy estimates](314-winding-energy.md)

## The shifted test separates boundary information discarded by the zero-frequency test

Take a circle centered at zero, \(d=(1,0)\), the full-circle mask, and smooth trace \(U=pz\) with \(z(\theta)=2+\sin\theta\). Start with \(P=aU\), for real positive \(a\), and vary it by \(t p\sin\theta/z\), \(t\in\mathbb R\). The normal current stays zero pointwise, and \(A,D_I,M_I^+,E_I^+\) stay fixed. In fact all entries of the [three-column disk test](314-amplitude-matrix.md) for this mask stay fixed. Each perturbation of an entry is an integral of \(\sin\theta\) times a function of \(\cos\theta\). At the starting trace the work matrix is \(a\) times the Gram matrix of \(\Re U,\Im U,|U|\), which is positive definite because \(kb\cos\theta\) ranges over an interval. Thus that disk test passes for sufficiently large fixed \(a\).

For the quadratic \(H\), the change in (2) is \(tb\int_0^{2\pi}e^{-ib(\xi_1\cos\theta+\xi_2\sin\theta)}\sin\theta\,d\theta\). It is zero at \(\xi=0\). Along \(\xi=k(\cos s-1,\sin s)\) its derivative at \(s=0\) is \(-it\pi kb^2\). Choose a small fixed nonzero \(s\), then large \(|t|\), to violate (4). This is a comparison of what the guard tests read from analytic Cauchy traces. It supplies no physical collision. Also, every confined Dirichlet eigenfield, including an annular doublet, obeys (1) after multiplication by any reference plane of unit direction. The full-chamber identities alone therefore cannot distinguish a local eigenfield from one admitting a traveling-wave completion. The exclusion in (4) uses the actual scattered field on an enclosing circle and the remaining interior energy budget.
