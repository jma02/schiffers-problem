# Local approximation of a chamber quasimode by a zero-boundary Helmholtz solution

Let \(t=j_{1,2}\), \(a=j_{1,1}/t\), and \(\mu=t^2\). Use an actual quasimode \(v\), protected unit dipole \(\phi\), chamber approximation \(\Phi\), and excess \(0<\delta<10^{-6}\) from [the differential residual argument](dipole-quasimode-transmission.md). In physical variables use \(\|v\|_\infty\le4\), \(\|\nabla v\|_2\le8\), chamber energy-dual defect \(\le147\sqrt\delta\) (one may equally use 148), and \(\|\Phi-\phi\|_{H^1(B)}\le4\sqrt\delta\). All chamber functions are zero extended.

In straight normal/tangential coordinates, or in circular coordinates \(r=ae^{\pm x}\), \(y=\pm(\theta-\theta_0)\), take two adjacent squares \(S_+=(0,R)\times(0,R)\), \(S_-=(-R,0)\times(0,R)\) with the physical interface at \(x=0\). Assume \(0<R\le.01\) and both charts lie in the unit disk. The pulled-back equation is \(-\Delta U=Q(x)U\), with \(Q=\mu\) or \(Q=\mu a^2e^{\pm2x}\), respectively. In both charts \(0<Q\le50\); conformal length scale is between \(1/2\) and 1. On \(S_+\) suppose \(|\phi(x,y)|\ge mx\), \(0<m\le1\), and write \(\eta=\|v\|_{L^2(S_-,dx\,dy)}\) in **chart area**, at most twice the corresponding physical norm. Define \(X=\sqrt\delta/(m^2R^2)\). If \(X^{4/9}\le1/4\), there exists a bounded real solution \(U\) of the exact pulled-back Helmholtz equation on \(S_+\), with zero trace on the open base and \(\|U\|_\infty\le5\), satisfying
\[
 \frac{\|v-U\|_{L^2(S_+)}}{R}
    \le 10^5X^{1/9}+2\eta/R+8\sqrt{\eta/R}.
\]
There is no lower cutoff in \(R\). The formula in particular applies at \(R=10^{-15}\). For extension by zero on the old side, add \(\eta/R\) to bound the scaled error on the union by the triangle inequality. The estimate applies on smaller observation rectangles and in physical area since the Jacobian is at most one.

## Experiment 1. Move arbitrary adjoint tests into the chamber

Rescale \(S_+\) to the unit square with coordinates \(z=(x/R,y/R)\); use the same letters for pulled-back fields. Write \(q_R=R^2Q\). For any real \(f\) of unit \(L^2\) norm let \((-\Delta-q_R)\psi=f\) with zero trace on the four square edges. The first Dirichlet eigenvalue is \(2\pi^2\), while \(\|q_R\|_\infty\le.005\). Testing and using the square sine expansion give \(\|\psi\|_2,\|\nabla\psi\|_2\le1\), \(\|D^2\psi\|_2=\|\Delta\psi\|_2\le2\), and \(\|\psi\|_\infty\le4\). For the last bound use Cauchy–Schwarz on the sine expansion and \(\sum_{p,q\ge1}(p^2+q^2)^{-2}\le(\sum p^{-2})^2/4\). Also \(\|\nabla\psi\|_4\le10\). For any scalar \(g\in H^1\) on the unit square, the fundamental theorem in each coordinate gives
\[
 \|g\|_4^4\le(\|g\|_2^2+2\|g\|_2\|g_x\|_2)
              (\|g\|_2^2+2\|g\|_2\|g_y\|_2).
\]
This follows by bounding \(|g|^4\) by the product of the horizontal and vertical line suprema of \(|g|^2\), then integrating. Apply the inequality to each first derivative of \(\psi\).

Choose \(0<l\le1/4\). Let \(\chi(z_1)\) equal zero through \(l\), rise linearly to one at \(2l\), and equal one thereafter. Set \(b=\chi\psi/\phi\), initially on the square and then extended by zero. It lies in \(W^{1,4}\), has zero trace on every square edge, and \(\Phi b\) is an admissible chamber test. This follows by approximation because multiplication by a bounded \(W^{1,4}\) function preserves \(H^1\) in two dimensions, using \(H^1\hookrightarrow L^4\) and the product rule. The smooth dipole has \(|\nabla_z\phi|\le10R\). Hence
\[
          \|b\|_\infty\le4/(mRl),\qquad
          \|\nabla b\|_4\le60/(m^2Rl^2).
\]
The three differentiated factors give respectively at most \(4/(mRl^2),10/(mRl),40/(m^2Rl^2)\). The protected error \(e=\Phi-\phi\) obeys \(\|e\|_2\le8\sqrt\delta/R,\ \|\nabla e\|_2\le4\sqrt\delta\), so the square inequality gives \(\|e\|_4\le12\sqrt\delta/R\). On the base strip \(0<z_1<2l\), \(\|\nabla\psi\|_2\le10(2l)^{1/4}\) and \(\|\psi\|_2\le2l\|\partial_1\psi\|_2\) there by its zero trace. Applying the product rule to the error yields
\[
       \|\psi-\Phi b\|_{H^1}\le100l^{1/4}+1500 X/l^2.
\]

Let \(B(v,h)=\int (\nabla v\cdot\nabla h-q_Rvh)\). For the zero-extended test \(\Phi b\), \(|B(v,\Phi b)|\le148\sqrt\delta\,\|\nabla(\Phi b)\|_2\) by conformal energy invariance and the physical chamber residual. For any other zero-trace square test \(|B(v,h)|\le9\|h\|_{H^1}\) by the physical energy and sup bounds. Thus \(|B(v,\psi)|\le148\sqrt\delta+(9+148\sqrt\delta)\|\psi-\Phi b\|_{H^1}\). Taking \(l=X^{4/9}\) bounds this by \(10^5X^{1/9}\). Here \(X<1\) and \(\sqrt\delta\le X\).

Let \(U_{\rm all}\) solve the exact zero-source equation with the full square boundary trace of \(v\). It exists uniquely in \(H^1\) by coercivity and the lift \(v\). By the adjoint equation for \(\psi\) and zero trace of \(v-U_{\rm all}\), one obtains \(\langle v-U_{\rm all},f\rangle=B(v,\psi)\). Taking the supremum proves the normalized \(L^2\) bound for this first approximation.

**What worked.** The adjoint's \(H^2\) bound supplies enough integrability for the multiplier estimate for all right-hand sides at once. Only the product with \(\Phi\) is used as a chamber test. **Where it stops.** The all-boundary comparison inherits the unknown trace on the reference interface; it does not yet have the required zero base.

## Experiment 2. Delete the true base trace without requiring corner compatibility

In the rescaled old square the norm of \(v\) is \(\eta/R\) and its gradient norm is at most 8. For \(g=v|_{z_1=0}\), the fundamental theorem and Cauchy–Schwarz, integrated over old normal levels and tangential coordinates, give
\[
                   \|g\|_2^2\le (\eta/R)^2+16\eta/R.
\]
The harmonic function with data \(g\) on the base only has square \(L^2\) norm at most \(\|g\|_2\). Indeed each sine coefficient in the tangential variable acquires the factor \(\sinh(n\pi(1-z_1))/\sinh(n\pi)\) of absolute value at most one. For bounded data use the bounded harmonic Dirichlet solution, with endpoints of the sides irrelevant. The linear operator converting harmonic boundary extensions to exact zero-source solutions is \((I-G q_R)^{-1}\), where \(G\) is the zero-Dirichlet inverse for the unit-square Laplacian. It has \(L^2\) norm at most 2. It also has \(L^\infty\) norm at most \((1-.005/8)^{-1}\), since the barrier \(z_1(1-z_1)/2\) gives \(\|G\|_{\infty\to\infty}\le1/8\). Define \(U\) this way using the exact boundary data of \(v\) on three sides and zero on the base. Its sup is below 5 by harmonic maximum principle, and the open base has classical zero trace and smooth boundary regularity away from the corners. Subtracting the base-only solution from \(U_{\rm all}\) proves the claimed estimate. A jump in side data at a corner can preclude global \(H^1\) for \(U\); all comparisons and the interior half-collar flux estimate use its bounded solution and local regularity only.

**What worked.** The trace of the old side enters through its small \(L^2\) mass and the known global energy. No high regularity of \(v\) on the reference interface is needed. **Where it stops.** The result gives an \(L^2\) local approximation, not a uniform gradient approximation across the unknown material.

## Experiment 3. Explicit dipole slope on every usable patch

Rotate so that the diameter is \(y_{\rm phys}=0\) and \(\phi=J_1(tr)y_{\rm phys}/(r\sqrt{N})\), \(N=\pi J_0(t)^2/2<2\). Throughout the unit disk one has
\[
             |\phi|\ge .05\,|y_{\rm phys}|\min(|r-a|,1-r).
\]
For \(r\le.2\) the first two terms of the alternating Bessel series give \(J_1(tr)\ge2r\), since \(7.015<t<7.016\). For \(r\ge.2\) the positive absolute amplitude \(F(r)=|\sqrt r J_1(tr)|\) is concave on each of \([.2,a]\) and \([a,1]\) by \(F''=-(t^2-3/(4r^2))F\). It exceeds .17 at .2 and .25 at .75. For the latter, at \(x=.75(7.0155)\) the first fourteen series terms give \(-.345310<J_1(x)<-.345308\) (the next term has magnitude below \(10^{-10}\)); vary with \(|J_1'|\le1\). The straight chords to the zeros at \(a,1\) give \(F(r)\ge.1\min(|r-a|,1-r)\). Since \(r^{3/2}\sqrt N<\sqrt2\), the displayed dipole inequality follows. [Disk dipole normalization and derivative bound](dipole-hole-gap.md)

On a straight normal square whose physical distance to both circles is at least \(D\), \(|y_{\rm phys}|=x\) and take \(m=.02D\). On a circular normal square with physical distance at least \(D\) from the diameter, \(|r-a|\ge.5x\) (\(.54<a<.55\), \(R\le.01\)), and \(1-r>|r-a|\). The same \(m=.02D\) works. If only the base midpoint's clearance is given, subtract the chart diameter before using it for \(D\).

**What worked.** Concavity between successive radial zeros gives a slope bound that remains explicit on arbitrarily small regular edge patches. **Where it stops.** A patch containing a crossing lacks a positive lower bound of this form; the location of a patch with sufficient clearance belongs to the separate live-interface argument.

## Experiment 4. Derivatives of the comparison on the central base collar

On \(0\le x\le R/4,\ R/4\le y\le3R/4\), chart-coordinate derivatives of the exact \(U\) satisfy the deliberately loose bounds
\[
 |\nabla U|\le300/R,\qquad |D^2U|\le3\cdot10^4/R^2,
 \qquad |U/\phi|\le300/(mR),\quad
 |\nabla(U/\phi)|\le 2\cdot10^5/(m^2R^2).
\]
For a direct check, odd-reflect \(U\) and even-reflect \(q_R\) across the base in **unit** coordinates. This is a local weak solution with the reflected coefficient, which is Lipschitz with both sup norm and first derivatives below .01. A bounded solution \(h\) on a disk of radius \(s\le1/8\), satisfying \(-\Delta h=g\), has each center derivative bounded by \(2(\|h\|_\infty+\|g\|_\infty/4)/s+\|g\|_\infty\). For this, subtract the logarithmic Newton potential of \(g\) on that disk: its magnitude on the disk is bounded by \(\|g\|_\infty/4\) and its first derivatives by \(\|g\|_\infty\), integrating the absolute kernels over a unit disk. Apply the harmonic Poisson gradient bound to the difference. Use \(s=1/8\) and \(\|h\|_\infty\le5\) to get \(|\partial_i U|<100\) on the enlarged central collar (points at distance at least \(1/8\) from the tangential ends and the reflected outer vertical sides). Apply the same estimate to each \(\partial_iU\) in disks of radius \(1/16\) inside that collar. Its right-hand side \(\partial_i(q_R U)\) has magnitude below 2. This gives the announced rescaled first and second derivative bounds after summing components. The disk estimate for bounded right-hand sides is valid weakly, by convolution or distributional harmonic regularity.

For the ratios write \(U/\phi=(U/x)/(\phi/x)\) on the positive side and extend by the normal integral formula to \(x=0\). The derivatives of each divided function are bounded by the corresponding Hessian on this collar, while \(|\phi/x|\ge m\). The physical dipole Hessian entries have magnitude below \(t^2/(2\sqrt N)<71\), by differentiating the angular plane-wave representation twice, bounding the extra cosine by one and applying the same Cauchy–Schwarz estimate as for its Lipschitz bound. In the circle coordinates each coordinate Hessian is bounded by 200, including the first derivative of the chart directions. These estimates and the quotient rule give the displayed constants. A subsequent smooth flux cutoff can use the usual product rule with these two ratio bounds.

**What worked.** The gradient estimate for the Newton potential of a bounded source, used twice, gives explicit derivative control on the open base independently of the unknown side traces. **Where it stops.** The same argument does not furnish uniform estimates up to the two corners where nonmatching adjacent boundary values may meet.
