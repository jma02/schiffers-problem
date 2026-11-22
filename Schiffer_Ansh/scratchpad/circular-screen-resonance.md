# A nearly complete circular screen at an exact disk eigenfrequency

The [small circular-aperture result](circular-screen-aperture.md) extends to a fixed resonant disk. Normalize its radius to one. For each \(k>0\) that is a Dirichlet eigenfrequency of the disk and each plane-wave direction, **all but finitely many aperture centers** give connected nonzero exterior for every sufficiently small positive opening. Consequently every connected admissible solid sufficiently Hausdorff-close to the whole resulting arc is uniquely identified among all admissible rivals. The threshold is for this fixed resonance. The argument uses explicit radial states and does not assume a uniformly bounded nonresonant interior Poisson operator.

Write \(q_j=\partial_\theta^j\partial_\nu U_{\rm disk}(1,0)\), centering the angular aperture at zero. Require \(\Im(\bar q_0 q_1)\ne0\), and for an angular resonance of order \(m>0\) also \(\Im(\bar q_0 q_2)\ne0\). These restrictions cost only finitely many positions. The first analytic function cannot be identically zero by Dirichlet Cauchy uniqueness and the travelling incidence. Its derivative is the second analytic function. If that derivative vanished identically, the first function would be constant, and reflection symmetry of the disk about the incidence axis gives a point where \(q'=0\), a contradiction.

## Experiment 1. Restore the resonant eigenfunctions as aperture multipliers

There is one nonnegative order \(m\) with \(J_m(k)=0\), by the integer-order Bessel no-common-zero theorem. Its positive zero is simple. Define \(R(r)=J_m(kr)/(kJ'_m(k))\), so \(R(1)=0,\ R'(1)=1\). Let \(P\) act as the regular interior disk Poisson operator on every other angular mode and zero on order \(m\). Its real smooth interior kernel is denoted by \(P(z,\phi)\). Use the supported aperture space and half-width \(\epsilon\) of the main proof. The trace \(g\) obeys

\[
\int_I e g=0,\quad e(\theta)=\cos(m\theta);
\qquad \int_I o g=0,\quad o(\theta)=\sin(m\theta)/m\quad(m>0).
\]

The interior solution is

\[
U_-=R(r)W_\epsilon(\theta)+Pg,\qquad
W_\epsilon=A_\epsilon e+B_\epsilon o ,
\]

with the odd term absent when \(m=0\). On the aperture the flux equation is \(Lg+W_\epsilon=q\), with \(L=2|D|+B\) the previous DtN-difference multiplier after omitting the singular interior modes. The finitely many changed coefficients preserve \(B:L^2\to L^\infty\), parity and symmetry under the bilinear pairing. Let \(T\) be the real, positive compressed inverse of \(2|D|\), \(T_B\) that of \(L\). The estimates already proved give \(\|T\|+\|T_B\|\le C\epsilon\), \(\|T_B-T\|\le C\epsilon^{5/2}\) on \(L^2(I)\).

For the even sector take \(A_\epsilon=\int e T_Bq_e/\int e T_Be\), and similarly \(B_\epsilon=\int o T_Bq_o/\int o T_Bo\) when \(m>0\). The denominators have positive real leading terms comparable to \(\epsilon^2,\epsilon^4\), respectively, by the rescaled even/odd dual tests for \(T\); replacing \(T\) by \(T_B\) incurs relative \(O(\epsilon^{3/2})\). Since \(q_e-q_0e=O(\epsilon^2)\), \(q_o-q_1o=O(\epsilon^3)\), it follows that \(A_\epsilon=q_0+O(\epsilon^2)\) and \(B_\epsilon=q_1+O(\epsilon^2)\). Consequently \(W_\epsilon\) tends to \(W=q_0 e+q_1 o\) for \(m>0\), or \(q_0\) for \(m=0\). These formulas give a unique gluing solution.

Let \(M_j=\int_I\theta^j g\). For \(m>0\), \(\|g_e\|_2=O(\epsilon^{7/2})\), \(\|g_o\|_2=O(\epsilon^{9/2})\) by the flux equation and the multiplier estimates. On the even subspace with \(\int e g=0\), denote by \(T_e\) the positive inverse of the restricted \(2|D|\) form. Set \(d_\epsilon=\int \theta^2 T_e\theta^2\asymp\epsilon^6\). For the lower bound choose a rescaled even smooth test of zero mean and nonzero second moment, adjusted by a second even bump to impose \(\int e\psi=0\) exactly. Its adjustment tends to zero since \(\cos(m\epsilon x)\to1\), its energy is bounded, and its \(\theta^2\) moment is bounded below by \(c\epsilon^3\). Thus the dual estimate applies. The same operator-norm perturbation estimate holds on this constrained subspace. Since \(q_e-q_0 e=(q_2+m^2q_0)\theta^2/2+O(\epsilon^4)\), testing its solution against \(\theta^2\) yields

\[
M_2=\tfrac12(q_2+m^2q_0)d_\epsilon+o(\epsilon^6).
\]

The two trace constraints give \(M_0=m^2M_2/2+O(\epsilon^8)\) and \(M_1=O(\epsilon^8)\) by parity and the norm bounds above. Taylor expansion on compact interior sets gives

\[
Pg=\tfrac14(q_2+m^2q_0)d_\epsilon
       (\partial_\phi^2+m^2)P(z,0)+o(\epsilon^6).
\]

For \(m=0\), \(M_0=0\) exactly. The even estimate is as above and the unconstrained odd part satisfies \(M_1=q_1 b_\epsilon+o(\epsilon^4)\), with \(b_\epsilon=\int\theta T\theta\asymp\epsilon^4\), \(\|g_o\|_2=O(\epsilon^{5/2})\). Hence \(Pg=q_1 b_\epsilon\partial_\phi P(z,0)+o(\epsilon^4)\).

**What worked.** Exact orthogonality removes the singular Poisson coefficients, while their radial eigenfunctions supply the boundary flux through finite-dimensional multipliers. The first surviving regular correction is a quadrupole for \(m>0\) and a dipole for \(m=0\). [Bessel no-common-zero property](https://dlmf.nist.gov/10.21.i)

## Experiment 2. Open the resonant nodal circles

For \(m>0\), \(W(\theta)\) never vanishes by \(\Im(\bar q_0q_1)\ne0\). The limiting interior field has only the finitely many interior circles where \(R(r)=0\), and possibly the origin. On each such circle the real function \(H=(\partial_\phi^2+m^2)P(z,0)\) is not identically zero by the nonzero sufficiently large Fourier coefficients \((m^2-n^2)J_n(kr)/(2\pi J_n(k))\). Also \(W(\theta)\) cannot be everywhere real-collinear with \(c=q_2+m^2q_0\); the two complex coefficients of \(W\) are real-linearly independent and \(c\ne0\). Choose an angle on that circle where \(H\ne0\) and \(\Im(c/W)\ne0\). On a short closed radial crossing there, \(\Im(U_-/W_\epsilon)\) divided by \(d_\epsilon\) tends to the nonzero \(\Im(c/W)H/4\); the entire \(R\) term has dropped out exactly. This gives a zero-free crossing for all small apertures. The complementary open annuli can be traversed along compact paths by ordinary convergence to \(RW\).

For \(m=0\), \(A_\epsilon\to q_0\ne0\), and \(\Im(U_-/A_\epsilon)/b_\epsilon\to\Im(q_1/q_0)\partial_\phi P\). The latter is not identically zero on any positive-radius circle of roots of \(R\), again by the high modes. The same crossing proof applies.

**What worked.** The linear combination cancelling the resonant radial profile is taken at one fixed crossing angle on each ring. Independence on the entire shrinking resonance layer is unnecessary.

## Experiment 3. Cross the aperture when the two leading real signs differ

Put \(p=3\) for \(m>0\) and \(p=2\) for \(m=0\). We have \(\|g\|_\infty\le C\epsilon^p\). To see this, the \(L^\infty\) norm of the right side of \(2|D|g=q-W_\epsilon-Bg\) on \(I\) is \(O(\epsilon^2)\) when \(m>0\), and \(O(\epsilon)\) when \(m=0\); use the preceding \(L^2\) bounds for \(Bg\). For a real bounded right side, the compressed \(2|D|\) inverse has \(L^\infty\) norm \(O(\epsilon)\). An explicit positive supersolution is \(C\epsilon\,\eta(\theta/\epsilon)\), where \(0\le\eta\le1\) is smooth, compactly supported and identically one on \([-1,1]\). On \(I\) the function attains its global maximum, and the positive singular integral for \(2|D|\) on an exterior interval a few \(\epsilon\) away gives a lower bound independent of \(\epsilon\). Comparison follows by testing the difference form with its negative part. Apply to both real phases.

There exists a central aperture angle \(\theta_\epsilon\), with distance at least \(c\epsilon\) from the tips, at which \(|\Im(g/q_0)|\ge c'\epsilon^p\). For \(m>0\) use the imaginary part of \(M_2/q_0\), of magnitude at least \(c_0\epsilon^6\) because \(\Im(q_2/q_0)\ne0\). The contribution of two tip intervals of relative length \(\delta\) is at most \(C\delta\epsilon^6\) by the sup bound. On removing these intervals a point of the claimed size remains. For \(m=0\) use \(M_1/q_0\) of imaginary magnitude at least \(c_0\epsilon^4\), since \(\Im(q_1/q_0)\ne0\), and the identical estimate with weight \(\theta\). The trace is smooth in the open aperture.

Both \(P_+g\) and \(Pg\) have sup norm bounded by \(C\|g\|_\infty\) on fixed sufficiently thin one-sided collars of the circle. This follows from the uniformly bounded angular \(L^1\) norms of their kernels: the leading Fourier multipliers \(r^{-|n|}\) on the outer side and \(r^{|n|}\) on the inner side are the Laplace Poisson kernels. For all high \(|n|\) the remaining coefficients are bounded by \(C |r-1|e^{-c|n||r-1|}/|n|\), by the fixed-argument Hankel and Bessel series differentiated on a compact radial interval. Their absolute sum is bounded uniformly, including at the wall. The finitely many discarded or modified modes are bounded separately.

Write \(s=r-1\). At \(\theta=\theta_\epsilon\) the real part of \(U/q_0\) has the sign of \(s\) for \(M\epsilon^p\le |s|\le\eta\), with \(M\) fixed sufficiently large and \(\eta>0\) sufficiently small. Outside, the background disk field has its true-wall value zero and radial derivative \(q(\theta_\epsilon)=q_0+O(\epsilon)\). Inside, \(RW_\epsilon\) has the same properties up to \(O(\epsilon)\) at that angle. The respective corrections are \(O(\epsilon^p)\). In the residual region \(|s|\le M\epsilon^p\), the full physical field instead satisfies \(\partial_r U=q_0+O(\epsilon)\) uniformly. Indeed a ball of radius \(c_1\epsilon\) centered at the aperture point lies in the physical domain by the central clearance. In that ball subtract the affine function \(\ell(x)=q_0(x-(1,0))\cdot(1,0)\). The two smooth backgrounds separately differ from \(\ell\) by \(O(\epsilon^2)\), by their wall expansions, the curvature of the circle, and the multiplier estimates. The two residual corrections obey the same bound. The full field solves Helmholtz across the open gap. The ordinary rescaled interior gradient estimate for \(U-\ell\), with forcing \(-k^2\ell\), gives the derivative assertion on a smaller concentric ball. Consequently \(\Im(U/q_0)\) varies by at most \(C M\epsilon^{p+1}\) across the residual normal segment, while its value at \(s=0\) has magnitude at least \(c'\epsilon^p\). This completes a zero-free bridge from \(r=1-\eta\) to \(1+\eta\).

The endpoints of these bridges tend to regular points in the exterior and outermost interior annulus by taking \(\eta\) sufficiently small. They can be connected to fixed paths there by local uniform convergence and nonvanishing. Experiments 2 and 3 therefore connect almost every fixed point of the disk and exterior to infinity through nonzero actual field for every sufficiently small gap. The fixed-ball dominated convergence, Faber–Krahn and Hausdorff stability steps in the main proof now apply unaltered.

**What worked.** Precisely at resonance the limiting interior field crosses the circle with nonzero radial derivative, so a positive-real-part argument cannot bridge the wall. The non-collinear complex height of the trace at one controlled point opens that crossing. **Where it stops.** The proof treats a fixed resonant radius. A simultaneous radius detuning at a rate comparable to the aperture strength would require uniform estimates for the multiplier system.
