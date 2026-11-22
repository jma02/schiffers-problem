# Confocal prolate hyperspheroids in dimensions at least five

Fix the frequency, focal axis, center, focal distance and one plane-wave direction. In ambient dimension \(D\ge5\), two complex angular far-field coefficients determine every positive prolate hyperspheroid radius and its unknown uniform soft or hard boundary type. If the boundary condition is known to be soft, the magnitude of one fixed linear combination of these coefficients increases strictly with the radius, for **every** incidence including axial incidence. The same proof applies off-axis in \(D=4\). The rival is in the prescribed confocal family.

## Direct separation and physical receiver calibration

Scale space by \(k\), let \(c=kf\) for focal half-distance \(f>0\), \(z=ka>c\) for the semimajor radius, \(p=z^2-c^2\), and \(\alpha=(D-1)/2\). Write \(x=(\sqrt p\sqrt{1-\eta^2}\,\xi,z\eta)\), \(\xi\in S^{D-2}\). The corresponding point on the round unit sphere is \(\Omega=(\sqrt{1-\eta^2}\,\xi,\eta)\). For a transverse spherical harmonic of degree \(m\), \(\mu=m(m+D-3)\). The separated angular problem is the round operator \(-\Delta_{S^{D-1}}+c^2\eta^2\) in this transverse sector; its meridional eigenfunctions are ordered by total degree \(n=m,m+1,\ldots\) via their number of meridional zeros. The radial equation is
\[
 p R''+2\alpha z R'+(z^2-\lambda-\mu c^2/p)R=0.
\]
Indeed the transverse angular Laplacian coefficient after multiplication of the physical Helmholtz operator by \(z^2-c^2\eta^2\) is \((z^2-c^2\eta^2)/[p(1-\eta^2)]=1/(1-\eta^2)+c^2/p\). The radial divergence term is \(p^{1-\alpha}\partial_z(p^\alpha\partial_z)\), the meridional one is \((1-\eta^2)^{1-\alpha}\partial_\eta[(1-\eta^2)^\alpha\partial_\eta]\).

Let \(R_j\) be outgoing, normalized by \(R_j\sim z^{-\alpha}\exp(i[z-(n_j+\alpha)\pi/2])\), and \(J_j=\Re R_j\). The projection of the plane wave onto a unit angular eigenfunction \(\Phi_j\) is \(2(2\pi)^\alpha i^{n_j}\overline{\Phi_j(d)}J_j\). To see this, projection satisfies the separated radial equation. Stationary phase at the two poles \(\Omega=\pm d\) at large \(z\), using \(x=z\Omega+O(1/z)\) in smooth angular norms and \(\Phi_j(-d)=(-1)^{n_j}\Phi_j(d)\), gives exactly the two outgoing and incoming amplitudes of the stated real radial solution. These amplitudes determine the radial solution. For an excited mode its regularity at the focal endpoint also follows from its representation as the angular integral of a smooth incident wave. Taking the far field to multiply \(r^{-\alpha}e^{ikr}\) in physical space yields
\[
 F_j=-2(2\pi)^\alpha k^{-\alpha}e^{-i\alpha\pi/2}\overline{\Phi_j(d)}\,T_j,
 \qquad T^D_j=J_j/R_j,\qquad T^N_j=J_j'/R_j'.
\]
The normal derivative at the wall is a positive angular factor times \(\partial_z\), so the last ratio indeed gives the hard wall measurement.

On the axis use sufficiently large consecutive zonal degrees \(N,N+1\) with \(m=0\). A regular nonzero zonal solution cannot vanish at a pole by its regular-singular series. Off-axis use consecutive ground sectors \((n,m)=(M,M),(M+1,M+1)\), with a transverse harmonic nonzero at the specified incident transverse direction in each degree. One may take the reproducing zonal harmonic about that direction. The meridional ground functions are positive in the interior. The larger of the two eigenvalues is strictly greater, by Sturm ordering in the zonal case, and by the increasing term \(\mu/(1-\eta^2)\) in the ground-state Rayleigh quotient otherwise.

## Positive radial comparison

Set \(u=p^{\alpha/2}R\). Direct differentiation gives \(u''+(1-V)u=0\), where
\[
 V=A/p+B c^2/p^2,\qquad A=\lambda-c^2+\alpha(\alpha-1),\qquad B=(m+(D-3)/2)^2-1.
\]
For \(D\ge5\), \(B\ge0\) even on the axis. Off-axis in \(D=4\) choose \(M\ge1\). At all focal parameters between 0 and the stated \(c\), take degrees high enough to make \(A\ge0\) using the round eigenvalue lower bound \(n(n+D-2)\) in the fixed parity/order Sturm enumeration. The second mode has strictly larger \(A\) and at least as large \(B\).

Now \(1/p\) is the Laplace transform of \(v_c(s)=\sinh(cs)/c\), and \(1/p^2\) is the transform of its convolution square. The positive Volterra comparison in [the radial proof, Sections 2–3](prolate-two-mode-radius.md) uses only the one-dimensional equation for \(u\), unit flux and unit outgoing amplitude. It therefore applies verbatim, giving \(H_j=|u_j|^2\ge1\), \(H_1-H_0>0\) with strictly negative derivative, and \(H_j'\le0\). In particular, for \(\theta_j=\arg R_j\),
\[
 G'=\theta_0'-\theta_1'=1/H_0-1/H_1>0.
\]
The total integral from \(z=c\) to infinity equals exactly \(\pi/2\). At infinity the two normalized outgoing phases differ by \(\pi/2\). At \(z=c>0\) the indicial exponents are \(m/2,-(m+D-3)/2\). For our modes the latter is strictly negative. The regular solution is real and a nonzero irregular component has the divergent leading term, including in resonant Frobenius cases. Since the real part is regular and the Wronskian nonzero, both phases at the endpoint are \(\pi/2\bmod\pi\). Their total relative variation is therefore \(\pi/2\bmod\pi\). Vary \(c\) continuously from zero. The integral is continuous by the same weighted Laplace estimates as in the three-dimensional proof, \(H_j\ge1\) controlling the moving lower endpoint and the uniform \(O(z^{-2})\) tail controlling infinity. At \(c=0\), the outgoing ratio reduces to \(H_{\nu+1}^{(1)}/H_\nu^{(1)}\), \(\nu=n+(D-2)/2>0\). Its imaginary part is strictly negative by the Bessel Wronskian and the derivative recurrence. Its argument starts at zero and ends at \(-\pi/2\), fixing the integer. [Bessel recurrence](https://dlmf.nist.gov/10.6), [small-argument limit](https://dlmf.nist.gov/10.7), [outgoing asymptotic](https://dlmf.nist.gov/10.17)

Choose the relative lift with \(G(c)=0\). Then \(0<G(z)<\pi/2\), and the single measured modulus \(|T_0-T_1|=\sin G\) increases strictly from 0 to 1 for soft walls, on and off the axis. At \(D=5,c=1\) and axial incidence, the first two zonal degrees \(n=0,1\) already suffice. Indeed \(\alpha=2,B=0, A_0\le2,A_1\le6\) and \(\lambda_1-\lambda_0\ge3\). These are exactly the potential estimates of [the explicit unit-focal test, Section 4](prolate-two-mode-radius.md). The gap in calibrated receiver magnitude between any \(1<z_1\le4\) and any \(z_2\ge5\) is at least \((117/2968)\sin(585/2968)>1/140\), by the same Volterra integral on \([4,5]\) and its large-\(z\) tail.

## Unknown soft or hard wall

For the derivative phase set \(\arg R_j'=\theta_j+\delta_j\); unit flux gives
\[
 \delta_j=\pi/2+\arctan(\alpha zH_j/p-H_j'/2).
\]
The positive comparison yields \(\pi/2<\delta_0<\delta_1<\pi\). Thus the hard relative phase \(G_H=G+\delta_0-\delta_1\) stays in the open interval \((-\pi/2,\pi/2)\). Any double return of the two readings would force the same oscillation index for both modes in their physical shell, by the identical Dirichlet, Neumann or crossed endpoint count in [the mixed shell proof](prolate-hard-modal-phase.md). In detail, equality of the unwrapped endpoint phases modulo \(\pi\) for both modes yields integers with difference zero, because the two relative phases differ by strictly less than \(\pi\). A real radial combination satisfying the selected endpoint conditions has zeros at equal \(\theta_j\) phases modulo \(\pi\); at a Neumann endpoint its boundary phase is strictly between that value phase and its increment by \(\pi\). This gives the same interior zero count for the two modes for each choice of endpoint conditions.

Their regular Sturm shell operators in weight \(p^{\alpha-1}\) are
\[
 -(p^\alpha R')'+(\mu c^2/p-z^2)p^{\alpha-1}R=-\lambda p^{\alpha-1}R.
\]
The higher mode has at least as large a potential but strictly smaller eigenvalue \(-\lambda\), contradicting min–max at that common index. At an identical radius the two wall types already differ in each excited channel by the unit Wronskian. This completes the two-receiver conclusion.

**What worked.** The radial Liouville correction increases the inverse-square coefficient in higher dimensions. Its positivity at zero transverse angular momentum removes the three-dimensional axial signed-density estimates and gives the globally monotone soft scalar on the axis as well. The explicit five-dimensional test uses only its monopole and first zonal angular mode.

**What failed.** In dimension four the axial value of \(B\) is \(-3/4\). A direct positive Laplace density argument then fails at large transform parameter. A [separate fixed-core comparison](prolate-axial-global-modulus-order.md) proves the four-dimensional axial result. No confocal receiver statement here identifies an unrestricted rival.
