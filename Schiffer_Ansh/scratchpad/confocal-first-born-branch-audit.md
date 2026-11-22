# What one confocal Born coefficient and one native column determine

## 1. Radial normalization and the exact inverse modulus

Use \(e^{ikr}/r\) for the three-dimensional outgoing far field and \(e^{ikd\cdot x}\) for the incident plane. In the standard real prolate coordinate \(\xi\) and focal parameter \(\gamma=kf\), put \(J=S^{(1)},\ Y=S^{(2)},\ O=S^{(3)}=J+iY\). The conventional Wronskian is \(W(J,O)=i/[\gamma(\xi^2-1)]\). For these special functions take \(p=\gamma(\xi^2-1)\); alternatively multiply both radial solutions by \(\sqrt\gamma\) to use \(p=\xi^2-1\). Rescaling only the regular solution would spoil \(J=\Re O\). The angular eigenfunctions are orthonormal on the ordinary sphere, and may be complex. [DLMF Wronskian](https://dlmf.nist.gov/30.11.E7) · [Outgoing asymptotic](https://dlmf.nist.gov/30.11.E6)

For native Dirichlet wall \(b\), set \(T_b=J_b/O_b\) and \(\phi_b=J-T_bO\). For the positive fundamental solution of \(-\Delta-k^2\), the single layer has coordinate-derivative jump **inside minus outside** equal to its coordinate source. A unit source at the outer wall \(a\) has trace
\[
 z=-\phi_b(a)O_a/W(J,O)(a)=i p(a)O_a^2(T_a-T_b).
\]
An interaction whose total-field derivative jump is **outside minus inside** \(=tU\) therefore has trace proportional to \((1+tz)^{-1}\). The physical outer-sheet weight is \(1/h_\xi\), with \(h_\xi\) the radial metric coefficient. If a coordinate has been changed, its metric coefficient and coupling strength must be calibrated in that same coordinate.

The regular incident coefficient in mode \(j=(n,m)\) is \(4\pi i^n\overline{\Phi_j(d)}\). One way to see the phase is to project the incoming and outgoing stationary contributions on the large prolate sphere, whose physical radius is \(f\xi+O(1/\xi)\); \(\Phi_j(-d)=(-1)^n\Phi_j(d)\) and \(J\sim j_n(kf\xi)\). The outgoing coefficient of \(O\) is \((-i)^{n+1}/k\). Hence the native physical coefficient is \((4\pi i/k)\overline{\Phi_j(d)}T_b\), and
\[
 \delta=F_{a,j}-F_{b,j}=\beta z,\qquad
 b_1=\beta z^2,\qquad \beta=\frac{(4\pi i/k)\overline{\Phi_j(d)}}{i p(a)O_a^2}.
\]
Changing to flux-rescaled radial functions leaves the physical formula invariant. The selected mode must be **excited**, \(\Phi_j(d)\ne0\). With a shifted center one rephases and recenters the full angular data before projection. In an unexcited mode both native separated amplitudes and the ideal first coefficient vanish identically, whether or not \(z=0\).

Writing \(L=p(a)|O_a|^2\), direct substitution of \(T=(1+\bar O/O)/2\) gives \(|z-iL/2|=L/2\). Only the positive-imaginary square root of \(b_1/\beta\) is possible at a nonzero jet. A sharp version of the inverse modulus follows from the parallelogram identity on this circle. For \(s=|z-w|\),
\[
 |z+w-iL|^2=L^2-s^2,\qquad
 |z^2-w^2|\ \ge\ s\left(L-\sqrt{L^2-s^2}\right).
\]
For each \(s\in[0,L]\), symmetric points on the lower circle attain equality. Near any interior simple silent radius the two required phases at small \(s\) are both physically available, since \(T'= -i/[pO^2]\ne0\) on positive soft levels. The modulus is \(s^3/(2L)+O(s^5/L^3)\) near zero. This yields sharp pairwise Hölder exponent \(1/3\), while comparison to the exactly silent observation has precisely the square-root modulus. For off-curve noisy data, fitting a point on the known circle avoids the ambiguous sign of a real root of a nonphysical value.

The actual uncoated column, with known outer reference, gives \(\delta\) directly by subtraction and hence gives \(b_1=\delta^2/\beta\) in every ideal excited channel. If the inner radius remains an unknown within a wider confocal pencil, one mode may repeat its phase. The inverse exponent just proved pertains to judgments from the positive-order coefficient alone with that uncoated reading withheld. A native unrestricted one-wave measurement does not separately supply the entire distorted Born column for an unspecified background. [Separated model](confocal-two-born-coefficients-and-stability.md)

### Passive absorbing interiors and an absolute Lipschitz improvement

The whole scalar positive result holds if a separated inner law absorbs energy. Denote its modal exterior response by \(J-T_bO\), with incoming and outgoing coefficients \(1/2\) and \(1/2-T_b\) in the basis \(\bar O,O\). Passivity gives \(|1-2T_b|\le1\) by their radial fluxes. For a local coordinate Robin law \(\phi'(b)+\eta\phi(b)=0\) this follows directly from \(\Im(\bar\phi\phi')(b)=-\Im\eta\,|\phi(b)|^2\le0\) when \(\Im\eta\ge0\), using the solid-to-fluid coordinate derivative. The Wronskian of \(J-T_bO\) with \(O\) remains the same for any complex \(T_b\), so \(\delta=\beta z,\ b_1=\beta z^2\) still hold. Moreover
\[
 z-iL/2=i p(a)O_a^2(1/2-T_b),\qquad |z-iL/2|\le L/2 .
\]
This closed disk meets the real axis only at zero, so the physical root is still unique. The parallelogram argument gives \(|z+w-iL|^2+s^2\le L^2\) for any two points of this disk. The exact uniform noise modulus derived on its boundary is thus also sharp for the full passive class.

If the modal reflection moduli of the possible backgrounds obey the quantitative bound \(|1-2T_b|\le\rho<1\), their parameters instead lie in a concentric disk of radius \(\rho L/2\). Hence \(\Im(z+w)\ge L(1-\rho)\) and
\[
 |z-w|\le\frac{|z^2-w^2|}{L(1-\rho)}.
\]
The constant is physically sharp for \(\rho>0\), by taking the two horizontally symmetric points near the smaller disk's bottom. In fact, any strictly interior \(T_b\) in the reflection disk can be realized on the *same* inner sphere or prolate coordinate level: the radial wave \(\phi=J-T_bO\) has strictly negative flux and therefore has no zero at \(b\). Set \(\eta=-\phi'(b)/\phi(b)\); the negative flux gives \(\Im\eta>0\), a strictly absorbing coordinate Robin law. This is an absolute two-point Lipschitz estimate, even without a lower bound on the measured jet. The assumed upper bound on reflection is quantitative. Merely specifying some positive absorption does not supply a class-uniform \(\rho<1\).

## 2. Departures from the mode-preserving coating

For a strictly positive real angular multiplier \(Q=1+p\), the coordinate-jump layer trace \(M_b\) of the uncoated background remains diagonal, while \(Q\) may mix modes. Let \(g_b\) be the actual native trace on the outer wall, \(M_b\Phi_j=z_b\Phi_j\), and \([g_b]_j=\eta_j z_b\) with known \(\eta_j\ne0\). Direct iteration of the jump equations gives
\[
 b_n(b;Q)=(-1)^{n-1}(\beta/\eta_j)\,z_b[Q(M_bQ)^{n-1}g_b]_j.
\]
In particular \(b_1/\beta=z^2+ze\), with \(|e|\le E=\|p\|_\infty\|g_b\|_2/|\eta_j|\). For two possible normalized readings at distance \(\nu\), put \(s=|z-w|,\ t=|z+w|\). Then \(st\le\nu+E(s+t)\) and \(t\ge s^2/(2L)\). Taking \(s>2E\) and \(s>\sqrt{8LE}\) gives \(s^3\le8L\nu\); the three-alternative bound in the mismatch note follows. On the confocal prior an active *first* coefficient is also computable for a specified mixing \(Q\) from the native field at the sheet and its active modal endpoint, via the \(n=1\) formula.

At an interior silent radius \(b_*\), a real multiplier supported on any prescribed open patch can change \([p g_*]_j\) independently in both real dimensions. For a real angular mode, failure of this rank would make a nontrivial real quadrature of \(g_*\) zero on the entire analytic outer wall. Its field solves a homogeneous Dirichlet problem in the finite shell, with only finitely many separated angular modes by finite eigenspace multiplicity. Its exterior continuation is therefore a finite sum of decaying radial solutions, contradicting the nondecaying real part of the incident plane. At a complex azimuth mode \(S(\eta)e^{im\varphi}\), \(m\ne0\), rotate to the incidence meridian. Reflection \(\varphi\mapsto-\varphi\) leaves \(g_*\) invariant; collinearity of \(\bar\Phi_jg_*\) would force \(e^{-2im\varphi}\) real on an open set. Real zero-mean controls also work: a real annihilator gives a constant by testing mean-zero perturbations, and the full angular mean of the response vanishes at silence.

Consequently the *same* positive \(Q_h=1+O(h^2)\) at \(b=b_*\pm h\) can exactly equalize their distorted first readings while their native endpoints differ by order \(h\). The numerical sphere test at \(h=.001\) gave \(\|Q_h-1\|_\infty/h^2<3.43447\) and a channel gap \(>.00199999\). For the independently rerun prolate matching test the silent radius was approximately \(4.80910675391748\); at \(b=7.99\) the first-jet endpoint error was below \(4.23\,10^{-14}\). These numerical comparisons are checks of the analytic results. [Mismatched coating theorem and Arb control tests](prolate-single-channel-mismatched-coatings.md) · [Independent interface matching](confocal-first-born-channel-check.py)

## 3. Finite positive jets can coincide on genuinely triaxial confocal shells in any dimension

This extension uses the established separation on arbitrary centered confocal ellipsoids, \(X_i(r,\omega)=\sqrt{r^2+a_i}\,\omega_i\), with smooth positive levels \(a>b>0\). Their angular operators commute with inversion and preserve real functions; choose a real joint orthonormal eigenbasis \(\Phi_j\) of parity \((-1)^{p_j}\), \(p_j=0,1\). Its complete elliptic angular spectral resolution is valid on distributions. [All-dimensional confocal separation](soft-confocal-ellipsoid-all-k.md)

Put \(s=(n-1)/2\). The radial outgoing solution may be chosen with far coefficient \(e^{-i\pi s/2}i^{-p_j}\) multiplying \(r^{-s}e^{ikr}\), and let \(J_j=\Re O_j\). The coefficients of the radial equation are real and its two infinity waves have positive and negative flux. Stationary phase for the incident projection at the stationary points \(\pm d\), using \(X(r,\omega)=r\omega+O(1/r)\) with all angular derivatives, gives
\[
 [I_d]_j(r)=2(2\pi/k)^s\,i^{p_j}\Phi_j(d)J_j(r).
\]
Both sides solve the same radial ODE and have the same incoming and outgoing asymptotics, hence coincide. Thus for a soft level \(x\), the native far operator in this angular basis is diagonal with eigenvalues equal to one fixed nonzero constant times \(T_j(x)=J_j(x)/O_j(x)\), independently of \(j\). Its smooth kernel makes it compact. It follows that \(T_j(a)\to0,\ T_j(b_*)\to0\) along all high indices. The trace layer \(M_*\), acting after the known metric matching in angular \(L^2\), is compact, since its physical single-layer trace gains one derivative on a smooth wall; the correction from the smooth separated inner boundary is smoothing. Its eigenvalues \(m_j\to0\), and only finitely many vanish since each zero gives a distinct angular component of the compact shell Dirichlet eigenspace.

Write \(O_j=J_j+iY_j\), \(H_j=J_j(a)Y_j(b_*)-Y_j(a)J_j(b_*)\) real. With a positive constant radial Wronskian normalization, the native angular trace coefficient has phase of
\[
  i^{p_j}\Phi_j(d)\frac{H_j}{Y_j(b_*)-iJ_j(b_*)},
\]
and the layer eigenvalue has phase of \(iO_j(a)H_j/[Y_j(b_*)-iJ_j(b_*)]\). Thus the phases of \(m_j\) approach the real line, and those of the nonzero \(g_j\) approach the real line in even parity and the imaginary line in odd parity, **modulo signs**. Each parity contains infinitely many excited indices, because \(\delta_d\pm\delta_{-d}\) cannot have a finite expansion in smooth eigenfunctions.

Fix a real, excited measured channel with a silent positive inner level \(b_*\). For any \(N\), consider the \(N\) complex functionals on real smooth multipliers
\[
 p\longmapsto [p M_*^{\,q}g_*]_{j_0},\qquad 0\le q<N .
\]
They are linearly independent over the reals as \(2N\) real coordinates, including on zero-mean multipliers supported in an arbitrary open wall patch. Otherwise some nonzero polynomial \(P\) of degree \(<N\) gives \(\Re(\Phi_{j_0}P(M_*)g_*)\) constant on that patch, hence everywhere by analyticity. Every \(M_*^q g_*\) is analytic on the wall: given an analytic velocity jump, solve locally the analytic Cauchy problem with zero trace and that jump, subtract this solution on one side of the genuine layer, and use elliptic regularity across the resulting homogeneous interface. Iteration starts with the native trace analytic in the open exterior of the inner wall. The constant is zero by the silent row and the mode calculation. Divide away the real angular factor on its dense nonzero set. If \(c\) is the lowest nonzero coefficient of \(P\), the identity \(\Re(P(m_j)g_j)=0\), divided by \(|m_j|^{\deg_{\min}P}|g_j|\), forces \(\Re c=0\) on an even subsequence and \(\Im c=0\) on an odd subsequence, a contradiction.

Take \(2N\) real controls witnessing this rank. For the measured channel compare every model coefficient of orders \(1,\ldots,N\) at \(b_*\pm h\) for one common multiplier formed from those controls. After division by \(2h\), the coefficient difference extends analytically and evenly through \(h=0\). With unit coating its value there is zero. Differentiating a control at \(h=0\) leaves, up to a nonzero scalar for each row, exactly the functionals above: every control insertion to the right of the leftmost one carries an extra \(m_{j_0}=0\), and the derivative of the external factor is nonzero by the soft radial Wronskian. The real finite-dimensional implicit function theorem supplies a common positive \(Q_h=1+O(h^2)\) for which all \(N\) reported scalar jets match exactly. The actual native endpoints differ by order \(h\). This covers all smooth positive triaxial or repeated-axis confocal levels in every dimension \(n\ge2\), conditional on existence of the indicated interior silent level. The list length is prescribed before choosing the coating; the coating can change with \(h\). A real separated inner Robin law allows the same proof when the chosen root remains simple: replace \(J_b,Y_b\) by their Robin traces, and use compactness of the corresponding native far operator and finite multiplicity of the mixed shell eigenvalue.

**Outcome.** The exact ideal scalar inverse is fully calibrated and has an optimal whole-circle noise modulus. Angular mixing admits physical finite positive-jet collisions across interior silence, even for the same known positive coating at both radii. These examples produce different native columns and impose no ambiguity on the unrestricted one-plane uncoated inverse problem.
