# One plane wave determines every planar sound-soft ellipse against arbitrary rivals

Let the true obstacle be a nondegenerate planar ellipse. For any incident direction and any positive wavenumber, its full complex far field for that one traveling plane wave distinguishes it from all other bounded admissible sound-soft obstacles with connected exterior. The rival may have disconnected or nonanalytic boundary. There is no size or eccentricity bound. A circular true ellipse is covered by [the disk proof](soft-disk-angular-fibers.md).

## Experiment 1. Obtain the exact factorial left after angular continuation

Align and center the noncircular ellipse, let its foci be \((\pm f,0)\), and write its boundary as \(\rho=a>0\) in elliptic coordinates. For real \(\theta\) put \(e_\theta=(\cos\theta,\sin\theta)\) and write

\[
 X(\rho,\theta)=R e_\theta+\frac{f^2}{4R}e_{-\theta},
 \qquad R=\frac f2 e^\rho,\qquad
 L=-\partial_\theta^2+2q\cos2\theta,\quad q=k^2f^2/4.
\]

Separation gives the radial equation \(h''=(\lambda-2q\cosh2\rho)h\) for any eigenfunction \(L\phi=\lambda\phi\). Choose a real orthonormal basis of periodic eigenfunctions with eigenvalues \(\lambda_n=n^2+O_q(1)\), counting at most a fixed number of functions per degree. This labeling follows from min–max comparison with the circle Laplacian. For a unit incidence of angle \(\delta\), the soft scattered Dirichlet datum \(g=-\exp(ikd\cdot X(a,\theta))\) has coefficients and the angular functions have bounds

\[
 |(g,\phi_n)|\le C^{n+1}/n!,\qquad
 |\phi_n(\theta+iy)|\le C^{n+1}\exp(n|y|+C e^{|y|}).
\]

The [Mathieu coefficient proof](mathieu-factorial.md) derives both estimates by spectral compression. Briefly, multiplication by the potential shifts angular Fourier frequencies by two. Compressing the eigenvalue equation to \(|j|\le n-2s\) gives norm bound \(C^s/(n^ss!)\) there for \(0\le 2s\le n\). The ordinary Fourier coefficients of \(g\) are bounded by \(D^{|j|+1}/|j|!\) by expanding its two exponential Laurent factors. In their scalar product the factorial ratios are absorbed since \(n^s/s!\le e^n\). For complex angular growth one can also propagate the ODE vertically with the state \((\phi,\partial_y\phi/H)\), \(H=n+C+Ce^{|y|}\). In either vertical direction the energy norm grows at logarithmic rate at most \(H\), since \(|\lambda-2q\cos2\theta|\le H^2\) on each horizontal line and \(H\) increases along the path. The real initial norms are polynomial in \(n+1\) by the eigenvalue equation. Integration gives the stated bound.

**What worked.** Separation preserves enough decay to sum over complex angles of arbitrary magnitude. Bounds on each fixed angular strip alone lose the growth information needed in the next experiment.

## Experiment 2. Control the outgoing wave for complex radius uniformly in the angular degree

Let the outgoing field with elliptic boundary datum \(\phi_n\) on the true ellipse be \(w_n(\rho,\theta)=h_n(\rho)\phi_n(\theta)\), \(h_n(a)=1\). The outgoing problem is diagonal in this angular basis, by projection, radiation, and uniqueness as in [the elliptic-coordinate proof](phase-ellipses.md). The Dirichlet-to-Neumann operator on the fixed ellipse bounds the physical \(H^{-1/2}\) Neumann data by the \(H^{1/2}\) norm of \(\phi_n\), hence by a polynomial in \(n+1\). The corresponding scalar \(h'_n(a)\) is polynomially bounded as well, by pairing with \(\phi_n\) using the elliptic metric factor. The entire radial ODE then gives \(|h_n(\rho)|\le C_K^{n+1}\) on any compact set \(K\) of the complex \(\rho\)-plane. Indeed the first-order system for \((h_n,h'_n/(n+1))\) has norm \(O_K(n+1)\) on a compact convex neighborhood containing \(K\) and \(a\).

On a fixed far sector \(|\arg R|\le\pi/4,\quad |R|\ge R_0\), the much better uniform estimate

\[
 |R^{1/2}e^{-ikR}h_n(\rho)|\le C(n+1)^M
 \tag{1}
\]

comes directly from the physical Green representation. Hold \(\theta\) real. In the complex observation point \(X=R e_\theta+(f^2/(4R))e_{-\theta}\), each analytically continued compact-source distance satisfies, using the bilinear Euclidean square,

\[
 \sqrt{(X-y)\cdot(X-y)}=R-e_\theta\cdot y+O(1/R)
\]

uniformly for real \(\theta\) and source points \(y\) on the fixed ellipse, with the analytic branch from positive \(R\). The corresponding normalized outgoing Hankel kernel and its fixed number of source derivatives are bounded there. This follows from the fixed-order sector asymptotics with the leading \(e^{ikR}/\sqrt R\) extracted, also after differentiating the distance. The single and double layers with the preceding boundary norm bounds are therefore at most \(C(n+1)^M\) after this normalization. On real radii their sum agrees with \(w_n\). Analytic continuation gives the same formula in the sector, and projection onto the normalized real \(\phi_n\) in \(\theta\) proves (1). [Hankel asymptotics](https://dlmf.nist.gov/10.17) · [Modified Mathieu equation](https://dlmf.nist.gov/28.20)

Set \(b=\cos(\theta-\delta)\). Over each complex \(b\), \(w=e^{i(\theta-\delta)}\) has two reciprocal values with \(W=\max(|w|,|w|^{-1})\le2(1+|b|)\). The compact radial and angular estimates, multiplied by the factorial bound for \(g_n\), give a normally convergent scattered field expansion on \(\mathbb C_\rho\times\mathbb C_w^*\). Its growth on compact \(\rho\)-sets is bounded by \(\exp(C_K(1+|b|))\). On the far strip the stronger (1) gives

\[
 |R^{1/2} e^{-ikR} w^{\rm sc}(\rho,w)|\le C\exp(C(1+|b|))
 \tag{2}
\]

on both angular sheets. The conjugate-reflected physical field uses \((\rho,w)\mapsto(\bar\rho,1/\bar w)\), and obeys the corresponding estimate with \(e^{ikR}\). The total field represents the physical solution on the real exterior of the true ellipse and gives its analytic continuation to the entire real elliptic cylinder.

**What worked.** Estimating one separated outgoing solution via its compact physical Cauchy data avoids an order-uniform asymptotic lower bound for radial Mathieu functions. The normalized kernel only needs real angular observation points, although the radii are complex.

## Experiment 3. Exclude every second common-zero curve

Let \(U_+,U_-\) be the total field and its conjugate reflection. Form an entire function \(H_+(\rho,b)\) by taking the product of \(e^{-ikR}U_+\) over the two angular sheets. The symmetric product descends holomorphically through \(b=\pm1\). Form \(H_-\) in the same way using \(e^{ikR}U_-\). At any common zero there is one vanishing factor for each sign, possibly on different sheets. Put \(x=\Re\rho\), \(F=kR(b-1)\). The exact incident contribution in the outgoing factor is

\[
 \exp\!\left(iF+ik\frac{f^2}{4R}\cos(\theta+\delta)\right).
\]

The second cosine is bounded by \(C(1+|b|)\) on either sheet. On the far strip (2) and its reflected estimate consequently imply at all common zeros

\[
 e^{|\Im F|}\le C e^{-x/2}\exp(C(1+|b|)),\quad
 |b-1|\ge c x,\quad
 |\Im F|/|F|\le C e^{-x}.
 \tag{3}
\]

At \(b=1\) both angular roots equal one, the incident correction is \(O(1/R)\) in the phase, and \(H_+(\rho,1)=1+O(e^{-x/2})\). Thus its zeros in \(\rho\) are discrete. On the far strip the count of zeros of \(H_+\) in \(|b-1|\le T\), with multiplicity, is at most \(C e^x T\) for \(T\ge1\), by the normalized value at 1, the estimate on the scattered term, and Jensen on the disk of radius \(2T\).

These are exactly the hypotheses proved sufficient in [the angular-fiber trace proof](soft-disk-angular-fibers.md) and [the trace audit](even-soft-trace-audit.md). For clarity, if a common-zero component \(C\) projects nonconstantly to \(\rho\), its fiber moments \(\sum_C(b-1)^{-j}\), \(j\ge2\), are holomorphic away from the discrete zero set of the anchor. The local trace proof uses the exponential-type bound on compact \(\rho\)-sets and counts intersection multiplicities on the reduced component. In the far strip the trace \(T(\rho)=\sum_C F^{-2}\) has modulus \(O(e^{-x}/x)\). All its summands have argument of magnitude \(O(e^{-x})\) by (3). Unless the trace vanishes identically it has positive real part and a branch of its logarithm with \(|\Im\log T|=O(e^{-x})\). Interior harmonic derivative estimates give \(|\partial_x\log|T(x)||=O(e^{-x})\), contradicting decay to zero. Hence these fibers are empty. All even moments vanish there and therefore everywhere off the discrete anchor zeros. For each such fiber the meromorphic sum \(\sum_C((b-1)^2-z)^{-1}\) has those moments as Taylor coefficients and a negative integer residue at every possible pole. Thus these fibers are all empty, contradicting nonconstant projection. Every one-dimensional component has constant \(\rho\).

On any compact real chart, the common-zero set has locally finitely many analytic germs. If there is a real wall arc in it, its \(\rho\) must consequently be locally constant. A nontrivial wall arc at constant real \(\rho_*\) reaches an interval of angular parameters and forces a zero trace around that entire level by analyticity. This statement also handles a subarc on the focal segment, where \(\rho_*=0\), away from its endpoints.

**What worked.** The additional incident phase contributed by the focal distance is bounded by \(C(1+|b|)/|R|\). This preserves the cone estimate for every angular fiber, including complex angles of unbounded size.

## Experiment 4. Lift the rival and compare confocal levels

The real elliptic cylinder maps to the physical plane by \(z=f\cosh(\rho+i\theta)\), a two-sheeted covering away from the two foci. Pick any rival wall point distinct from the foci. In its connected exterior one may reach the outer side of a small boundary chart from infinity by a path missing both foci. Continue the observed true field along this path starting on the physical sheet. The continued field equals the rival's physical field by uniqueness of analytic continuation. In the chart it is zero at the rival's wall and analytic on a neighborhood of it; the conjugate field shares this zero trace. Which sheet the path selects can depend on the path. The preceding argument applies on either sheet. Hence each small wall arc away from the foci is part of a full zero level for some real \(\rho_*\).

The only full real zero level of the continued true total field is \(\rho=a\). If \(\rho_*\ne a\), each total radial coefficient \(u_n\) vanishes at both levels. Integration of its ODE between them gives

\[
 \int\big(|u_n'|^2+(\lambda_n-2q\cosh 2\rho)|u_n|^2\big)\,d\rho=0.
\]

For all sufficiently large degrees, \(u_n\) is therefore identically zero, including on the physical exterior. This would put \(U(\rho,\cdot)\) in one fixed finite-dimensional angular space at all positive radii. As real \(R\to\infty\), the physical incident trace has constant \(L^2(d\theta)\) norm and converges weakly to zero. Indeed its phase differs uniformly by \(O(1/R)\) from \(kR\cos(\theta-\delta)\); the latter oscillatory integral tends to zero against smooth angular tests by separating small neighborhoods of the two stationary points and integrating by parts on the complement, then by density against every \(L^2\) test. The outgoing trace converges uniformly to zero. The total trace consequently converges weakly to zero but keeps a strictly positive limiting norm, impossible in a fixed finite-dimensional space.

Every smooth wall point distinct from the foci thus belongs to the true physical ellipse. These points are dense, so closure gives the same conclusion at all wall points. A compact boundary component in that ellipse is open and closed there by equal dimension. Boundedness and the usual one-sided boundary condition identify the entire rival with the true solid ellipse.

**What worked.** Path lifting in the rival exterior accommodates disconnected rivals and crossings of the focal segment. The real-radial shell identity rules out all other levels on both sheets, without requiring the rival itself to be analytic. **Remaining case.** A general smooth planar obstacle need not admit separated angular coordinates or an expansion with the required factorial decay.
