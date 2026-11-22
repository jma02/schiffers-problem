# Eight fixed amplitudes on any open cap determine a small ellipsoid

In three dimensions write the soft solid as \(c+A^{1/2}B\), \(A=A^\top>0\), and prescribe any incident plane direction \(d\). Let \(R^2=\lambda_{\max}(A)\), and fix a bound \(M\) on the ratio of the largest to the smallest semiaxis. There are **eight explicit receiver locations** in any prescribed open cap, fixed simultaneously for all shapes in the class and all \(d\), whose individual scattered magnitudes determine \(A\) whenever \(0<kR<\kappa_{M,\mathrm{cap}}\). Translation is invisible. There is also a six-location result for all sufficiently round ellipsoids, with an elementary receiver design, and a local six-location result near every reference shape on any open cap.

## 1. Angular expansion and its linear term

Center at zero and work first on a normalized compact convex matrix box \(a^2I\le A\le I\), \(a>0\). With \(r=\mathrm{cap}(A^{1/2}B)/(4\pi)\) the argument by uniform differentiated layer inversion in [the twelve-measurement proof](phaseless-ellipsoid-shape-one-wave.md) gives
\[
  \log|F(u,d)|=\log r+k^2\{b(A,d)+u\cdot p(A,d)-u^\top A u/6\}
                          +O_{C^1(A)}(k^4).
  \tag{1}
\]
The remainder is uniform on the compact real wave-direction spheres. The equilibrium measure centered at zero is the affine image of uniform sphere probability, explaining its directional covariance \(A/3\). Every coefficient of odd order in the real log vanishes by conjugation at \(-k\).

Here the static odd vector has the explicit formula
\[
 I_0=\int_0^\infty \frac{ds}{\sqrt{\det(A+sI)}},\quad
 J=\int_0^\infty\frac{(A+sI)^{-1}\,ds}{\sqrt{\det(A+sI)}},\quad
 p=\frac{I_0}{3}J^{-1}d=\frac16(\nabla_A\log r)^{-1}d.
 \tag{2}
\]
Indeed the \(ik\) term of the native layer density has static boundary forcing \(d\cdot y-r\). Its constant part has zero first moment. For the linear part, put \(L=\sqrt{\det A}\,J/2\). The uniform ellipsoid's Newtonian volume potential has interior gradient \(-L y\) in the \(1/(4\pi |x|)\) convention. The surface density \((L^{-1}d)\cdot\nu\) therefore produces the boundary potential \(d\cdot y\), by the divergence theorem. Its first moment is \(|A^{1/2}B|L^{-1}d\). Division by the static mass \(4\pi r=8\pi/I_0\) proves the first equality in (2); differentiation of \(r=2/I_0\) proves the second. This also shows that \(p\) has a finite uniform Lipschitz constant \(L_a\) on the box, in Frobenius norm, independent of \(d\). Only this bound is needed for eight samples. [Ellipsoid potential and depolarization integral](hard-oblique-spheroid-frobenius.md)

## 2. A nearly linear missing angular polynomial

Use any orthonormal coordinates \((x,y,z)\) on the receiver sphere with \(+z\) inside the chosen cap. Choose \(0<z_*<1\) so that the whole latitude \(z=z_*\) is strictly in the cap. Fix \(0<\delta<(1-z_*^2)/4\). On the curve
\[
                  P(x,y,z)=z-z_*+\epsilon(x^2-y^2)=0
\]
put \(X(z)^2=[1-z^2-(z-z_*)/\epsilon]/2\), \(Y(z)^2=[1-z^2+(z-z_*)/\epsilon]/2\), using positive square roots. Use these eight directions:

| Height | Pairs of signs for \((X,Y)\) |
| --- | --- |
| \(z_*\) | \(++,+-,-+,--\) |
| \(z_*+\epsilon\delta\) | \(++,+-,-+\) |
| \(z_*-\epsilon\delta\) | \(++\) |

All points are real, distinct and in the cap for small positive \(\epsilon\). In the nine-dimensional space of polynomials of degree at most two on the unit sphere, their evaluation kernel is precisely \(\mathbb RP\). On the curve every polynomial restricts to the form
\[
 q_2(z)+x q_1(z)+y\widetilde q_1(z)+bxy ,
\]
with subscript denoting maximum degree. This follows by eliminating both \(x^2,y^2\) with the two displayed equations. At the first latitude the four sign evaluations force \(b=0\) and the three other polynomials to vanish there. The three sign pairs on the second latitude make all three vanish there as well. The two linear terms therefore vanish identically. The last sample kills the remaining quadratic, which now has three distinct roots. The eight reduced monomials \(1,z,z^2,x,xz,y,yz,xy\) are themselves admissible sphere polynomials, and these evaluations are an invertible eight-by-eight map on their span. This proves the kernel statement with no irreducibility assumptions.

## 3. Exact positive-frequency separation

Use the first measured log amplitude for size and the seven differences from that log divided by \(k^2\). The resulting map limits in \(C^1\) to \(\log r\) and the corresponding seven differences of \(u\cdot p-u^\top Au/6\). If two parameters \(A,B\) agree in these limiting coordinates, set \(H=A-B\), \(P_0=\operatorname{dev}H\) and \(h=\operatorname{tr}H/3\). Since their capacities agree,
\[
 0=\bar G:H,\qquad
 \bar G=\int_0^1\nabla\log r(B+tH)\,dt>0.
\]
In particular \(|h|=|\bar G:P_0|/\operatorname{tr}\bar G\le\|P_0\|_{\rm op}\) and \(\|H\|_F\le2\|P_0\|_F\). Equal difference measurements mean the angular polynomial of their difference equals a constant at all eight directions. Subtract that constant and apply the kernel statement. Its linear coefficient and its traceless quadratic coefficient give, for some \(t\in\mathbb R\),
\[
       \Delta p=t e_z,\qquad -P_0/6=t\epsilon\,\mathrm{diag}(1,-1,0).
\]
Thus \(|t|\le L_a\|H\|_F\le12\sqrt2 L_a\epsilon |t|\). Choose \(\epsilon>0\) also satisfying \(12\sqrt2 L_a\epsilon<1\). Then \(t=0\) and \(H=0\). The identical computation with \(\bar G=\nabla\log r(A)\) and with \(Dp[H]\) proves injectivity of every differential. The compact limiting map therefore has a uniform positive lower secant constant: away from the diagonal use continuity and injectivity, and near it use uniform continuity and the uniform lower singular value of the differential. This argument is uniform in \(d\) by compactness, because the same receiver directions and uniform Lipschitz bound were used. Equation (1) and convexity preserve that lower secant bound up to a factor of two for sufficiently small positive \(k\). This proves exact discrimination, including arbitrarily close shape parameters.

For unnormalized candidates of aspect ratio at most \(M\), an equal absolute amplitude implies that their outer sizes differ by at most a factor \(4M\) once both electrical sizes are small: the dimensionless leading capacity radius for each is between \(1/M\) and 1. Rescale both by the larger size. They then belong to the single box above with \(a=1/(4M^2)\). The small-frequency threshold and receiver design depend only on this bound and the cap. Absolute calibration is used for the first individually measured magnitude. The nearly coplanar receiver geometry can give a poor conditioning constant as \(\epsilon\) or the aperture shrinks.

One entirely explicit design uses \(\epsilon=a^6/64\). In fact \(I_0\le2/a,\ J\succeq(2/3)I\). Differentiating the integrals and using \(\|(A+sI)^{-1}\|\le(a^2+s)^{-1}\) gives \(|DI_0[H]|\le(\sqrt3/3)a^{-3}\|H\|_F\) and \(\|DJ[H]\|\le(2/5)(1+\sqrt3/2)a^{-5}\|H\|_F\). Formula (2) thus gives \(L_a\le2a^{-6}\), as required for this choice of \(\epsilon\). In a cap of angular radius \(\theta\), take \(\theta'=\min(\theta,\pi/3)\), \(z_*=\cos(\theta'/2)\), and \(\delta=(1-z_*^2)/8\). Then \(z_*-\cos\theta'=(1-z_*)(2z_*+1)\), all three latitudes stay in the cap, and the two squared coordinates at every node are positive. This choice deliberately prioritizes a proof for the whole aspect range over numerical conditioning.

## 4. Six explicit samples near a round ellipsoid

Set \(d=e_3\). At \(A=bI\) one has \(p=bd\), and differentiating (2) gives
\[
       Dp[H]=\tfrac35 H d+\tfrac2{15}\operatorname{tr}(H)d .
\]
For example \(J=(2/3)b^{-3/2}I\) and \(DJ[H]=-(2/5)b^{-5/2}(H+\operatorname{tr}(H)I/2)\). The scale tangent is controlled by the leading capacity derivative. On its traceless kernel the directional derivative is
\[
             g_H(u)=\tfrac35 u^\top H d-u^\top H u/6 .
\]
Use five equally spaced directions on the equator perpendicular to \(d\) and a sixth direction \(+d\). On the pentagon \(g_H\) has real Fourier degrees at most two; its four nonconstant coefficients give \(H_{13},H_{23},H_{11}-H_{22},H_{12}\). Its equatorial mean is \(H_{33}/12\), while \(g_H(d)=(13/30)H_{33}\). Their difference \((7/20)H_{33}\) determines the last traceless coordinate. The six limiting measurements are therefore an isomorphism at a round reference. Uniform \(C^1\) convergence and the same local secant argument give exact injectivity for a neighborhood of the unit sphere and every sufficiently small positive \(k\). The physical result applies to all sizes when the aspect ratio is near one and \(kR\) is small. Otherwise a sequence of equal pairs with aspect ratios tending to one and electrical size tending to zero, normalized by the larger radius, would converge to two balls with equal static amplitude, hence both to the same unit ball. This contradicts the common neighborhood just proved.

At any fixed SPD reference, possibly far from round, six individually selected directions also suffice **locally**, and all may be taken in any prescribed open cap. On \(\ker D\log r\) set \(g_H(u)=u\cdot Dp[H]-u^\top Hu/6\). A \(g_H\) constant on a cap is constant on the sphere by analyticity, so its degree-two traceless harmonic forces \(\operatorname{dev}H=0\); \(D\log r[I]>0\) then forces \(H=0\). Thus the five functions from a basis of that kernel and the constant function are linearly independent on the cap. Select six evaluation points by successive rank increase and use the same finite-dimensional inverse estimate. This last choice can depend on the normalized reference and incidence.

The [deterministic static check](check_eight_ellipsoid_amplitudes.py) at \(z_*=.82,\delta=.06,\epsilon=.04\) gives least reduced sampling singular value \(2.28385842\,10^{-6}\). For the stated round tangent basis the pentagon and forward sample give .1863389981. Differentiating the integral formula by a numerical central difference agreed with its spherical derivative within \(6.15\,10^{-12}\). These checks illustrate the cost of the narrow latitude spacing; they do not set a quantitative physical frequency threshold.

## 5. The same eight complex samples recover an unbounded center

The three equally spaced heights in §2 permit an exact vertical period \(2\pi/(k\epsilon\delta)\) whenever \(d_z=z_*\). An explicit refinement preserves the entire amplitude theorem and encodes every translation, simultaneously for all incidences \(d\). Use the \(4,3,1\) sign pattern of §2. Pick an integer \(H\ge2\) with \(1/H<(1-\cos\theta)/2\), for a cap of angular radius \(\theta\). Choose any odd integer \(K\ge\max(17,128a^{-6})\), with \(a=1/(4M^2)\), and define
\[
 z_0=1-1/H,\quad b=(1-z_0^2)/2,\quad t=1/(HK),\quad
 z_1=z_0+t,\quad z_2=z_0-\sqrt2\,t,\quad
 L=(1-z_1^2)/b,\quad
 \epsilon=\frac{t}{b(L-1)} .
\]
All nodes still lie on \(z-z_0+\epsilon(x^2-y^2)=0\) with positive squared horizontal coordinates. Indeed \(t/b\le4/(3K)\), \(L=2-(2z_0+t)t/b\ge2-8/(3K)\), and \(\epsilon<2/K\le a^6/64\). At \(z_2\), the smaller horizontal squared coordinate is \([1-z_2^2-\sqrt2 t/\epsilon]/2>0\) since \(0<z_2<z_0\), \(t/\epsilon=b(L-1)<b\). All three heights exceed \(\cos\theta\), by the stated margin. The proof of the amplitude gap needs just the three distinct heights, the signs, and the upper bound on \(\epsilon\).

Denote the two horizontal coordinate magnitudes by \(X_i,Y_i\) at each height. On the first ring \(X_0=Y_0=\sqrt b\), and on the second ring
\[
   (X_1/X_0)^2=1/2,\qquad (Y_1/Y_0)^2=L-1/2 .
\]
The positive rational \(L=2[H^2 K^2-((H-1)K+1)^2]/[K^2(2H-1)]\) has odd reduced denominator. Therefore \(L-1/2\) has exactly one factor of 2 in its reduced denominator and is not a rational square. Both horizontal ratios and the vertical baseline ratio \(\sqrt2\) are quadratic irrationals.

Recover \(A\) from the amplitudes and divide each complex value by the corresponding nonzero centered prediction. The result is \(e^{ik(d-u_j)\cdot c}\). For two centers differing by \(h\), let \(v=kh/(2\pi)\) and \(s=\max_j\mathrm{dist}((d-u_j)\cdot v,\mathbb Z)\). Differences of readings at the first ring give \(2X_0 v_x,2Y_0v_y\) within \(2s\) of integers; two differences at the second ring do the same for \(2X_1 v_x,2Y_1v_y\). Accordingly \(s=0\) forces \(v_x=v_y=0\) by the two irrational ratios. Comparing any one reading at each of the three heights then forces \(tv_z\) and \(\sqrt2 tv_z\) integral, so \(v_z=0\).

There is also a global phase bound with computable positive constant \(c_*\) depending only on the design:
\[
 \max_j\left|e^{ik(d-u_j)\cdot h}-1\right|
       \ \ge\ c_*\,\min\{k|h|,(1+k|h|)^{-1}\}.
 \tag{3}
\]
Every fixed positive quadratic irrational \(\alpha\) above satisfies \(|m\alpha-n|\ge c_\alpha/(1+|m|)\) for \(m\ne0,\ n\in\mathbb Z\). For \(\alpha=\sqrt{P/Q}\) in lowest terms, when \(|m\alpha-n|<1\) this follows from \(|P m^2-Q n^2|\ge1\) and \(|m\alpha+n|\le2\alpha|m|+1\). For the first coordinate let \(m,n\) be the nearest integers to \(2X_0v_x,2X_1v_x\). They give \(|m(X_1/X_0)-n|\le2s(1+X_1/X_0)\) and \(|m|\le2X_0|v|+1\). Thus either \(s\ge c/(1+|v|)\) or \(m=0\) and \(|v_x|\le s/X_0\). The second coordinate gives the same alternative for \(v_y\). In the remaining case their contributions to any difference between two chosen ring points are \(O(s)\). Hence \(tv_z,\sqrt2 tv_z\) are within \(C s\) of integers. The same quadratic estimate gives \(s\ge c'/(1+|v|)\) or \(|v_z|\le C's/t\). The inequality \(|e^{2\pi i w}-1|\ge4\,\mathrm{dist}(w,\mathbb Z)\) proves (3). On a prescribed search ball of physical radius \(B\), calibrated phase error below a design multiple of \((1+2kB)^{-1}\) forces center error at most a design multiple of the phase error divided by \(k\). Calibration here means that the centered shape phases have been accounted for. The estimate allows very close phase recurrences at large distances.

If only a tiny perturbation of the literal original three latitudes is desired, the following alternative preserves an arbitrary strict cap and secant margin. Choose rational first and second heights close to their given values, put \(b=(1-z_0^2)/2,\ L=(1-z_1^2)/b\), and choose a positive rational \(\gamma=n/q\) as close as needed to the original \(X_1^2/b\). Take \(q\) prime not dividing the denominator of \(L\), and \(q\nmid n\). Then \(\gamma\) and \(L-\gamma\) both have a factor \(q\) of multiplicity one in their reduced denominators. Use \(X_1^2=b\gamma,\ Y_1^2=b(L-\gamma)\), and \(\epsilon=(z_1-z_0)/[b(L-2\gamma)]\). It is as close as required to the original positive coefficient. Take \(z_2=z_0-\beta(z_1-z_0)\) with \(\beta=1+\sqrt2/j\) arbitrarily close to 1. Real coordinates, the aperture margin and the strict static secant condition all persist. The same proof gives (3), using the integer quadratic of \(\beta\) for the final Diophantine estimate.

## 6. An arbitrarily small perturbation of five or more general receivers

The near-round six-sample design of §4, or any other receiver design with a stable shape secant bound and at least five point readings, can also incorporate center recovery. Choose the first four unit vectors arbitrarily near their original values with rational coordinates and affine independence. Such choices are dense by rational stereographic parametrization, since any three chosen points' plane cuts out a proper circle. The three difference rows give an invertible rational matrix \(B\). Choose the fifth vector as a rational orthogonal rotation of
\[
 u(\xi)=(2\xi,\,2\xi^2,\,1-\xi^2-\xi^4)/(1+\xi^2+\xi^4),
 \qquad \xi=(1+\sqrt[4]2)/m .
\]
For large integer \(m\) this approaches the rotated north pole. Rational rotations can put that pole in any prescribed open patch: rational sphere points are dense, and a Householder reflection from the pole to any such rational point has rational entries (a second rational reflection fixing the pole corrects the determinant). Thus the perturbation can be kept inside any given open measurement aperture and within any stable shape neighborhood.

The four scalars \(1,u_x,u_y,u_z\) are linearly independent over the rationals. Clearing the displayed denominator converts a rational dependence into a polynomial of degree at most four having no cubic term. The irreducible quartic \((m\xi-1)^4-2\) has nonzero cubic coefficient, so the resulting polynomial must be zero identically. Its constant, linear, quadratic and quartic coefficients force all four rational coefficients to vanish. Rational rotations preserve this independence. Let \(u_5\) be the rotated fifth direction and \(u_1\) the first rational one. Exact equality of all phase differences would force \(Bv\in\mathbb Z^3\), so \(v\in\mathbb Q^3\); \((u_5-u_1)\cdot v\in\mathbb Z\) then forces \(v=0\).

With phase discrepancy \(s\) as in §5, choose the nearest integer vector \(n\) to \(Bv\); then \(v=B^{-1}n+O_B(s)\). If \(n\ne0\), the nonzero real algebraic number \((u_5-u_1)\cdot B^{-1}n-\ell\), with nearest integer \(\ell\), lies in \(\mathbb Q(\sqrt[4]2)\). One fixed integer clears its algebraic denominators for all \(n,\ell\). Each of its three other conjugates is \(O(1+|n|)\), so the absolute field norm of the cleared algebraic integer, a positive integer in modulus, bounds the displayed quantity below by \(c/(1+|n|)^3\). Its upper bound from phase comparisons is \(O(s)\). If \(n=0\), then \(|v|\le C s\). Consequently the general perturbed design has a phase inequality of the form (3) with inverse-cubic instead of inverse-linear decay. The near-round shape secant bound persists for a sufficiently small perturbation by uniform \(C^1(A)\) continuity. The design and its constants can be rotated with the incidence.

**What worked.** Eight fixed ordinary magnitudes on any open cap leave exactly one missing degree-two angular polynomial. Its large linear-to-quadratic coefficient ratio rules out every physical equal-capacity secant. Six suffice near any specified shape; for all sufficiently round shapes one explicit regular pentagon and the forward receiver work. Three explicitly incommensurate baselines allow the same eight complex readings to locate an arbitrary center, and an algebraic perturbation also supplies center recovery for the six-reading designs. **What remains.** This proof does not settle whether six or seven fixed magnitudes determine the entire bounded-aspect class. Neither smallness threshold nor the inverse conditioning constants have been numerically optimized.
