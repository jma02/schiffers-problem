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

**What worked.** Eight fixed ordinary magnitudes on any open cap leave exactly one missing degree-two angular polynomial. Its large linear-to-quadratic coefficient ratio rules out every physical equal-capacity secant. Six suffice near any specified shape; for all sufficiently round shapes one explicit regular pentagon and the forward receiver work. **What remains.** This proof does not settle whether six or seven fixed magnitudes determine the entire bounded-aspect class. Neither smallness threshold nor the inverse conditioning constants have been numerically optimized.
