# Three fixed positive angular receivers distinguish nested obstacles at unknown positions

Fix \(k>0\), one incident direction \(d\), and the three-dimensional convention \(u^s=e^{ikr}F(\omega,d)/r+O(r^{-2})\). Use three real smooth weights on the whole sphere,

\[
 w_j(\omega)=(2+\omega_j)/3,\quad j=1,2,3,\qquad d\sigma=d\omega/(4\pi).
\]

Each weight lies in \([1/3,1]\). Use the same weights for every position, obstacle shape and incident direction. For nested smooth sound-soft solids \(K\Subset D^\circ\subset B_R(c)\), each with connected exterior, set \(G_c=F_K-F_D\), \(Q=(\operatorname{cap}(D)-\operatorname{cap}(K))/(4\pi)\), and \(r=k|c|\). If \(kR\le1/400\), then

\[
 \max_{1\le j\le3}\left|\int_{S^2}w_j(\omega)G_c(\omega)\,d\sigma\right|
       \ \ge\ \frac{Q}{16\max(1,r)}.
 \tag{1}
\]

If \(kR\le1/1000\), the right side can be strengthened to
\(\max(Q,\|G_c\|_\infty)/(10\max(1,r))\). There is no prior on the star-shapedness of the obstacles, their relative volume or their boundary curvature. The position \(c\) enters the guarantee but need not be known to make the measurements.

For the explicit eccentric triaxial pair in the [single adaptive receiver experiment](nested-nonnegative-phase-receivers.md), (1) holds at the larger fixed scale \(kR=1/100\). In that example its right side is at least \(19R/(960\max(1,r))\). Two placement-independent smooth **real** angular weights cannot give this asymptotic order, even for this one pair. The data from each angular receiver are complex. Only one incident plane is used.

## 1. Angular variation of the discrepancy, relative to its own signal

Move the enclosing ball to the origin and denote its centered discrepancy by \(G\). Translation then multiplies \(G(\omega)\) by \(e^{ik(d-\omega)\cdot c}\). Put \(x=kR\). In \(B_{3R}\setminus J\) let \(H_J\) be the positive solution of the Helmholtz equation with zero trace on \(J\) and with the exterior static total field \(h_J=1-p_J\) on \(\partial B_{3R}\). The equilibrium potential satisfies \(0\le p_J\le1/3\) there. The Dirichlet maximum principle on this guard applies since \(k^2<\lambda_1(B_{3R})\), and gives \(H_J\ge h_J\). Define

\[
  P=\frac1{4\pi}\int_{\partial D}H_K\,\partial_\nu H_D\,dS \ \ge\ Q.
\]

For a complex angular function, the derivative norm throughout is the supremum of \(|dG(v)|\) over real unit tangent vectors. The inequality for \(P\) follows by the static reciprocal capacity identity and normal comparison at the Dirichlet boundary. The ordered-capacity proof gives, for every real plane wave direction \(e\),

\[
  |U_J^e-H_J|\le E H_J,\qquad
  |q_D^e-\partial_\nu H_D|\le E\,\partial_\nu H_D,\qquad
  E=x\left(6+\frac{1+3x}{1-3x}\right).
\]

Here \(q_D^e=\partial_\nu U_D^e\) and normals point into the fluid. These follow first on the reporting sphere and then for all real phase projections by the positive Dirichlet comparison. Recall also the screened exterior comparison: the outgoing solution with trace \(g\) on \(D\) has modulus at most \(C_0\|g\|_\infty\) on the reporting sphere, \(C_0=(1/3+x)/(1-3x)\). [Ordered capacity proof](../scratchpad/one-angle-ordered-capacity-gap.md)

For two reciprocal incident planes \(e^{-ik\omega\cdot y}\), \(e^{-ik\omega'\cdot y}\), let \(a=|\omega-\omega'|\), the Euclidean chord. The modulus of their difference is at most \(3xa\) on the reporting sphere and \(xa\) on the material. The reciprocal *total field* difference is their incident difference plus the outgoing solution with minus the incident difference as its wall trace. Its modulus on the sphere is at most \((3+C_0)xa\). Dividing by \(h_D\ge2/3\) and comparing all real phase projections in the guard gives

\[
 |q_D^{-\omega}-q_D^{-\omega'}|\le L a\,\partial_\nu H_D,
      \qquad L=\tfrac32(3+C_0)x .
\]

Use the exact nested formula \(G(\omega)=(4\pi)^{-1}\int_{\partial D}U_K^d q_D^{-\omega}\,dS\). Products of the two unit-centered radius-\(E\) disks give

\[
 |G(d)|\ge(1-E)^2P,\qquad
 \|G\|_\infty\le(1+E)^2P,\qquad
 |G(\omega)-G(\omega')|\le bP|\omega-\omega'|,\quad b=(1+E)L .
 \tag{2}
\]

For the first inequality, \(\Re(z_1z_2)\ge(1-E)^2\) when \(|z_i-1|\le E\le1/2\); integrate with the positive weights defining \(P\). One quick verification minimizes \(\Re z_1-E|z_1|\) over the first disk at \(z_1=1-E\). In particular \(Z=G-G(d)\) has \(\|Z\|_\infty\le2bP\) and \(\|\nabla_S Z\|_\infty\le bP\). This comparison uses the positive *dynamic* weights on both sides of the nested identity. It requires no relative upper bound on \(P/Q\) for an arbitrarily thin or convoluted buried shell.

## 2. Calculate the three readings at every translation

Drop their common unit incident phase. At \(r>0\) write \(v=c/|c|\). For a constant angular pattern, the outputs are

\[
 \int w_j(\omega)e^{-irv\cdot\omega}\,d\sigma
   =\frac{2j_0(r)+i v_j j_0'(r)}3,\qquad j_0(r)=\frac{\sin r}{r}.
\]

For \(r\ge1\) put \(A=\max(2|\sin r|,|\cos r-\sin r/r|/\sqrt3)\). One coordinate satisfies \(|v_j|\ge1/\sqrt3\); the real and imaginary contributions in that reading are orthogonal. Also \(|\cos r|\le(\sqrt3+1/2)A\), so
\(1\le[1/4+(\sqrt3+1/2)^2]A^2<(7A/3)^2\). The largest constant-pattern reading is thus at least \(1/(7r)\). For \(0\le r\le1\) its real part is at least \(5/9\), by \(j_0(r)\ge5/6\).

For any smooth amplitude \(a(\omega)\), averaging over the latitude \(t=v\cdot\omega\) and integrating by parts once gives

\[
 \left|\int a(\omega)e^{-irv\cdot\omega}\,d\sigma\right|
 \le \frac{\|a\|_\infty+(\pi/2)\|\nabla_S a\|_\infty}{r}.
\]

Indeed the derivative of its longitude mean has absolute value at most \(\|\nabla_S a\|_\infty/\sqrt{1-t^2}\), integrable up to both poles. Apply this to \(a=w_j Z\). At \(r\ge1\) the error relative to the constant \(G(d)\) is at most \((2+5\pi/6)bP/r\). At \(r\le1\) its absolute value is at most \(2bP\). Consequently the respective lower factors multiplying \(P/\max(1,r)\) are

\[
 (1-E)^2/7-(2+5\pi/6)b,\qquad 5(1-E)^2/9-2b .
\]

At \(x\le1/400\) both exceed \(1/16\); at \(x\le1/1000\) both exceed \((1+E)^2/10\). All the adverse terms are increasing in \(x\). This proves the asserted constants.

The bounds can be checked with rational arithmetic using \(\pi<22/7\). [Rational scalar checks](nested_nonnegative_receiver_check.py)

For the specific \(1/20\) homothetic triaxial ellipsoids at \(x=1/100\) with relative offset between \(R/8\) and \(R/6\), the exact separate-layer formula gives the sharper chord bound

\[
 |G(\omega)-G(\omega')|\le |\omega-\omega'|\,x M(x)
              \frac{\operatorname{cap}(D)+\operatorname{cap}(K)}
                        {\operatorname{cap}(D)-\operatorname{cap}(K)} Q
 \le .0115|\omega-\omega'|Q .
\]

Here \(|q_J^d|\le M(x)\partial_\nu h_J\) holds for each star-shaped ellipsoid, with
\(M(x)=\sqrt{(1+20x^2)^2+(7.36x)^2}/(1-8x^2/3)<1.01\) at this \(x\), and the capacity ratio in the middle is \(21/19\). In the layer representation the far-field test is \(e^{-ik\omega\cdot y}\), and every \(y\) on either centered wall has \(|y|\le R\), giving the chord estimate directly. Also \(|G(d)|\ge.86Q\) by the capacity lower bound. The high-\(r\) coefficient is now at least \(.86/7-(2+5\pi/6).0115>1/16\), and the low-\(r\) coefficient is larger. [Star-shaped conormal bound](../scratchpad/capacity-gap-one-star.md)

## 3. Two fixed real weights necessarily lose the leading power

Let \(G\) be the centered discrepancy of the specified pair, or any smooth angular pattern without zeros on \(S^2\). Given any two smooth real weights \(p_1,p_2\), the continuous map
\(v\mapsto(p_1(v)|G(v)|,p_2(v)|G(v)|)\) from \(S^2\) to \(\mathbb R^2\) agrees at some antipodal pair by Borsuk–Ulam. One elementary proof normalizes the hypothetical nonzero difference of the map at \(v\) and \(-v\) to an odd map \(S^2\to S^1\). Its restriction to the equator has odd winding, even though it extends over the hemisphere, a contradiction.

Fix such a \(v\). Stationary phase at \(v,-v\) gives the leading pair

\[
 i\,e^{-ir}p_j(v)G(v)-i\,e^{ir}p_j(-v)G(-v)
\]

for \(2r\) times the \(j\)-th sphere-averaged reading after removing the common incident phase, up to \(O(1/r)\). At every \(j\) where the product is nonzero its two coefficients have exactly the same modulus. Their phase ratio is the same for both receivers, because the weights are real and the antipodal weights at each \(j\) have the same sign. For any zero weight at \(v\) its opposite is also zero. Thus one sequence of increasing positive radii cancels both leading pairs. The two actual readings are \(O(r^{-2})\) there. In particular no two fixed smooth real weights can give a positive constant times \(1/\max(1,r)\) uniformly for this pair, even when the complex values from both are retained. The argument concerns smooth angular averages; point evaluations have different translation behavior.

## 4. The number of fixed real receivers in other dimensions

Let \(n\ge3,\ m=n-1\). Fix \(n\) weights \(w_j=(2+\omega_j)/3\), and let \(\sigma\) be normalized angular measure. There are positive constants \(x_n,b_n\), depending only on \(n\), such that every strictly nested admissible soft pair in a ball of electrical radius \(kR\le x_n\) satisfies

\[
 \max_j\left|\int w_j G_c\,d\sigma\right|
 \ge \frac{b_n}{(1+k|c|)^{m/2}}
   \max\!\left(\|G_c\|_\infty,\ |g_{n,k}|
      [\operatorname{cap}(D)-\operatorname{cap}(K)]\right).
\]

Here \(g_{n,k}\) is the far-field coefficient of the outgoing fundamental solution. All obstacle and receiver sampling directions use the same original plane illumination. The coefficient and electrical-radius threshold in this section are dimension dependent. The companion proves the corresponding two-receiver result in the plane, where the constant spherical mode requires logarithmic normalization. [All dimensions, including the planar comparison](dimension-many-positive-receivers.md)

Scale the centered enclosing ball to radius one. On the sphere of radius four use the outgoing Dirichlet-to-Neumann form. At zero frequency its real form is uniformly coercive on every reporting-ball Dirichlet subspace: gradients plus the positive static spherical boundary form control the \(H^1\) norm of the zero extensions. The perturbation of the form has norm \(O_n(x)\), \(x=kR\). The native total field therefore differs in \(H^1\) by \(O_n(x)\) from its static solution \(h_J=1-p_J\); on the free interior report of radius three the difference has sup norm \(O_n(x)\) by interior elliptic regularity. Every angular derivative of positive order \(|\alpha|\le m+2\) of the incident trace and radial derivative on the radius-four sphere is \(O_{n,\alpha}(x)\) in the fixed Sobolev norms. The variational operator is independent of the incidence direction, so the angular derivatives of the native total field itself have the same bounds on the radius-three reporting sphere, uniformly in the obstacle. These statements can be taken in any finite collection of fixed angular coordinate charts. [Uniform fixed-sphere form in Newtonian dimensions](../scratchpad/one-angle-ordered-capacity-all-dimensions.md)

On that inner report \(h_J\ge1-3^{2-n}\). Comparison to the positive Helmholtz lift \(H_J\) of \(h_J\) gives the same relative \(O_n(x)\) closeness of the native field and conormal to \(H_J,\partial_\nu H_J\). For each positive angular derivative it gives a bound \(O_{n,\alpha}(x)\partial_\nu H_J\) on the conormal. Use the centered reciprocal identity in Section 1 with coefficient \(g_{n,k}\) in place of \(1/(4\pi)\), and put \(P=|g_{n,k}|\int_{\partial D} H_K\partial_\nu H_D\). Thus
\[
 \|G-G(d)\|_{C^{m+2}(S^{n-1})}\le C_n xP,\qquad
 |G(d)|\ge (1-C_n x)P,\qquad
 \|G\|_\infty\le(1+C_n x)P,
\]
and \(P\) bounds the stated capacity signal from below.

The constant-amplitude angular Fourier transform \(f_n(r)=\int e^{-irv\cdot\omega}d\sigma(\omega)\) is real, radial, and has \(f_n(0)=1\). Its equation is \(f_n''+m f_n'/r+f_n=0\). Thus \(f_n,f_n'\) have no common zero for \(r>0\), and their stationary-phase leading terms at large \(r\) are nonzero cosine and sine terms in quadrature. Consequently
\[
 (1+r)^{m/2}\max(|f_n(r)|,|f_n'(r)|)\ge a_n>0 .
\]
At least one \(|v_j|\ge1/\sqrt n\). The constant-amplitude readings \((2f_n+i v_j f_n')G(d)/3\) therefore have maximum at least \(a_n |G(d)|/(3\sqrt n(1+r)^{m/2})\). For the residual angular amplitude, the uniform sphere oscillatory integral estimate bounds each reading by \(C_n\|G-G(d)\|_{C^{m+2}}/(1+r)^{m/2}\). For clarity, localize to caps at the two stationary points and a nonstationary region using rotated fixed cutoffs. On a stationary cap a fixed Morse chart gives a quadratic phase. The Fourier inversion and explicit Fresnel formula for this phase bound the integral by \(C_nr^{-m/2}\|\widehat a\|_1\le C_nr^{-m/2}\|a\|_{C^{m+2}}\) for the localized amplitude \(a\); away from the caps integrate by parts \(m+1\) times. Small \(r\) uses the absolute integral. Taking \(x_n\) sufficiently small leaves a strict positive fraction of the constant signal, as claimed.

With only \(n-1\) fixed smooth real weights, Borsuk–Ulam on \(S^{n-1}\to\mathbb R^{n-1}\) gives the same balanced antipodal pair as in Section 3. The two stationary contributions there differ only by one common phase for all the receivers, so a sequence of radii cancels all their leading terms. Their actual complex readings are \(O(r^{-m/2-1})\). This applies even to a single nonvanishing centered discrepancy such as the small nested ellipsoids. Thus \(n\) is the least number of fixed smooth real weights that can achieve the stated translation rate.

**What worked.** The known positive weights measure the monopole and coordinate dipole contributions using their different optical phases. A weighted comparison of the reciprocal incident derivatives treats arbitrary nested shells, including very small material changes. The antipodal obstruction shows the receiver count is necessary for the stated rate.

**Limits.** At large displacement all three angular returns can decay. The placement-dependent positive receiver in the companion maintains a fixed-amplitude margin by increasing its angular resolution. The present receivers are fixed independently of placement and have a \(1/(k|c|)\) lower scale.
