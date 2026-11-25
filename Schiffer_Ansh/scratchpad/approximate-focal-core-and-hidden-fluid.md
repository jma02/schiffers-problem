# Stable occupied guards from approximate focal columns, and a cavity countertest

Use one incident traveling plane \(I=e^{ikd\cdot x}\) and its full complex three-dimensional far field \(F\), normalized by \(e^{ikr}/r\). The following sufficient conditions use only receiver coefficients, a specified focal trial, and any stated tail bounds. They allow a genuinely nonzonal error in the trial. Ordinary far-field proximity alone does not imply even occupation of a fixed interior ball.

## A weighted coefficient error with no line-source assumption on the actual column

Choose a unit complex phase \(c\) and form \(S=(cF(\omega)+\overline{cF(-\omega)})/2\) and \(T=(cF(\omega)-\overline{cF(-\omega)})/(2i)\). Let \(S_0\) be a model projected far field, for example the negative far transform of a real positive density on a specified line segment. Its regular complement can be any specified \(T_0\), including zero. Denote the resulting reference real total quadrature by \(V_0\), given explicitly by the [focal-line formula](focal-line-measured-solid-core.md). Its identified real singular set is assumed contained strictly inside the desired guard.

About any center \(a\), expand \(e^{ik\omega\cdot a}(S-S_0)\) in normalized spherical harmonics \(Y_{\ell m}\) on \(S^2\), and write \(e_\ell\) for its coefficient vector. Put \(b_\ell=\sqrt{(2\ell+1)/(4\pi)}\). At a prescribed radius \(R\), define
\[
\begin{split}
 D_R&=k\sum b_\ell\|e_\ell\|_2\,|h_\ell^{(1)}(kR)|,\\
 N_R&=k^2\sum b_\ell\|e_\ell\|_2
       [\ell |h_\ell^{(1)}(kR)|/(kR)+|h_{\ell+1}^{(1)}(kR)|],\\
 L_R&=(k/R)\sum b_\ell\|e_\ell\|_2
                   \sqrt{\ell(\ell+1)}\,|h_\ell^{(1)}(kR)|.
\end{split}
\]
These quantities control the value, radial derivative and tangential gradient of the outgoing error field outside that ball. Indeed its \(\ell,m\) term is \(ki^{\ell+1}e_{\ell m}h_\ell^{(1)}(k|x-a|)Y_{\ell m}(\widehat{x-a})\), matching exactly its measured far coefficients. Use the addition theorem for harmonic values and gradients, the derivative recurrence, and the decreasing modulus of the spherical Hankel functions (also immediate from their positive modulus-squared polynomial). Finite sums bound the partial waves; convergence of the displayed series supplies a continuous value and gradient up to the reporting sphere. Its interior equation on the outside follows by local distributional convergence, and agrees with the actual outgoing germ near infinity by the outgoing expansion.

The regular Herglotz remainder contributes at most \(h=k\|T-T_0\|_1/(4\pi)\) and \(kh\) to value and full gradient. Thus a spherical guard at the same center has errors \(\epsilon_f=D_R+h,\ \epsilon_g=N_R+kh\) in its real Dirichlet and normal traces. The true real quadrature agrees with this measured continuation in every region accessible from infinity in the intersection of the physical and guard exteriors. No exact line or symmetry condition on \(F\) is assumed.

More generally take any bounded smooth guard \(G\) with connected boundary and exterior, containing the model singular support in its interior. One reporting ball, for the *error alone*, can be placed strictly inside \(G\), regardless of the length of the model segment. Alternatively use finitely many centers and radii with \(\bigcap_j\overline B_{R_j}(a_j)\Subset G\) for which the corresponding coefficient sums are finite. Their convergent error fields agree on overlapping ball exteriors: the complement of two closed balls is connected, and each agrees with the same far germ. At each \(x\in\partial G\) take bounds from any ball whose exterior contains \(x\), using \(N_{R_j}+L_{R_j}\) for the arbitrary normal derivative. This certifies a continuation all around an elongated or nonconfocal guard. The same construction works for a finite union of model segments inside this guard.

## An explicit occupancy inequality for arbitrary competitors

Suppose \(G\subset B_L(b)\), \(kL<\pi\), and the measured bounds on its boundary imply, for the continued real phase \(V\),
\[
 V\le-a_0<0,\qquad |V|\le A,\qquad \partial_\nu V\ge b_0>0,\qquad
 a_0b_0|\partial G|>{k^2|G|A^2\over j_0(kL)^2},
 \qquad j_0(s)={\sin s\over s}.
\]
Then \(\overline G\) is contained in every admissible \(C^2\) soft generator, with no shape, topology, or location prior on that generator. Also \(G\) is contained in its material interior. The pointwise normal inequality can be replaced by the directly integrated strict inequality \(-\int_{\partial G}V\partial_\nu V>k^2|G|A^2/j_0(kL)^2\), provided the nonzero trace is still verified everywhere. A robust integral certificate follows by bounding its perturbation by \(\int_{\partial G}(|V_0|\epsilon_g+|\partial_\nu V_0|\epsilon_f+\epsilon_f\epsilon_g)\).

For the proof, if \(\overline G\not\subset K\), a path from an interior free point to infinity in the connected physical exterior has a last hit of the closed guard at a free point. This exposes a free half-neighborhood where the measured and physical real phase agree. Exposed free points are relatively open and closed in the guard boundary: a limit at an unknown soft wall would have zero physical trace, contradicting \(V\ne0\); a free limit is exposed by its connected half-chart. Connectedness gives the measured Cauchy data everywhere on the guard. Let \(W\) be the physical real field, zero-extended through the material inside \(G\). Then
\[
 \int_{\partial G}V\partial_\nu V=\int_G(|\nabla W|^2-k^2 W^2).
\]
In the free part of \(G\), \(|W|\le A j_0(k|x-b|)/j_0(kL)\le A/j_0(kL)\). Indeed this comparison function is positive, solves Helmholtz on \(B_L\), and dominates both \(W,-W\) at the guard and all inner soft walls. The first Dirichlet eigenvalue of any such free part is at least \(\pi^2/L^2>k^2\), so testing the positive part of either difference gives the comparison. The integral identity now contradicts the strict assumed inequality. This specializes the [general occupied-guard argument](two-phase-heat-occupancy.md) to an explicit stable test using only one real phase.

## A quantitative trial and a physical off-axis residual

Take focal endpoints \(\pm e\), unit half-length, center zero, density \(m=1/\log3\), model complement \(T_0=0\), and a spherical guard of radius \(R=3/2\). The static model on this sphere is \(V_{\rm stat}=1-m\log[(\xi+1)/(\xi-1)]\). Its least \(-V_{\rm stat}\) is \(m\log[(\sqrt{13}/2+1)/(\sqrt{13}/2-1)]-1>0.138\), and its greatest is \(m\log5-1<0.465\). Its outward derivative is at least \(2m(R-1)/(R+1)^3>0.0582\), by differentiating every axial Newton kernel. For arbitrary \(d\) and \(k\le0.02\), replacing the static model by its real cosine model costs at most \([R^2/2+m(R+1)]k^2\) in value and \((R+3m)k^2\) in normal derivative. The derivative follows by differentiating \((1-\cos(ks))/s\) and \(|\partial_r s|\le1\).

Consequently a total measured value error at most \(0.01\) and normal error at most \(0.005\) relative to the cosine model allow \(a_0=0.12,\ b_0=0.05,\ A=0.50\). The spherical guard inequality holds with a strict margin: its right side divided by area is \(k^2 R A^2/[3j_0(kR)^2]<0.000051\), whereas \(a_0 b_0=0.006\). This test forces the entire fixed ball at original electrical scale \(k\), while leaving arbitrary nonzonal measured coefficient error subject to the explicit bounds.

For a genuine physical example prescribe in the real-source construction the above positive line and an additional positive point of strength \(10^{-3}\) at \(p\perp e,\ |p|=1/4\), with a transverse traveling incidence. The static unit-potential wall is a small regular normal graph over the strict nonball prolate. Directly, along rays from the origin beyond radius \(1.5\) the potential of each source is strictly decreasing, it exceeds one everywhere on and inside \(B_{1.5}\) (use the line formula), and tends to zero. It bounds one regular analytic solid. It is not an ellipsoid of revolution about the chosen line: at the same axial value and cylindrical radius the off-axis source creates a nonconstant potential in azimuth. The [physical distributed-source theorem](soft-distributed-phase-sources.md) realizes this projected source for all sufficiently small positive \(k\). The true walls remain nonaxisymmetric about that line and nonball by convergence to this static wall; a ball would have an exterior Newtonian monopole, incompatible with the measured positive segment-plus-point static source by continuation off their union. The projected residual itself is nonzonal and nonzero. The complementary Herglotz contribution is \(O(k^2)\).

For a residual point source of absolute weight \(w\) at \(|p|=s<R\), the addition theorem gives \(b_\ell\|e_\ell\|_2=w(2\ell+1)|j_\ell(ks)|\). The bounds
\[
 |j_\ell(x)|\le {x^\ell\over(2\ell+1)!!},\qquad
 |h_\ell^{(1)}(z)|\le {e^z(2\ell-1)!!\over z^{\ell+1}}\quad(x,z>0)
\]
yield \(D_R\le w e^{kR}/(R-s)\) and \(N_R\le w e^{kR}(1+2s/R)/(R-s)^2\). The first Bessel bound follows from the plane integral with weight \((1-u^2)^\ell\). For the second, successive coefficients in the finite spherical Hankel polynomial, compared backward to the leading coefficient \((2\ell-1)!!\), cost at most \(1/j!\) after \(j\) backward steps. This example satisfies both tolerances for all sufficiently small \(k\), although its actual projected pattern has no single-line representation. Indeed a line measure equivalent to the segment plus off-axis point would be the same distribution by Rellich, unique continuation off their union and local integrability.

The coefficient inequalities are implementable from finitely many orders **if there is a certified tail**. For example suppose merely the residual has some compact signed or complex source representation of total variation at most \(M\) in \(B_s(a)\), \(s<R\). Let \(q=s/R\). Integrating the preceding point bounds shows the tail after degree \(J\) in \(D_R\) is at most \(M e^{kR}q^{J+1}/[R(1-q)]\). For \(N_R\) the bound is
\[
 {M e^{kR}q^{J+1}\over R^2}
 \left[{3J+4\over1-q}+{3q\over(1-q)^2}\right].
\]
The full-gradient version uses \(4\ell+2\) in place of \(3\ell+1\) in this geometric sum. Prior support and variation are one sufficient way to prove the tail, independent of the finite observed residual coefficients. One may instead supply direct analytic bounds on those coefficients, and an ordinary \(L^1\) or \(L^2\) bound for the complementary measured angular tail. The physical example has a literal one-point residual.

## Why ordinary angular error can conceal a fixed fluid cavity

Take any of the smooth strict nonball physical reference solids \(D\) just described. Choose a fixed smaller ball \(H\Subset B_{1.5}\subset D^\circ\) with \(k^2<\lambda_1(H)\). There are connected smooth admissible soft solids \(K_j\subset D\) whose exterior contains all of \(H\), and whose ordinary far fields tend to that of \(D\) in **every** \(C^m\) norm of both angular variables. They converge uniformly even on each fixed compact subset of the complex receiver and incident quadrics. One may simultaneously cover any prescribed compact frequency interval strictly below \(\sqrt{\lambda_1(H)}\). The cavity size is independent of \(j\).

To construct them cut out \(H\) and a tube of width tending to zero about a fixed smooth embedded arc joining \(H\) to the outer wall. Choose positive-width mouths and round the joins, removing a little extra material so that \(H\) stays wholly fluid. In the present ball-topology reference one can use a straight transverse route and make \(K_j\) connected, with smooth connected boundary and connected exterior. They eventually contain every compact subset of \(D^\circ\setminus(\overline H\cup\text{arc})\), and all are contained in \(D\setminus H\).

For a fixed enclosing sphere, zero-extend the Dirichlet energy spaces through these solids. Their weak limits vanish almost everywhere on \(D^\circ\setminus\overline H\) because the arc has zero volume. The resulting limiting space is the orthogonal direct sum (in the energy norm) of the usual exterior Dirichlet space for \(D\) and \(H^1_0(H)\). Conversely both summands lie in every approximating energy space, so recovery is immediate. The limiting exact-DtN outgoing problem has trivial kernel by Rellich in the exterior and the chosen nonresonance in the cavity. For clarity, the uniform energy bound follows by contradiction: normalized solutions with loads tending to zero have a weak \(H^1\), strong \(L^2\) limit solving this direct sum. It is zero. Adding a sufficiently large positive \(L^2\) term to the real truncated form gives a uniform coercive estimate: the outer spherical outgoing DtN has nonpositive real part, and zero extension through the arbitrary inner material does not change this estimate. Testing by the solutions then contradicts normalization. Limits of physical solutions for the original plane therefore give \(U_D\) on the exterior and zero in the isolated cavity.

Interior elliptic estimates on a fixed exterior annulus give convergence of all the enclosing-sphere derivatives on a slightly smaller annulus. Its Green far integral and the incident trace depend holomorphically on the complex receiver and incident directions. For incident directions in any given compact complex subset the truncated loads are uniformly bounded and vary continuously. The preceding compactness argument works along all convergent subsequences of these parameters and of the real frequencies, giving local uniform convergence on the complex quadrics. Cauchy estimates give convergence of all real angular derivatives. The same applies to the antipodal-conjugate projected records. The width or reach of the competing solid is not bounded from below for this construction.

It follows that no positive absolute tolerance on any finite set of angular coefficients, on any fixed collection of ordinary smooth norms, or on the sup norm over any fixed compact complex angular aperture can certify that even a smaller fixed ball in the proposed core is occupied by unrestricted generators. In the limit the unperturbed reference may itself be completely identifiable from its exact column. Its finite-error obstruction is produced by physical competing plane waves and an actual fluid chamber, rather than by a formal high-order outgoing multipole. In conjunction with the positive result, when such a sequence approximates a strictly passing reference, the weighted high-order residual must eventually exceed the allowance somewhere, or the required weighted tail series must fail to converge.

## An ordinary far-field tolerance for convex candidates in a small enclosure

Assume that the reference is physical, with real-source projection \(S_*\) represented by a signed measure of total variation \(M\) in \(B_g(0)\) in the normalization \(e^{ikr}/r\). Its known continued real total field satisfies \(V_*\le-a<0\) all around \(|x|=p>g\). Use real phase \(c=1\). Fix the candidate enclosure \(B_L(0)\), with \(p<4L,\ kL\le1/12\). Every **convex** soft candidate \(K\subset B_L\) that fails to contain \(\overline B_g\) has an explicit positive gap in ordinary \(L^2(S^2)\) from the reference column. The reference itself need not be convex. The concentration loss can be large because the gap is obtained by inward continuation over a finite clearance.

By separation there is a direction \(n\) with \(\sup_{x\in K}x\cdot n<g\). At \(P=pn\) the physical \(\Re U_K(P)\ge0\) by the [small-body guard bound](nested-gaussian-pressure.md), Experiment 6. For a fixed \(t>\max(0,(L^2-p^2)/(2(p-g)))\) choose \(A\) strictly between \(Q=\max\{t+g,\sqrt{t^2+2tg+L^2}\}\) and \(R=t+p\). The ball of radius \(Q\) around \(o=-tn\) contains both the source model and \(K\). In particular \(P\), which is on the radius-\(R\) sphere about \(o\), can be approached from infinity without crossing either set.

Write \(\delta=\|F_K-F_*\|_2\), and restrict to \(\delta\le1\). The difference of outgoing real-source fields \(W=w_{S_K}-w_{S_*}\) on radius \(A\) has the uniform bound
\[
 B={1+kL\over1-3kL}
  +{2k\over\sqrt{4\pi}}(\|F_*\|_2+1)+{M\over A-Q}.
\]
Indeed the pointwise Yukawa estimate of the same small-body calculation gives \(|w_K|\le(1+kL)/(1-3kL)\) everywhere outside \(K\). Decomposing its physical complex layer into real and imaginary layers shows \(\Re w_{S_K}\) differs from \(\Re w_K\) by an entire Herglotz term bounded by \(k\|T_K\|_1/(4\pi)\). The imaginary part of \(w_{S_K}\) is likewise bounded by \(k\|S_K\|_1/(4\pi)\) from the sine kernel. Both projected \(L^2\) norms are at most \(\|F_K\|_2\). The last term in \(B\) bounds the compact reference layer by its variation and clearance.

Write \(q=A/R\). Choose any \(J\) for which
\[
 B e^{kR}\sqrt{\sum_{\ell>J}(2\ell+1)q^{2\ell+2}}<a/2 .
\]
This bounds the high-mode pointwise error at \(P\) by Parseval on radius \(A\) and the addition theorem. The spherical Hankel quotient is bounded by \(e^{kR}q^{\ell+1}\), using the preceding upper bound and \(|h_\ell(z)|\ge (2\ell-1)!!/z^{\ell+1}\) from its positive squared-modulus polynomial. Low modes use \(\|e^{ik\omega\cdot o}(S_K-S_*)\|_2\le\delta\); the regular complementary difference at \(P\) costs at most \(k\delta/\sqrt{4\pi}\). Since the physical and continued reference values differ by at least \(a\), it follows that
\[
 \delta\ \ge\
 \min\left\{1,\ {a\over
  2k\left[(4\pi)^{-1/2}
       +\sqrt{\sum_{\ell=0}^J b_\ell^2|h_\ell^{(1)}(kR)|^2}\right]}\right\}.
\]
All constants are independent of the separating direction and unknown candidate. The positive line-plus-point example above permits any \(1<g<p=1.5\). Its interval computations, including the unrestricted weighted data test, are in [the rational checker](approximate-focal-core-check.py).

**What worked.** Outgoing harmonic coefficients with the Hankel weights appropriate to the guard radius control the two physical Cauchy quantities that enter an integrated interior test. For convex candidates a separating plane supplies a shifted spherical continuation estimate, giving an ordinary far-field tolerance.

**What failed.** Fixed-aperture complex angular regularity, arbitrarily many unweighted derivatives, and any finite list of measured modes can all survive removing an entire fixed interior ball. None supplies the needed inward continuation bound by itself.
