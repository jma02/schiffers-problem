# Every soft solid between the radii 3.93 and 4.07 is identifiable by each single incident plane wave

**Theorem.** Set \(k=1\) in three dimensions. Suppose the true smooth regular-closed sound-soft obstacle with connected fluid exterior satisfies
\[
       \overline B_{3.93}(0)\subset D\subset \overline B_{4.07}(0).
\]
Every admissible smooth sound-soft obstacle with the same far-field pattern for one specified plane-wave direction equals \(D\). This holds for each direction independently. The competitor may have arbitrary size and topology. The true obstacle need not be a radial graph and may have an arbitrary number of components. Translation and rescaling replace the two radii by \(3.93/k,4.07/k\) about any known common center. The oscillator is above the first interior eigenfrequency of the central ball. The proof uses only the unmodified physical fields.

## 1. Uniform comparison for an arbitrary obstacle occupying a spherical core

Write \(a=3.93\), \(b=4.07\) and \(h=b-a\). The following comparison works more generally whenever \(0<a<b\) and \(h<\pi/2\) at \(k=1\). Let \(\Lambda_b\) be the outgoing exterior Dirichlet-to-Neumann map on \(S_b\) with derivative in increasing radius, \(Z_b\) the outgoing extension of a trace there, \(U_b\) the native total field of the radius-\(b\) soft sphere and \(q_b=\partial_rU_b|_{S_b}\). For the actual solid let \(f=U_D|_{S_b}\). Then
\[
 \left\|f-wq_b\right\|_{L^2(S_b)}\le w\|q_b\|_{L^2(S_b)},\qquad w=\tfrac12\tan h. \tag{1}
\]
Here is a variational derivation with no regularity constants for \(D\). First choose a supporting sphere strictly beyond \(D\), then let its radius decrease to \(b\) if there are contacts. On \(B_b\setminus D\) the exact variational forcing of the plane \(I\) at that sphere is \(\partial_rI-\Lambda_b I=q_b\). The real energy identity for \(u=U_D\) is
\[
 \Re\langle q_b,f\rangle=\int_{B_b\setminus D}(|\nabla u|^2-|u|^2)-\Re\langle\Lambda_b f,f\rangle.
\]
Extend \(u\) by zero across \(D\); this is in \(H^1(B_b)\) because the true wall is soft. It vanishes on \(B_a\). The radial multipliers of \(\Lambda_b\) have real part \(\Re h_l'(b)/h_l(b)\le-1/b\), with \(h_l\) the spherical outgoing Hankel function; this follows from the positive polynomial for \(|r h_l(r)|^2\) in §2. More precisely the inequality concerns \(\Re(h_l'(b)/h_l(b))\). Dropping angular energy and writing \(v=ru\) along rays gives the lower bound
\[
 \int_{S^2}\int_a^b(|v'|^2-|v|^2)\,dr\,d\omega
     \ \ge\ \cot h\,\|f\|_{L^2(S_b)}^2.
\]
The endpoint term in converting \(r^2|u'|^2\) is exactly canceled by the lower exterior DtN contribution \(b^{-1}\|f\|^2\). Among one-dimensional functions with fixed endpoints \(v(a)=0,v(b)\) the sine interpolant minimizes this quadratic form: its difference from any competitor has homogeneous Dirichlet ends and nonnegative energy for \(h<\pi\). The cost is \(\cot h\,|v(b)|^2\). Completing the square gives (1). In the tangent case one can apply the resulting *observation* bounds on balls of radius \(b'>b\) and take \(b'\downarrow b\); every reference sphere kernel and constant converges. Thus no trace-space regularity at an intersecting reporting surface is necessary.

For any real exterior point \(x\), \(r=|x|>b\), define \(P_b(x)\) as the norm of the map \(g\mapsto(Z_b g)(x)\) on \(L^2(S_b)\). Outside the reporting sphere one has \(U_D=U_b+Z_b f\). Therefore
\[
 |U_D(x)-W(x)|\le w\|q_b\|P_b(x),\qquad W=U_b+w Z_b q_b. \tag{2}
\]
The centering in (2) is known. For a known receiving direction the analogous inequality applies to the far operator; here point receivers are used only to certify nonzero physical paths from the native field. No extra physical incident sources are required.

## 2. Exact bounds on the spherical series

Writing \(\mu=d\cdot x/r\), the center is a plane plus outgoing round modes
\[
 W=e^{ir\mu}+\sum_{l\ge0} c_l h_l(r)P_l(\mu),\quad
 c_l=-(2l+1)i^l\left[\frac{j_l(b)}{h_l(b)}+\frac{iw}{b^2 h_l(b)^2}\right].
\]
Indeed \(j_l'-j_l h_l'/h_l=-i/(b^2h_l)\) by the spherical Wronskian. Orthogonality and the addition theorem give
\[
 \|q_b\|^2=\frac{4\pi}{b^2}\sum_{l\ge0}\frac{2l+1}{|h_l(b)|^2},\qquad
 P_b(x)^2=\frac1{4\pi b^2}\sum_{l\ge0}(2l+1)\left|\frac{h_l(r)}{h_l(b)}\right|^2 .
\]
The positive identity
\[
 |s h_l(s)|^2=\sum_{j=0}^l\frac{(2j)!(l+j)!}{2^{2j}(j!)^2(l-j)!}\,s^{-2j}
\]
can be checked by substituting the series into the squared-modulus equation \(H'''+4(1-l(l+1)/s^2)H'+4l(l+1)H/s^3=0\). The exact finite Hankel polynomial shows that its modulus square is even in \(1/s\) and has constant term one, so coefficient recurrence determines it. In particular \(s|h_l(s)|\) decreases and \(|h_l(b)|\ge(2l-1)!!/b^{l+1}\). For finite partial sums the explicit polynomial gives \(|h_l(s)|\le H_l(s)=s^{-1}\sum_{j=0}^l(l+j)!/[j!(l-j)!(2s)^j]\). Relative to its leading \(j=l\) term the absolute \(j=l-p\) term is at most \((2s)^p/p!\), yielding the convenient high-order ratio bound \(|h_l(s)/h_l(b)|\le e^{2s}(b/s)^{l+1}\). These estimates are only used for the remote or discarded part of the series.

The verifier evaluates both conormal norms through degree 80 with rigorous interval arithmetic. Beyond degree 80 it bounds the first tail by twice the first omitted term of the double-factorial majorant, and the second tail by the explicitly summed derivative of the geometric series with ratio \((b/r)^2\) after using the preceding exponential ratio bound. Monotonicity extends each computed \(P_b\) to all larger radii. In the center \(W\) the code retains modes through degree 24. Since \((2l+1)|j_l(b)|\le b^l/(2l-1)!!\) by the regular Rodrigues integral and \(|h_l(r)/h_l(b)|\le1\), the omitted value tail is at most twice the first omitted term of each of \(b^l/(2l-1)!!\) and \(w(2l+1)b^{l-1}/(2l-1)!!\). Their successive ratios are less than \(1/2\) for \(l\ge25\). This gives an absolute error below \(1.12\cdot10^{-16}\) at every tested real point. [Arb verifier](soft_radius_four_rough_squeeze.py)

## 3. Certified all-direction guards and exclusion of every rival

The same one-dimensional angular evaluation handles every physical direction because the center, pressure norm and receiving norm are rotationally covariant or invariant as appropriate. The unknown true field need not have any symmetry. Each guard is evaluated with 8,192 equal cosine-variable intervals: its midpoint trial value is reduced by the bound \((r+\sum |c_lh_l(r)|l(l+1)/2)/8192\), the omitted value tail and the right side of (2). The equatorial connector uses 512 radial midpoints, \(\mu=0\), and the finite derivative bound \(|h_l'(r)|\le(l/s)H_l(s)+H_{l+1}(s)\) for \(r\ge s=7.06\). For \(r\ge25\) the native scattered wave is bounded by (2) and the finite outgoing radial sum. The reproducible strict bounds are

| Physical test set | Uniform bound |
| --- | ---: |
| \(r=7.06\) | \(\inf |U_D|>0.0050961\) |
| \(r=10,13,16\) | \(\inf |U_D|>0.19611,0.32106,0.41042\), respectively |
| \(r=19,22,25\) | \(\inf |U_D|>0.47814,0.53143,0.57454\), respectively |
| Whole equatorial connector from \(7.06\) to 25 | \(\inf |U_D|>0.52843\) |
| All \(r\ge25\) | \(\sup |U_D-I|<0.85975\) |

Given a matching competitor, paths from infinity in the native nonzero region propagate equality up to any first contact and cannot enter its solid. Consequently the entire guards are reachable. A protruding part would supply a bounded hidden open room in the true exterior, with the native quadratures in \(H^1_0\) at energy one. The room construction uses the unbounded common exterior and both soft boundaries. It does not require the occupied true component to have been identified. In each radial band the substitution \(v=ru\) and zero extension give \(\lambda_1\ge\pi^2/h_{\rm band}^2>1\), since the largest gap is \(7.06-3.93=3.13<\pi\). For the first band the zero-extended function vanishes on the entire core \(B_{3.93}\), even if the exterior of the true wall cuts a radial ray repeatedly. All protrusions are ruled out. A proper contained rival would then give an interior fluid component with two independent real Dirichlet modes at energy one and a strictly lower ground eigenvalue. This is impossible inside \(B_{4.07}\), whose third eigenvalue is \((x_{1,1}/4.07)^2>1\) with \(x_{1,1}\) the first positive spherical \(j_1\) root. Indeed \(\sin x-x\cos x\) increases to \(\pi\) and is positive at \(x=4.07\) by writing \(0<x-\pi<1\) and using \(x\cos(x-\pi)-\sin(x-\pi)>x/2-1>0\). This proves the theorem. [Discrepancy room and third eigenvalue](porous-soft-finite-path-eigenvalue.md)

For an explicit analytic family let the distinct degree harmonics \(P_2,P_3,H_m\) be as in §4 of the normal-guard paper and set \(\rho_m^4=256+P_2+P_3+H_m\), \(m\ge4\). The value of the sum lies in \([-9,9]\), so \(3.93<\rho_m<4.07\). Its degree-one moment is zero and the distinct degree-two and degree-three parts force trivial Euclidean symmetry as in that proof. Unlike the previous small-slope family, these analytic graphs have unbounded slopes and curvatures as \(m\to\infty\). The set theorem also covers nonstar shapes obtained by adding smooth handles within the annulus and disconnected true solids with any finite number of smooth flecks outside a filled core. [Normal guards and harmonic example](soft-perforated-normal-guards-and-separated-arrays.md)

## 4. Shape-free guard construction at every frequency in dimension at least three

The trace estimate (1) holds in any \(n\ge3\) with \(w=\tan(k(b-a))/(2k)\) at physical frequency \(k\) when \(k(b-a)<\pi/2\). In the radial form now set \(v=r^{(n-1)/2}u\). The additional volume potential \((n-1)(n-3)/(4r^2)\) is nonnegative; the exterior DtN cancels or exceeds the endpoint correction \((n-1)/(2b)\). To verify the last claim the outgoing degree-\(l\) solution is a constant times \(r^{-(n-2)/2}H_\nu^{(1)}(kr)\) with \(\nu=l+(n-2)/2\ge1/2\). In Nicholson's positive integral for \(J_\nu^2+Y_\nu^2\), put \(u=2s\sinh t\). Then \(s|H_\nu^{(1)}(s)|^2\) is the integral of a positive constant times \(K_0(u)\cosh(2\nu t)/\cosh t\). At fixed \(u\) the variable \(t\) decreases with \(s\), and the hyperbolic quotient increases with \(t\) since \(2\nu\tanh(2\nu t)\ge\tanh t\). This proves the required sign. [Nicholson's integral, DLMF (10.9.30)](https://dlmf.nist.gov/10.9.E30)

In particular for every fixed sphere, however high its dimensionless radius, a sufficiently narrow *two-sided set squeeze* around that sphere guarantees that every matching obstacle is contained in the true obstacle, uniformly for every single incident direction. On a positive-clearance compact meridional rectangle the spherical reference field has only finitely many \((r,\mu)\) zeros by the angular-fiber theorem; one may select finite guard radii avoiding their radial projections and a connector cosine avoiding their angular projections. Choose the outer guard in the uniform remote seed, and every radial spacing with strict margin below \(\pi/k\). The centered bound (2) tends uniformly to zero on these surfaces as the squeeze width decreases, by smooth dependence of the spherical response kernels and bounds on the fixed positive-clearance receiver maps. The native fields then pass the same tests even for arbitrarily rough squeezed shapes. At computable radius in three dimensions the certified rational search of the normal-guard paper terminates with such a positive set tolerance by using the explicit round-mode tail estimates here, without any slope input. The core and outer radii are requirements only on the true obstacle. For sufficiently narrow squeezes below the spherical third-index threshold the same extra argument as §3 gives full uniqueness. [Finite angular/radial search, §5](soft-perforated-normal-guards-and-separated-arrays.md)

**What worked.** The angular pressure ball of an arbitrary true obstacle follows from a one-dimensional sharp variational inequality and two known enclosing radii. Its center removes half of the worst-case size error. Seven spherical guards then convert the uniform physical comparison into an all-rival uniqueness theorem with concrete thresholds.

## 5. A second validated case at the repeated spherical eigenvalue

Running `soft_radius_four_rough_squeeze.py --endpoint` uses \(a=4.40,b=4.50\), the same degree orders and eight guards at \(7.50,10,13,16,19,22,25,28\). The worst certified guard lower modulus is \(0.0152739\), the connector lower modulus is \(0.53610\), and the scattered field modulus beyond 28 is below \(0.90061\). Thus every shape in this larger-radius bracket excludes every protruding rival for each incidence. The following interior conclusions require no further physical calculations.

* All true shapes with \(B_{4.40}\subset D\subset B_{x_{1,1}}\) are fully identified, including the exact repeated eigenvalue at the outer endpoint. A proper regular-closed subset misses an open ball in the outer ball, so strict third-eigenvalue domain monotonicity gives \(\lambda_3(D)>1\), componentwise if needed. Strictness follows by zero-extending three independent low modes and choosing a combination orthogonal to the first two ball modes; equality would make the combination a ball eigenfunction vanishing on the open missing region. The endpoint sphere itself is identified by the all-frequency sphere theorem.
* The reporting radius can actually be attained by nonspherical analytic shapes too. For \(E\) with semiaxes \((4.40,4.50,4.50)\), stretching the unit ball gives \(\lambda_3(E)\ge x_{1,1}^2/4.50^2+(4.40^{-2}-4.50^{-2})\pi^2/4>1\). The extra summand comes from the first coordinate's one-dimensional Dirichlet Poincaré inequality on unit-ball slices. For completeness \(4.492<x_{1,1}<4.497\) follows by bracketing the first post-\(\pi\) zero of \(\sin x-x\cos x\) between those rational numbers by alternating sine and cosine series. Consequently every \(B_{4.40}\subset D\subset E\) is identified, including rough and asymmetric choices, even though the circumradius alone can exceed the threshold.
* Genuinely high-index true obstacles also follow under a different geometric condition. If \(D\) has no open analytic wall patch, a strictly contained matching rival is impossible: its exterior analytic field would vanish on an exposed open patch of the true wall, and some real projection there has nonzero gradient on a smaller patch by Cauchy uniqueness. For a concrete high-index \(C^2\) example take the closure of \(\{|x|^2+10^{-6}\sum_{i=1}^3\sum_{j\ge1}2^{-j}|x_i-q_j|^3<4.5^2\}\), with \(q_j\) enumerating the distinct rationals in \([-5,5]\). It contains \(B_{4.497}\), since the added term there is below \(0.0026\), and is contained in \(B_{4.50}\). Hence \(\lambda_3(D)<1\). Its strongly convex wall is \(C^2\) and carries no nonconstant real-analytic arc: at a transverse crossing of a rational coordinate level a constituent's one-sided third derivatives along the candidate analytic arc have a positive jump, and all other crossing jumps are nonnegative, with domination by the summable weights. An analytic open patch is excluded. This conclusion does not require an analytic true obstacle. [Dense-ridge construction](dense-ridge-hard-solids.md) [Exposed patch argument](connected-field.md)

**What failed and what remains.** The exterior guards need an independent argument for buried rivals. Here the entire true obstacle is below the third Dirichlet eigenvalue of the outer ball, although the core is already above its ground-state frequency. The finite calculations establish the given bracket and do not determine its optimal width or a high-index two-sided neighborhood.
