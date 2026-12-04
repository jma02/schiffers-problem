# An explicit upstream support from a single plane near the planar unit disk

Let \(d\) be any prescribed incident direction and let \(D\) be a bounded sound-soft planar solid with connected exterior satisfying \(B_{1-\delta}\subset D\subset \overline B_{1+\delta}\). Let \(K\subset\overline B_{1.01}\) be any competing admissible sound-soft solid star-shaped about some point of its interior. The star center is unknown. In particular the competing solid may be any convex solid in the reporting ball. If the full complex far fields are equal at \((k,d)\), then

\[
                 h_K(-d)>\tfrac14
\]

under either of the following hypotheses (lengths are in unit-radius coordinates).

* \(k\ge2000\) and \(\delta\le10^{-6} k^{-3/2}\). This allows any host under the stated two-sided disk squeeze. At \(k=2000\) the permitted deviation is approximately \(1.1180\times10^{-11}\) radii.
* \(k\ge5\times10^{15}\), \(\delta\le.001\), and \(D\) is convex. This uses only monotonicity of the tangent on a convex arc. There are no curvature bounds on either wall.

The same proof allows a protruding rival anywhere in the indicated reporting ball and an arbitrarily thin buried rival. These are finite-frequency, exact-column necessary conditions on one **support direction**. The explicit residuals below apply to the candidate field on the tested native wall arc. No far-field noise tolerance of the same size is asserted. The [reflected-chord argument](buried-convex-reflected-chord-input.md) gives the asymptotic target \(1/\sqrt2\) in this direction under smooth host convergence. This finite test yields the weaker height \(1/4\) under the stated explicit assumptions.

## 1. A source budget for a missed support plane

Rotate so that \(d=(1,0)\) and suppose \(K\subset\{x_1\ge-.25\}\). Write the rival total as \(I+w\), \(I=e^{ikx_1}\). Use the cubic step \(H(t)=3t^2-2t^3\) on \([0,1]\), extended by its endpoint constants outside. Its weak derivatives obey \(|H'|\le1.5\), \(|H''|\le6\). Put

\[
 L(x_1)=H((x_1+.35)/.08),\quad S(r)=1-H((r-1.03)/.17),\quad \eta=1-LS.
\]

The extension by zero of \(\eta w\) is outgoing with a free-space source \(f=(\Delta\eta)w+2\nabla\eta\cdot\nabla w\) supported in \(\{y_1\ge-.35,\ |y|\le1.2\}\). The cutoff is identically zero near \(K\). The derivative bounds give \(\|\nabla\eta\|_\infty<28,\ \|\Delta\eta\|_\infty<1500\). Every tested point below lies where \(\eta=1\).

For the radius-only estimate take the outgoing field \(v=I+w-H(|x|-2)I\), which has zero wall trace. Its force has \(L^2\)-norm at most \(\sqrt{5\pi}(3k+6.75)\). Center the star-shaped Morawetz identity at a star center \(c\) of \(K\), with observation/source ball \(B_5(c)\). Both support and observation regions fit in it. The multiplier \((x-c)\cdot\nabla+1/2-ik\max(5,|x-c|)\) gives a bound for \(\|(\nabla v,kv)\|_{L^2(B_5(c)\setminus K)}\) of \(2\sqrt{25+(5+1/(2k))^2}\) times the force norm. This follows by Cauchy–Schwarz in the integrated identity with nonpositive wall flux; the sign uses only star-shapedness. The step function used here is \(C^{1,1}\), sufficient by approximation. Subtracting \(I\) on \(B_{1.2}\) and bounding the two separate norms gives \(\|\nabla w\|_2<228 k\), \(\|w\|_2<228\). Thus for \(k\ge2000\),

\[
       \|f\|_1\le1.2\sqrt\pi\,228(56k+1500)<35000 k.             \tag{1}
\]

This estimate is independent of a star-shaped height or the curvature of \(K\). [Detailed outgoing identity](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/convex-silhouettes-without-curvature-bounds.md)

Write \(\Phi_k(R)=iH_0^{(1)}(kR)/4=e^{ikR}a_k(R)\). For \(\Re R>0\),

\[
 |a_k(R)|\le c/\sqrt{k\Re R},\qquad |a'_k(R)|\le c/[2\sqrt k(\Re R)^{3/2}],
 \qquad c=\sqrt{2/\pi}/4<.2.
\]

Indeed, apart from its constant phase,
\[
 a_k(R)=\frac c{\sqrt\pi}\int_0^\infty
        (kR+it/2)^{-1/2}e^{-t}t^{-1/2}\,dt .
\]
This identity follows by substitution in the integral for \(K_0\) at positive argument and analytic continuation to the right \(R\)-half-plane. Differentiation under the integral gives the derivative estimate. [NIST integral representation](https://dlmf.nist.gov/10.32.E8), [Hankel connection formula](https://dlmf.nist.gov/10.27.E8)

## 2. An exponentially small rival trace average on a circular arc

Use \(X(t)=(t,g(t))\) with \(g(t)=\sqrt{1-t^2}\) on \(I_0=[-.59,-.40]\), midpoint \(t_0=-.495\), half-length \(b=.095\). Test the scattered trace against \(e^{-ikt}e^{-1.5k(t-t_0)^2}dt\). The incident average divided by the positive window mass \(M\) is exactly one, and \(M>.60/\sqrt k\) by integrating over \(|t-t_0|\le1/\sqrt{1.5k}\).

To bound the same normalized integral of one kernel, shift the segment to \(t=u-is\), \(0\le s\le h=.05\), including the vertical sides. For any allowed source \(y=(y_1,y_2)\), put \(A=y_1-u\ge .05\), \(B=\Re g-y_2\), and \(C=\Im g/s\) with the continuous convention at \(s=0\). The elementary identity \(C=u/\Re g\) for this negative real \(u\) gives \(-.732<C<0\), as \(\Re g\ge\sqrt{1-u^2}\). Write \(c_0=|C|\). For the outgoing continuation \(R=\sqrt{(t-y_1)^2+(g-y_2)^2}=p+iq\) the squared radicand has real and imaginary parts

\[
 A^2+B^2-s^2(1+C^2),\qquad 2s(A+CB).
\]

One has \(p\ge\sqrt{A^2-C^2s^2}>.034\). Indeed evaluate the monic quadratic equation for \(p^2\) at \(A^2-C^2s^2\); its value is \(-(Cs^2+AB)^2\). At \(s=0\) the chosen square root is positive. Any potential negative-real-axis crossing would require \(A+CB=0\), when the radicand is positive since \(|Cs|<A\). Next \(q\ge-c_0s\). Only \(A+CB<0\) needs a check. It entails \(|B|>A/c_0\) and

\[
 p^2\ge A^2+B^2-s^2(1+c_0^2)\ge (|B|-A/c_0)^2,
\]

the last inequality using \(s c_0<A\). Now \(q=s(A+CB)/p\) gives the claim. Consequently \(\Im(R-t)\ge(1-.732)s\). The entire horizontal integral has an exponential factor bounded by \(\exp[-k((1-.732)h-1.5h^2)]\). On the two vertical sides the bound is \(\exp[-1.5 k(b^2-h^2)]\). In both cases the exponent coefficient exceeds .00964. The total contour length is .29. Multiplying by (1) and dividing by \(M\) gives the normalized scattered-trace bound

\[
 35000 k\,\frac{.29c}{.60\sqrt{.034}}e^{-.00964 k}<.155
 \quad(k\ge2000).
\]

For the actual host top write \(g_D(t)=\max\{y:(t,y)\in D\}\). The disk squeeze gives \(|g_D-g|\le2\delta\) on the tested interval, even for a nonconvex host. The top points are accessible from above at fixed first coordinate, with no rival material on these lines. Rellich equality from the common exterior would therefore make the rival total vanish there. On the vertical segments between these top points and \(X(t)\) the real source distance is at least .05. The kernel's full gradient on each segment is bounded by \(c\sqrt{k/.05}(1+1/(.10k))\). The normalized testing error of changing from \(g\) to \(g_D\) is at most this bound times \(2\delta\|f\|_1\). It is less than .063 for \(\delta\le10^{-6}k^{-3/2}\). The incident wave does not change under this vertical shift. The actual rival total has normalized trace modulus greater than .78 on average, contradicting a missing support plane at a collision.

## 3. A fixed-width convex host neighborhood at all sufficiently large explicit frequencies

Now take \(I_1=[-.57,-.45]\) and write \(X_D(t)=(t,g_D(t))\). Convexity makes \(g_D\) concave. On the larger interval \([-.62,-.40]\) its displacement from the circular top is less than .0013 from the disk squeeze with \(\delta\le .001\). The two difference quotients of span .05 and the circular slope bound give \(0\le g_D'\le .86\) on \(I_1\); the total variation of the slope is at most .86. Corners, when allowed, obey the same one-sided bounds.

For \(\phi(t)=|X_D(t)-y|-t\), the unit vector from source to test has negative first coordinate, so \(\phi'\le-.14\) wherever defined. Its total derivative variation satisfies

\[
 \operatorname{Var}(\phi')\le (1+.86^2)\,.12/.10 +.86.
\]

Indeed \(R=|X_D-y|\ge .10\), and differentiating the range gives the absolutely continuous curvature of the distance, bounded in mass by \(\int |X_D'|^2/R\), plus \(v_2 dg_D'\) where \(|v_2|\le1\). The kernel amplitude is bounded by \(A=c/\sqrt{.10k}\) and has variation at most \(V=c\sqrt{1+.86^2}\,.12/(2\sqrt k\,.10^{3/2})\). On the actual arc use uniform measure \(dt/.12\) and multiply by \(e^{-ikt}\). One Stieltjes integration by parts bounds the normalized scattered trace by

\[
 \frac{\|f\|_1}{.12 k}\left[\frac{2A+V}{.14}+
       \frac{A\operatorname{Var}(\phi')}{.14^2}\right]
 <3.14\times 10^7/\sqrt k.
\]

This is below .444 at \(5\times10^{15}\) and decreases thereafter. No derivatives of curvature occur. The [150-bit Arb checker](upstream_trace_constants.py) verifies all rounded constants in both experiments.

## 4. A fixed interior ball with entirely numerical constants

A conservative extension supplies a specified full-dimensional core. Assume that \(D\) is convex, \(\delta\le10^{-6}\), \(K\subset B_{1.0001}\), and \(k\ge10^{52}\). Under a match, the closed convex hull of \(K\) contains \(\overline B_{.02}(-.057d)\). This is a ball in the material itself when \(K\) is convex. The very large explicit threshold comes from estimating a derivative on a nearly tangent ray. The [all-support asymptotic rate](reflection-core-sharp-trace-rate.md) gives a much larger limiting ball with a qualitative constant.

In the running coordinates it suffices to show that both transverse heights exceed .9995. Suppose \(y_2\le.9995\) on \(K\). Replace the first cutoff factor in §1 by \(1-H((y_2-.99951)/.0001)\) and keep its radial factor. The source is supported in \(y_2\le.99961\), with \(\|f\|_1<1.5\times10^7 k\) for \(k\ge10^6\), by the same product derivative bounds. On \(.006\le t\le.018\) the actual upper graph satisfies \(-.023\le g_D'(t)\le-.002\), by concavity, secants of span .003 and the circle squeeze on \([.003,.021]\). At each such point \(g_D(t)-y_2>.00022\). The unit vector \(v=(X_D-y)/|X_D-y|\) satisfies \(v_2>.00022/2.21\), since the source and test radii are at most 1.2 and 1.000001. Consequently \(\phi'=v_1-1+g_D' v_2\le-.002(.00022)/2.21\). The top is directly accessible along the upwards vertical ray, which is entirely above the source height once the wall is reached. Use §3 with interval length .012, minimum distance .00022 and derivative variation bounded by \((1+.023^2).012/.00022+.023\). The checker gives a normalized scattered-trace upper bound less than \(2.32\times10^{25}/\sqrt{k}\), below .232 at the stated threshold. Reflection in the incident axis gives the lower transverse support without changing the illumination.

Take points \(p_+,p_-\in K\) giving these heights and \(v\in K\) with \(v_1<-.25\) by §3. Each \(p_\pm\) is less than .035 from \((0,\pm1)\), by the reporting radius and the two heights. The ideal triangle with vertices \(v,(0,1),(0,-1)\) contains \(\overline B_{.057}((-.057,0))\). Indeed at \(-.114\le x_1\le0\) its section is centered at \(t v_2\) with half-length \(1-t\), where \(0\le t=x_1/v_1\le.114/.25\). Thus this section contains \([-.057,.057]\). Moving its two equatorial vertices by at most .035 changes each support value by at most .035. The asserted ball follows. This numerical core is a separate high-frequency illustration; the \(k=2000\) calculation above supplies one upstream support only.

**What worked.** An explicit source cutoff separates the entire rival from the incident-side testing patch even as the rival inradius collapses. Moving the known circle into a complex strip substantially improves the usable frequency at the price of a small geometric neighborhood. Direct integration on the actual convex boundary preserves a fixed neighborhood with no curvature regularity in the constants.

**What failed.** The trace comparison with the circle loses \(k^{3/2}\delta\) after the source estimate. One integration by parts accommodates arbitrary curvature concentrations, but gives only an inverse square-root frequency gain after the same source bound. These losses account for the numerical scales and leave the stronger asymptotic upstream height unresolved at moderate frequencies.
